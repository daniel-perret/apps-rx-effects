#### Two-stage canopy severity model: helper functions
#
# Shared by 1.0_build_training_data.R, 2.0_train_models.R and
# 3.0_predict_burn_unit.R. Defines constants and functions only; sourcing it
# changes nothing on disk.
#
# Model is broken into stages so that outcomes are ordered:
#   stage 1: Closed vs Impacted (Open + Early Seral)
#   stage 2: Open vs Early Seral, among impacted pixels
# With p1 = P(impacted) and p2 = P(Early Seral | impacted):
#   P(Closed) = 1 - p1,  P(Open) = p1 * (1 - p2),  P(Early Seral) = p1 * p2
# Three forests are trained (see 2.0_train_models.R): stage1 (first entries),
# stage1_cs (later entries, trained on pixels that were Closed before the burn)
# and stage2 (both pathways).

library(tidyverse)
library(randomForest)
library(sf)
library(terra)

# ---- 1. constants ----

class_levels  <- c("Closed", "Open", "Early Seral")
class_colors  <- c("Closed" = "#2c7a3f", "Open" = "#f2c14e", "Early Seral" = "#c8553d")
stage1_levels <- c("Closed", "Impacted")
stage2_levels <- c("Open", "Early Seral")

# Predictors constant within a burn event, supplied by the user as weather
weather_predictors <- c("X10HrFM", "days_since_precip", "daily_mean_temp_aft",
                        "daily_meanRH_aft", "KBDI")

# Every predictor the forests use
model_predictors <- c(
  # pixel-level
  "chili", "tpi", "slp.dg", "elev", "ecozone",
  "ndvi_winter_prior_year", "canopy_cover_prior_year",
  # constant within a burn event
  "burn_doy", "burn_entry", "yrs_since_burn", "area_ha", "tpi_sd", "ignit_grp",
  weather_predictors
)

# ---- 2. raster inputs and pixel predictors ----

# Load the raster layers the pixel-level predictors come from. Ecozones are
# resampled onto the terrain grid (nearest neighbor), as in training.
load_rasters <- function(
    data_dir = "data"  # folder holding topography/, winter_NDVI/, RAP/ and ecozones/
) {
  terrain <- rast(file.path(data_dir, "topography/topo_stack.tif"))

  list(
    terrain = terrain,   # layers chili, tpi, slp.dg, elev (30 m, EPSG:4326)
    ndvi    = rast(file.path(data_dir, "winter_NDVI/NDVI_bins_mosaic.tif")),   # layers y_YYYY
    canopy  = rast(file.path(data_dir, "RAP/TreeCover_mosaic.tif")),           # layers YYYY_TRE_YYYY
    ecozone = rast(file.path(data_dir, "ecozones/merged_ecozones.tif")) %>%
      terra::project(terrain, method = "near")
  )
}

# Value at each coordinate from a layer chosen row by row (NA where the layer
# does not exist, e.g. a burn year outside the raster's years)
extract_by_layer <- function(
    stack,  # SpatRaster with one named layer per year
    layer,  # character: layer name wanted for each row (recycled to nrow(xy))
    xy      # matrix of x/y coordinates in the raster CRS
) {
  layer <- rep_len(layer, nrow(xy))
  out   <- rep(NA_real_, nrow(xy))

  for (l in unique(layer[!is.na(layer)])) {
    if (!l %in% names(stack)) next
    rows <- which(layer == l)
    out[rows] <- terra::extract(stack[[l]], xy[rows, , drop = FALSE])[[1]]
  }
  out
}

# Most recent year with a layer in an annual raster stack (layer names contain
# a four-digit year)
latest_layer_year <- function(
    stack   # SpatRaster with one named layer per year
) {
  max(as.integer(regmatches(names(stack), regexpr("[0-9]{4}", names(stack)))))
}

# Ecozone, prior-year winter NDVI bin and prior-year canopy cover at each
# coordinate. Returned as plain values; the caller sets factor levels.
# With fix_future = TRUE, a prior year later than the newest layer uses the
# newest layer (for planned burns in the future); training leaves it FALSE.
extract_pixel_vegetation <- function(
    xy,                   # matrix of x/y coordinates in the terrain CRS
    burn_year,            # burn year of each row (scalar or one per row)
    rasters,              # list from load_rasters()
    fix_future = FALSE    # use the most recent available layer when the prior year is not available
) {
  burn_year <- rep_len(burn_year, nrow(xy))

  ndvi_year   <- burn_year - 1
  canopy_year <- burn_year - 1
  if (fix_future) {
    ndvi_year   <- pmin(ndvi_year, latest_layer_year(rasters$ndvi))
    canopy_year <- pmin(canopy_year, latest_layer_year(rasters$canopy))
  }

  tibble(
    ecozone = as.character(terra::extract(rasters$ecozone, xy)[[1]]),
    ndvi_winter_prior_year = as.character(
      extract_by_layer(rasters$ndvi, paste0("y_", ndvi_year), xy)),
    canopy_cover_prior_year = extract_by_layer(
      rasters$canopy, paste0(canopy_year, "_TRE_", canopy_year), xy)
  )
}

# One row per pixel of a planned burn unit, with every predictor the forests use.
# `complete` marks pixels with no missing predictor.
build_unit_pixels <- function(
    unit_poly,       # sf polygon(s) of the unit (any CRS); dissolved to one footprint
    burn_date,       # planned burn date (Date)
    burn_entry,      # entry number of this burn for the unit (1 = first burn)
    yrs_since_burn,  # years since the unit's previous entry (100 for a first entry)
    ignit_grp,       # ignition method; one of the levels in meta$factor_levels$ignit_grp
    weather,         # named list/data frame with the values in weather_predictors
    rasters,         # list from load_rasters()
    meta,            # metadata list saved by 2.0_train_models.R
    burn_doy = NULL  # day of year of the burn (1-366); defaults to the day of year of burn_date
) {
  stopifnot(inherits(unit_poly, "sf"), inherits(burn_date, "Date"), length(burn_date) == 1)

  if (is.null(burn_doy)) burn_doy <- as.integer(format(burn_date, "%j"))
  stopifnot(length(burn_doy) == 1, burn_doy >= 1, burn_doy <= 366)

  missing_weather <- setdiff(weather_predictors, names(weather))
  if (length(missing_weather) > 0) {
    stop("Missing weather values: ", paste(missing_weather, collapse = ", "))
  }
  if (!ignit_grp %in% meta$factor_levels$ignit_grp) {
    stop("ignit_grp must be one of: ", paste(meta$factor_levels$ignit_grp, collapse = ", "))
  }

  terrain <- rasters$terrain

  footprint <- unit_poly %>%
    st_union() %>%
    st_sf(geometry = .)

  # Area in an equal-area CRS, as in training; SD of TPI over the footprint
  area_ha <- footprint %>% st_transform(5070) %>% st_area() %>% as.numeric() / 10000
  tpi_sd  <- exactextractr::exact_extract(
    terrain[["tpi"]], st_transform(footprint, crs(terrain)), fun = "stdev")

  poly <- footprint %>% st_transform(crs(terrain)) %>% vect()
  topo <- crop(terrain, poly) %>% mask(poly)

  pix <- as.data.frame(topo, xy = TRUE, na.rm = FALSE)
  pix <- pix[!is.na(pix$chili), ]
  if (nrow(pix) == 0) stop("The unit does not overlap the terrain rasters.")

  burn_year <- as.integer(format(burn_date, "%Y"))
  # Prior-year NDVI and canopy cover do not exist yet for future burns: hold them
  # at the most recent available layer
  if (burn_year - 1 > min(latest_layer_year(rasters$ndvi), latest_layer_year(rasters$canopy))) {
    warning("Future predictions are calibrated on current-year vegetation and canopy conditions",
            call. = FALSE)
  }

  veg <- extract_pixel_vegetation(as.matrix(pix[, c("x", "y")]), burn_year, rasters,
                                  fix_future = TRUE)

  pix <- bind_cols(pix, veg) %>%
    mutate(
      ecozone = factor(ecozone, levels = meta$factor_levels$ecozone),
      ndvi_winter_prior_year = factor(ndvi_winter_prior_year,
                                      levels = meta$factor_levels$ndvi_winter_prior_year),
      burn_doy       = as.integer(burn_doy),
      burn_entry     = as.integer(burn_entry),
      yrs_since_burn = yrs_since_burn,
      area_ha        = area_ha,
      tpi_sd         = tpi_sd,
      ignit_grp      = factor(ignit_grp, levels = meta$factor_levels$ignit_grp)
    )

  for (v in weather_predictors) pix[[v]] <- as.numeric(weather[[v]])

  pix$complete <- complete.cases(pix[, meta$predictors])
  pix
}

# ---- 3. model fitting ----

# Closed-start stage 1: trained only on pixels that were Closed before the burn
# (`closed_start` TRUE), so its score estimates the chance that a still-Closed
# pixel becomes impacted at this burn. Used at later entries.
fit_stage1_closed_start <- function(
    data,         # training data frame: Severity_1, closed_start (logical) and the predictors
    predictors,   # character vector of predictor names
    ntree = 1000, # number of trees
    mtry = 6,     # variables tried per split
    samp,         # named rows drawn per class per tree (Closed, Impacted)
    seed          # RNG seed for the fit
) {
  d <- data %>%
    filter(closed_start) %>%
    mutate(stage1 = factor(if_else(Severity_1 == "Closed", "Closed", "Impacted"),
                           levels = stage1_levels))

  set.seed(seed)
  randomForest(reformulate(predictors, response = "stage1"),
               data = d, ntree = ntree, mtry = mtry, sampsize = samp)
}

# Fit all three forests. Returns list(stage1, stage1_cs, stage2): stage 1 on all
# rows, closed-start stage 1 on closed_start rows, stage 2 (Open vs Early Seral)
# on impacted rows only.
fit_two_stage <- function(
    data,         # training data frame: Severity_1 (factor), closed_start (logical) and the predictors
    predictors,   # character vector of predictor names
    ntree = 1000, # trees per forest
    mtry1 = 6,    # variables tried per split, stage 1 (standard and closed-start)
    mtry2 = 6,    # variables tried per split, stage 2
    samp1,        # named rows drawn per class per tree for stage 1 (Closed, Impacted)
    seed          # RNG seed for the fit
) {
  d1 <- data %>%
    mutate(stage1 = factor(if_else(Severity_1 == "Closed", "Closed", "Impacted"),
                           levels = stage1_levels))

  d2 <- data %>%
    filter(Severity_1 != "Closed") %>%
    mutate(stage2 = factor(as.character(Severity_1), levels = stage2_levels))

  set.seed(seed)
  stage1 <- randomForest(reformulate(predictors, response = "stage1"),
                         data = d1, ntree = ntree, mtry = mtry1, sampsize = samp1)

  # Open and Early Seral are close to balanced among impacted points, so stage 2
  # uses the randomForest default sampling
  stage2 <- randomForest(reformulate(predictors, response = "stage2"),
                         data = d2, ntree = ntree, mtry = mtry2)

  stage1_cs <- fit_stage1_closed_start(
    data = data, predictors = predictors, ntree = ntree, mtry = mtry1,
    samp = samp1, seed = seed
  )

  list(stage1 = stage1, stage1_cs = stage1_cs, stage2 = stage2)
}

# ---- 4. prediction ----

# Shift stage 1 scores from the class mix the trees were trained on back to the
# real mix. The trees see a balanced draw, so their impacted score runs high;
# this rescales the odds by the ratio of real to training odds. Approximate.
correct_prior_shift <- function(
    p,             # numeric vector of raw P(impacted) from a stage 1 forest
    train_share,   # impacted share in each tree's training draw (e.g. 270 / 600)
    target_share   # impacted share in the real training data to correct to
) {
  p <- pmin(pmax(p, 1e-6), 1 - 1e-6)
  odds <- p / (1 - p) * (target_share / (1 - target_share)) / (train_share / (1 - train_share))
  odds / (1 + odds)
}

# Raw stage scores for new pixels: P(impacted) from the chosen stage 1 forest
# and P(Early Seral | impacted) from stage 2
predict_stage_scores <- function(
    stage1,   # stage 1 forest (rf_two_stage$stage1 or $stage1_cs)
    stage2,   # stage 2 forest (rf_two_stage$stage2)
    newdata   # data frame containing the predictors
) {
  tibble(
    p1_raw = predict(stage1, newdata = newdata, type = "prob")[, "Impacted"],
    p2     = predict(stage2, newdata = newdata, type = "prob")[, "Early Seral"]
  )
}

# Hard classes for one burn event, given the class each pixel held before the
# burn. With every pixel Closed this is the first-entry rank rule.
#   - Early Seral pixels stay Early Seral.
#   - Closed pixels go through stage 1: the top share of them by corrected
#     score (share = their mean corrected score) become impacted.
#   - The pool for stage 2 is those newly impacted pixels plus the pixels that
#     were Open. Within the pool, the top share by stage 2 score becomes Early
#     Seral and the rest Open. The share is the expected Early Seral fraction:
#     newly impacted candidates count by their stage 1 score, Open pixels count
#     fully (they are already impacted).
chain_step <- function(
    p1_cor,  # corrected P(impacted) for each pixel (numeric)
    p2,      # P(Early Seral | impacted) for each pixel (numeric)
    state    # class held before the burn: Closed, Open or Early Seral (all Closed for a first entry)
) {
  state     <- as.character(state)
  is_closed <- state == "Closed"
  is_open   <- state == "Open"
  is_seral  <- state == "Early Seral"

  n_closed <- sum(is_closed)
  n_new    <- if (n_closed > 0) round(mean(p1_cor[is_closed]) * n_closed) else 0
  new_impacted <- is_closed & rank(if_else(is_closed, -p1_cor, Inf), ties.method = "first") <= n_new

  pool   <- new_impacted | is_open
  n_pool <- sum(pool)

  weight_total <- sum(p1_cor[is_closed]) + sum(is_open)
  seral_fraction <- if (weight_total > 0) {
    (sum(p1_cor[is_closed] * p2[is_closed]) + sum(p2[is_open])) / weight_total
  } else {
    0
  }
  n_seral   <- round(seral_fraction * n_pool)
  new_seral <- pool & rank(if_else(pool, -p2, Inf), ties.method = "first") <= n_seral

  factor(
    case_when(is_seral | new_seral ~ "Early Seral", pool ~ "Open", .default = "Closed"),
    levels = class_levels
  )
}

# Class probabilities (Closed, Open, Early Seral) for each pixel given the class
# it held before the burn, matching chain_step(): Early Seral stays, Open splits
# by p2, Closed splits by p1 then p2. With every pixel Closed this is the plain
# two-stage probability.
class_probabilities <- function(
    p1_cor,  # corrected P(impacted) for each pixel (numeric)
    p2,      # P(Early Seral | impacted) for each pixel (numeric)
    state    # class held before the burn: Closed, Open or Early Seral
) {
  state    <- as.character(state)
  is_seral <- state == "Early Seral"
  is_open  <- state == "Open"

  cbind(
    "Closed"      = if_else(is_seral | is_open, 0, 1 - p1_cor),
    "Open"        = case_when(is_seral ~ 0, is_open ~ 1 - p2, .default = p1_cor * (1 - p2)),
    "Early Seral" = case_when(is_seral ~ 1, is_open ~ p2, .default = p1_cor * p2)
  )
}

# Raster with a predicted layer (1 = Closed, 2 = Open, 3 = Early Seral) and one
# probability layer per class, from the pixels of one burn unit
pixels_to_raster <- function(
    pix,        # data frame with x, y (terrain grid cell centers)
    predicted,  # factor of hard classes, one per pixel
    probs,      # matrix of class probabilities (columns = class_levels)
    terrain     # terrain SpatRaster, for resolution and CRS
) {
  half <- terra::res(terrain) / 2
  template <- terra::rast(
    xmin = min(pix$x) - half[1], xmax = max(pix$x) + half[1],
    ymin = min(pix$y) - half[2], ymax = max(pix$y) + half[2],
    resolution = 2 * half, crs = terra::crs(terrain)
  )
  cells <- terra::cellFromXY(template, as.matrix(pix[, c("x", "y")]))

  layer <- function(values) {
    r <- template
    terra::values(r) <- NA_real_
    r[cells] <- values
    r
  }

  layers <- c(
    list(layer(as.integer(predicted))),
    lapply(class_levels, function(cl) layer(probs[, cl]))
  )
  out <- terra::rast(layers)
  names(out) <- c("predicted", paste0("prob_", gsub(" ", "", class_levels)))
  out
}
