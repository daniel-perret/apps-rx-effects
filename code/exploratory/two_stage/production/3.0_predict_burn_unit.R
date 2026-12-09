#### Predict canopy severity for a planned burn unit
#
# predict_burn_unit() takes a unit polygon and the planned burn conditions and
# returns, for every 30 m pixel of the unit, the probability of each canopy
# class (Closed, Open, Early Seral), a hard-class map, and expected class shares
# for the whole unit. Works for units that are not in the training data.
#
# Inputs from the planner:
#   unit polygon (sf), burn date, ignition method, entry number, years since the
#   previous entry, and five weather/fuel values (weather_predictors): X10HrFM,
#   days_since_precip, daily_mean_temp_aft, daily_meanRH_aft, KBDI. Terrain,
#   ecozone, prior-year winter NDVI and canopy cover are taken from the rasters.
#
# Pathway by entry:
#   First entry: standard stage 1 + stage 2, every pixel starts Closed.
#   Later entry: closed-start stage 1 + stage 2. Each pixel starts in the class
#     it held after the previous burn (`prior_state`, e.g. the `predicted` layer
#     from the previous call for this unit). Early Seral pixels stay Early Seral,
#     Closed pixels become impacted by stage 1 score, and newly impacted plus
#     previously Open pixels are split into Open / Early Seral by stage 2 score.
#     Without `prior_state` every pixel is assumed Closed, which understates the
#     impacted share.
#
# Outputs:
#   expected  share of the unit in each class from the mean probabilities (the
#             planning estimate)
#   predicted share of pixels in each hard class (for display maps)
#   raster    layers predicted (1 = Closed, 2 = Open, 3 = Early Seral) and
#             prob_Closed, prob_Open, prob_EarlySeral
#
# Requires: 0.0_helpers.R, 2.0_train_models.R (output/production/two_stage_models.rds)

source("code/exploratory/two_stage/production/0.0_helpers.R")

# Load the saved forests and metadata
load_production_models <- function(
    path = "output/production/two_stage_models.rds"  # file written by 2.0_train_models.R
) {
  readRDS(path)
}

predict_burn_unit <- function(
    unit_poly,             # sf polygon(s) of the planned unit (any CRS)
    burn_date,             # planned burn date (Date)
    ignit_grp,             # ignition method: "hand" or "aerial"
    weather,               # named list/data frame with the values in weather_predictors
    rasters,               # list from load_rasters()
    fit,                   # list(models, meta) from load_production_models()
    burn_entry = 1,        # entry number of this burn for the unit (1 = first burn)
    yrs_since_burn = NULL, # years since the unit's previous entry; defaults to 100 for entry 1
    prior_state = NULL,    # SpatRaster of classes held before the burn (1 = Closed, 2 = Open, 3 = Early Seral); entry 2+ only
    burn_doy = NULL        # day of year of the burn (1-366); defaults to the day of year of burn_date
) {
  models <- fit$models
  meta   <- fit$meta
  
  if (is.null(yrs_since_burn)) {
    if (burn_entry > 1) stop("yrs_since_burn is required for burn_entry > 1.")
    yrs_since_burn <- 100
  }
  
  pix <- build_unit_pixels(
    unit_poly = unit_poly, burn_date = burn_date, burn_entry = burn_entry,
    yrs_since_burn = yrs_since_burn, ignit_grp = ignit_grp, weather = weather,
    rasters = rasters, meta = meta, burn_doy = burn_doy
  )
  
  n_dropped <- sum(!pix$complete)
  pix <- pix[pix$complete, ]
  if (nrow(pix) == 0) stop("No pixel has a complete set of predictors.")
  
  # Pathway and class held before the burn
  if (burn_entry == 1) {
    stage1       <- models$stage1
    target_share <- meta$target_share
    start        <- rep("Closed", nrow(pix))
  } else {
    stage1       <- models$stage1_cs
    target_share <- meta$target_share_cs
    
    if (is.null(prior_state)) {
      warning("No prior_state supplied for entry ", burn_entry,
              ": every pixel is assumed Closed, which underestimates impact.")
      start <- rep("Closed", nrow(pix))
    } else {
      prior_value <- terra::extract(prior_state[[1]], as.matrix(pix[, c("x", "y")]))[[1]]
      start <- class_levels[prior_value]
      start[is.na(start)] <- "Closed"
    }
  }
  
  scores <- predict_stage_scores(stage1, models$stage2, pix[, meta$predictors])
  p1_cor <- correct_prior_shift(scores$p1_raw, train_share = meta$train_share,
                                target_share = target_share)
  
  predicted <- chain_step(p1_cor, scores$p2, start)
  probs     <- class_probabilities(p1_cor, scores$p2, start)
  
  list(
    expected  = tibble(class = factor(class_levels, levels = class_levels),
                       share = as.numeric(colMeans(probs))),
    predicted = tibble(class = factor(class_levels, levels = class_levels),
                       share = as.numeric(prop.table(table(predicted)))),
    raster    = pixels_to_raster(pix, predicted, probs, rasters$terrain),
    pixels    = bind_cols(pix[, c("x", "y")], tibble(predicted = predicted), as_tibble(probs)),
    n_pixels  = nrow(pix),
    n_dropped = n_dropped,
    pathway   = if (burn_entry == 1) "first entry" else "later entry"
  )
}

# ---- example (not run when sourced) ----

if (FALSE) {
  fit     <- load_production_models()
  rasters <- load_rasters()
  
  # Any unit polygon works; here, one existing unit's footprint as a stand-in
  unit <- read_sf("data/burn_polygons/rx_canopy_all_entries.gpkg") %>%
    filter(burn_name == "Bald Mtn 4", burn_entry == 1)
  
  result <- predict_burn_unit(
    unit_poly = unit,
    burn_date = as.Date("2027-06-10"),
    ignit_grp = "hand",
    weather = list(X10HrFM = 25, 
                   days_since_precip = 1, 
                   daily_mean_temp_aft = 40,
                   daily_meanRH_aft = 70, 
                   KBDI = 15),
    rasters = rasters,
    fit = fit
  )
  
  result$expected
  plot(result$raster[["predicted"]])
  
  # A later burn of the same unit, seeded with the first burn's predicted map
  result2 <- predict_burn_unit(
    unit_poly = unit,
    burn_date = as.Date("2031-04-10"),
    ignit_grp = "hand",
    weather = list(X10HrFM = 9, 
                   days_since_precip = 4, 
                   daily_mean_temp_aft = 18,
                   daily_meanRH_aft = 35, 
                   KBDI = 150),
    rasters = rasters,
    fit = fit,
    burn_entry = 2,
    yrs_since_burn = 4,
    prior_state = result$raster[["predicted"]]
  )
}
