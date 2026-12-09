#### Pixel-level predictor tables for burn events
#
# Shared by 0.4.1, 0.4.2, 0.4.3 and 0.5. Source it after running
# 0.4_exploratory_model.R, which creates the objects used below.

required <- c("rf_data", "predictors", "rx_pool", "rx_prior", "terrain_stack",
              "eric_stack", "cc_stack", "ecozones", "insdis_stack")
missing_objects <- required[!vapply(required, exists, logical(1))]
if (length(missing_objects) > 0) {
  stop("Run 0.4_exploratory_model.R first. Missing: ",
       paste(missing_objects, collapse = ", "))
}

class_levels <- levels(rf_data$Severity_1)
class_colors <- c("Closed" = "#2c7a3f", "Open" = "#f2c14e", "Early Seral" = "#c8553d")

pixel_predictors <- c("chili", "tpi", "slp.dg", "elev", "ecozone",
                      "insect_disease_5yr", "ndvi_winter_prior_year",
                      "canopy_cover_prior_year", "prev.class")
event_predictors <- setdiff(predictors, c(pixel_predictors, "burn_entry"))

# One row per burn event (unit x entry): burn year and the predictors that are
# constant within the event
event_info <- rf_data %>%
  group_by(burn_name, burn_entry) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(burn_year = as.integer(format(as.Date(date), "%Y"))) %>%
  dplyr::select(burn_name, burn_entry, burn_year, all_of(event_predictors)) %>%
  # categorical event-level predictor: keep the factor levels seen in training
  mutate(ignit_grp = factor(as.character(ignit_grp), levels = levels(rf_data$ignit_grp)))

insdis_names <- grep("^insdis_[0-9]{4}$", names(insdis_stack), value = TRUE)
insdis_years <- as.integer(sub("^insdis_", "", insdis_names))

# Values of one layer at the given coordinates (NA if the layer doesn't exist)
extract_layer <- function(stack, layer, xy) {
  if (!layer %in% names(stack)) return(rep(NA_real_, nrow(xy)))
  terra::extract(stack[[layer]], xy)[[1]]
}

# Previous canopy class at pixel coordinates: Severity_1 of the most recent
# earlier entry of the same unit covering the pixel. First entries are "Closed";
# pixels outside every earlier-entry polygon get NA (as in 0.4).
extract_prev_class <- function(
    xy,     # matrix of pixel x/y coordinates (terrain_stack CRS)
    burn,   # burn_name of the event
    entry   # burn_entry of the event
) {
  if (as.numeric(entry) <= 1) {
    return(factor(rep("Closed", nrow(xy)), levels = class_levels))
  }
  priors <- rx_prior %>%
    filter(burn_name == burn, prior_entry < as.numeric(entry))
  prev <- xy %>%
    as.data.frame() %>%
    mutate(pt_id = row_number()) %>%
    st_as_sf(coords = c("x", "y"), crs = st_crs(rx_prior)) %>%
    st_join(priors, join = st_within) %>%
    st_drop_geometry() %>%
    group_by(pt_id) %>%
    slice_max(prior_entry, n = 1, with_ties = FALSE, na_rm = TRUE) %>%
    ungroup()
  factor(class_levels[as.integer(prev$prior_class[match(seq_len(nrow(xy)), prev$pt_id)]) + 1],
         levels = class_levels)
}

# One row per pixel of a burn event, with the observed severity class and every
# predictor. `complete` marks pixels with no missing predictor.
build_event_pixels <- function(burn, entry) {
  info <- event_info %>% filter(burn_name == burn, burn_entry == entry)
  poly <- rx_pool %>% filter(burn_name == burn, burn_entry == entry) %>% terra::vect()

  topo     <- crop(terrain_stack, poly) %>% mask(poly)
  observed <- terra::rasterize(poly, topo[[1]], field = "Severity_1")

  pix <- as.data.frame(topo, xy = TRUE, na.rm = FALSE)
  pix$observed <- factor(terra::values(observed)[, 1], levels = 0:2, labels = class_levels)
  pix <- pix[!is.na(pix$observed) & !is.na(pix$chili), ]
  if (nrow(pix) == 0) return(NULL)
  xy <- as.matrix(pix[, c("x", "y")])

  # insect/disease: 1 if any disturbance in the 5 years before the burn
  window <- insdis_names[insdis_years %in% (info$burn_year - 5):(info$burn_year - 1)]
  pix$insect_disease_5yr <- if (length(window) == 0) {
    NA_integer_
  } else {
    as.integer(rowSums(terra::extract(insdis_stack[[window]], xy) == 1,
                       na.rm = TRUE) > 0)
  }

  # categorical predictors use the factor levels seen in training
  pix$ecozone <- factor(as.character(terra::extract(ecozones, xy)[[1]]),
                        levels = levels(rf_data$ecozone))
  pix$ndvi_winter_prior_year <- factor(
    as.character(extract_layer(eric_stack, paste0("y_", info$burn_year - 1), xy)),
    levels = levels(rf_data$ndvi_winter_prior_year))
  pix$canopy_cover_prior_year <- extract_layer(
    cc_stack, paste0(info$burn_year - 1, "_TRE_", info$burn_year - 1), xy)

  pix$prev.class <- extract_prev_class(xy, burn, entry)

  pix <- cbind(burn_name = burn, pix,
               info[rep(1, nrow(pix)), c("burn_entry", event_predictors)])
  pix$complete <- complete.cases(pix[, predictors])
  pix
}

# Raster with layers observed, predicted (1 = Closed, 2 = Open, 3 = Early Seral)
# and one probability layer per class, from the pixels of one event
prediction_raster <- function(pix, predicted, probs) {
  half <- terra::res(terrain_stack) / 2
  template <- terra::rast(
    xmin = min(pix$x) - half[1], xmax = max(pix$x) + half[1],
    ymin = min(pix$y) - half[2], ymax = max(pix$y) + half[2],
    resolution = 2 * half, crs = terra::crs(terrain_stack)
  )
  cells <- terra::cellFromXY(template, as.matrix(pix[, c("x", "y")]))

  layer <- function(values) {
    r <- template
    terra::values(r) <- NA_real_
    r[cells] <- values
    r
  }

  layers <- c(
    list(layer(as.integer(pix$observed)), layer(as.integer(predicted))),
    lapply(class_levels, function(cl) layer(probs[, cl]))
  )
  out <- terra::rast(layers)
  names(out) <- c("observed", "predicted", paste0("prob_", gsub(" ", "", class_levels)))
  out
}
