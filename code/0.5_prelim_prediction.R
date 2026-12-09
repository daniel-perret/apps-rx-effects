#### Predict canopy severity for every burn event with the final model
#
# Applies rf_model to every pixel of each burn event (unit x entry), using that
# event's own weather, timing and prior-year vegetation. These events were used
# to train rf_model, so the predictions are in-sample; see 0.4.1_blocked_cv.R
# for out-of-unit accuracy.
#
# Requires: 0.4_exploratory_model.R
# Outputs (output/predictions/):
#   <burn>_entry<n>.tif          observed, predicted (1 = Closed, 2 = Open,
#                                3 = Early Seral) and probability layers
#   event_class_shares.csv       observed and predicted class shares per event
#   mosaics/mosaic_entry<n>.tif  predicted class for all units burned n times

library(tidyverse)
library(randomForest)
library(sf)
library(terra)

source("code/00_event_pixels.R")

out_dir <- "output/predictions"
dir.create(file.path(out_dir, "mosaics"), showWarnings = FALSE, recursive = TRUE)

# ---- 1. predict each event ----

predict_event <- function(burn, entry) {
  pix <- build_event_pixels(burn, entry)
  if (is.null(pix) || !any(pix$complete)) return(NULL)
  pix <- pix[pix$complete, ]

  probs <- predict(rf_model, newdata = pix[, predictors], type = "prob")[, class_levels]
  predicted <- factor(class_levels[max.col(probs, ties.method = "first")], levels = class_levels)

  raster <- prediction_raster(pix, predicted, probs)
  stem <- sprintf("%s_entry%s", gsub("[^A-Za-z0-9_-]", "_", burn), entry)
  writeRaster(raster, file.path(out_dir, paste0(stem, ".tif")), overwrite = TRUE)

  shares <- tibble(
    burn_name = burn, burn_entry = entry, n_pixels = nrow(pix),
    class = factor(class_levels, levels = class_levels),
    observed  = as.numeric(prop.table(table(pix$observed))),
    predicted = as.numeric(prop.table(table(predicted)))
  )

  list(shares = shares, raster = raster)
}

safe_predict <- possibly(predict_event, otherwise = NULL, quiet = FALSE)

results <- pmap(select(event_info, burn_name, burn_entry), function(burn_name, burn_entry) {
  message("Predicting ", burn_name, " entry ", burn_entry)
  safe_predict(burn_name, burn_entry)
}) %>%
  compact()

# ---- 2. class shares per event ----

event_class_shares <- map_dfr(results, "shares")

write_csv(event_class_shares, file.path(out_dir, "event_class_shares.csv"))

event_class_shares

ggplot(event_class_shares, aes(observed, predicted, color = class)) +
  geom_abline(linetype = "dashed") +
  geom_point(alpha = 0.7) +
  scale_color_manual(values = class_colors) +
  coord_equal() +
  labs(x = "Observed share of event", y = "Predicted share of event", color = NULL)

# ---- 3. mosaics of predicted class, one per burn entry ----

entry_numbers <- map_dbl(results, ~ .x$shares$burn_entry[1])

for (entry in sort(unique(entry_numbers))) {
  tiles <- results[entry_numbers == entry] %>%
    map(~ .x$raster[["predicted"]]) %>%
    sprc()

  mosaic(tiles, fun = "first", overwrite = TRUE,
         filename = file.path(out_dir, "mosaics", paste0("mosaic_entry", entry, ".tif")))
}
