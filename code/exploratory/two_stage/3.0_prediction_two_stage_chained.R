#### Predict canopy severity for every burn event: two-stage model, chained pathway
#
# Applies the full-data two-stage forests to every pixel of each burn event,
# using that event's own weather, timing and prior-year vegetation. These events
# were used to train the forests, so the predictions are in-sample; see 0.4.1 and
# 0.4.3 in this folder for out-of-unit accuracy.
#
# Two pathways, by entry:
#   First entries (entry 1): the standard two-stage forest (rf_two_stage) with the
#     per-event rank rule, every pixel starting Closed (non-chained). Stage 1
#     scores are corrected to the impacted share of the full training data.
#   Later entries (entry 2+): the chained closed-start pathway (chained_cs in
#     0.4.3). Stage 1 is the closed-start forest (rf_two_stage$stage1_cs), which scores
#     the chance that a still-Closed pixel becomes impacted; its scores are
#     corrected to the closed-start training mix. Stage 2 is the standard
#     forest's stage 2 (rf_two_stage$stage2). Each pixel starts
#     in the class predicted at the unit's previous entry, and chain_step()
#     sorts pixels into Closed / Open / Early Seral (see 00_two_stage.R):
#     Early Seral stays Early Seral, Closed pixels become impacted by stage 1
#     score, and newly impacted plus previously Open pixels are split into Open
#     and Early Seral by stage 2 score.
#
# The carried class of each pixel comes from the predicted class at the previous
# usable entry (so a first-entry prediction seeds the chain). A chain runs through
# consecutive usable entries of a unit (entries in the model, with a weather
# summary and complete predictors). If an entry is unusable, the next usable
# entry starts a new chain with every pixel Closed; pixels with no earlier
# prediction also start Closed. At a later entry that starts a chain this way,
# the closed-start score covers new impact only, so the impacted share can be
# understated (0.4.3, group later_start).
#
# Requires: 0.1_rf_data_prep.R, 1.0_rf_model_two_stage.R
#   (rf_two_stage with stage1, stage1_cs and stage2; samp_stage1; impacted_share_cs)
# Outputs (output/predictions_two_stage/):
#   <burn>_entry<n>.tif          observed, predicted (1 = Closed, 2 = Open,
#                                3 = Early Seral; hard classes) and probability
#                                layers (at later entries, given the carried class)
#   event_class_shares.csv       observed share, predicted share (hard classes)
#                                and expected share (mean probability) per event
#                                (at later entries, given the carried class)
#   mosaics/mosaic_entry<n>.tif  predicted class for all units burned n times

library(tidyverse)
library(randomForest)
library(sf)
library(terra)

source("code/00_event_pixels.R")
source("code/exploratory/two_stage/0.0_two_stage_event_pixels.R")

stopifnot(exists("rf_two_stage"), exists("samp_stage1"),
          exists("impacted_share_cs"))

out_dir <- "output/predictions_two_stage"
dir.create(file.path(out_dir, "mosaics"), showWarnings = FALSE, recursive = TRUE)

# Impacted shares the stage 1 scores are corrected to: the training mix of each
# full-data fit (training data only, never a unit's own outcomes)
train_share     <- samp_stage1[["Impacted"]] / sum(samp_stage1)
target_share    <- mean(rf_data$Severity_1 != "Closed")
train_share_cs  <- train_share
target_share_cs <- impacted_share_cs

# Closed-start stage 1 with the standard stage 2, as in 0.4.3
models_cs <- list(stage1 = rf_two_stage$stage1_cs, stage2 = rf_two_stage$stage2)

# ---- 1. chain each unit through its usable entries ----

predict_unit <- function(
    unit   # burn_name
) {
  ev <- event_info %>%
    filter(burn_name == unit) %>%
    mutate(entry = as.numeric(burn_entry)) %>%
    arrange(entry)

  # Class held by each pixel (named by cell number) after the latest predicted entry
  state    <- character(0)
  last_ok  <- -Inf
  position <- 0
  out <- list()

  for (i in seq_len(nrow(ev))) {
    entry      <- ev$entry[i]
    burn_entry <- ev$burn_entry[i]

    if (entry - 1 == last_ok) {
      position <- position + 1
    } else {
      position <- 1
      state    <- character(0)
    }
    last_ok <- -Inf

    pix <- build_event_pixels(unit, burn_entry)
    if (is.null(pix)) next
    pix <- pix[pix$complete, ]
    if (nrow(pix) == 0) next

    cells <- as.character(terra::cellFromXY(terrain_stack, as.matrix(pix[, c("x", "y")])))

    if (entry == 1) {
      # First entry: standard model, every pixel starts Closed
      probs  <- predict_two_stage(rf_two_stage, pix[, predictors])
      p1_raw <- 1 - probs[, "Closed"]
      p1_cor <- correct_prior_shift(p1_raw, train_share = train_share, target_share = target_share)
      p2     <- if_else(p1_raw > 0, probs[, "Early Seral"] / p1_raw, 0.5)

      predicted <- chain_step(p1_cor, p2, rep("Closed", nrow(pix)))
      probs_cor <- cbind("Closed" = 1 - p1_cor, "Open" = p1_cor * (1 - p2), "Early Seral" = p1_cor * p2)
    } else {
      # Later entry: closed-start stage 1, carried state from the previous entry
      probs  <- predict_two_stage(models_cs, pix[, predictors])
      p1_raw <- 1 - probs[, "Closed"]
      p1_cor <- correct_prior_shift(p1_raw, train_share = train_share_cs, target_share = target_share_cs)
      p2     <- if_else(p1_raw > 0, probs[, "Early Seral"] / p1_raw, 0.5)

      start <- unname(state[cells])
      start[is.na(start)] <- "Closed"

      predicted <- chain_step(p1_cor, p2, start)
      # Class probabilities given the carried class, matching chain_step():
      # Early Seral stays, Open splits by p2, Closed by p1 then p2
      is_seral  <- start == "Early Seral"
      is_open   <- start == "Open"
      probs_cor <- cbind(
        "Closed"      = if_else(is_seral | is_open, 0, 1 - p1_cor),
        "Open"        = case_when(is_seral ~ 0, is_open ~ 1 - p2, .default = p1_cor * (1 - p2)),
        "Early Seral" = case_when(is_seral ~ 1, is_open ~ p2, .default = p1_cor * p2)
      )
    }

    state[cells] <- as.character(predicted)
    last_ok <- entry

    raster <- prediction_raster(pix, predicted, probs_cor)
    stem <- sprintf("%s_entry%s", gsub("[^A-Za-z0-9_-]", "_", unit), burn_entry)
    writeRaster(raster, file.path(out_dir, paste0(stem, ".tif")), overwrite = TRUE)

    shares <- tibble(
      burn_name = unit, burn_entry = burn_entry, chain_position = position,
      n_pixels = nrow(pix),
      class = factor(class_levels, levels = class_levels),
      observed  = as.numeric(prop.table(table(pix$observed))),
      predicted = as.numeric(prop.table(table(predicted))),
      expected  = as.numeric(colMeans(probs_cor))
    )

    out[[length(out) + 1]] <- list(shares = shares, raster = raster)
  }
  out
}

safe_predict_unit <- possibly(predict_unit, otherwise = NULL, quiet = FALSE)

results <- unique(event_info$burn_name) %>%
  map(function(unit) {
    message("Predicting ", unit)
    safe_predict_unit(unit)
  }) %>%
  list_flatten() %>%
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
  labs(x = "Observed share of event", y = "Predicted share of event (hard classes)", color = NULL)

# ---- 3. mosaics of predicted class, one per burn entry ----

entry_numbers <- map_dbl(results, ~ .x$shares$burn_entry[1])

for (entry in sort(unique(entry_numbers))) {
  tiles <- results[entry_numbers == entry] %>%
    map(~ .x$raster[["predicted"]]) %>%
    sprc()

  mosaic(tiles, fun = "first", overwrite = TRUE,
         filename = file.path(out_dir, "mosaics", paste0("mosaic_entry", entry, ".tif")))
}
