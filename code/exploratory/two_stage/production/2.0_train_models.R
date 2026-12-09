#### Train the two-stage random forests
#
# Fits three forests on the full training data and saves them with the
# metadata the prediction function needs.
#   stage1     Closed vs Impacted, trained on all points (first entries)
#   stage1_cs  closed-start stage 1, trained only on pixels that were Closed
#              before the burn. Its score is the chance that a still-Closed pixel
#              becomes impacted, which is what later entries need (the standard
#              stage 1 score also includes pixels impacted by earlier burns).
#   stage2     Open vs Early Seral, trained on all impacted pixels; shared by both
#              pathways
#
# Stage 1 draws a balanced sample per tree (Closed 330, Impacted 270), which
# inflates the impacted score; prediction rescales it back to the real impacted
# share (correct_prior_shift()), so the shares are saved in the metadata.
#
# Requires: 0.0_helpers.R, 1.0_build_training_data.R
# Input:  output/production/training_data.rds
# Output: output/production/two_stage_models.rds  (list: models, meta)

source("code/exploratory/two_stage/production/0.0_helpers.R")

out_dir <- "output/production"

training_data <- readRDS(file.path(out_dir, "training_data.rds"))

stopifnot(all(model_predictors %in% names(training_data)),
          is.logical(training_data$closed_start))

# ---- 1. fit ----

# Rows per tree for stage 1 (both stage 1 forests)
samp_stage1 <- c("Closed" = 330, "Impacted" = 128 + 142)

fit_seed <- 2764

rf_two_stage <- fit_two_stage(
  data = training_data,
  predictors = model_predictors,
  ntree = 1000,
  mtry1 = 6,
  mtry2 = 6,
  samp1 = samp_stage1,
  seed = fit_seed
)

rf_two_stage

# ---- 2. metadata ----

# Everything the prediction function needs besides the forests. Factor levels
# come from the training data so new pixels are coded the same way.
meta <- list(
  predictors = model_predictors,
  class_levels = class_levels,
  factor_levels = list(
    ecozone = levels(training_data$ecozone),
    ndvi_winter_prior_year = levels(training_data$ndvi_winter_prior_year),
    ignit_grp = levels(training_data$ignit_grp)
  ),
  samp_stage1 = samp_stage1,
  # Impacted share in each tree's training draw (both stage 1 forests)
  train_share = samp_stage1[["Impacted"]] / sum(samp_stage1),
  # Real impacted share the scores are corrected to: all rows for stage1,
  # closed-start rows for stage1_cs
  target_share = mean(training_data$Severity_1 != "Closed"),
  target_share_cs = training_data %>%
    filter(closed_start) %>%
    summarise(share = mean(Severity_1 != "Closed")) %>%
    pull(share),
  n_rows = nrow(training_data),
  n_events = n_distinct(training_data$burn_name, training_data$burn_entry),
  fit_seed = fit_seed,
  trained_on = Sys.Date()
)

str(meta)

# ---- 3. save ----

saveRDS(list(models = rf_two_stage, meta = meta),
        file.path(out_dir, "two_stage_models.rds"))
