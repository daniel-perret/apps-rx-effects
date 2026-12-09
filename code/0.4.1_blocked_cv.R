#### Burn-unit-blocked cross-validation
#
# All entries of a burn unit go to the same fold, so no unit is split between
# training and testing. Units are stratified by their dominant class (by area).
# Each fold model predicts every pixel of its held-out burn events, and the
# predictions are compared with the observed severity polygons. Per event we
# report pixel accuracy, kappa, and predicted vs observed class shares. The
# baseline gives every event the class mix of the training folds.
#
# Requires: 0.4_exploratory_model.R
# Outputs (output/unit_validation/): CSV summaries, a prediction raster
# (rasters/) and an observed-vs-predicted map (maps/) for each event, and the
# `unit_validation` list in the session.

library(tidyverse)
library(randomForest)
library(sf)
library(terra)

source("code/00_event_pixels.R")

# ---- settings ----

k        <- 5
seed_cv  <- 5481
ntree    <- 1000
mtry     <- 6
prop_tol <- 0.10   # a class share is "close" if within 10 percentage points
write_maps <- TRUE

out_dir    <- "output/unit_validation_120326_samptune"
raster_dir <- file.path(out_dir, "rasters")
map_dir    <- file.path(out_dir, "maps")
walk(c(raster_dir, map_dir), dir.create, showWarnings = FALSE, recursive = TRUE)

cohens_kappa <- function(cm) {
  n  <- sum(cm)
  po <- sum(diag(cm)) / n
  pe <- sum(rowSums(cm) / n * colSums(cm) / n)
  if (isTRUE(all.equal(pe, 1))) return(NA_real_)
  (po - pe) / (1 - pe)
}

# ---- 1. folds ----

unit_area <- tibble(
  burn_name  = rx_pool$burn_name,
  Severity_1 = rx_pool$Severity_1,
  area_m2    = as.numeric(st_area(rx_pool))
)

set.seed(seed_cv)

unit_folds <- unit_area %>%
  filter(burn_name %in% rf_data$burn_name) %>%
  group_by(burn_name, Severity_1) %>%
  summarise(area_m2 = sum(area_m2), .groups = "drop") %>%
  group_by(burn_name) %>%
  slice_max(area_m2, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(dominant_class = factor(Severity_1, levels = 0:2, labels = class_levels)) %>%
  group_by(dominant_class) %>%
  mutate(fold = sample(rep_len(seq_len(k), n()))) %>%
  ungroup() %>%
  select(burn_name, dominant_class, fold)

# Units per fold and dominant class
unit_folds %>%
  count(fold, dominant_class) %>%
  pivot_wider(names_from = dominant_class, values_from = n, values_fill = 0)

train_data <- rf_data %>%
  left_join(select(unit_folds, burn_name, fold), by = "burn_name")

events <- event_info %>%
  select(burn_name, burn_entry) %>%
  left_join(select(unit_folds, burn_name, fold), by = "burn_name")

# ---- 2. fold models ----

# fold_models[[f]] was trained without the units in fold f
fold_models <- map(seq_len(k), function(f) {
  set.seed(seed_cv + f)
  randomForest(reformulate(predictors, response = "Severity_1"),
               data = train_data %>% filter(fold != f) %>% select(-fold),
               ntree = ntree, mtry = mtry, sampsize = samp_size)
})

# Baseline: class shares of each fold's training sample
baseline_props <- map(seq_len(k), function(f) {
  train_data %>%
    filter(fold != f) %>%
    pull(Severity_1) %>%
    table() %>%
    prop.table() %>%
    as.numeric()
})

# ---- 3. predict and score each held-out event ----

save_event_maps <- function(pix, predicted, probs, burn, entry, fold, accuracy, kappa) {
  stem <- sprintf("%s_entry%s_fold%s", gsub("[^A-Za-z0-9_-]", "_", burn), entry, fold)

  writeRaster(prediction_raster(pix, predicted, probs),
              file.path(raster_dir, paste0(stem, ".tif")), overwrite = TRUE)

  map_plot <- pix %>%
    mutate(predicted = predicted) %>%
    select(x, y, observed, predicted) %>%
    pivot_longer(c(observed, predicted), names_to = "layer", values_to = "class") %>%
    mutate(layer = factor(layer, levels = c("observed", "predicted"))) %>%
    ggplot(aes(x, y, fill = class)) +
    geom_raster() +
    facet_wrap(~ layer) +
    scale_fill_manual(values = class_colors, drop = FALSE) +
    coord_quickmap() +
    labs(title = sprintf("%s (entry %s, fold %s)", burn, entry, fold),
         subtitle = sprintf("pixel accuracy %.2f, kappa %.2f", accuracy, kappa),
         x = NULL, y = NULL, fill = NULL)

  ggsave(file.path(map_dir, paste0(stem, ".jpg")), map_plot, width = 10, height = 5, dpi = 150)
}

validate_event <- function(burn, entry, fold) {
  pix <- build_event_pixels(burn, entry)
  if (is.null(pix) || !any(pix$complete)) return(NULL)
  n_excluded <- sum(!pix$complete)
  pix <- pix[pix$complete, ]

  probs <- predict(fold_models[[fold]], newdata = pix[, predictors], type = "prob")[, class_levels]
  predicted <- factor(class_levels[max.col(probs, ties.method = "first")], levels = class_levels)

  cm        <- table(observed = pix$observed, predicted = predicted)
  accuracy  <- sum(diag(cm)) / sum(cm)
  kappa     <- cohens_kappa(cm)
  obs_prop  <- as.numeric(prop.table(table(pix$observed)))
  pred_prop <- as.numeric(prop.table(table(predicted)))
  soft_prop <- as.numeric(colMeans(probs))
  base_prop <- baseline_props[[fold]]

  if (write_maps) save_event_maps(pix, predicted, probs, burn, entry, fold, accuracy, kappa)

  list(
    metrics = tibble(
      burn_name = burn, burn_entry = entry, fold = fold,
      n_pix = nrow(pix), n_excluded = n_excluded,
      accuracy = accuracy, kappa = kappa,
      tvd_model    = 0.5 * sum(abs(pred_prop - obs_prop)),
      tvd_soft     = 0.5 * sum(abs(soft_prop - obs_prop)),
      tvd_baseline = 0.5 * sum(abs(base_prop - obs_prop)),
      obs_dominant  = class_levels[which.max(obs_prop)],
      pred_dominant = class_levels[which.max(pred_prop)]
    ),
    props = tibble(
      burn_name = burn, burn_entry = entry, fold = fold, n_pix = nrow(pix),
      class = factor(class_levels, levels = class_levels),
      obs_prop = obs_prop, pred_prop = pred_prop,
      soft_prop = soft_prop, baseline_prop = base_prop
    ),
    cm = cm
  )
}

safe_validate <- possibly(validate_event, otherwise = NULL, quiet = FALSE)

results <- pmap(events, function(burn_name, burn_entry, fold) {
  message("Validating ", burn_name, " entry ", burn_entry, " (fold ", fold, ")")
  safe_validate(burn_name, burn_entry, fold)
}) %>%
  setNames(paste0(events$burn_name, "_entry", events$burn_entry))

failed_events <- names(results)[map_lgl(results, is.null)]
failed_events

results <- compact(results)

# ---- 4. summaries ----

# TVD = total-variation distance between predicted and observed class shares
event_metrics <- map_dfr(results, "metrics") %>%
  mutate(dominant_match = obs_dominant == pred_dominant,
         tvd_skill = 1 - tvd_model / tvd_baseline)   # > 0: closer to truth than baseline

event_props <- map_dfr(results, "props") %>%
  mutate(err_hard = pred_prop - obs_prop,
         err_soft = soft_prop - obs_prop,
         err_base = baseline_prop - obs_prop)

pooled_confusion <- Reduce(`+`, map(results, "cm"))

class_accuracy <- tibble(
  class     = class_levels,
  n_obs_pix = as.numeric(rowSums(pooled_confusion)),
  recall    = diag(pooled_confusion) / rowSums(pooled_confusion),
  precision = diag(pooled_confusion) / colSums(pooled_confusion)
)

pooled_summary <- tibble(
  n_events          = nrow(event_metrics),
  n_pixels          = sum(pooled_confusion),
  pixel_accuracy    = sum(diag(pooled_confusion)) / sum(pooled_confusion),
  balanced_accuracy = mean(class_accuracy$recall, na.rm = TRUE),
  kappa             = cohens_kappa(pooled_confusion)
)

# Each event weighted equally
event_summary <- event_metrics %>%
  summarise(
    n_events = n(),
    mean_accuracy = mean(accuracy),
    mean_kappa    = mean(kappa, na.rm = TRUE),
    mean_tvd_model    = mean(tvd_model),
    mean_tvd_soft     = mean(tvd_soft),
    mean_tvd_baseline = mean(tvd_baseline),
    share_events_beating_baseline = mean(tvd_model < tvd_baseline),
    share_dominant_class_correct  = mean(dominant_match)
  )

# Class-share agreement across events (hard = share of pixels assigned to the
# class, soft = mean predicted probability)
class_proportion_summary <- event_props %>%
  group_by(class) %>%
  summarise(
    n_events        = n(),
    mean_obs        = mean(obs_prop),
    mean_pred       = mean(pred_prop),
    bias_hard       = mean(err_hard),
    mae_hard        = mean(abs(err_hard)),
    rmse_hard       = sqrt(mean(err_hard^2)),
    r_hard          = cor(obs_prop, pred_prop),
    within_tol_hard = mean(abs(err_hard) <= prop_tol),
    bias_soft       = mean(err_soft),
    mae_soft        = mean(abs(err_soft)),
    r_soft          = cor(obs_prop, soft_prop),
    within_tol_soft = mean(abs(err_soft) <= prop_tol),
    mae_baseline    = mean(abs(err_base)),
    .groups = "drop"
  )

fold_summary <- event_metrics %>%
  group_by(fold) %>%
  summarise(n_events = n(), n_pix = sum(n_pix),
            mean_accuracy = mean(accuracy),
            mean_tvd_model = mean(tvd_model),
            mean_tvd_baseline = mean(tvd_baseline))

pooled_summary
event_summary
fold_summary
pooled_confusion
class_accuracy
class_proportion_summary
arrange(event_metrics, desc(tvd_model))

# Predicted vs observed class share per event
ggplot(event_props, aes(obs_prop, pred_prop)) +
  geom_abline(linetype = "dashed") +
  geom_point(alpha = 0.6) +
  facet_wrap(~ class) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Observed share of event", y = "Predicted share of event (hard classes)")

# ---- 5. save ----

unit_validation <- list(
  unit_folds = unit_folds, event_metrics = event_metrics, event_props = event_props,
  class_proportion_summary = class_proportion_summary,
  pooled_confusion = pooled_confusion, class_accuracy = class_accuracy,
  pooled_summary = pooled_summary, event_summary = event_summary,
  fold_summary = fold_summary, fold_models = fold_models, failed_events = failed_events
)

write_csv(event_metrics, file.path(out_dir, "event_metrics.csv"))
write_csv(event_props, file.path(out_dir, "event_class_proportions.csv"))
write_csv(class_proportion_summary, file.path(out_dir, "class_proportion_summary.csv"))

# Model formula and run parameters
writeLines(
  c(
    paste("Run time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    "",
    "Formula:",
    paste(deparse(reformulate(predictors, response = "Severity_1")), collapse = "\n"),
    "",
    paste("Predictors:", paste(predictors, collapse = ", ")),
    paste("k (folds):", k),
    paste("seed_cv:", seed_cv, "(fold assignment; fold f model uses seed_cv + f)"),
    paste("ntree:", ntree),
    paste("mtry:", mtry),
    paste("samp_size:", paste(names(samp_size), samp_size, sep = " = ", collapse = ", ")),
    paste("n_per_event:", n_per_event),
    paste("prop_tol:", prop_tol),
    paste("Training rows (rf_data):", nrow(rf_data)),
    paste("Events scored:", nrow(event_metrics))
  ),
  file.path(out_dir, "model_run_parameters.txt")
)
