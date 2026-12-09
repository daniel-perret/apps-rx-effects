#### Burn-unit-blocked cross-validation, closed-origin model
#
# Same design as 0.4.1_blocked_cv.R: all entries of a burn unit go to the same
# fold, units are stratified by dominant class, and each fold model predicts every
# pixel of its held-out events. Differences for the closed-origin model:
#  - fold models are trained on closed-origin points only (rf_data_co,
#    predictors_co), but predictions cover ALL pixels of each held-out event,
#    whatever their previous canopy class, to see how far the model carries
#  - yrs_since_burn is added to each event's pixels
#  - events are scored on probabilities (log loss, Brier) as well as hard classes
#  - pixel confusion is also tabulated by previous class (prev.class), so
#    closed-origin pixels (the training domain) can be compared with the rest
#
# Requires: 0.4_exploratory_model.R and 0.4_rf_model_closed_origin.R
# Outputs (output/unit_validation_closed_origin/): CSV summaries, per-event
# prediction rasters and maps, and the `unit_validation_co` list in the session.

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

out_dir    <- "output/unit_validation_closed_origin"
raster_dir <- file.path(out_dir, "rasters")
map_dir    <- file.path(out_dir, "maps")
walk(c(raster_dir, map_dir), dir.create, showWarnings = FALSE, recursive = TRUE)

cohens_kappa <- function(
    cm   # confusion matrix (observed in rows, predicted in columns)
) {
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
  filter(burn_name %in% rf_data_co$burn_name) %>%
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

train_data <- rf_data_co %>%
  left_join(select(unit_folds, burn_name, fold), by = "burn_name")

# Every event (unit x entry) of the units in the folds, whether or not it
# contributed closed-origin training points
events <- event_info %>%
  select(burn_name, burn_entry) %>%
  inner_join(select(unit_folds, burn_name, fold), by = "burn_name") %>%
  arrange(burn_name, burn_entry)

# ---- 2. fold models ----

# fold_models_co[[f]] was trained without the units in fold f
fold_models_co <- map(seq_len(k), function(f) {
  train_f <- train_data %>% filter(fold != f) %>% select(-fold)
  n_class <- table(train_f$Severity_1)
  # Cap class sizes so sampling without replacement leaves out-of-bag rows
  samp_size_f <- pmin(samp_size, floor(0.632 * n_class))[names(n_class)]

  set.seed(seed_cv + f)
  randomForest(reformulate(predictors_co, response = "Severity_1"),
               data = train_f,
               ntree = ntree, mtry = mtry, sampsize = samp_size_f)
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

# All pixels of one event, with yrs_since_burn. prev.class is kept for
# reporting only; it is not a predictor of this model.
build_event_pixels_co <- function(
    burn,   # burn_name
    entry   # burn_entry
) {
  pix <- build_event_pixels(burn, entry)
  if (is.null(pix)) return(NULL)

  pix$yrs_since_burn <- entry_years %>%
    filter(burn_name == burn, burn_entry == entry) %>%
    pull(yrs_since_burn)
  pix$prev_label <- as.character(pix$prev.class) %>%
    replace_na("Outside earlier entries")
  pix$complete <- complete.cases(pix[, predictors_co])
  pix
}

save_event_maps <- function(
    pix,        # event pixel table
    predicted,  # predicted class factor
    probs,      # class probability matrix
    burn,       # burn_name
    entry,      # burn_entry
    fold,       # CV fold of the event
    accuracy,   # pixel accuracy of the event
    kappa       # Cohen's kappa of the event
) {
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

validate_event <- function(
    burn,   # burn_name
    entry,  # burn_entry
    fold    # CV fold of the event
) {
  pix <- build_event_pixels_co(burn, entry)
  if (is.null(pix) || !any(pix$complete)) return(NULL)
  n_excluded <- sum(!pix$complete)
  pix <- pix[pix$complete, ]

  probs <- predict(fold_models_co[[fold]], newdata = pix[, predictors_co], type = "prob")[, class_levels]
  predicted <- factor(class_levels[max.col(probs, ties.method = "first")], levels = class_levels)

  cm        <- table(observed = pix$observed, predicted = predicted)
  accuracy  <- sum(diag(cm)) / sum(cm)
  kappa     <- cohens_kappa(cm)
  obs_prop  <- as.numeric(prop.table(table(pix$observed)))
  pred_prop <- as.numeric(prop.table(table(predicted)))
  soft_prop <- as.numeric(colMeans(probs))
  base_prop <- baseline_props[[fold]]

  # Probability scores, averaged over pixels (the baseline gives every pixel the
  # training class shares)
  obs_idx   <- as.integer(pix$observed)
  eps       <- 1e-4
  onehot    <- diag(length(class_levels))[obs_idx, , drop = FALSE]
  logloss   <- -mean(log(pmax(probs[cbind(seq_along(obs_idx), obs_idx)], eps)))
  brier     <- mean(rowSums((probs - onehot)^2))
  base_mat  <- matrix(base_prop, nrow = nrow(pix), ncol = length(class_levels), byrow = TRUE)
  logloss_b <- -mean(log(pmax(base_prop[obs_idx], eps)))
  brier_b   <- mean(rowSums((base_mat - onehot)^2))

  if (write_maps) save_event_maps(pix, predicted, probs, burn, entry, fold, accuracy, kappa)

  list(
    metrics = tibble(
      burn_name = burn, burn_entry = entry, fold = fold,
      n_pix = nrow(pix), n_excluded = n_excluded,
      accuracy = accuracy, kappa = kappa,
      logloss = logloss, logloss_baseline = logloss_b,
      brier = brier, brier_baseline = brier_b,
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
    cm = cm,
    cm_prev = tibble(prev_class = pix$prev_label, observed = pix$observed,
                     predicted = predicted) %>%
      count(prev_class, observed, predicted)
  )
}

safe_validate <- possibly(validate_event, otherwise = NULL, quiet = FALSE)

results_co <- pmap(events, function(burn_name, burn_entry, fold) {
  message("Validating ", burn_name, " entry ", burn_entry, " (fold ", fold, ")")
  safe_validate(burn_name, burn_entry, fold)
}) %>%
  setNames(paste0(events$burn_name, "_entry", events$burn_entry))

failed_events <- names(results_co)[map_lgl(results_co, is.null)]
failed_events

results_co <- compact(results_co)

# ---- 4. summaries ----

# TVD = total-variation distance between predicted and observed class shares
event_metrics <- map_dfr(results_co, "metrics") %>%
  mutate(first_entry = burn_entry == 1,
         dominant_match = obs_dominant == pred_dominant,
         tvd_skill = 1 - tvd_model / tvd_baseline)   # > 0: closer to truth than baseline

event_props <- map_dfr(results_co, "props") %>%
  mutate(first_entry = burn_entry == 1,
         err_hard = pred_prop - obs_prop,
         err_soft = soft_prop - obs_prop,
         err_base = baseline_prop - obs_prop)

pooled_confusion <- Reduce(`+`, map(results_co, "cm"))

# Pixel counts by previous class, observed class and predicted class
prev_class_counts <- map_dfr(results_co, "cm_prev") %>%
  group_by(prev_class, observed, predicted) %>%
  summarise(n = sum(n), .groups = "drop")

# Accuracy and class recall by previous class. Closed is the training domain;
# the other rows are extrapolation.
prev_class_accuracy <- prev_class_counts %>%
  group_by(prev_class) %>%
  summarise(
    n_pix    = sum(n),
    accuracy = sum(n[observed == predicted]) / sum(n),
    obs_Closed      = sum(n[observed == "Closed"]) / sum(n),
    pred_Closed     = sum(n[predicted == "Closed"]) / sum(n),
    obs_impacted    = sum(n[observed != "Closed"]) / sum(n),
    pred_impacted   = sum(n[predicted != "Closed"]) / sum(n),
    recall_impacted = sum(n[observed != "Closed" & predicted != "Closed"]) /
      sum(n[observed != "Closed"]),
    .groups = "drop"
  )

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

# Each event weighted equally, overall and for first vs later entries
summarise_events <- function(
    data   # event_metrics, possibly grouped
) {
  data %>%
    summarise(
      n_events = n(),
      mean_accuracy = mean(accuracy),
      mean_kappa    = mean(kappa, na.rm = TRUE),
      mean_logloss          = mean(logloss),
      mean_logloss_baseline = mean(logloss_baseline),
      mean_brier            = mean(brier),
      mean_brier_baseline   = mean(brier_baseline),
      mean_tvd_model    = mean(tvd_model),
      mean_tvd_soft     = mean(tvd_soft),
      mean_tvd_baseline = mean(tvd_baseline),
      share_events_beating_baseline = mean(tvd_model < tvd_baseline),
      share_dominant_class_correct  = mean(dominant_match)
    )
}

event_summary <- summarise_events(event_metrics)
event_summary_by_entry <- event_metrics %>% group_by(first_entry) %>% summarise_events()

# Class-share agreement across events (hard = share of pixels assigned to the
# class, soft = mean predicted probability)
summarise_props <- function(
    data   # event_props, possibly grouped
) {
  data %>%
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
}

class_proportion_summary <- event_props %>% group_by(class) %>% summarise_props()
class_proportion_by_entry <- event_props %>% group_by(first_entry, class) %>% summarise_props()

fold_summary <- event_metrics %>%
  group_by(fold) %>%
  summarise(n_events = n(), n_pix = sum(n_pix),
            mean_accuracy = mean(accuracy),
            mean_tvd_model = mean(tvd_model),
            mean_tvd_baseline = mean(tvd_baseline))

pooled_summary
event_summary
event_summary_by_entry
prev_class_accuracy
fold_summary
pooled_confusion
class_accuracy
class_proportion_summary
class_proportion_by_entry
arrange(event_metrics, desc(tvd_model))

# Predicted vs observed class share per event
ggplot(event_props, aes(obs_prop, pred_prop, color = first_entry)) +
  geom_abline(linetype = "dashed") +
  geom_point(alpha = 0.6) +
  facet_wrap(~ class) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Observed share of event", y = "Predicted share of event (hard classes)",
       color = "First entry")

# ---- 5. save ----

unit_validation_co <- list(
  unit_folds = unit_folds, event_metrics = event_metrics, event_props = event_props,
  class_proportion_summary = class_proportion_summary,
  class_proportion_by_entry = class_proportion_by_entry,
  pooled_confusion = pooled_confusion, class_accuracy = class_accuracy,
  prev_class_counts = prev_class_counts, prev_class_accuracy = prev_class_accuracy,
  pooled_summary = pooled_summary, event_summary = event_summary,
  event_summary_by_entry = event_summary_by_entry,
  fold_summary = fold_summary, fold_models = fold_models_co, failed_events = failed_events
)

write_csv(event_metrics, file.path(out_dir, "event_metrics.csv"))
write_csv(event_props, file.path(out_dir, "event_class_proportions.csv"))
write_csv(class_proportion_summary, file.path(out_dir, "class_proportion_summary.csv"))
write_csv(prev_class_accuracy, file.path(out_dir, "prev_class_accuracy.csv"))
