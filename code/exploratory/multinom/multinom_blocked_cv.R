#### Burn-unit-blocked cross-validation: brms multinomial model
#
# Mirrors 0.4.1_blocked_cv.R so results are directly comparable to the random
# forest: same fold assignment (same code and seed), same held-out events, same
# pixel tables (00_event_pixels.R) and the same metrics (pixel accuracy, kappa,
# total-variation distance of class shares, baseline = training-fold class mix).
#
# Differences from the RF version:
#   - each fold fits the brms categorical model from multinom_model.R, with a
#     random intercept per burn event
#   - held-out events are predicted with re_formula = NA (population-level
#     effects only; the event intercept is unknown for a new event)
#   - predictors are standardized inside each fold using training-fold means and
#     SDs, so nothing leaks from the held-out units
#   - class probabilities are posterior means over `ndraws` draws, and the hard
#     class is the most probable one
#
# Requires: 0.4_exploratory_model.R (creates rf_data, predictors, rx_pool, ...)
# Outputs (output/unit_validation_brms/): CSV summaries, optional rasters/maps,
# and the `mn_validation` list in the session. Fold fits are cached in
# code/exploratory/multinom/fold_fits/.

library(tidyverse)
library(sf)
library(terra)
library(brms)

source("code/00_event_pixels.R")

# ---- settings ----

k        <- 5
seed_cv  <- 5481       # same as 0.4.1 so folds are identical
prop_tol <- 0.10       # a class share is "close" if within 10 percentage points
ndraws   <- 200        # posterior draws used for prediction
chunk_n  <- 5000       # pixels predicted per chunk (limits memory)
write_maps <- TRUE

out_dir    <- "output/unit_validation_brms"
raster_dir <- file.path(out_dir, "rasters")
map_dir    <- file.path(out_dir, "maps")
fit_dir    <- "code/exploratory/multinom/fold_fits"
walk(c(raster_dir, map_dir, fit_dir), dir.create, showWarnings = FALSE, recursive = TRUE)

cohens_kappa <- function(
    cm  # square confusion matrix (observed x predicted)
) {
  n  <- sum(cm)
  po <- sum(diag(cm)) / n
  pe <- sum(rowSums(cm) / n * colSums(cm) / n)
  if (isTRUE(all.equal(pe, 1))) return(NA_real_)
  (po - pe) / (1 - pe)
}

# ---- 1. folds (identical to 0.4.1) ----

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

# If the RF CV is in the session, confirm the folds match
if (exists("unit_validation")) {
  stopifnot(identical(
    arrange(unit_folds, burn_name)$fold,
    arrange(unit_validation$unit_folds, burn_name)$fold
  ))
}

train_data <- rf_data %>%
  left_join(select(unit_folds, burn_name, fold), by = "burn_name") %>%
  mutate(event = paste(burn_name, burn_entry, sep = "_"))

events <- event_info %>%
  select(burn_name, burn_entry) %>%
  left_join(select(unit_folds, burn_name, fold), by = "burn_name")

# ---- 2. model specification ----

numeric_vars <- predictors[vapply(rf_data[predictors], is.numeric, logical(1))]

mn_formula <- bf(
  reformulate(c(predictors, "(1 | event)"), response = "Severity_1"),
  family = categorical(refcat = "Closed")
)

mn_priors <- c(
  prior(normal(0, 1), class = "b", dpar = "muOpen"),
  prior(normal(0, 1), class = "b", dpar = "muEarlySeral"),
  prior(normal(0, 2.5), class = "Intercept", dpar = "muOpen"),
  prior(normal(0, 2.5), class = "Intercept", dpar = "muEarlySeral"),
  prior(exponential(1), class = "sd", dpar = "muOpen"),
  prior(exponential(1), class = "sd", dpar = "muEarlySeral")
)

# log(area) is applied to every table before scaling
log_area <- function(
    data  # data frame with an area_ha column
) {
  data$area_ha <- log(data$area_ha)
  data
}

# Training-fold means and SDs of the numeric predictors
make_scaling <- function(
    train  # training-fold data frame
) {
  train <- log_area(train)
  list(
    mean = vapply(train[numeric_vars], mean, numeric(1)),
    sd   = vapply(train[numeric_vars], sd, numeric(1))
  )
}

# Standardize numeric predictors with a fold's scaling
apply_scaling <- function(
    data,    # data frame with the predictor columns
    scaling  # output of make_scaling()
) {
  data <- log_area(data)
  for (v in numeric_vars) {
    data[[v]] <- (data[[v]] - scaling$mean[[v]]) / scaling$sd[[v]]
  }
  data
}

# ---- 3. fold models ----

# fold_models[[f]] was trained without the units in fold f
fold_scaling <- map(seq_len(k), function(f) {
  make_scaling(train_data %>% filter(fold != f))
})

fold_models <- map(seq_len(k), function(f) {
  message("Fitting fold ", f)
  brm(
    mn_formula,
    data   = apply_scaling(train_data %>% filter(fold != f), fold_scaling[[f]]),
    prior  = mn_priors,
    chains = 4,
    cores  = 4,
    iter   = 2000,
    seed   = seed_cv + f,
    file   = file.path(fit_dir, paste0("fold", f))
  )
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

# ---- 4. predict and score each held-out event ----

# Posterior-mean class probabilities for new pixels, population-level effects only
predict_probs <- function(
    fit,      # brmsfit for the fold
    newdata   # scaled pixel table (must include all predictors)
) {
  newdata$event <- "new_event"
  chunks <- split(seq_len(nrow(newdata)), ceiling(seq_len(nrow(newdata)) / chunk_n))

  map(chunks, function(idx) {
    draws <- posterior_epred(fit, newdata = newdata[idx, ], re_formula = NA, ndraws = ndraws)
    apply(draws, c(2, 3), mean)
  }) %>%
    do.call(rbind, .) %>%
    `colnames<-`(class_levels)
}

save_event_maps <- function(
    pix,        # pixel table of the event
    predicted,  # predicted class factor
    probs,      # class probability matrix
    burn,       # burn unit name
    entry,      # burn entry
    fold,       # CV fold
    accuracy,   # pixel accuracy
    kappa       # Cohen's kappa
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
    burn,   # burn unit name
    entry,  # burn entry
    fold    # CV fold the event is held out in
) {
  pix <- build_event_pixels(burn, entry)
  if (is.null(pix) || !any(pix$complete)) return(NULL)
  n_excluded <- sum(!pix$complete)
  pix <- pix[pix$complete, ]

  probs <- predict_probs(
    fold_models[[fold]],
    apply_scaling(pix[, c("burn_name", predictors)], fold_scaling[[fold]])
  )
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

mn_results <- pmap(events, function(burn_name, burn_entry, fold) {
  message("Validating ", burn_name, " entry ", burn_entry, " (fold ", fold, ")")
  safe_validate(burn_name, burn_entry, fold)
}) %>%
  setNames(paste0(events$burn_name, "_ entry", events$burn_entry))

mn_failed_events <- names(mn_results)[map_lgl(mn_results, is.null)]
mn_failed_events

mn_results <- compact(mn_results)

# ---- 5. summaries ----

event_metrics <- map_dfr(mn_results, "metrics") %>%
  mutate(dominant_match = obs_dominant == pred_dominant,
         tvd_skill = 1 - tvd_model / tvd_baseline)

event_props <- map_dfr(mn_results, "props") %>%
  mutate(err_hard = pred_prop - obs_prop,
         err_soft = soft_prop - obs_prop,
         err_base = baseline_prop - obs_prop)

pooled_confusion <- Reduce(`+`, map(mn_results, "cm"))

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

ggplot(event_props, aes(obs_prop, soft_prop)) +
  geom_abline(linetype = "dashed") +
  geom_point(alpha = 0.6) +
  facet_wrap(~ class) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Observed share of event", y = "Predicted share of event (mean probability)")

# ---- 6. compare with the random forest ----

# Only if 0.4.1 has been run in this session (`unit_validation`)
if (exists("unit_validation")) {
  model_comparison <- bind_rows(
    mutate(unit_validation$pooled_summary, model = "random forest"),
    mutate(pooled_summary, model = "brms multinomial")
  ) %>%
    left_join(
      bind_rows(
        mutate(unit_validation$event_summary, model = "random forest"),
        mutate(event_summary, model = "brms multinomial")
      ) %>% select(-n_events),
      by = "model"
    ) %>%
    relocate(model)

  model_comparison

  # Per-event TVD (hard classes), paired by event
  inner_join(
    select(unit_validation$event_metrics, burn_name, burn_entry, tvd_rf = tvd_model, tvd_soft_rf = tvd_soft),
    select(event_metrics, burn_name, burn_entry, tvd_mn = tvd_model, tvd_soft_mn = tvd_soft),
    by = c("burn_name", "burn_entry")
  ) %>%
    ggplot(aes(tvd_rf, tvd_mn)) +
    geom_abline(linetype = "dashed") +
    geom_point(alpha = 0.6) +
    coord_equal() +
    labs(x = "TVD, random forest", y = "TVD, brms multinomial")
}

# ---- 7. save ----

mn_validation <- list(
  unit_folds = unit_folds, event_metrics = event_metrics, event_props = event_props,
  class_proportion_summary = class_proportion_summary,
  pooled_confusion = pooled_confusion, class_accuracy = class_accuracy,
  pooled_summary = pooled_summary, event_summary = event_summary,
  fold_summary = fold_summary, fold_models = fold_models,
  fold_scaling = fold_scaling, failed_events = mn_failed_events
)

write_csv(event_metrics, file.path(out_dir, "event_metrics.csv"))
write_csv(event_props, file.path(out_dir, "event_class_proportions.csv"))
write_csv(class_proportion_summary, file.path(out_dir, "class_proportion_summary.csv"))
