#### Burn-unit-blocked cross-validation: two-stage vs three-class forest
#
# Same folds, event pixels and scoring as code/0.4.1_blocked_cv.R (same seed_cv
# and fold construction, so the folds match). Within each fold, the two-stage
# forest and the single three-class forest are trained on the same rows and
# predict every pixel of the held-out events. Results are reported for all
# events and separately for first entries and later entries.
#
# Two-stage hard classes (maps and event tables) use a per-event rule: stage 1
# scores are corrected to the training-fold class mix, the top share of pixels
# (share = mean corrected score) is called impacted, and the top share of those
# by stage 2 score (share = expected Early Seral fraction) is Early Seral, the
# rest Open. The three-class forest uses its highest-probability class.
#
# Soft shares (soft_prop, tvd_soft) are mean predicted probabilities. For the
# two-stage model they are built from the corrected stage 1 score; the
# three-class forest's are uncorrected, so its soft shares keep the balancing
# distortion and are not directly comparable.
#
# Requires: 0.1_rf_data_prep.R
# Outputs (output/unit_validation_two_stage/): CSV summaries and the
# `two_stage_validation` list in the session. A random `map_pct` percent of
# events also get a map (maps/) of observed vs two-stage vs three-class classes.

library(tidyverse)
library(randomForest)
library(sf)
library(terra)

source("code/00_event_pixels.R")
source("code/exploratory/two_stage/0.0_two_stage_event_pixels.R")

# ---- settings ----

k        <- 5
seed_cv  <- 5481
ntree    <- 1000
mtry     <- 6
prop_tol <- 0.10   # a class share is "close" if within 10 percentage points

samp_stage1 <- c("Closed" = unname(samp_size["Closed"]),
                 "Impacted" = unname(samp_size["Open"] + samp_size["Early Seral"]))

map_pct  <- 100     # percent of events (0-100) that get an observed-vs-predicted map
seed_map <- 3306   # seed for choosing which events are mapped

out_dir <- "output/unit_validation_two_stage_corrected3"
map_dir <- file.path(out_dir, "maps")
dir.create(map_dir, showWarnings = FALSE, recursive = TRUE)

model_names <- c("two_stage", "three_class")

cohens_kappa <- function(cm) {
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

train_data <- rf_data %>%
  left_join(select(unit_folds, burn_name, fold), by = "burn_name")

events <- event_info %>%
  select(burn_name, burn_entry) %>%
  left_join(select(unit_folds, burn_name, fold), by = "burn_name")

# ---- 2. fold models ----

fold_models <- map(seq_len(k), function(f) {
  train <- train_data %>% filter(fold != f) %>% select(-fold)

  set.seed(seed_cv + f)
  three_class <- randomForest(reformulate(predictors, response = "Severity_1"),
                              data = train, ntree = ntree, mtry = mtry,
                              sampsize = samp_size)

  list(
    two_stage = fit_two_stage(train, predictors, ntree = ntree, mtry1 = mtry,
                              mtry2 = mtry, samp1 = samp_stage1, seed = seed_cv + f),
    three_class = three_class
  )
})

baseline_props <- map(seq_len(k), function(f) {
  train_data %>%
    filter(fold != f) %>%
    pull(Severity_1) %>%
    table() %>%
    prop.table() %>%
    as.numeric()
})

# ---- 3. predict and score each held-out event ----

# Metrics and class shares for one model's probabilities on one event
score_probs <- function(
    probs,             # matrix of class probabilities (columns = class_levels)
    observed,          # factor of observed classes
    base_prop,         # baseline class shares (training-fold mix)
    model,             # model label
    predicted = NULL   # hard classes to score; NULL = highest-probability class
) {
  if (is.null(predicted)) {
    predicted <- factor(class_levels[max.col(probs, ties.method = "first")], levels = class_levels)
  }
  cm        <- table(observed = observed, predicted = predicted)
  obs_prop  <- as.numeric(prop.table(table(observed)))
  pred_prop <- as.numeric(prop.table(table(predicted)))
  soft_prop <- as.numeric(colMeans(probs))

  list(
    metrics = tibble(
      model = model,
      accuracy = sum(diag(cm)) / sum(cm),
      kappa = cohens_kappa(cm),
      tvd_hard     = 0.5 * sum(abs(pred_prop - obs_prop)),
      tvd_soft     = 0.5 * sum(abs(soft_prop - obs_prop)),
      tvd_baseline = 0.5 * sum(abs(base_prop - obs_prop))
    ),
    props = tibble(
      model = model,
      class = factor(class_levels, levels = class_levels),
      obs_prop = obs_prop, pred_prop = pred_prop,
      soft_prop = soft_prop, baseline_prop = base_prop
    ),
    cm = cm
  )
}

# AUC of a score for separating positive from negative pixels (rank form;
# 0.5 = no better than chance). NA when the event has only one class.
auc_rank <- function(
    score,     # numeric vector of scores
    positive   # logical vector, TRUE for the positive class
) {
  n_pos <- sum(positive)
  n_neg <- sum(!positive)
  if (n_pos == 0 || n_neg == 0) return(NA_real_)
  (sum(rank(score)[positive]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

# Events chosen for maps: a random map_pct percent of all events
set.seed(seed_map)
mapped_events <- events %>%
  slice_sample(n = round(nrow(events) * map_pct / 100)) %>%
  transmute(key = paste(burn_name, burn_entry)) %>%
  pull(key)

# Observed vs two-stage vs three-class map for one event (hard classes)
save_event_map <- function(
    pix,        # event pixel table from build_event_pixels()
    predicted,  # named list of predicted class factors, one per model
    scored,     # named list of score_probs() results, one per model
    burn,       # burn_name
    entry,      # burn_entry
    fold,       # fold index
    auc         # within-event AUC of the stage 1 score (impacted vs Closed)
) {
  stem <- sprintf("%s_entry%s_fold%s", gsub("[^A-Za-z0-9_-]", "_", burn), entry, fold)
  m <- scored$two_stage$metrics
  subtitle <- sprintf("two_stage: TVD %.2f, AUC %.2f, accuracy %.2f",
                      m$tvd_hard, auc, m$accuracy)

  map_plot <- pix %>%
    transmute(x, y, observed, two_stage = predicted$two_stage) %>%
    pivot_longer(c(observed, two_stage), names_to = "layer", values_to = "class") %>%
    mutate(layer = factor(layer, levels = c("observed", "two_stage"),
                          labels = c("observed", "two_stage (per-event share rule)"))) %>%
    ggplot(aes(x, y, fill = class)) +
    geom_raster() +
    facet_wrap(~ layer) +
    scale_fill_manual(values = class_colors, drop = FALSE) +
    coord_quickmap() +
    labs(title = sprintf("%s (entry %s, fold %s)", burn, entry, fold),
         subtitle = subtitle, x = NULL, y = NULL, fill = NULL)

  ggsave(file.path(map_dir, paste0(stem, ".jpg")), map_plot, width = 10, height = 5, dpi = 150)
}

validate_event <- function(
    burn,    # burn_name
    entry,   # burn_entry
    fold     # fold index of the held-out unit
) {
  pix <- build_event_pixels(burn, entry)
  if (is.null(pix) || !any(pix$complete)) return(NULL)
  n_excluded <- sum(!pix$complete)
  pix <- pix[pix$complete, ]

  probs <- list(
    two_stage   = predict_two_stage(fold_models[[fold]]$two_stage, pix[, predictors]),
    three_class = predict(fold_models[[fold]]$three_class, newdata = pix[, predictors],
                          type = "prob")[, class_levels]
  )

  # Stage 1 score before and after the correction to the training-fold class mix
  p1_raw <- 1 - probs$two_stage[, "Closed"]
  p1_cor <- correct_prior_shift(
    p1_raw,
    train_share  = samp_stage1[["Impacted"]] / sum(samp_stage1),
    target_share = 1 - baseline_props[[fold]][1]
  )

  # Per-event rule, applied at both stages. Stage 1: the top share of pixels by
  # corrected score is impacted, where the share is the event's mean corrected
  # score. Stage 2: among the impacted pixels, the top share by P(Early Seral)
  # is Early Seral, where the share is the expected Early Seral fraction of the
  # impacted area, sum(p1 * p2) / sum(p1). Stage 2 scores get no prior correction.
  p2 <- if_else(p1_raw > 0, probs$two_stage[, "Early Seral"] / p1_raw, 0.5)
  n_impacted <- round(mean(p1_cor) * length(p1_cor))
  is_impacted <- rank(-p1_cor, ties.method = "first") <= n_impacted

  seral_fraction <- sum(p1_cor * p2) / sum(p1_cor)
  n_seral <- round(seral_fraction * n_impacted)
  is_seral <- rank(if_else(is_impacted, -p2, Inf), ties.method = "first") <= n_seral

  two_stage_rule <- factor(
    case_when(!is_impacted ~ "Closed", is_seral ~ "Early Seral", .default = "Open"),
    levels = class_levels
  )

  # Three-class probabilities rebuilt from the corrected stage 1 score; these
  # feed the soft shares (the hard classes come from two_stage_rule)
  probs_two_stage_cor <- cbind(
    "Closed"      = 1 - p1_cor,
    "Open"        = p1_cor * (1 - p2),
    "Early Seral" = p1_cor * p2
  )

  scored <- list(
    two_stage   = score_probs(probs_two_stage_cor, pix$observed, baseline_props[[fold]],
                              "two_stage", predicted = two_stage_rule),
    three_class = score_probs(probs$three_class, pix$observed, baseline_props[[fold]],
                              "three_class")
  )

  if (paste(burn, entry) %in% mapped_events) {
    predicted <- list(
      two_stage   = two_stage_rule,
      three_class = factor(class_levels[max.col(probs$three_class, ties.method = "first")],
                           levels = class_levels)
    )
    save_event_map(pix, predicted, scored, burn, entry, fold,
                   auc = auc_rank(p1_cor, pix$observed != "Closed"))
  }

  event_id <- tibble(burn_name = burn, burn_entry = entry, fold = fold,
                     n_pix = nrow(pix), n_excluded = n_excluded)

  # Impacted share (Closed is column 1): observed, hard maps, and mean stage 1
  # score before and after the correction

  impacted <- tibble(
    obs_impacted         = mean(pix$observed != "Closed"),
    hard_two_stage       = mean(max.col(probs$two_stage, ties.method = "first") != 1),
    hard_three_class     = mean(max.col(probs$three_class, ties.method = "first") != 1),
    hard_two_stage_cor   = mean(p1_cor > 0.5),
    expected_raw         = mean(p1_raw),
    expected_corrected   = mean(p1_cor),
    baseline             = 1 - baseline_props[[fold]][1],
    # Pixel ranking within the event: impacted vs Closed. The correction is
    # monotone, so the corrected and raw stage 1 scores give the same AUC.
    auc_two_stage        = auc_rank(p1_cor, pix$observed != "Closed"),
    auc_three_class      = auc_rank(1 - probs$three_class[, "Closed"], pix$observed != "Closed")
  ) %>%
    bind_cols(event_id, .)

  list(
    impacted = impacted,
    metrics = map_dfr(scored, "metrics") %>% bind_cols(event_id, .),
    props   = map_dfr(scored, "props") %>% bind_cols(event_id, .),
    cm      = map(scored, "cm")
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

add_entry_group <- function(d) {
  d %>% mutate(entry_group = if_else(as.numeric(burn_entry) == 1, "first", "later"))
}

event_metrics <- map_dfr(results, "metrics") %>% add_entry_group()
event_props   <- map_dfr(results, "props") %>%
  add_entry_group() %>%
  mutate(err_hard = pred_prop - obs_prop,
         err_soft = soft_prop - obs_prop,
         err_base = baseline_prop - obs_prop)

# Pooled pixel confusion matrix per model
pooled_confusion <- map(model_names, function(m) {
  Reduce(`+`, map(results, ~ .x$cm[[m]]))
}) %>%
  setNames(model_names)

# Each event weighted equally; "all" row plus first vs later entries
event_summary <- bind_rows(
  event_metrics %>% mutate(entry_group = "all"),
  event_metrics
) %>%
  group_by(model, entry_group) %>%
  summarise(
    n_events = n(),
    mean_accuracy = mean(accuracy),
    mean_kappa    = mean(kappa, na.rm = TRUE),
    mean_tvd_hard     = mean(tvd_hard),
    mean_tvd_soft     = mean(tvd_soft),
    mean_tvd_baseline = mean(tvd_baseline),
    share_beating_baseline = mean(tvd_hard < tvd_baseline),
    .groups = "drop"
  ) %>%
  arrange(entry_group, model)

# Class-share agreement across events. The Closed row is the (inverted)
# impacted share, which is what stage 1 targets.
class_proportion_summary <- bind_rows(
  event_props %>% mutate(entry_group = "all"),
  event_props
) %>%
  group_by(model, entry_group, class) %>%
  summarise(
    n_events  = n(),
    mean_obs  = mean(obs_prop),
    mean_pred = mean(pred_prop),
    bias_hard = mean(err_hard),
    mae_hard  = mean(abs(err_hard)),
    r_hard    = cor(obs_prop, pred_prop),
    within_tol_hard = mean(abs(err_hard) <= prop_tol),
    bias_soft = mean(err_soft),
    mae_soft  = mean(abs(err_soft)),
    r_soft    = cor(obs_prop, soft_prop),
    mae_baseline = mean(abs(err_base)),
    .groups = "drop"
  ) %>%
  arrange(entry_group, class, model)

# Paired comparison: per-event TVD difference (negative = two-stage closer)
paired_tvd <- event_metrics %>%
  select(burn_name, burn_entry, entry_group, model, tvd_hard, tvd_soft) %>%
  pivot_wider(names_from = model, values_from = c(tvd_hard, tvd_soft)) %>%
  mutate(diff_hard = tvd_hard_two_stage - tvd_hard_three_class,
         diff_soft = tvd_soft_two_stage - tvd_soft_three_class)

paired_summary <- bind_rows(paired_tvd %>% mutate(entry_group = "all"), paired_tvd) %>%
  group_by(entry_group) %>%
  summarise(
    n_events = n(),
    mean_diff_hard = mean(diff_hard),
    se_diff_hard   = sd(diff_hard) / sqrt(n()),
    share_two_stage_better_hard = mean(diff_hard < 0),
    mean_diff_soft = mean(diff_soft),
    se_diff_soft   = sd(diff_soft) / sqrt(n()),
    .groups = "drop"
  )

# Impacted share per event: observed vs each estimate
impacted_events <- map_dfr(results, "impacted") %>% add_entry_group()

estimate_cols <- c("hard_two_stage", "hard_three_class", "hard_two_stage_cor",
                   "expected_raw", "expected_corrected", "baseline")

impacted_long <- impacted_events %>%
  pivot_longer(all_of(estimate_cols), names_to = "estimate", values_to = "predicted") %>%
  mutate(estimate = factor(estimate, levels = estimate_cols),
         error = predicted - obs_impacted)

impacted_summary <- bind_rows(
  impacted_long %>% mutate(entry_group = "all"),
  impacted_long
) %>%
  group_by(entry_group, estimate) %>%
  summarise(
    n_events  = n(),
    mean_obs  = mean(obs_impacted),
    mean_pred = mean(predicted),
    bias      = mean(error),
    mae       = mean(abs(error)),
    r         = cor(obs_impacted, predicted),
    within_tol = mean(abs(error) <= prop_tol),
    .groups = "drop"
  ) %>%
  arrange(entry_group, estimate)

# Per-event AUC for impacted vs Closed pixels (events with both classes only)
auc_events <- impacted_events %>%
  select(burn_name, burn_entry, entry_group, auc_two_stage, auc_three_class) %>%
  filter(!is.na(auc_two_stage)) %>%
  mutate(auc_diff = auc_two_stage - auc_three_class)

auc_summary <- bind_rows(auc_events %>% mutate(entry_group = "all"), auc_events) %>%
  group_by(entry_group) %>%
  summarise(
    n_events = n(),
    mean_auc_two_stage   = mean(auc_two_stage),
    mean_auc_three_class = mean(auc_three_class),
    mean_diff = mean(auc_diff),
    se_diff   = sd(auc_diff) / sqrt(n()),
    share_two_stage_higher = mean(auc_diff > 0),
    share_two_stage_above_chance = mean(auc_two_stage > 0.5),
    share_three_class_above_chance = mean(auc_three_class > 0.5),
    .groups = "drop"
  )

event_summary
paired_summary
class_proportion_summary
pooled_confusion
impacted_summary
auc_summary

ggplot(auc_events, aes(auc_three_class, auc_two_stage, color = entry_group)) +
  geom_abline(linetype = "dashed") +
  geom_hline(yintercept = 0.5, linetype = "dotted") +
  geom_vline(xintercept = 0.5, linetype = "dotted") +
  geom_point(alpha = 0.6) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "AUC, three-class (1 - P(Closed))", y = "AUC, two-stage stage 1 score", color = NULL)

# Impacted share per event: observed vs each estimate
ggplot(impacted_long, aes(obs_impacted, predicted, color = entry_group)) +
  geom_abline(linetype = "dashed") +
  geom_point(alpha = 0.6) +
  facet_wrap(~ estimate) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Observed impacted share of event", y = "Predicted impacted share", color = NULL)

# Predicted vs observed class share per event, by model
ggplot(event_props, aes(obs_prop, pred_prop, color = entry_group)) +
  geom_abline(linetype = "dashed") +
  geom_point(alpha = 0.6) +
  facet_grid(model ~ class) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Observed share of event", y = "Predicted share of event (hard classes)", color = NULL)

# ---- 5. save ----

two_stage_validation <- list(
  unit_folds = unit_folds, event_metrics = event_metrics, event_props = event_props,
  event_summary = event_summary, paired_summary = paired_summary,
  class_proportion_summary = class_proportion_summary,
  impacted_events = impacted_events, impacted_summary = impacted_summary,
  auc_events = auc_events, auc_summary = auc_summary,
  pooled_confusion = pooled_confusion, fold_models = fold_models,
  failed_events = failed_events
)

write_csv(event_metrics, file.path(out_dir, "event_metrics.csv"))
write_csv(event_props, file.path(out_dir, "event_class_proportions.csv"))
write_csv(event_summary, file.path(out_dir, "event_summary.csv"))
write_csv(paired_summary, file.path(out_dir, "paired_summary.csv"))
write_csv(class_proportion_summary, file.path(out_dir, "class_proportion_summary.csv"))
write_csv(impacted_events, file.path(out_dir, "event_impacted_share.csv"))
write_csv(impacted_summary, file.path(out_dir, "impacted_summary.csv"))
write_csv(auc_events, file.path(out_dir, "event_auc.csv"))
write_csv(auc_summary, file.path(out_dir, "auc_summary.csv"))

writeLines(
  c(
    paste("Run time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    "",
    paste("Predictors:", paste(predictors, collapse = ", ")),
    paste("k (folds):", k),
    paste("seed_cv:", seed_cv, "(fold assignment; fold f models use seed_cv + f)"),
    paste("ntree:", ntree),
    paste("mtry:", mtry, "(both stages and the three-class forest)"),
    paste("three-class samp_size:", paste(names(samp_size), samp_size, sep = " = ", collapse = ", ")),
    paste("stage 1 samp_size:", paste(names(samp_stage1), samp_stage1, sep = " = ", collapse = ", ")),
    "stage 2 samp_size: randomForest default",
    paste("n_per_event:", n_per_event),
    paste0("map_pct: ", map_pct, " (", length(mapped_events), " events mapped, seed_map ", seed_map, ")"),
    paste("Training rows (rf_data):", nrow(rf_data)),
    paste("Events scored:", n_distinct(event_metrics$burn_name, event_metrics$burn_entry))
  ),
  file.path(out_dir, "model_run_parameters.txt")
)
