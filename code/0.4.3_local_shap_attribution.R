#### Local Shapley attribution of held-out class-share predictions
#
# Which predictors drive the errors on held-out units? For units where the fold
# model does worse than the constant-mix baseline, and a comparison set where it
# does better, this computes kernelshap (permutation SHAP) contributions of each
# predictor to each class probability, using the fold model that never saw the
# unit. Contributions are averaged over a sample of the unit's pixels.
#
# `phi_toward_error` is the contribution multiplied by the sign of the unit's
# class-share error (predicted - observed): positive means the predictor pushed
# the prediction toward the error. Shapley values show what moved a prediction,
# not why it was wrong. Correlated predictors can share or swap credit, and
# contributions are on the probability scale, which sampsize shifts.
#
# Requires: 0.4.1_blocked_cv.R (fold_models, unit_folds, event_props)
# Output: shap_events, shap_summary, and files in output/unit_validation/

library(tidyverse)
library(randomForest)

if (!requireNamespace("kernelshap", quietly = TRUE)) {
  stop("Install kernelshap first: install.packages('kernelshap')")
}

source("code/00_event_pixels.R")

# ---- settings ----

n_units      <- 8     # units in each group (worse / better than baseline)
n_px         <- 200   # pixels explained per event
n_background <- 300   # training rows used as the Shapley background
seed_shap    <- 4172

out_dir <- "output/unit_validation"

# ---- 1. choose units ----

# Change in mean absolute class-share error relative to the baseline
# (positive = model worse than baseline)
unit_diff <- event_props %>%
  group_by(burn_name) %>%
  summarise(diff = mean(abs(err_hard)) - mean(abs(err_base)))

set.seed(seed_shap)

# One event per unit: the one with the most scored pixels
event_pick <- event_props %>%
  distinct(burn_name, burn_entry, fold, n_pix) %>%
  group_by(burn_name) %>%
  slice_max(n_pix, n = 1, with_ties = FALSE) %>%
  ungroup()

selected <- bind_rows(
  unit_diff %>% filter(diff > 0) %>% slice_max(diff, n = n_units) %>%
    mutate(set = "worse than baseline"),
  unit_diff %>% filter(diff < 0) %>% slice_sample(n = n_units) %>%
    mutate(set = "better than baseline")
) %>%
  left_join(event_pick, by = "burn_name")

selected

# ---- 2. contributions per event and class ----

# Matrix of class probabilities (one column per class), as kernelshap expects
class_probs <- function(object, newdata) {
  predict(object, newdata = newdata, type = "prob")[, class_levels]
}

shap_for_event <- function(burn, entry, fold) {
  fit <- fold_models[[fold]]

  # Background: training rows from units outside the held-out fold
  background <- rf_data %>%
    filter(burn_name %in% unit_folds$burn_name[unit_folds$fold != fold]) %>%
    slice_sample(n = n_background) %>%
    select(all_of(predictors))

  pix <- build_event_pixels(burn, entry)
  pix <- pix[pix$complete, ]
  pix <- pix[sample.int(nrow(pix), min(n_px, nrow(pix))), ]
  newdata <- pix[, predictors]

  probs <- class_probs(fit, newdata)
  hard  <- tabulate(max.col(probs, ties.method = "first"), nbins = length(class_levels)) / nrow(probs)

  shap <- kernelshap::permshap(fit, X = newdata, bg_X = background,
                               pred_fun = class_probs, verbose = FALSE)

  map_dfr(seq_along(class_levels), function(j) {
    phi <- shap$S[[j]]

    tibble(burn_name = burn, burn_entry = entry, fold = fold,
           class = class_levels[j], predictor = colnames(phi),
           phi = colMeans(phi), baseline = shap$baseline[[j]],
           pred_soft = mean(probs[, j]), pred_hard = hard[j])
  })
}

shap_events <- pmap_dfr(
  select(selected, burn_name, burn_entry, fold, set),
  function(burn_name, burn_entry, fold, set) {
    message("Explaining ", burn_name, " entry ", burn_entry, " (", set, ")")
    mutate(shap_for_event(burn_name, burn_entry, fold), set = set)
  }
) %>%
  left_join(select(event_props, burn_name, burn_entry, class, obs_prop),
            by = c("burn_name", "burn_entry", "class")) %>%
  mutate(class = factor(class, levels = class_levels),
         err_hard = pred_hard - obs_prop,
         phi_toward_error = phi * sign(err_hard))

# Check: baseline + sum of contributions should equal the mean probability
shap_events %>%
  group_by(burn_name, burn_entry, class) %>%
  summarise(gap = abs(first(baseline) + sum(phi) - first(pred_soft)), .groups = "drop") %>%
  summarise(max_additivity_gap = max(gap))

# ---- 3. summaries ----

shap_summary <- shap_events %>%
  group_by(set, class, predictor) %>%
  summarise(n_units = n(),
            mean_phi = mean(phi),
            mean_toward_error = mean(phi_toward_error),
            mean_abs_phi = mean(abs(phi)),
            .groups = "drop") %>%
  arrange(set, class, desc(mean_toward_error))

# Predictors that most consistently pushed toward the error
shap_summary %>%
  group_by(set, class) %>%
  slice_max(mean_toward_error, n = 3) %>%
  ungroup() %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

# ---- 4. plots ----

ggplot(shap_summary, aes(mean_toward_error, fct_reorder(predictor, mean_abs_phi), fill = set)) +
  geom_col(position = "dodge") +
  geom_vline(xintercept = 0) +
  facet_wrap(~ class) +
  labs(x = "Mean contribution toward the error (probability scale)", y = NULL, fill = NULL)
ggsave(file.path(out_dir, "shap_toward_error.jpg"), width = 11, height = 6, dpi = 150)

shap_events %>%
  filter(set == "worse than baseline") %>%
  ggplot(aes(burn_name, predictor, fill = phi)) +
  geom_tile() +
  scale_fill_gradient2(midpoint = 0) +
  facet_wrap(~ class) +
  labs(x = NULL, y = NULL, fill = "Mean phi") +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))
ggsave(file.path(out_dir, "shap_worse_units_heatmap.jpg"), width = 12, height = 6, dpi = 150)

write_csv(shap_events, file.path(out_dir, "shap_attribution.csv"))
