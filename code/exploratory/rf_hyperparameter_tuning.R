#### Tune randomForest hyperparameters (mtry, nodesize) with burn-unit-blocked CV
#
# Scans a grid of `mtry` (variables tried per split) and `nodesize` (minimum
# size of a node that can still be split) using the folds from 0.4.1. Class
# balancing (`samp_size`) and `ntree` are held fixed; tune sampsize separately
# in 0.4.2. Each setting is scored on how well held-out events' predicted class
# shares match their observed shares, plus pixel-level accuracy.
#
# Criterion: mean total-variation distance (TVD) between predicted and observed
# class shares across held-out events. "best" minimises it; "parsimonious" is
# the simplest setting (smallest mtry, then largest nodesize) within 1 SE of the
# best (SE is across events, which are not fully independent).
#
# To save time, up to `n_pix_cap` pixels per event are sampled once and reused
# for every setting. Tuning and scoring use the same folds, so the best
# setting's scores are somewhat optimistic; confirm the choice in 0.4.1 with a
# new `seed_cv`.
#
# Requires: 0.4.1_blocked_cv.R (unit_folds, events, train_data, k,
#           cohens_kappa), plus predictors, class_levels, samp_size from 0.4
# Output: hp_results, chosen_hp, output/unit_validation/hyperparameter_tuning.csv

library(tidyverse)
library(randomForest)

source("code/00_event_pixels.R")

# ---- settings ----

mtry_grid     <- c(2, 4, 6, 8, 12)
nodesize_grid <- c(1, 5, 10, 25, 50)
ntree_tune    <- 500
n_pix_cap     <- 5000
seed_tune     <- 6027

mtry_grid <- sort(unique(pmin(mtry_grid, length(predictors))))

rf_formula <- reformulate(predictors, response = "Severity_1")

# ---- 1. pixel sample for each held-out event ----

set.seed(seed_tune)

safe_pixels <- possibly(build_event_pixels, otherwise = NULL, quiet = FALSE)

pix_cache <- pmap_dfr(events, function(burn_name, burn_entry, fold) {
  message("Sampling pixels: ", burn_name, " entry ", burn_entry)
  pix <- safe_pixels(burn_name, burn_entry)
  if (is.null(pix)) return(NULL)
  pix <- pix[pix$complete, ]
  pix <- pix[sample.int(nrow(pix), min(nrow(pix), n_pix_cap)), ]
  pix$fold <- fold
  pix
})

# ---- 2. score each setting ----

evaluate_config <- function(
    mtry,      # number of variables tried at each split
    nodesize   # minimum size of a node that can still be split
) {
  preds <- map_dfr(seq_len(k), function(f) {
    train <- train_data %>% filter(fold != f) %>% select(-fold)

    set.seed(seed_tune + f)
    fit <- randomForest(rf_formula, data = train, ntree = ntree_tune,
                        mtry = mtry, nodesize = nodesize, sampsize = samp_size)

    test  <- pix_cache %>% filter(fold == f)
    probs <- predict(fit, newdata = test[, predictors], type = "prob")[, class_levels]

    tibble(burn_name = test$burn_name, burn_entry = test$burn_entry,
           observed = test$observed,
           predicted = factor(class_levels[max.col(probs, ties.method = "first")],
                              levels = class_levels)) %>%
      bind_cols(as_tibble(probs))
  })

  # Observed, predicted (hard) and mean-probability (soft) share per event and class
  shares <- map_dfr(class_levels, function(cl) {
    preds %>%
      group_by(burn_name, burn_entry) %>%
      summarise(class = cl,
                obs_share  = mean(observed == cl),
                pred_share = mean(predicted == cl),
                soft_share = mean(.data[[cl]]),
                .groups = "drop")
  })

  event_tvd <- shares %>%
    group_by(burn_name, burn_entry) %>%
    summarise(hard = 0.5 * sum(abs(pred_share - obs_share)),
              soft = 0.5 * sum(abs(soft_share - obs_share)),
              .groups = "drop")

  bias <- shares %>%
    group_by(class) %>%
    summarise(bias = mean(pred_share - obs_share)) %>%
    pivot_wider(names_from = class, values_from = bias, names_prefix = "bias_")

  cm <- table(observed = preds$observed, predicted = preds$predicted)

  tibble(
    mtry = mtry, nodesize = nodesize,
    mean_tvd_hard = mean(event_tvd$hard),
    se_tvd_hard   = sd(event_tvd$hard) / sqrt(nrow(event_tvd)),
    mean_tvd_soft = mean(event_tvd$soft),
    mean_abs_bias = mean(abs(unlist(bias))),
    balanced_accuracy = mean(diag(cm) / rowSums(cm)),
    kappa = cohens_kappa(cm),
    pixel_accuracy = sum(diag(cm)) / sum(cm)
  ) %>%
    bind_cols(bias)
}

configs <- expand_grid(mtry = mtry_grid, nodesize = nodesize_grid)

hp_results <- pmap_dfr(configs, function(mtry, nodesize) {
  message("Setting: mtry = ", mtry, ", nodesize = ", nodesize)
  evaluate_config(mtry, nodesize)
})

# ---- 3. choose a setting ----

hp_results %>% arrange(mean_tvd_hard) %>% print(width = Inf)

best <- slice_min(hp_results, mean_tvd_hard, n = 1, with_ties = FALSE)

parsimonious <- hp_results %>%
  filter(mean_tvd_hard <= best$mean_tvd_hard + best$se_tvd_hard) %>%
  arrange(mtry, desc(nodesize)) %>%
  slice(1)

best
parsimonious

# mtry and nodesize for the final model: copy into 0.4_exploratory_model.R
chosen_hp <- parsimonious %>% select(mtry, nodesize)
chosen_hp

# ---- 4. plots ----

ggplot(hp_results, aes(nodesize, mean_tvd_hard, color = factor(mtry), group = mtry)) +
  geom_line() +
  geom_point() +
  scale_x_log10() +
  labs(x = "nodesize (log scale)", y = "Mean TVD of class shares", color = "mtry")

ggplot(hp_results, aes(factor(nodesize), factor(mtry), fill = mean_tvd_hard)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.3f", mean_tvd_hard))) +
  labs(x = "nodesize", y = "mtry", fill = "Mean TVD")

ggplot(hp_results, aes(nodesize, balanced_accuracy, color = factor(mtry), group = mtry)) +
  geom_line() +
  geom_point() +
  scale_x_log10() +
  labs(x = "nodesize (log scale)", y = "Balanced accuracy (pooled pixels)", color = "mtry")

write_csv(hp_results, "output/unit_validation/hyperparameter_tuning.csv")
