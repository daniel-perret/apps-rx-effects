#### Tune partial class balancing (sampsize) for out-of-unit class shares
#
# Full balancing fixes the collapse to "Closed" but over-predicts Open and Early
# Seral. This script scans partial balancing between the natural class mix and
# equal classes, using the folds from 0.4.1, and scores each setting on how well
# held-out events' predicted class shares match their observed shares.
#
# For balancing level alpha (0 = natural mix, 1 = equal classes), class c is
# drawn with share  (1 - alpha) * natural_share_c + alpha / n_classes,
# and `total` rows are drawn per tree. A row for randomForest's default
# sampling is included for reference.
#
# Criterion: mean total-variation distance (TVD) between predicted and observed
# class shares across held-out events. "best" minimises it; "parsimonious" is
# the least-balanced setting within 1 SE of the best (SE is across events,
# which are not fully independent).
#
# To save time, up to `n_pix_cap` pixels per event are sampled once and reused
# for every setting. Tuning and scoring use the same folds, so the best
# setting's scores are somewhat optimistic; confirm the choice in 0.4.1 with a
# new `seed_cv`.
#
# Requires: 0.4.1_blocked_cv.R (unit_folds, events, train_data, k, cohens_kappa)
# Output: tuning_results, chosen_sampsize, output/unit_validation/sampsize_tuning.csv

library(tidyverse)
library(randomForest)

source("code/00_event_pixels.R")

# ---- settings ----

alpha_grid <- c(0, 0.25, 0.5, 0.75, 1)
total_grid <- c(600, 900)
ntree_tune <- 500
mtry_tune  <- 6
n_pix_cap  <- 5000
seed_tune  <- 8153

n_classes <- length(class_levels)

fold_counts <- map(seq_len(k), function(f) {
  table(factor(train_data$Severity_1[train_data$fold != f], levels = class_levels))
})
fold_props <- map(fold_counts, ~ as.numeric(prop.table(.x)))

make_sampsize <- function(natural_props, alpha, total) {
  shares <- (1 - alpha) * natural_props + alpha / n_classes
  setNames(pmax(round(total * shares), 1), class_levels)
}

# Largest number of times any class is drawn relative to its count in a fold
draw_ratio <- function(alpha, total) {
  map_dbl(seq_len(k), function(f) {
    max(make_sampsize(fold_props[[f]], alpha, total) / as.numeric(fold_counts[[f]]))
  }) %>% max()
}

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

evaluate_config <- function(alpha, total) {
  use_default <- is.na(alpha)

  preds <- map_dfr(seq_len(k), function(f) {
    train <- train_data %>% filter(fold != f) %>% select(-fold)
    formula <- reformulate(predictors, response = "Severity_1")

    set.seed(seed_tune + f)
    fit <- if (use_default) {
      randomForest(formula, data = train, ntree = ntree_tune, mtry = mtry_tune)
    } else {
      randomForest(formula, data = train, ntree = ntree_tune, mtry = mtry_tune,
                   sampsize = make_sampsize(fold_props[[f]], alpha, total))
    }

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
    alpha = alpha, total = total,
    mean_tvd_hard = mean(event_tvd$hard),
    se_tvd_hard   = sd(event_tvd$hard) / sqrt(nrow(event_tvd)),
    mean_tvd_soft = mean(event_tvd$soft),
    mean_abs_bias = mean(abs(unlist(bias))),
    balanced_accuracy = mean(diag(cm) / rowSums(cm)),
    kappa = cohens_kappa(cm),
    pixel_accuracy = sum(diag(cm)) / sum(cm),
    max_draw_ratio = if (use_default) NA_real_ else draw_ratio(alpha, total)
  ) %>%
    bind_cols(bias)
}

configs <- bind_rows(
  tibble(alpha = NA_real_, total = NA_real_),
  expand_grid(alpha = alpha_grid, total = total_grid)
)

tuning_results <- pmap_dfr(configs, function(alpha, total) {
  message("Setting: alpha = ", alpha, ", total = ", total)
  evaluate_config(alpha, total)
})

# ---- 3. choose a setting ----

# The row with alpha = NA is randomForest's default sampling
tuning_results %>% arrange(mean_tvd_hard) %>% print(width = Inf)

tuned <- filter(tuning_results, !is.na(alpha))

best <- slice_min(tuned, mean_tvd_hard, n = 1, with_ties = FALSE)

parsimonious <- tuned %>%
  filter(mean_tvd_hard <= best$mean_tvd_hard + best$se_tvd_hard) %>%
  arrange(alpha, total) %>%
  slice(1)

best
parsimonious

# sampsize for the final model: copy into samp_size in 0.4_exploratory_model.R
chosen_sampsize <- make_sampsize(as.numeric(prop.table(table(rf_data$Severity_1))),
                                 parsimonious$alpha, parsimonious$total)
chosen_sampsize

# ---- 4. plots ----

ggplot(tuned, aes(alpha, mean_tvd_hard, color = factor(total), group = total)) +
  geom_line() +
  geom_point() +
  geom_hline(yintercept = tuning_results$mean_tvd_hard[is.na(tuning_results$alpha)],
             linetype = "dashed") +
  labs(x = "Balancing alpha (0 = natural mix, 1 = equal classes)",
       y = "Mean TVD of class shares", color = "Rows per tree",
       caption = "Dashed line: default sampling")

tuned %>%
  pivot_longer(starts_with("bias_"), names_to = "class", values_to = "bias",
               names_prefix = "bias_") %>%
  ggplot(aes(alpha, bias, color = class)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line() +
  geom_point() +
  facet_wrap(~ total, labeller = label_both) +
  labs(x = "Balancing alpha (0 = natural mix, 1 = equal classes)",
       y = "Mean predicted - observed class share")

write_csv(tuning_results, "output/unit_validation_120326/sampsize_tuning.csv")
