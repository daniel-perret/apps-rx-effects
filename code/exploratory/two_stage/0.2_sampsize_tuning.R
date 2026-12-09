#### Does stage 1 sampsize balancing matter, given the prior correction and the rank rule?
#
# Stage 1 (Closed vs Impacted) is refit within each CV fold at several levels of
# class balancing. Every fit gets the same treatment as in the two-stage CV: the
# impacted score is corrected from the tree training mix back to the fold's
# training mix, and the share of pixels called impacted is the mean corrected
# score (rank rule). Pixels are scored on held-out events only.
#
# For balancing level alpha (0 = natural mix, 1 = equal classes), class c is
# drawn with share  (1 - alpha) * natural_share_c + alpha / 2,  and `total` rows
# are drawn per tree. The row with alpha = NA is randomForest's default sampling
# (natural mix, corrected by nothing).
#
# What to look at:
#   - mean_auc: how well pixels are ranked within an event. The correction does
#     not change ranking, so differences here come from the forests themselves.
#   - mean_abs_err_share / bias_share: error of the expected impacted share
#     (corrected mean score) against the observed share. Under the rank rule the
#     two-class share error of the map equals this error.
#   - mean_accuracy: pixel accuracy of the rank-rule impacted / Closed map.
#   - mean_diff_vs_default (and its SE): paired change in share error against
#     default sampling. SEs are across events, which are not fully independent.
# Differences smaller than the seed-to-seed noise (one seed per fold, ntree_tune
# trees) should not be read as real; rerun with another seed_tune to check.
#
# Up to `n_pix_cap` pixels per event are sampled once and reused for every setting.
#
# Requires: 2.0_blocked_cv_two_stage.R (unit_folds, events, train_data, k,
#   auc_rank, out_dir) and the objects of 0.1_rf_data_prep.R
# Output: tuning_results, event_results, out_dir/sampsize_tuning_stage1.csv

library(tidyverse)
library(randomForest)

source("code/00_event_pixels.R")
source("code/exploratory/two_stage/0.0_two_stage_event_pixels.R")

stopifnot(exists("train_data"), exists("events"), exists("k"),
          exists("auc_rank"), exists("out_dir"))

# ---- settings ----

alpha_grid <- c(0, 0.25, 0.5, 0.75, 1)
total_grid <- c(600, 1200)
ntree_tune <- 500
mtry_tune  <- 6
n_pix_cap  <- 5000
seed_tune  <- 6127

make_sampsize <- function(
    natural_share,   # impacted share of the training rows
    alpha,           # balancing level, 0 = natural mix, 1 = equal classes
    total            # rows drawn per tree
) {
  impacted <- (1 - alpha) * natural_share + alpha / 2
  c("Closed" = round(total * (1 - impacted)), "Impacted" = round(total * impacted))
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

# Event-level results for one setting: stage 1 fit in each fold, scored on the
# held-out events of that fold
evaluate_config <- function(
    alpha,   # balancing level (NA = randomForest default sampling)
    total    # rows per tree (NA for default sampling)
) {
  map_dfr(seq_len(k), function(f) {
    train <- train_data %>%
      filter(fold != f) %>%
      mutate(stage1 = factor(if_else(Severity_1 == "Closed", "Closed", "Impacted"),
                             levels = stage1_levels)) %>%
      select(stage1, all_of(predictors))

    natural_share <- mean(train$stage1 == "Impacted")
    formula <- reformulate(predictors, response = "stage1")

    set.seed(seed_tune + f)
    if (is.na(alpha)) {
      fit <- randomForest(formula, data = train, ntree = ntree_tune, mtry = mtry_tune)
      train_share <- natural_share
    } else {
      samp <- make_sampsize(natural_share, alpha, total)
      fit <- randomForest(formula, data = train, ntree = ntree_tune, mtry = mtry_tune,
                          sampsize = samp)
      train_share <- samp[["Impacted"]] / sum(samp)
    }

    test <- pix_cache %>% filter(fold == f)
    p1_raw <- predict(fit, newdata = test[, predictors], type = "prob")[, "Impacted"]

    test %>%
      transmute(
        burn_name, burn_entry,
        impacted_obs = observed != "Closed",
        p1_raw,
        p1_cor = correct_prior_shift(p1_raw, train_share, natural_share)
      ) %>%
      group_by(burn_name, burn_entry) %>%
      summarise(
        n_pix    = n(),
        obs      = mean(impacted_obs),
        exp_raw  = mean(p1_raw),
        exp_cor  = mean(p1_cor),
        auc      = auc_rank(p1_raw, impacted_obs),
        accuracy = mean((rank(-p1_cor, ties.method = "first") <= round(exp_cor * n())) == impacted_obs),
        .groups = "drop"
      ) %>%
      mutate(baseline = natural_share)
  }) %>%
    mutate(alpha = alpha, total = total, .before = 1)
}

configs <- bind_rows(
  tibble(alpha = NA_real_, total = NA_real_),
  expand_grid(alpha = alpha_grid, total = total_grid)
)

event_results <- pmap_dfr(configs, function(alpha, total) {
  message("Setting: alpha = ", alpha, ", total = ", total)
  evaluate_config(alpha, total)
})

# ---- 3. summarise ----

default_error <- event_results %>%
  filter(is.na(alpha)) %>%
  transmute(burn_name, burn_entry, err_default = abs(exp_cor - obs))

tuning_results <- event_results %>%
  mutate(err = abs(exp_cor - obs)) %>%
  left_join(default_error, by = c("burn_name", "burn_entry")) %>%
  group_by(alpha, total) %>%
  summarise(
    n_events = n(),
    mean_auc = mean(auc, na.rm = TRUE),
    mean_abs_err_share = mean(err),
    se_abs_err_share   = sd(err) / sqrt(n()),
    bias_share = mean(exp_cor - obs),
    r_share    = cor(obs, exp_cor),
    mean_abs_err_raw = mean(abs(exp_raw - obs)),
    mean_accuracy    = mean(accuracy),
    mean_abs_err_baseline = mean(abs(baseline - obs)),
    mean_diff_vs_default = mean(err - err_default),
    se_diff_vs_default   = sd(err - err_default) / sqrt(n()),
    .groups = "drop"
  )

tuning_results %>% print(width = Inf)

# ---- 4. plots ----

tuned <- tuning_results %>% filter(!is.na(alpha))

tuned %>%
  select(alpha, total, mean_auc, mean_abs_err_share, bias_share) %>%
  pivot_longer(c(mean_auc, mean_abs_err_share, bias_share), names_to = "measure") %>%
  ggplot(aes(alpha, value, color = factor(total), group = total)) +
  geom_line() +
  geom_point() +
  facet_wrap(~ measure, scales = "free_y") +
  labs(x = "Balancing alpha (0 = natural mix, 1 = equal classes)",
       y = NULL, color = "Rows per tree")

write_csv(tuning_results, file.path(out_dir, "sampsize_tuning_stage1.csv"))
