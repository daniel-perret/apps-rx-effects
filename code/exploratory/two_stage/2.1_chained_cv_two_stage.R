#### Chained prediction for later entries: evaluation against non-chained
#
# The first four versions use the same fold models as
# 2.0_blocked_cv_two_stage.R. Only the prediction pathway changes, to reflect
# that the classes are ordered (Closed -> Open -> Early Seral) and that later
# burns build on earlier ones:
#   chain start: the two-stage rank rule on all pixels (every pixel starts Closed)
#   next entries: pixels predicted Early Seral at the previous entry stay Early
#             Seral. Stage 1 is applied to the pixels predicted Closed. Pixels
#             predicted Open join the newly impacted pixels in a pool, and stage 2
#             sorts the pool into Open and Early Seral (see chain_step()).
# Each entry's predicted classes become the starting state of the next entry.
#
# Where the chain starts: at a unit's first usable entry, i.e. an entry that is
# in the model (weather summary, polygon and complete predictors). A chain runs
# through consecutive usable entries. If an entry is unusable, the next usable
# entry starts a new chain, with every pixel Closed. For such a chain start that
# is not entry 1, earlier burns are not represented in the starting state.
# The predictors `burn_entry` and `yrs_since_burn` are not affected: they are
# built from the unit's true burn history (build_event_pixels), exactly as in the
# fitted models. Only the starting class of each pixel is chained.
#
# Six versions are scored on the same pixels of the same held-out events:
#   non_chained  every pixel starts Closed at every entry (the CV's rank rule)
#   chained      starting state = the classes this pathway predicted before.
#                The share of new impact and of Early Seral comes from the
#                scores of the pixels being processed (chain_step()).
#   anchored     same chain (with its own carried state), but the event totals
#                (impacted share, Early Seral share) are fixed at the
#                non_chained values; the chain only decides which pixels carry
#                them, and pixels already impacted stay impacted. When the
#                carried area already meets the total, nothing new is added
#                (chain_step_anchored())
#   non_chained_cs  the closed-start models (see chained_cs) with no carried
#                state: every pixel starts Closed at every entry. The like-for-like
#                comparison for chained_cs; the difference between the two is
#                what chaining adds. At later entries its score covers new impact
#                only, so it is expected to understate the total impacted share.
#   chained_cs   the chain_step() pathway with a different stage 1: trained only
#                on pixels that were Closed before the burn (see
#                1.0_rf_model_two_stage.R), so its score estimates
#                new impact. Stage 1 scores are corrected to the closed-start
#                training mix of the fold. Stage 2 is the standard fold's stage 2
#                (same rows and settings), so only stage 1 differs. It has its
#                own carried state. It applies at every entry, first entries too.
#   oracle       starting state = the observed class at the previous entry, with
#                the chain_step() rule and the standard models (not available to
#                a planner; shows what a perfect starting state would give; it
#                uses the real previous class even at a chain start that is not
#                entry 1)
#
# Event groups (entry_group):
#   first         entry 1 (non_chained, chained, anchored and oracle are identical;
#                 non_chained_cs and chained_cs are identical to each other but
#                 differ from the rest because their stage 1 is a different model)
#   later_start   later entry that starts a chain (every pixel starts Closed; the
#                 standard versions are identical, as are the two closed-start
#                 versions; oracle differs)
#   later_chained later entry with a predicted state from the entry before it;
#                 the group where the pathways can differ
#   later_all     later_start and later_chained together
# Pixels with no earlier-entry prediction inside a chain (outside earlier
# footprints, or with missing predictors) start Closed, and are counted in
# `n_no_history`.
#
# Hard classes only; expected shares are not defined for the chain.
#
# Requires: 2.0_blocked_cv_two_stage.R in the session (events, fold_models,
#   baseline_props, samp_stage1, train_data, k, seed_cv, ntree, mtry,
#   cohens_kappa, out_dir), 0.1_rf_data_prep.R, and
#   1.0_rf_model_two_stage.R (rf_data_cs)
# Outputs (out_dir/chained_closedstart/): CSV summaries and maps; `chained_validation`
#   list in the session.

library(tidyverse)
library(randomForest)
library(terra)

source("code/00_event_pixels.R")
source("code/exploratory/two_stage/0.0_two_stage_event_pixels.R")

stopifnot(exists("events"), exists("fold_models"), exists("baseline_props"),
          exists("samp_stage1"), exists("train_data"), exists("k"),
          exists("seed_cv"), exists("ntree"), exists("mtry"),
          exists("cohens_kappa"), exists("out_dir"),
          exists("rf_data_cs"))

chain_dir <- file.path(out_dir, "chained_closedstart3")
dir.create(chain_dir, showWarnings = FALSE, recursive = TRUE)

variants <- c("non_chained", "chained", "anchored", "non_chained_cs", "chained_cs", "oracle")

# ---- 0. closed-start fold models ----

# Same folds as the standard CV: each unit keeps its fold
train_cs <- rf_data_cs %>%
  left_join(distinct(train_data, burn_name, fold), by = "burn_name")
stopifnot(!anyNA(train_cs$fold))

# Add the closed-start stage 1 to each fold's two-stage list (stage1, stage2,
# stage1_cs). The closed-start pathway uses stage1_cs with the fold's own
# stage 2, so only stage 1 differs.
for (f in seq_len(k)) {
  fold_models[[f]]$two_stage$stage1_cs <- fit_stage1_closed_start(
    data = train_cs %>% filter(fold != f) %>% select(-fold),
    predictors = predictors,
    ntree = ntree,
    mtry = mtry,
    samp = samp_stage1,
    seed = seed_cv + f
  )
}

# Impacted share of the closed-start rows in each training fold: the share the
# closed-start stage 1 score is corrected to
target_share_cs <- map_dbl(seq_len(k), function(f) {
  d <- train_cs %>% filter(fold != f, closed_start)
  mean(d$Severity_1 != "Closed")
})
target_share_cs

# Every event whose chained prediction has a predicted starting state (chain
# position 2 or later) gets a map of observed vs all versions
map_dir <- file.path(chain_dir, "maps")
dir.create(map_dir, showWarnings = FALSE, recursive = TRUE)

save_chain_map <- function(
    pix,         # event pixel table from build_event_pixels()
    predicted,   # named list of predicted class factors, one per version in `variants`
    burn,        # burn_name
    entry,       # burn_entry
    fold,        # fold index
    position     # position of the entry in its chain
) {
  stem <- sprintf("%s_entry%s_fold%s", gsub("[^A-Za-z0-9_-]", "_", burn), entry, fold)
  obs_prop <- as.numeric(prop.table(table(pix$observed)))
  subtitle <- predicted %>%
    imap_chr(function(pred, version) {
      pred_prop <- as.numeric(prop.table(table(pred)))
      sprintf("%s: acc %.2f, TVD %.2f", version, mean(pred == pix$observed),
              0.5 * sum(abs(pred_prop - obs_prop)))
    }) %>%
    paste(collapse = "  |  ")

  map_plot <- pix %>%
    select(x, y, observed) %>%
    bind_cols(as_tibble(predicted)) %>%
    pivot_longer(c(observed, all_of(variants)), names_to = "layer", values_to = "class") %>%
    mutate(layer = factor(layer, levels = c("observed", variants))) %>%
    ggplot(aes(x, y, fill = class)) +
    geom_raster() +
    facet_wrap(~ layer, nrow = 1) +
    scale_fill_manual(values = class_colors, drop = FALSE) +
    coord_quickmap() +
    labs(title = sprintf("%s (entry %s, chain position %s, fold %s)", burn, entry, position, fold),
         subtitle = subtitle, x = NULL, y = NULL, fill = NULL)

  ggsave(file.path(map_dir, paste0(stem, ".jpg")), map_plot, width = 26, height = 5, dpi = 150)
}

# ---- 1. scoring ----

score_hard <- function(
    predicted,   # factor of predicted classes
    observed,    # factor of observed classes
    base_prop    # baseline class shares (training-fold mix)
) {
  cm        <- table(observed = observed, predicted = predicted)
  obs_prop  <- as.numeric(prop.table(table(observed)))
  pred_prop <- as.numeric(prop.table(table(predicted)))

  list(
    metrics = tibble(
      accuracy     = sum(diag(cm)) / sum(cm),
      kappa        = cohens_kappa(cm),
      tvd_hard     = 0.5 * sum(abs(pred_prop - obs_prop)),
      tvd_baseline = 0.5 * sum(abs(base_prop - obs_prop))
    ),
    props = tibble(
      class = factor(class_levels, levels = class_levels),
      obs_prop = obs_prop, pred_prop = pred_prop, baseline_prop = base_prop
    )
  )
}

# ---- 2. chain one unit through its usable entries ----

run_unit <- function(
    unit,   # burn_name
    fold    # fold index of the held-out unit
) {
  ev <- events %>%
    filter(burn_name == unit) %>%
    mutate(entry = as.numeric(burn_entry)) %>%
    arrange(entry)

  models       <- fold_models[[fold]]$two_stage
  models_cs    <- list(stage1 = models$stage1_cs, stage2 = models$stage2)
  base         <- baseline_props[[fold]]
  train_share  <- samp_stage1[["Impacted"]] / sum(samp_stage1)
  target_share <- 1 - base[1]
  train_share_cs <- train_share

  # Class held by each pixel (named by cell number) after its latest predicted
  # entry, one state per chained version, reset whenever the chain restarts
  chain_state    <- character(0)
  anchored_state <- character(0)
  cs_state       <- character(0)
  last_ok  <- -Inf   # entry number of the last successfully predicted entry
  position <- 0      # 1 = chain start, 2 = second entry of the chain, ...
  out <- list()

  # Starting class of each pixel from a carried state (Closed if none)
  start_from <- function(
      state,   # named character vector of carried classes, names = cell numbers
      cells    # character vector of cell numbers of the event's pixels
  ) {
    start <- unname(state[cells])
    start[is.na(start)] <- "Closed"
    start
  }

  for (i in seq_len(nrow(ev))) {
    entry      <- ev$entry[i]
    burn_entry <- ev$burn_entry[i]

    if (entry - 1 == last_ok) {
      position <- position + 1
    } else {
      position       <- 1
      chain_state    <- character(0)
      anchored_state <- character(0)
      cs_state       <- character(0)
    }
    last_ok <- -Inf

    pix <- build_event_pixels(unit, burn_entry)
    if (is.null(pix)) next
    n_excluded <- sum(!pix$complete)
    pix <- pix[pix$complete, ]
    if (nrow(pix) == 0) next

    probs  <- predict_two_stage(models, pix[, predictors])
    p1_raw <- 1 - probs[, "Closed"]
    p1_cor <- correct_prior_shift(p1_raw, train_share = train_share, target_share = target_share)
    p2     <- if_else(p1_raw > 0, probs[, "Early Seral"] / p1_raw, 0.5)

    probs_cs  <- predict_two_stage(models_cs, pix[, predictors])
    p1_raw_cs <- 1 - probs_cs[, "Closed"]
    p1_cor_cs <- correct_prior_shift(p1_raw_cs, train_share = train_share_cs,
                                     target_share = target_share_cs[[fold]])
    p2_cs     <- if_else(p1_raw_cs > 0, probs_cs[, "Early Seral"] / p1_raw_cs, 0.5)

    cells <- as.character(terra::cellFromXY(terrain_stack, as.matrix(pix[, c("x", "y")])))

    n_no_history <- if (position == 1) 0L else sum(is.na(unname(chain_state[cells])))

    oracle_start <- as.character(pix$prev.class)
    oracle_start[is.na(oracle_start)] <- "Closed"

    predicted <- list(
      non_chained    = chain_step(p1_cor, p2, rep("Closed", nrow(pix))),
      chained        = chain_step(p1_cor, p2, start_from(chain_state, cells)),
      anchored       = chain_step_anchored(p1_cor, p2, start_from(anchored_state, cells)),
      non_chained_cs = chain_step(p1_cor_cs, p2_cs, rep("Closed", nrow(pix))),
      chained_cs     = chain_step(p1_cor_cs, p2_cs, start_from(cs_state, cells)),
      oracle         = chain_step(p1_cor, p2, oracle_start)
    )

    chain_state[cells]    <- as.character(predicted$chained)
    anchored_state[cells] <- as.character(predicted$anchored)
    cs_state[cells]       <- as.character(predicted$chained_cs)
    last_ok <- entry

    if (position > 1) save_chain_map(pix, predicted, unit, burn_entry, fold, position)

    scored <- map(predicted, score_hard, observed = pix$observed, base_prop = base)
    id <- tibble(burn_name = unit, burn_entry = burn_entry, fold = fold,
                 chain_position = position,
                 n_pix = nrow(pix), n_excluded = n_excluded, n_no_history = n_no_history)

    out[[length(out) + 1]] <- list(
      metrics = imap_dfr(scored, ~ bind_cols(id, variant = .y, .x$metrics)),
      props   = imap_dfr(scored, ~ bind_cols(id, variant = .y, .x$props))
    )
  }
  out
}

safe_run_unit <- possibly(run_unit, otherwise = NULL, quiet = FALSE)

unit_list <- events %>% distinct(burn_name, fold)

unit_results <- pmap(unit_list, function(burn_name, fold) {
  message("Chaining ", burn_name, " (fold ", fold, ")")
  safe_run_unit(burn_name, fold)
}) %>%
  setNames(unit_list$burn_name)

event_results <- unit_results %>% list_flatten() %>% compact()

# Events in the non-chained CV that could not be predicted here (failure)
scored_keys <- map_chr(event_results, ~ paste(.x$metrics$burn_name[1], .x$metrics$burn_entry[1]))
dropped_events <- events %>%
  filter(!paste(burn_name, burn_entry) %in% scored_keys) %>%
  select(burn_name, burn_entry, fold)

# ---- 3. summaries ----

add_entry_group <- function(d) {
  d %>%
    mutate(
      entry_group = case_when(
        as.numeric(burn_entry) == 1 ~ "first",
        chain_position == 1         ~ "later_start",
        .default                    = "later_chained"
      ),
      variant = factor(variant, levels = variants)
    )
}

# Each event under its own group, plus later_start and later_chained together
with_later_all <- function(d) {
  bind_rows(d, d %>% filter(entry_group != "first") %>% mutate(entry_group = "later_all"))
}

event_metrics <- map_dfr(event_results, "metrics") %>% add_entry_group()
event_props   <- map_dfr(event_results, "props") %>%
  add_entry_group() %>%
  mutate(err = pred_prop - obs_prop, err_base = baseline_prop - obs_prop)

event_summary <- event_metrics %>%
  with_later_all() %>%
  group_by(entry_group, variant) %>%
  summarise(
    n_events = n(),
    mean_accuracy = mean(accuracy),
    mean_kappa    = mean(kappa, na.rm = TRUE),
    mean_tvd      = mean(tvd_hard),
    mean_tvd_baseline = mean(tvd_baseline),
    share_beating_baseline = mean(tvd_hard < tvd_baseline),
    .groups = "drop"
  ) %>%
  arrange(entry_group, variant)

# Paired per-event TVD differences (negative = first-named version is closer to
# the observed shares)
paired_tvd <- event_metrics %>%
  select(burn_name, burn_entry, entry_group, variant, tvd_hard) %>%
  pivot_wider(names_from = variant, values_from = tvd_hard) %>%
  mutate(chained_cs_vs_non_chained_cs = chained_cs - non_chained_cs,
         non_chained_cs_vs_non_chained = non_chained_cs - non_chained,
         chained_cs_vs_non_chained    = chained_cs - non_chained,
         chained_cs_vs_chained        = chained_cs - chained,
         chained_cs_vs_anchored       = chained_cs - anchored,
         chained_cs_vs_oracle         = chained_cs - oracle,
         anchored_vs_non_chained      = anchored - non_chained,
         anchored_vs_chained          = anchored - chained,
         chained_vs_non_chained       = chained - non_chained)

paired_summary <- paired_tvd %>%
  with_later_all() %>%
  pivot_longer(contains("_vs_"), names_to = "comparison", values_to = "diff") %>%
  group_by(entry_group, comparison) %>%
  summarise(n_events = n(), mean_diff = mean(diff), se_diff = sd(diff) / sqrt(n()),
            share_first_closer = mean(diff < 0), .groups = "drop") %>%
  arrange(entry_group, comparison)

# Class-share agreement across events. The Closed row is the (inverted)
# impacted share.
class_share_summary <- event_props %>%
  with_later_all() %>%
  group_by(entry_group, variant, class) %>%
  summarise(
    n_events = n(),
    mean_obs = mean(obs_prop), mean_pred = mean(pred_prop),
    bias = mean(err), mae = mean(abs(err)),
    r = cor(obs_prop, pred_prop),
    mae_baseline = mean(abs(err_base)),
    .groups = "drop"
  ) %>%
  arrange(entry_group, class, variant)

# Pixels that started without a prior prediction, within chained steps
history_summary <- event_metrics %>%
  filter(variant == "chained", entry_group == "later_chained") %>%
  summarise(n_events = n(), pixels = sum(n_pix), no_history = sum(n_no_history),
            share_no_history = no_history / pixels)

event_summary
paired_summary
class_share_summary
history_summary
dropped_events

ggplot(filter(event_props, entry_group == "later_chained"), aes(obs_prop, pred_prop)) +
  geom_abline(linetype = "dashed") +
  geom_point(alpha = 0.6) +
  facet_grid(variant ~ class) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Observed share of event", y = "Predicted share of event (hard classes)")

# ---- 4. save ----

chained_validation <- list(
  event_metrics = event_metrics, event_props = event_props,
  event_summary = event_summary, paired_summary = paired_summary,
  class_share_summary = class_share_summary, history_summary = history_summary,
  dropped_events = dropped_events,
  fold_models = fold_models, target_share_cs = target_share_cs
)

write_csv(event_metrics, file.path(chain_dir, "event_metrics.csv"))
write_csv(event_props, file.path(chain_dir, "event_class_proportions.csv"))
write_csv(event_summary, file.path(chain_dir, "event_summary.csv"))
write_csv(paired_summary, file.path(chain_dir, "paired_summary.csv"))
write_csv(class_share_summary, file.path(chain_dir, "class_share_summary.csv"))
write_csv(dropped_events, file.path(chain_dir, "dropped_events.csv"))
