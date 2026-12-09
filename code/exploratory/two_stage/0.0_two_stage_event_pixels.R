#### Two-stage (sequential) random forest: helpers
#
# The three severity classes are ordered by how much canopy is lost and are
# treated as sequential, with Early Seral as the end state:
#   stage 1: Closed vs Impacted (Open + Early Seral), fit on all points
#   stage 2: Open vs Early Seral, fit on impacted points only
# Class probabilities (continuation-ratio form), with p1 = P(impacted) and
# p2 = P(Early Seral | impacted):
#   P(Closed) = 1 - p1,  P(Open) = p1 * (1 - p2),  P(Early Seral) = p1 * p2
#
# Source after 0.1_rf_data_prep.R (needs rf_data, predictors, samp_size).

library(randomForest)
library(dplyr)

stopifnot(exists("rf_data"), exists("predictors"))

stage1_levels <- c("Closed", "Impacted")
stage2_levels <- c("Open", "Early Seral")

# Closed-start stage 1: trained only on pixels that were Closed before the burn
# (`closed_start` TRUE), so its score estimates the chance that a still-Closed
# pixel becomes impacted at this burn. Used by the chained pathway at later entries.
fit_stage1_closed_start <- function(
    data,         # training data frame: Severity_1, closed_start (logical) and the predictors
    predictors,   # character vector of predictor names
    ntree = 1000, # number of trees
    mtry = 6,     # variables tried per split
    samp,         # named rows drawn per class per tree (Closed, Impacted)
    seed          # RNG seed for the fit
) {
  d <- data %>%
    filter(closed_start) %>%
    mutate(stage1 = factor(if_else(Severity_1 == "Closed", "Closed", "Impacted"),
                           levels = stage1_levels))

  set.seed(seed)
  randomForest(reformulate(predictors, response = "stage1"),
               data = d, ntree = ntree, mtry = mtry, sampsize = samp)
}

# Fit the forests on a data frame with Severity_1 and the predictors. Returns a
# list: stage1 (Closed vs Impacted, all rows), stage1_cs (closed-start stage 1,
# only if `data` has a logical `closed_start` column) and stage2 (Open vs Early
# Seral, impacted rows only).
fit_two_stage <- function(
    data,         # training data frame (Severity_1 factor plus predictor columns; optional closed_start)
    predictors,   # character vector of predictor names
    ntree = 1000, # trees per forest
    mtry1 = 6,    # variables tried per split, stage 1 (standard and closed-start)
    mtry2 = 6,    # variables tried per split, stage 2
    samp1,        # named rows drawn per class per tree for stage 1 (Closed, Impacted)
    seed          # RNG seed for the fit
) {
  d1 <- data %>%
    mutate(stage1 = factor(if_else(Severity_1 == "Closed", "Closed", "Impacted"),
                           levels = stage1_levels))

  d2 <- data %>%
    filter(Severity_1 != "Closed") %>%
    mutate(stage2 = factor(as.character(Severity_1), levels = stage2_levels))

  set.seed(seed)
  stage1 <- randomForest(reformulate(predictors, response = "stage1"),
                         data = d1, ntree = ntree, mtry = mtry1, sampsize = samp1)

  # Open and Early Seral are close to balanced among impacted points, so stage 2
  # uses the randomForest default sampling
  stage2 <- randomForest(reformulate(predictors, response = "stage2"),
                         data = d2, ntree = ntree, mtry = mtry2)

  out <- list(stage1 = stage1)

  if ("closed_start" %in% names(data)) {
    out$stage1_cs <- fit_stage1_closed_start(
      data = data,
      predictors = predictors,
      ntree = ntree,
      mtry = mtry1,
      samp = samp1,
      seed = seed
    )
  }

  out$stage2 <- stage2
  out
}

# Shift stage 1 scores from the class mix the trees were trained on back to the
# real mix. The trees see a balanced draw (e.g. 55% Closed), so their impacted
# score runs high; this rescales the odds by the ratio of real to training odds.
# Approximate: it assumes the raw forest score matches the training mix.
correct_prior_shift <- function(
    p,             # numeric vector of raw P(impacted) from the stage 1 forest
    train_share,   # impacted share in each tree's training draw (e.g. 270 / 600)
    target_share   # impacted share in the real mix to correct to
) {
  p <- pmin(pmax(p, 1e-6), 1 - 1e-6)
  odds <- p / (1 - p) * (target_share / (1 - target_share)) / (train_share / (1 - train_share))
  odds / (1 + odds)
}

# Three-class probability matrix (Closed, Open, Early Seral) for new rows
predict_two_stage <- function(
    models,   # list(stage1, stage2): fit_two_stage() output, or list(stage1 = <fit>$stage1_cs, stage2 = <fit>$stage2) for the closed-start pathway
    newdata   # data frame containing the predictors
) {
  p1 <- predict(models$stage1, newdata = newdata, type = "prob")[, "Impacted"]
  p2 <- predict(models$stage2, newdata = newdata, type = "prob")[, "Early Seral"]

  cbind("Closed" = 1 - p1, "Open" = p1 * (1 - p2), "Early Seral" = p1 * p2)
}

# Hard classes for one burn event, given the class each pixel held after the
# previous entry (the chained pathway). With every pixel Closed this is the
# first-entry rank rule.
#   - Early Seral pixels stay Early Seral.
#   - Closed pixels go through stage 1: the top share of them by corrected
#     score (share = their mean corrected score) become impacted.
#   - The pool for stage 2 is those newly impacted pixels plus the pixels that
#     were Open. Within the pool, the top share by stage 2 score becomes Early
#     Seral and the rest Open. The share is the expected Early Seral fraction:
#     newly impacted candidates count by their stage 1 score, Open pixels count
#     fully (they are already impacted).
chain_step <- function(
    p1_cor,  # corrected P(impacted) for each pixel (numeric)
    p2,      # P(Early Seral | impacted) for each pixel (numeric)
    state    # class held after the previous entry: Closed, Open or Early Seral (all Closed for a first entry)
) {
  state     <- as.character(state)
  is_closed <- state == "Closed"
  is_open   <- state == "Open"
  is_seral  <- state == "Early Seral"

  n_closed <- sum(is_closed)
  n_new    <- if (n_closed > 0) round(mean(p1_cor[is_closed]) * n_closed) else 0
  new_impacted <- is_closed & rank(if_else(is_closed, -p1_cor, Inf), ties.method = "first") <= n_new

  pool   <- new_impacted | is_open
  n_pool <- sum(pool)

  weight_total <- sum(p1_cor[is_closed]) + sum(is_open)
  seral_fraction <- if (weight_total > 0) {
    (sum(p1_cor[is_closed] * p2[is_closed]) + sum(p2[is_open])) / weight_total
  } else {
    0
  }
  n_seral   <- round(seral_fraction * n_pool)
  new_seral <- pool & rank(if_else(pool, -p2, Inf), ties.method = "first") <= n_seral

  factor(
    case_when(is_seral | new_seral ~ "Early Seral", pool ~ "Open", .default = "Closed"),
    levels = c("Closed", "Open", "Early Seral")
  )
}

# Same chained pathway, but the event totals are fixed at the non-chained
# ("naive") rule's values, and the chain only decides which pixels carry them:
#   - target impacted count = mean corrected score x pixels, as in the first-entry rule
#   - target Early Seral count = expected Early Seral fraction x target impacted
#   - pixels already Open or Early Seral stay impacted; new impact = target minus
#     those, chosen among Closed pixels by stage 1 score
#   - Early Seral pixels stay Early Seral; new Early Seral = target minus those,
#     chosen from the pool (new impacted + Open) by stage 2 score
# With every pixel Closed this equals chain_step() and the first-entry rule.
# When the carried impacted (or Early Seral) area already meets its target, no
# new pixels are added for that class.
chain_step_anchored <- function(
    p1_cor,  # corrected P(impacted) for each pixel (numeric)
    p2,      # P(Early Seral | impacted) for each pixel (numeric)
    state    # class held after the previous entry: Closed, Open or Early Seral (all Closed for a first entry)
) {
  state     <- as.character(state)
  is_closed <- state == "Closed"
  is_open   <- state == "Open"
  is_seral  <- state == "Early Seral"

  n_impacted_target <- round(mean(p1_cor) * length(p1_cor))
  seral_fraction    <- sum(p1_cor * p2) / sum(p1_cor)
  n_seral_target    <- round(seral_fraction * n_impacted_target)

  n_new <- min(max(0, n_impacted_target - sum(is_open | is_seral)), sum(is_closed))
  new_impacted <- is_closed & rank(if_else(is_closed, -p1_cor, Inf), ties.method = "first") <= n_new

  pool        <- new_impacted | is_open
  n_new_seral <- min(max(0, n_seral_target - sum(is_seral)), sum(pool))
  new_seral   <- pool & rank(if_else(pool, -p2, Inf), ties.method = "first") <= n_new_seral

  factor(
    case_when(is_seral | new_seral ~ "Early Seral", pool ~ "Open", .default = "Closed"),
    levels = c("Closed", "Open", "Early Seral")
  )
}
