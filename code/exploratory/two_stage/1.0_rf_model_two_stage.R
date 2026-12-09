#### Two-stage random forest
#
# One list, `rf_two_stage`, holds all three forests:
#   stage1     Closed vs Impacted, trained on all points (first entries)
#   stage1_cs  closed-start stage 1, trained only on pixels that were Closed
#              before the burn: every first-entry pixel, plus later-entry pixels
#              that were still Closed. Its score is the chance that a still-Closed
#              pixel becomes impacted at this burn, which is what the chained
#              pathway needs at later entries (the standard stage 1 score also
#              includes pixels impacted by earlier burns). Use with the chained
#              pathway only: applied to every pixel as if all started Closed, it
#              would understate the total impacted share at later entries.
#   stage2     Open vs Early Seral, trained on all impacted pixels, whatever their
#              earlier class; shared by both pathways
#
# A later-entry pixel with no known earlier class (outside every earlier-entry
# polygon, or the unit's earlier entries are not in the data) is assumed to have
# started Closed, as in the chained pathway. `closed_start` in rf_data_cs marks
# the rows used for stage1_cs.
#
# Requires: 0.1_rf_data_prep.R (model_data, unit_tpi_sd, rf_data, predictors,
#   samp_size)
# Creates: rf_two_stage (list: stage1, stage1_cs, stage2), samp_stage1 (rows per
#   tree for both stage 1 forests), rf_data_cs (same rows as rf_data plus
#   `closed_start`), impacted_share_cs

library(tidyverse)
library(randomForest)

source("code/exploratory/two_stage/0.0_two_stage_event_pixels.R")

stopifnot(exists("model_data"), exists("unit_tpi_sd"), exists("rf_data"))

# ---- 1. training data ----

rf_data_cs <- model_data %>%
  left_join(unit_tpi_sd, by = "burn_name") %>%
  mutate(closed_start = is.na(prev.class) | prev.class == "Closed") %>%
  select(Severity_1, burn_name, date, closed_start, all_of(predictors)) %>%
  na.omit() %>%
  as.data.frame()

# Same rows, in the same order, as the standard two-stage training data
stopifnot(nrow(rf_data_cs) == nrow(rf_data),
          identical(rf_data_cs$Severity_1, rf_data$Severity_1))

# Rows used for stage1_cs, and the impacted share in them, by entry type
rf_data_cs %>%
  mutate(entry_type = if_else(as.numeric(burn_entry) == 1, "first entry", "later entry")) %>%
  group_by(entry_type) %>%
  summarise(rows = n(),
            closed_start_rows = sum(closed_start),
            impacted_share_closed_start = mean(Severity_1[closed_start] != "Closed"),
            impacted_share_all_rows = mean(Severity_1 != "Closed"),
            .groups = "drop")

# Impacted share the stage1_cs score is corrected to (closed-start rows only)
impacted_share_cs <- rf_data_cs %>%
  filter(closed_start) %>%
  summarise(share = mean(Severity_1 != "Closed")) %>%
  pull(share)

impacted_share_cs

# ---- 2. fit ----

# Stage 1 rows per tree (both stage 1 forests): same Closed draw as the
# three-class forest; the two impacted classes together contribute the rows they
# contribute there

samp_size <- c("Closed" = 330, "Open" = 128, "Early Seral" = 142)

samp_stage1 <- c("Closed" = unname(samp_size["Closed"]),
                 "Impacted" = unname(samp_size["Open"] + samp_size["Early Seral"]))

rf_two_stage <- fit_two_stage(
  data = rf_data_cs,
  predictors = predictors,
  ntree = 1000,
  mtry1 = 6,
  mtry2 = 6,
  samp1 = samp_stage1,
  seed = 2764
)

rf_two_stage$stage1
rf_two_stage$stage1_cs
rf_two_stage$stage2

# ---- 3. diagnostics ----

# Importance of each forest side by side: do the stages use different predictors,
# and does the closed-start stage 1 differ from the standard one?
importance_stages <- map2_dfr(
  rf_two_stage, names(rf_two_stage),
  function(model, stage) {
    importance(model) %>%
      as.data.frame() %>%
      rownames_to_column("variable") %>%
      mutate(stage = stage, rel_importance = MeanDecreaseGini / sum(MeanDecreaseGini))
  }
)

importance_stages %>%
  group_by(variable) %>%
  mutate(sum_imp = sum(rel_importance)) %>%
ggplot(.,
       aes(rel_importance, fct_reorder(variable, sum_imp, .fun = max), fill = stage)) +
  geom_col(position = "stack") +
  labs(x = "Share of total Gini decrease", y = NULL, fill = NULL)

# OOB-based three-class share check (stage 1 OOB probs are affected by the
# balanced sampsize, so compare shares, not calibration)
oob_probs <- cbind(
  "Closed"   = 1 - rf_two_stage$stage1$votes[, "Impacted"],
  "Impacted" = rf_two_stage$stage1$votes[, "Impacted"]
)

table(observed = if_else(rf_data$Severity_1 == "Closed", "Closed", "Impacted"),
      predicted = colnames(oob_probs)[max.col(oob_probs)])

rf_two_stage$stage2$confusion
