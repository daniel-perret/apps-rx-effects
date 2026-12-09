#### Two-stage random forest, closed-start version: full-data fit
#
# Stage 1 (Closed vs Impacted) is trained only on pixels that were Closed before
# the burn: every first-entry pixel, plus later-entry pixels that were still
# Closed. Its score is then the chance that a still-Closed pixel becomes impacted
# at this burn, which is the quantity the chained pathway needs (the standard
# stage 1 score also includes pixels impacted by earlier burns).
# Stage 2 (Open vs Early Seral) is unchanged: all impacted pixels, whatever their
# earlier class.
#
# A later-entry pixel with no known earlier class (outside every earlier-entry
# polygon, or the unit's earlier entries are not in the data) is assumed to have
# started Closed, as in the chained pathway. `closed_start` marks the rows used
# for stage 1.
#
# Use with the chained pathway only. At a later entry the stage 1 score covers new
# impact only, so applying it to every pixel as if all started Closed would
# understate the total impacted share.
#
# Requires: 0.1_rf_data_prep.R (model_data, unit_tpi_sd, rf_data, predictors,
#   samp_size)
# Creates: rf_data_cs (same rows as rf_data plus `closed_start`), samp_stage1_cs,
#   rf_two_stage_cs (list with stage1 and stage2 forests), impacted_share_cs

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

# Same rows as the standard two-stage training data
stopifnot(nrow(rf_data_cs) == nrow(rf_data))

# Rows used for stage 1, and the impacted share in them, by entry type
rf_data_cs %>%
  mutate(entry_type = if_else(as.numeric(burn_entry) == 1, "first entry", "later entry")) %>%
  group_by(entry_type) %>%
  summarise(rows = n(),
            closed_start_rows = sum(closed_start),
            impacted_share_closed_start = mean(Severity_1[closed_start] != "Closed"),
            impacted_share_all_rows = mean(Severity_1 != "Closed"),
            .groups = "drop")

# Impacted share the stage 1 score is corrected to (closed-start rows only)
impacted_share_cs <- rf_data_cs %>%
  filter(closed_start) %>%
  summarise(share = mean(Severity_1 != "Closed")) %>%
  pull(share)

impacted_share_cs

# ---- 2. fit ----

# Stage 1 rows per tree: same Closed and Impacted draws as the standard two-stage
# forest
samp_stage1_cs <- c("Closed" = unname(samp_size["Closed"]),
                    "Impacted" = unname(samp_size["Open"] + samp_size["Early Seral"]))

rf_two_stage_cs <- fit_two_stage_closed_start(
  data = rf_data_cs,
  predictors = predictors,
  ntree = 1000,
  mtry1 = 6,
  mtry2 = 6,
  samp1 = samp_stage1_cs,
  seed = 2764
)

rf_two_stage_cs$stage1
rf_two_stage_cs$stage2

# ---- 3. diagnostics ----

# Stage 1 importance, closed-start vs standard (if the standard fit is loaded)
importance_cs <- importance(rf_two_stage_cs$stage1) %>%
  as.data.frame() %>%
  rownames_to_column("variable") %>%
  mutate(model = "closed_start", rel_importance = MeanDecreaseGini / sum(MeanDecreaseGini))

if (exists("rf_two_stage")) {
  importance_cs <- bind_rows(
    importance_cs,
    importance(rf_two_stage$stage1) %>%
      as.data.frame() %>%
      rownames_to_column("variable") %>%
      mutate(model = "standard", rel_importance = MeanDecreaseGini / sum(MeanDecreaseGini))
  )
}

ggplot(importance_cs,
       aes(rel_importance, fct_reorder(variable, rel_importance, .fun = max), fill = model)) +
  geom_col(position = "dodge") +
  labs(x = "Share of total Gini decrease (stage 1)", y = NULL, fill = NULL)
