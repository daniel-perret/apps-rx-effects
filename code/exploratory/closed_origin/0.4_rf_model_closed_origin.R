#### Random forest, closed-origin model: canopy severity class (Severity_1)
#### for points that were Closed before the burn
#
# Exploratory. Trains only on points whose previous canopy class was Closed
# (all first entries, plus later entries that were still Closed before the burn),
# so prev.class is constant and left out. Adds `yrs_since_burn`: years since the
# previous entry of the same unit (100 for first entries).
#
# Requires objects from 0.4_exploratory_model.R in the session: model_data,
# unit_tpi_sd, predictors, samp_size, rx.shp

library(tidyverse)
library(randomForest)

# ---- 1. years since last burn ----

# Burn year of every entry of every unit (including entries without weather data)
entry_years <- rx.shp %>%
  st_drop_geometry() %>%
  distinct(burn_name, burn_entry, Burn_Yea_1) %>%
  arrange(burn_name, burn_entry) %>%
  group_by(burn_name) %>%
  mutate(yrs_since_burn = if_else(burn_entry == 1, 100, Burn_Yea_1 - lag(Burn_Yea_1))) %>%
  ungroup() %>%
  select(burn_name, burn_entry, yrs_since_burn)

# Entries other than 1 whose previous entry is missing get NA (dropped below)
entry_years %>%
  filter(burn_entry > 1) %>%
  summarise(n = n(), n_na = sum(is.na(yrs_since_burn)), min = min(yrs_since_burn, na.rm = TRUE),
            median = median(yrs_since_burn, na.rm = TRUE), max = max(yrs_since_burn, na.rm = TRUE))

# ---- 2. closed-origin data ----

predictors_co <- c(setdiff(predictors, "prev.class"), "yrs_since_burn")

rf_data_co <- model_data %>%
  filter(prev.class == "Closed") %>%
  left_join(unit_tpi_sd, by = "burn_name") %>%
  left_join(entry_years, by = c("burn_name", "burn_entry")) %>%
  select(Severity_1, burn_name, date, all_of(predictors_co)) %>%
  na.omit() %>%
  as.data.frame()

# Points per class and entry type
rf_data_co %>%
  count(first_entry = burn_entry == 1, Severity_1) %>%
  pivot_wider(names_from = Severity_1, values_from = n, values_fill = 0)

# ---- 3. random forest ----

# Keep the class targets from 0.4 but cap each at ~63% of the available points,
# so sampling without replacement leaves out-of-bag rows
n_class <- table(rf_data_co$Severity_1)
samp_size_co <- pmin(samp_size, floor(0.632 * n_class))[names(n_class)]
samp_size_co

set.seed(2764)
rf_model_co <- randomForest(reformulate(predictors_co, response = "Severity_1"),
                            data = rf_data_co,
                            ntree = 1000,
                            mtry = 6,
                            sampsize = samp_size_co)

rf_model_co

# ---- 4. diagnostics ----

varImpPlot(rf_model_co)

rf_model_co$confusion

1 - rf_model_co$err.rate[nrow(rf_model_co$err.rate), "OOB"]

partialPlot(rf_model_co, rf_data_co, yrs_since_burn)
