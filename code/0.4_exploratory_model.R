#### Random forest: canopy severity class (Severity_1) from terrain, vegetation
#### and fire-weather predictors
#
# Training sample: `n_per_event` random points per burn event (burn unit x
# entry), drawn over the whole event footprint. Class shares within an event
# follow polygon area, so between-unit differences in class composition are kept.
# Class balance within each tree is set by `samp_size`; tune it with
# 0.4.2_sampsize_tuning.R.

library(tidyverse)
library(sf)
library(terra)
library(randomForest)

# ---- 1. load data ----

final.weather <- read.csv("data/fire_weather_summaries/fireweather_summary_RxAllEntries_120426.csv",
                          stringsAsFactors = FALSE) %>%
  filter(date_confirm == "y")

# Burn outcome polygons, all entries (built by 0.1_burn_polygon_prep.R). Keep
# polygons whose burn year matches the burn history so weather joins correctly.
rx.shp <- read_sf("data/burn_polygons/rx_canopy_all_entries.gpkg") %>%
  filter(year_check == "ok")

terrain_stack <- rast("data/topography/topo_stack.tif")
eric_stack    <- rast("data/winter_NDVI/NDVI_bins_mosaic.tif")
cc_stack      <- rast("data/RAP/TreeCover_mosaic.tif")
insdis_stack  <- rast("data/LCMS/lcms_v2/LCMS_InsectDisease_binary_2000_2025_mosaic.tif")
ecozones      <- rast("data/ecozones/merged_ecozones.tif") %>%
  terra::project(terrain_stack, method = "near")

unit.geo <- read.csv("data/unit_geometry.csv")

# SD of TPI within each burn unit
rx_units <- rx.shp %>%
  group_by(burn_name) %>%
  summarise(do_union = TRUE, .groups = "drop")

unit_tpi_sd <- exactextractr::exact_extract(terrain_stack[["tpi"]], rx_units, fun = "stdev") %>%
  tibble(burn_name = rx_units$burn_name, tpi_sd = .)

# ---- 2. equal-n point sample per burn event ----

set.seed(3917)

n_per_event <- 100

# Polygons with a weather summary for the same unit and entry
rx_pool <- rx.shp %>%
  filter(Severity_1 %in% 0:2,
         paste(burn_name, burn_entry) %in%
           paste(final.weather$fire_name, final.weather$burn_entry)) %>%
  st_transform(crs(terrain_stack))

# Sample each event separately: entries overlap spatially, so joining points to
# the full layer would duplicate them. Points in the same pixel are collapsed.
unit_sample <- rx_pool %>%
  group_split(burn_name, burn_entry) %>%
  map(function(event) {
    pts <- st_sample(event, size = n_per_event, type = "random") %>%
      st_as_sf() %>%
      st_join(event %>% select(burn_name, Severity_1, burn_entry), join = st_within)
    pts$cell <- cellFromXY(terrain_stack, st_coordinates(pts))
    distinct(pts, cell, .keep_all = TRUE)
  }) %>%
  bind_rows()

# ---- 2b. previous canopy class (prev.class) ----

# Severity class at each point from the most recent earlier entry of the same
# unit. First entries are presumed "Closed". Points in a later entry that fall
# outside every earlier-entry polygon get NA (dropped by na.omit() below).
sev_labels <- c("Closed", "Open", "Early Seral")

rx_prior <- rx.shp %>%
  filter(Severity_1 %in% 0:2) %>%
  st_transform(crs(terrain_stack)) %>%
  transmute(burn_name, prior_entry = as.numeric(burn_entry), prior_class = Severity_1)

add_prev_class <- function(
    pts   # sf points for one burn event (one burn_name x burn_entry)
) {
  entry <- as.numeric(pts$burn_entry[1])
  if (entry <= 1) {
    pts$prev.class <- "Closed"
    return(pts)
  }
  priors <- rx_prior %>%
    filter(burn_name == pts$burn_name[1], prior_entry < entry)
  pts$pt_id <- seq_len(nrow(pts))
  prev <- pts %>%
    select(pt_id) %>%
    st_join(priors, join = st_within) %>%
    st_drop_geometry() %>%
    group_by(pt_id) %>%
    slice_max(prior_entry, n = 1, with_ties = FALSE, na_rm = TRUE) %>%
    ungroup()
  pts$prev.class <- sev_labels[as.integer(prev$prior_class[match(pts$pt_id, prev$pt_id)]) + 1]
  pts$pt_id <- NULL
  pts
}

unit_sample <- unit_sample %>%
  group_split(burn_name, burn_entry) %>%
  map(add_prev_class) %>%
  bind_rows() %>%
  mutate(prev.class = factor(prev.class, levels = sev_labels))

unit_sample <- unit_sample %>%
  bind_cols(
    terra::extract(terrain_stack, vect(unit_sample), ID = FALSE),
    terra::extract(eric_stack, vect(unit_sample), ID = FALSE),
    terra::extract(cc_stack, vect(unit_sample), ID = FALSE),
    terra::extract(insdis_stack, vect(unit_sample), ID = FALSE),
    terra::extract(ecozones, vect(unit_sample), ID = FALSE)
  )

# ---- 3. join weather and build annual predictors ----

model_data <- unit_sample %>%
  st_drop_geometry() %>%
  left_join(final.weather, by = c("burn_name" = "fire_name", "burn_entry")) %>%
  mutate(
    Severity_1 = factor(Severity_1, levels = 0:2, labels = c("Closed", "Open", "Early Seral")),
    burn_year  = as.integer(format(as.Date(date), "%Y")),
    burn_doy   = as.integer(format(as.Date(date), "%j")),
    ecozone    = factor(as.character(merged_ecozones)),
    ignit_grp  = factor(as.character(ignit_grp))
  )

ndvi_cols   <- grep("^y_[0-9]{4}$", names(model_data), value = TRUE)
cc_cols     <- grep("^[0-9]{4}_TRE_[0-9]{4}$", names(model_data), value = TRUE)
insdis_cols <- grep("^insdis_[0-9]{4}$", names(model_data), value = TRUE)

# Value from the annual layer named in `wanted`, chosen row by row
pick_layer <- function(data, layer_cols, wanted) {
  as.matrix(data[layer_cols])[cbind(seq_len(nrow(data)), match(wanted, layer_cols))]
}

# Prior-year winter NDVI (categorical bins) and canopy cover
model_data$ndvi_winter_prior_year <-
  pick_layer(model_data, ndvi_cols, paste0("y_", model_data$burn_year - 1)) %>%
  as.character() %>%
  factor()

model_data$canopy_cover_prior_year <-
  pick_layer(model_data, cc_cols, paste0(model_data$burn_year - 1, "_TRE_", model_data$burn_year - 1))

# Insect/disease: 1 if any disturbance in the 5 years before the burn
insdis_years  <- as.integer(sub("^insdis_", "", insdis_cols))
insdis_matrix <- as.matrix(model_data[insdis_cols])

model_data$insect_disease_5yr <- vapply(seq_len(nrow(model_data)), function(i) {
  year <- model_data$burn_year[i]
  if (is.na(year)) return(NA_integer_)
  in_window <- insdis_years %in% (year - 5):(year - 1)
  if (!any(in_window)) return(NA_integer_)
  as.integer(any(insdis_matrix[i, in_window] == 1, na.rm = TRUE))
}, integer(1))

# Years since the previous entry of the same unit (100 for first entries). Uses
# every entry in rx.shp, including entries without weather data; later entries
# with no earlier entry on record get NA (dropped by na.omit() below).
entry_years <- rx.shp %>%
  st_drop_geometry() %>%
  distinct(burn_name, burn_entry, Burn_Yea_1) %>%
  arrange(burn_name, burn_entry) %>%
  group_by(burn_name) %>%
  mutate(yrs_since_burn = if_else(burn_entry == 1, 100, Burn_Yea_1 - lag(Burn_Yea_1))) %>%
  ungroup() %>%
  select(burn_name, burn_entry, yrs_since_burn)

model_data <- model_data %>%
  select(-all_of(c(ndvi_cols, cc_cols, insdis_cols)), -burn_year, -merged_ecozones) %>%
  left_join(unit.geo, by = c("burn_name", "burn_entry")) %>%
  left_join(entry_years, by = c("burn_name", "burn_entry"))

# ---- 4. random forest ----

# Other candidates in model_data: insect_disease_5yr, perimeter_m, fire weather
# and fuels variables (see names(model_data))
predictors <- c(
  # pixel-level
  "chili", "tpi", "slp.dg", "elev", "ecozone",
  "ndvi_winter_prior_year", "canopy_cover_prior_year", #"prev.class",
  # constant within a burn event
  "burn_doy", "burn_entry", "yrs_since_burn", "area_ha", "tpi_sd","ignit_grp",
  "X10HrFM", "days_since_precip", "daily_mean_temp_aft", "daily_meanRH_aft", "KBDI"
)

rf_data <- model_data %>%
  left_join(unit_tpi_sd, by = "burn_name") %>%
  select(Severity_1, burn_name, date, all_of(predictors)) %>%
  na.omit() %>%
  as.data.frame()

# Points per event after dropping rows with missing predictors
rf_data %>%
  count(burn_name, burn_entry) %>%
  summarise(events = n(), min = min(n), median = median(n), max = max(n))

# Rows drawn per class for each tree
samp_size <- c("Closed" = 330, "Open" = 128, "Early Seral" = 142)

set.seed(2764)
rf_model <- randomForest(reformulate(predictors, response = "Severity_1"),
                         data = rf_data,
                         ntree = 1000,
                         mtry = 6,
                         sampsize = samp_size)

rf_model

# ---- 5. diagnostics ----

varImpPlot(rf_model)

# OOB confusion matrix and accuracy
rf_model$confusion

1 - rf_model$err.rate[nrow(rf_model$err.rate), "OOB"]

# OOB error vs. number of trees
rf_model$err.rate %>%
  as.data.frame() %>%
  mutate(trees = row_number()) %>%
  pivot_longer(-trees, names_to = "class", values_to = "error") %>%
  ggplot(aes(trees, error, color = class)) +
  geom_line() +
  labs(x = "Number of trees", y = "OOB error rate", color = NULL)

# Variable importance
importance_df <- importance(rf_model) %>%
  as.data.frame() %>%
  rownames_to_column("variable") %>%
  arrange(desc(MeanDecreaseGini)) %>%
  mutate(
    type = case_when(
      str_detect(variable, "FM|prior_year") ~ "fuels",
      str_detect(variable, "trend|MAP|daily|precip") | variable %in% c("ERC", "KBDI") ~ "weather",
      variable %in% c("chili", "elev", "slp.dg", "tpi", "tpi_sd") ~ "topo",
      .default = "other"
    )
  )

ggplot(importance_df, aes(x = fct_reorder(variable, -MeanDecreaseGini),
                          y = MeanDecreaseGini, fill = type)) +
  geom_col() +
  labs(x = NULL, y = "Mean decrease in Gini impurity") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
