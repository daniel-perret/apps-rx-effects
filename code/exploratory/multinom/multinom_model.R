#### Bayesian multinomial (categorical) model: canopy severity class (Severity_1)
#### from terrain, vegetation and fire-weather predictors
#
# Same data, sample and predictors as 0.4_exploratory_model.R (random forest), so
# the two are directly comparable. Differences:
#   - brms `categorical` family, "Closed" as the reference class
#   - random intercept per burn event, so event-level covariates (weather, area,
#     tpi_sd, ...) are effectively estimated against the number of events rather
#     than the number of sampled pixels
#   - continuous predictors are standardized

library(tidyverse)
library(sf)
library(terra)
library(brms)

# ---- 1. load data ----

final.weather <- read.csv("data/fire_weather_summaries/fireweather_summary_RxAllEntries_110226.csv",
                          stringsAsFactors = FALSE) %>%
  filter(date_confirm == "y")

rx.shp <- read_sf("data/burn_polygons/rx_canopy_all_entries.gpkg") %>%
  filter(year_check == "ok")

terrain_stack <- rast("data/topography/topo_stack.tif")
eric_stack    <- rast("data/winter_NDVI/NDVI_bins_mosaic.tif")
cc_stack      <- rast("data/RAP/TreeCover_mosaic.tif")
insdis_stack  <- rast("data/LCMS/lcms_v2/LCMS_InsectDisease_binary_2000_2025_mosaic.tif")
ecozones      <- rast("data/ecozones/merged_ecozones.tif") %>%
  terra::project(terrain_stack, method = "near")

unit.geo <- read.csv("data/unit_geometry.csv")

rx_units <- rx.shp %>%
  group_by(burn_name) %>%
  summarise(do_union = TRUE, .groups = "drop")

unit_tpi_sd <- exactextractr::exact_extract(terrain_stack[["tpi"]], rx_units, fun = "stdev") %>%
  tibble(burn_name = rx_units$burn_name, tpi_sd = .)

# ---- 2. equal-n point sample per burn event ----

set.seed(3917)

n_per_event <- 100

rx_pool <- rx.shp %>%
  filter(Severity_1 %in% 0:2,
         paste(burn_name, burn_entry) %in%
           paste(final.weather$fire_name, final.weather$burn_entry)) %>%
  st_transform(crs(terrain_stack))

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
    ecozone    = factor(as.character(merged_ecozones))
  )

ndvi_cols <- grep("^y_[0-9]{4}$", names(model_data), value = TRUE)
cc_cols   <- grep("^[0-9]{4}_TRE_[0-9]{4}$", names(model_data), value = TRUE)
insdis_cols <- grep("^insdis_[0-9]{4}$", names(model_data), value = TRUE)

# Value from the annual layer named in `wanted`, chosen row by row
pick_layer <- function(
    data,       # data frame holding the annual layer columns
    layer_cols, # names of the annual layer columns
    wanted      # layer name wanted for each row
) {
  as.matrix(data[layer_cols])[cbind(seq_len(nrow(data)), match(wanted, layer_cols))]
}

model_data$ndvi_winter_prior_year <-
  pick_layer(model_data, ndvi_cols, paste0("y_", model_data$burn_year - 1)) %>%
  as.character() %>%
  factor()

model_data$canopy_cover_prior_year <-
  pick_layer(model_data, cc_cols, paste0(model_data$burn_year - 1, "_TRE_", model_data$burn_year - 1))

insdis_years  <- as.integer(sub("^insdis_", "", insdis_cols))
insdis_matrix <- as.matrix(model_data[insdis_cols])

model_data$insect_disease_5yr <- vapply(seq_len(nrow(model_data)), function(i) {
  year <- model_data$burn_year[i]
  if (is.na(year)) return(NA_integer_)
  in_window <- insdis_years %in% (year - 5):(year - 1)
  if (!any(in_window)) return(NA_integer_)
  as.integer(any(insdis_matrix[i, in_window] == 1, na.rm = TRUE))
}, integer(1))

model_data <- model_data %>%
  select(-all_of(c(ndvi_cols, cc_cols, insdis_cols)), -burn_year, -merged_ecozones) %>%
  left_join(unit.geo, by = c("burn_name", "burn_entry"))

# ---- 4. model data ----

# Same predictors as the random forest
pixel_vars <- c("chili", "tpi", "slp.dg", "elev", "canopy_cover_prior_year")
event_vars <- c("burn_doy", "burn_entry", "area_ha", "tpi_sd",
                "X10HrFM", "days_since_precip", "daily_mean_temp_aft",
                "daily_meanRH_aft", "KBDI")
factor_vars <- c("ecozone", "ndvi_winter_prior_year")

mn_data <- model_data %>%
  left_join(unit_tpi_sd, by = "burn_name") %>%
  select(Severity_1, burn_name, date, all_of(c(pixel_vars, event_vars, factor_vars))) %>%
  na.omit() %>%
  mutate(
    event = paste(burn_name, burn_entry, sep = "_"),
    # skewed size variable
    area_ha = log(area_ha)
  ) %>%
  # Standardize continuous predictors (burn_entry stays numeric but is scaled too)
  mutate(across(all_of(c(pixel_vars, event_vars)), ~ as.numeric(scale(.x)))) %>%
  as.data.frame()

mn_data %>%
  count(event) %>%
  summarise(events = n(), min = min(n), median = median(n), max = max(n))

count(mn_data, Severity_1)

# ---- 5. brms categorical model ----

mn_formula <- bf(
  reformulate(
    c(pixel_vars, event_vars, factor_vars, "(1 | event)"),
    response = "Severity_1"
  ),
  family = categorical(refcat = "Closed")
)

# Weakly informative priors on the standardized scale
mn_priors <- c(
  prior(normal(0, 1), class = "b", dpar = "muOpen"),
  prior(normal(0, 1), class = "b", dpar = "muEarlySeral"),
  prior(normal(0, 2.5), class = "Intercept", dpar = "muOpen"),
  prior(normal(0, 2.5), class = "Intercept", dpar = "muEarlySeral"),
  prior(exponential(1), class = "sd", dpar = "muOpen"),
  prior(exponential(1), class = "sd", dpar = "muEarlySeral")
)

mn_model <- brm(
  mn_formula,
  data    = mn_data,
  prior   = mn_priors,
  chains  = 4,
  cores   = 4,
  iter    = 2000,
  seed    = 5821,
  file    = "code/exploratory/multinom/mn_model"
)

# ---- 6. diagnostics ----

summary(mn_model)

# Coefficients (logit vs. Closed) for each class
mcmc_plot(mn_model, type = "intervals", variable = "^b_", regex = TRUE)

# Posterior-predictive check on class frequencies
pp_check(mn_model, type = "bars", ndraws = 100)

# In-sample pixel accuracy, for rough comparison with RF OOB only
# (use the blocked CV for a fair comparison)
mn_pred <- posterior_epred(mn_model)
mn_class <- factor(
  levels(mn_data$Severity_1)[apply(apply(mn_pred, c(2, 3), mean), 1, which.max)],
  levels = levels(mn_data$Severity_1)
)
mn_confusion <- table(observed = mn_data$Severity_1, predicted = mn_class)
mn_confusion
mean(mn_class == mn_data$Severity_1)

# Class-specific accuracy: recall = correct / observed in class,
# precision = correct / predicted as class
tibble(
  class     = levels(mn_data$Severity_1),
  n_obs     = as.numeric(rowSums(mn_confusion)),
  recall    = diag(mn_confusion) / rowSums(mn_confusion),
  precision = diag(mn_confusion) / colSums(mn_confusion)
)
