#### Build the training data for the two-stage models
#
# One row per sampled pixel, 100 random points per burn event (burn unit x
# entry) with the observed severity class, the pixel and event predictors, and a
# flag for whether the pixel was Closed before the burn (used to train the
# closed-start stage 1).
#
# Inputs (data/):
#   burn_polygons/rx_canopy_all_entries.gpkg   outcome polygons, all entries
#       (built by code/0.1_burn_polygon_prep.R); several sub-polygons per event,
#       one per severity class (Severity_1: 0 Closed, 1 Open, 2 Early Seral)
#   fire_weather_summaries/fireweather_summary_RxAllEntries_120426.csv
#   unit_geometry.csv                          event area (code/0.2.6_unit_geometry.R)
#   topography/, winter_NDVI/, RAP/, ecozones/ rasters (see load_rasters())
# Output: output/production/training_data.rds
#   (Severity_1, burn_name, date, closed_start, then model_predictors)
#
# Requires: 0.0_helpers.R

source("code/exploratory/two_stage/production/0.0_helpers.R")

out_dir <- "output/production"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 1. load data ----

final.weather <- read.csv("data/fire_weather_summaries/fireweather_summary_RxAllEntries_120426.csv",
                          stringsAsFactors = FALSE) %>%
  filter(date_confirm == "y")

stopifnot(!anyDuplicated(final.weather[c("fire_name", "burn_entry")]))

# Keep polygons whose burn year matches the burn history so weather joins correctly
rx.shp <- read_sf("data/burn_polygons/rx_canopy_all_entries.gpkg") %>%
  filter(year_check == "ok")

rasters       <- load_rasters()
terrain_stack <- rasters$terrain

unit.geo <- read.csv("data/unit_geometry.csv")

# SD of TPI over each dissolved burn unit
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

# ---- 3. class before the burn ----

# Severity class at each point from the most recent earlier entry of the same
# unit. First entries are presumed Closed. Points in a later entry outside every
# earlier-entry polygon get NA, treated as Closed at the start (as in prediction).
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
  pts$prev.class <- class_levels[as.integer(prev$prior_class[match(pts$pt_id, prev$pt_id)]) + 1]
  pts$pt_id <- NULL
  pts
}

unit_sample <- unit_sample %>%
  group_split(burn_name, burn_entry) %>%
  map(add_prev_class) %>%
  bind_rows() %>%
  mutate(prev.class = factor(prev.class, levels = class_levels))

# ---- 4. join weather, extract pixel predictors ----

sample_xy <- st_coordinates(unit_sample)

model_data <- unit_sample %>%
  st_drop_geometry() %>%
  bind_cols(terra::extract(terrain_stack, sample_xy)) %>%
  left_join(final.weather, by = c("burn_name" = "fire_name", "burn_entry")) %>%
  mutate(
    Severity_1 = factor(Severity_1, levels = 0:2, labels = class_levels),
    burn_year  = as.integer(format(as.Date(date), "%Y")),
    burn_doy   = as.integer(format(as.Date(date), "%j")),
    ignit_grp  = factor(as.character(ignit_grp))
  )

# One row per sampled point still (weather keys are unique)

model_data <- bind_cols(
  model_data,
  extract_pixel_vegetation(sample_xy, model_data$burn_year, rasters) %>%
    mutate(ecozone = factor(ecozone),
           ndvi_winter_prior_year = factor(ndvi_winter_prior_year))
)

# Years since the previous entry of the same unit (100 for first entries). Uses
# every entry in rx.shp, including entries without weather data; later entries
# with no earlier entry on record get NA (dropped below).
entry_years <- rx.shp %>%
  st_drop_geometry() %>%
  distinct(burn_name, burn_entry, Burn_Yea_1) %>%
  arrange(burn_name, burn_entry) %>%
  group_by(burn_name) %>%
  mutate(yrs_since_burn = if_else(burn_entry == 1, 100, Burn_Yea_1 - lag(Burn_Yea_1))) %>%
  ungroup() %>%
  select(burn_name, burn_entry, yrs_since_burn)

model_data <- model_data %>%
  left_join(unit.geo, by = c("burn_name", "burn_entry")) %>%
  left_join(entry_years, by = c("burn_name", "burn_entry")) %>%
  left_join(unit_tpi_sd, by = "burn_name")

# ---- 5. training table ----

training_data <- model_data %>%
  mutate(closed_start = is.na(prev.class) | prev.class == "Closed") %>%
  select(Severity_1, burn_name, date, closed_start, all_of(model_predictors)) %>%
  na.omit() %>%
  as.data.frame()

saveRDS(training_data, file.path(out_dir, "training_data.rds"))
