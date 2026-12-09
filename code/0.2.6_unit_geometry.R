#### Burn event geometry: perimeter and area
#
# Computes the perimeter and area of each burn event (burn unit x entry) from
# the all-entries outcome polygons. That layer has multiple sub-polygons per
# event (one per canopy severity class), so polygons are dissolved to a single
# polygon per burn_name x burn_entry before measuring. Entries overlap
# spatially but their footprints can differ, so geometry is kept per event.
#
# Filtering matches 0.4_exploratory_model.R (year_check == "ok"), so every
# event that can enter the model has a row here.
#
# Data: data/burn_polygons/rx_canopy_all_entries.gpkg (built by 0.1_burn_polygon_prep.R)
# Output: data/unit_geometry.csv
#         (burn_name, burn_entry, perimeter_m, perimeter_mi, area_m2, area_ha, area_acres)

library(tidyverse)
library(sf)

# ---- 1. load + dissolve ----

rx.shp <- read_sf("data/burn_polygons/rx_canopy_all_entries.gpkg") %>%
  filter(year_check == "ok")

rx_events <- rx.shp %>%
  group_by(burn_name, burn_entry) %>%
  summarise(geom = st_union(geom), .groups = "drop")

# ---- 2. project to an equal-area CRS for accurate length/area ----
# Albers Equal Area (CONUS) keeps area/perimeter distortion low for VA/WV extent.

rx_events_proj <- st_transform(rx_events, crs = 5070)

# ---- 3. compute perimeter and area ----

unit_geometry <- rx_events_proj %>%
  mutate(
    perimeter_m = as.numeric(st_length(st_boundary(rx_events_proj))),
    area_m2 = as.numeric(st_area(rx_events_proj)),
    area_ha = area_m2 / 10000,
    perimeter_mi = perimeter_m / 1609.344,
    area_acres = area_m2 / 4046.8564224
  ) %>%
  st_drop_geometry() %>%
  select(burn_name, burn_entry, perimeter_m, perimeter_mi, area_m2, area_ha, area_acres)

# ---- 4. checks ----

# One row per event, none missing
stopifnot(!anyDuplicated(unit_geometry[c("burn_name", "burn_entry")]))
stopifnot(!anyNA(unit_geometry$area_ha))
n_distinct(rx.shp$burn_name)
nrow(unit_geometry)

# ---- 5. write output ----

write.csv(unit_geometry, "data/unit_geometry.csv", row.names = FALSE)
