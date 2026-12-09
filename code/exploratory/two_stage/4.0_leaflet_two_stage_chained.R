#### Interactive leaflet map of predicted canopy severity: two-stage chained model
#
# One toggleable layer of predicted class per burn entry, plus burn unit outlines
# whose popups show observed and predicted class shares for each entry. Predicted
# classes are the hard classes of the chained two-stage pathway; the popup also
# gives the expected share (mean predicted probability), the better planning
# estimate of the class mix.
#
# Requires the outputs of 3.0_prediction_two_stage_chained.R in
# output/predictions_two_stage/

library(tidyverse)
library(sf)
library(terra)
library(leaflet)

pred_dir <- "output/predictions_two_stage"

class_colors <- c("Closed" = "#2c7a3f", "Open" = "#f2c14e", "Early Seral" = "#c8553d")

# ---- 1. data ----

mosaic_files <- list.files(file.path(pred_dir, "mosaics"),
                           pattern = "^mosaic_entry[0-9]+\\.tif$", full.names = TRUE)
entry_groups <- paste("Entry", str_extract(basename(mosaic_files), "[0-9]+"))

shares <- read_csv(file.path(pred_dir, "event_class_shares.csv"), show_col_types = FALSE)

# Popup text: observed (predicted hard share; expected share) of each class, per entry
popups <- shares %>%
  mutate(text = sprintf("%s %.0f%% (%.0f%%; %.0f%%)", class,
                        100 * observed, 100 * predicted, 100 * expected)) %>%
  group_by(burn_name, burn_entry) %>%
  summarise(line = paste0("Entry ", first(burn_entry), ": ", paste(text, collapse = ", ")),
            .groups = "drop") %>%
  group_by(burn_name) %>%
  summarise(popup = paste0("<b>", first(burn_name),
                           "</b><br>Observed (predicted; expected)<br>",
                           paste(line, collapse = "<br>")))

units <- read_sf("data/burn_polygons/rx_canopy_all_entries.gpkg") %>%
  filter(year_check == "ok", burn_name %in% popups$burn_name) %>%
  group_by(burn_name) %>%
  summarise(do_union = TRUE) %>%
  st_transform(4326) %>%
  left_join(popups, by = "burn_name")

# Observed outcome sub-polygons (Severity_1: 0 = Closed, 1 = Open, 2 = Early Seral),
# kept as separate class polygons per entry
obs_polys <- read_sf("data/burn_polygons/rx_canopy_all_entries.gpkg") %>%
  filter(year_check == "ok", burn_name %in% popups$burn_name, !is.na(Severity_1)) %>%
  mutate(class = factor(Severity_1, levels = 0:2, labels = names(class_colors))) %>%
  st_make_valid() %>%
  # Simplify in UTM (metres) before reprojecting; 10 m is well below the 30 m pixel size
  st_simplify(preserveTopology = TRUE, dTolerance = 10) %>%
  st_transform(4326)

obs_groups <- paste("Observed: Entry", sort(unique(obs_polys$burn_entry)))

# ---- 2. map ----

class_pal <- colorFactor(unname(class_colors), levels = 1:3, na.color = "transparent")

leaflet_map <- leaflet() %>%
  addProviderTiles("Esri.WorldTopoMap", group = "Topo") %>%
  addProviderTiles("Esri.WorldImagery", group = "Satellite")

for (i in seq_along(mosaic_files)) {
  leaflet_map <- leaflet_map %>%
    addRasterImage(rast(mosaic_files[i]), colors = class_pal, method = "ngb",
                   opacity = 0.75, group = entry_groups[i], maxBytes = Inf)
}

obs_pal <- colorFactor(unname(class_colors), levels = names(class_colors))

for (g in obs_groups) {
  entry_i <- as.integer(str_extract(g, "[0-9]+"))
  leaflet_map <- leaflet_map %>%
    addPolygons(data = filter(obs_polys, burn_entry == entry_i),
                fillColor = ~obs_pal(class), fillOpacity = 0.75,
                color = "black", weight = 0.5,
                label = ~paste0(burn_name, ": ", class), group = g)
}

leaflet_map <- leaflet_map %>%
  addPolygons(data = units, color = "white", weight = 2, fillOpacity = 0,
              label = ~burn_name, popup = ~popup, group = "Burn units") %>%
  addLegend(position = "bottomright", colors = unname(class_colors),
            labels = names(class_colors),
            title = "Canopy class<br>(predicted, two-stage chained / observed)") %>%
  addLayersControl(baseGroups = c("Topo", "Satellite"),
                   overlayGroups = c(entry_groups, obs_groups, "Burn units"),
                   options = layersControlOptions(collapsed = FALSE)) %>%
  hideGroup(c(entry_groups[-1], obs_groups))

leaflet_map

# ---- 3. save ----

out_html <- file.path(pred_dir, "leaflet", "apps_rx_predictions_two_stage.html")
dir.create(dirname(out_html), showWarnings = FALSE, recursive = TRUE)
htmlwidgets::saveWidget(leaflet_map, file = normalizePath(out_html, mustWork = FALSE))
message("Map saved to: ", out_html)
