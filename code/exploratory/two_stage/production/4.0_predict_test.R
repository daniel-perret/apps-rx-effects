#### Test the prediction pathway against observed past burns
#
# Runs predict_burn_unit() on a few past burns as if they were planned: the
# unit polygon, burn date, ignition method, entry number, years since the
# previous entry and weather values are taken from the training inputs, and the
# result is compared with the observed canopy classes. Units with entries 1 and
# 2 are chosen so both pathways run: entry 1 (standard forests) and entry 2
# (closed-start forest, seeded with the entry-1 prediction).
#
# These burns were in the training data, so agreement is in-sample and says the
# pathway works end to end, not how well it predicts a new unit (see the blocked
# CV in 2.0_blocked_cv_two_stage.R and 2.1_chained_cv_two_stage.R for that).
#
# Checks:
#   1. input checks: bad inputs raise errors, probabilities sum to 1
#   2. observed vs predicted class shares per event (TVD = half the summed
#      absolute difference in the three shares) and pixel-level agreement
#   3. maps of observed vs predicted
#   4. comparison with 3.0_prediction_two_stage_chained.R output, if it exists
#
# Requires: 0.0_helpers.R, 1.0_build_training_data.R, 2.0_train_models.R,
#   3.0_predict_burn_unit.R

source("code/exploratory/two_stage/production/3.0_predict_burn_unit.R")

# ---- 1. inputs ----

fit           <- load_production_models()
rasters       <- load_rasters()
training_data <- readRDS("output/production/training_data.rds")

final.weather <- read.csv("data/fire_weather_summaries/fireweather_summary_RxAllEntries_120426.csv",
                          stringsAsFactors = FALSE) %>%
  filter(date_confirm == "y")

rx.shp <- read_sf("data/burn_polygons/rx_canopy_all_entries.gpkg") %>%
  filter(year_check == "ok", Severity_1 %in% 0:2)

# Units with entries 1 and 2 both in the training data
events <- training_data %>%
  distinct(burn_name, burn_entry, yrs_since_burn)

chain_units <- events %>%
  group_by(burn_name) %>%
  filter(all(1:2 %in% burn_entry)) %>%
  pull(burn_name) %>%
  unique()

set.seed(6207)
test_units <- sample(chain_units, min(2, length(chain_units)))

test_units

# ---- 2. one event: predict as if planned, compare with observed ----

run_event_test <- function(
    burn,              # burn_name of the unit
    entry,             # burn_entry to predict
    prior_state = NULL # SpatRaster of predicted classes from the previous entry (entry 2+)
) {
  wx <- final.weather %>%
    filter(fire_name == burn, burn_entry == entry)
  stopifnot(nrow(wx) == 1)

  yrs <- events %>%
    filter(burn_name == burn, burn_entry == entry) %>%
    pull(yrs_since_burn)

  poly <- rx.shp %>%
    filter(burn_name == burn, burn_entry == entry)

  pred <- predict_burn_unit(
    unit_poly = poly,
    burn_date = as.Date(wx$date),
    ignit_grp = wx$ignit_grp,
    weather = wx[, weather_predictors],
    rasters = rasters,
    fit = fit,
    burn_entry = entry,
    yrs_since_burn = yrs,
    prior_state = prior_state
  )

  # Observed class of each predicted pixel
  observed_raster <- terra::rasterize(vect(st_transform(poly, crs(rasters$terrain))),
                                      rasters$terrain[[1]], field = "Severity_1")
  obs_value <- terra::extract(observed_raster, as.matrix(pred$pixels[, c("x", "y")]))[[1]]

  pixels <- pred$pixels %>%
    mutate(observed = factor(class_levels[obs_value + 1], levels = class_levels))

  scored <- pixels %>% filter(!is.na(observed))

  shares <- tibble(
    burn_name = burn,
    burn_entry = entry,
    class = factor(class_levels, levels = class_levels),
    observed = as.numeric(prop.table(table(scored$observed))),
    predicted = pred$predicted$share,
    expected = pred$expected$share
  )

  list(
    prediction = pred,
    pixels = pixels,
    shares = shares,
    accuracy = mean(scored$predicted == scored$observed),
    confusion = table(observed = scored$observed, predicted = scored$predicted)
  )
}

# ---- 3. run each unit through entries 1 and 2 ----

results <- list()

for (burn in test_units) {
  prior <- NULL
  for (entry in 1:2) {
    message("Testing ", burn, ", entry ", entry)
    res <- run_event_test(burn, entry, prior_state = prior)
    results[[paste(burn, entry, sep = " | ")]] <- res
    # Entry 1's predicted map seeds entry 2
    prior <- res$prediction$raster[["predicted"]]
  }
}

# ---- 4. checks ----

# Probabilities sum to 1 in every pixel, and the shares sum to 1
map_lgl(results, function(r) {
  all(abs(rowSums(r$prediction$pixels[, class_levels]) - 1) < 1e-8) &&
    abs(sum(r$prediction$expected$share) - 1) < 1e-8
})

# Bad inputs raise errors
first_poly <- rx.shp %>% filter(burn_name == test_units[1], burn_entry == 1)
first_wx   <- final.weather %>% filter(fire_name == test_units[1], burn_entry == 1)

bad_ignit <- try(predict_burn_unit(
  unit_poly = first_poly, burn_date = as.Date(first_wx$date), ignit_grp = "drone",
  weather = first_wx[, weather_predictors], rasters = rasters, fit = fit), silent = TRUE)

bad_weather <- try(predict_burn_unit(
  unit_poly = first_poly, burn_date = as.Date(first_wx$date), ignit_grp = first_wx$ignit_grp,
  weather = first_wx[, setdiff(weather_predictors, "KBDI")], rasters = rasters, fit = fit),
  silent = TRUE)

no_yrs <- try(predict_burn_unit(
  unit_poly = first_poly, burn_date = as.Date(first_wx$date), ignit_grp = first_wx$ignit_grp,
  weather = first_wx[, weather_predictors], rasters = rasters, fit = fit, burn_entry = 2),
  silent = TRUE)

c(bad_ignit = inherits(bad_ignit, "try-error"),
  bad_weather = inherits(bad_weather, "try-error"),
  missing_yrs_since_burn = inherits(no_yrs, "try-error"))

# ---- 5. observed vs predicted ----

event_shares <- map_dfr(results, "shares")

event_shares

# Per event: total variation distance between observed and predicted shares
# (hard classes) and between observed and expected shares (mean probability)
event_summary <- event_shares %>%
  group_by(burn_name, burn_entry) %>%
  summarise(
    tvd_hard = 0.5 * sum(abs(observed - predicted)),
    tvd_expected = 0.5 * sum(abs(observed - expected)),
    .groups = "drop"
  ) %>%
  left_join(
    tibble(
      key = names(results),
      accuracy = map_dbl(results, "accuracy"),
      n_pixels = map_dbl(results, ~ .x$prediction$n_pixels),
      n_dropped = map_dbl(results, ~ .x$prediction$n_dropped),
      pathway = map_chr(results, ~ .x$prediction$pathway)
    ) %>%
      separate(key, into = c("burn_name", "burn_entry"), sep = " \\| ", convert = TRUE),
    by = c("burn_name", "burn_entry")
  )

event_summary

map(results, "confusion")

ggplot(event_shares, aes(observed, predicted, color = class)) +
  geom_abline(linetype = "dashed") +
  geom_point(aes(shape = factor(burn_entry)), size = 2.5) +
  scale_color_manual(values = class_colors) +
  coord_equal() +
  labs(x = "Observed share of event", y = "Predicted share (hard classes)",
       color = NULL, shape = "Entry")

# ---- 6. maps ----

map_data <- imap_dfr(results, function(r, key) {
  r$pixels %>%
    select(x, y, observed, predicted) %>%
    pivot_longer(c(observed, predicted), names_to = "layer", values_to = "class") %>%
    mutate(event = key)
}) %>%
  filter(!is.na(class))

ggplot(map_data, aes(x, y, fill = class)) +
  geom_raster() +
  facet_grid(layer ~ event, scales = "free") +
  scale_fill_manual(values = class_colors) +
  coord_equal() +
  labs(x = NULL, y = NULL, fill = NULL)

# ---- 7. compare with the exploratory chained predictions ----

# Not expected to match exactly: tpi_sd here comes from the event's own polygon
# (the earlier run used the whole unit), and the earlier run treats a
# later entry's carried state in the same way but over its own pixel set.
old_path <- "output/predictions_two_stage/event_class_shares.csv"

if (file.exists(old_path)) {
  read_csv(old_path, show_col_types = FALSE) %>%
    select(burn_name, burn_entry, class, old_predicted = predicted, old_expected = expected) %>%
    mutate(class = factor(class, levels = class_levels)) %>%
    inner_join(event_shares, by = c("burn_name", "burn_entry", "class")) %>%
    mutate(diff_predicted = predicted - old_predicted,
           diff_expected = expected - old_expected)
}
