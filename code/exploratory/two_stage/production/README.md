# Canopy severity prediction: production code

R code that predicts the canopy effects of a planned prescribed burn. For a burn unit polygon and planned burn conditions, it returns per-pixel (30 m) probabilities of each class (Closed, Open, Early Seral), a hard-class map, and expected class shares for the whole unit. It works for units that were not in the training data.

## Files

| Script | Role | Run when |
|---|---|---|
| `0.0_helpers.R` | Helper functions and raster loading (`load_rasters()`) | Sourced by the others |
| `1.0_build_training_data.R` | Builds `output/production/training_data.rds` | Training data change |
| `2.0_train_models.R` | Fits the random forests, writes `output/production/two_stage_models.rds` | Retraining |
| `3.0_predict_burn_unit.R` | Defines `predict_burn_unit()` and `load_production_models()` | The prediction entry point |
| `4.0_predict_test.R` | Replays past burns through the pipeline as a smoke test | After any change |

Scripts 1.0 and 2.0 are offline. A web app only needs `two_stage_models.rds`, the rasters, and `3.0_predict_burn_unit.R` (which sources `0.0_helpers.R`). Paths are relative to the project root, so set the working directory there.

## Using it in a web app

Load the models and rasters once at app start, not per request. Both are large.

```r
source("code/exploratory/two_stage/production/3.0_predict_burn_unit.R")

fit     <- load_production_models()   # once
rasters <- load_rasters()             # once

result <- predict_burn_unit(
  unit_poly = unit_sf,                # sf polygon, any CRS
  burn_date = as.Date("2027-06-10"),
  ignit_grp = "hand",                 # "hand" or "aerial"
  weather   = list(X10HrFM = 25, days_since_precip = 1,
                   daily_mean_temp_aft = 40, daily_meanRH_aft = 70, KBDI = 15),
  rasters   = rasters,
  fit       = fit
)
```

### Inputs the user must supply

- Unit polygon (drawn or uploaded).
- Planned burn date and ignition method (`"hand"` or `"aerial"`).
- Five weather/fuel values: `X10HrFM`, `days_since_precip`, `daily_mean_temp_aft`, `daily_meanRH_aft`, `KBDI`.
- For repeat burns: `burn_entry` (2, 3, ...) and `yrs_since_burn`. Entry 1 is the default.

Terrain, ecozone, prior-year winter NDVI and canopy cover come from the rasters.

### Outputs

| Element | Contents |
|---|---|
| `result$expected` | Share of the unit in each class, from mean probabilities.
| `result$predicted` | Share of pixels in each hard class (for display) |
| `result$raster` | `terra` SpatRaster with `predicted` (1 = Closed, 2 = Open, 3 = Early Seral), `prob_Closed`, `prob_Open`, `prob_EarlySeral` |
| `result$pixels` | Data frame of pixel `x`, `y`, predicted class and probabilities |
| `result$n_pixels`, `result$n_dropped` | Pixels used, and pixels dropped for missing predictors |
| `result$pathway` | `"first entry"` or `"later entry"` |

Show `expected` as the headline numbers and `raster` as the map. The hard-class map is for display only. Typical event-level error in expected shares was around 12 percentage points in cross-validation, so present them as estimates, not precise values.

### Repeat burns

Entry 2 and later use a different pathway that starts each pixel in the class it held after the previous burn. Pass the previous result's `predicted` layer:

```r
result2 <- predict_burn_unit(
  ..., burn_entry = 2, yrs_since_burn = 4,
  prior_state = result$raster[["predicted"]]
)
```

The app has to store each unit's previous prediction (or let the user upload it) to supply `prior_state`. Without it, every pixel is assumed Closed and the function warns. That understates impact.

## Practical notes

- R is required on the server. Options: Shiny, a `plumber` API wrapping `predict_burn_unit()`, or a Posit Connect deployment. Return `expected` as JSON and the raster as GeoTIFF or PNG tiles.
- Runtime scales with the number of pixels in the unit (30 m grid). Test with your largest expected unit and consider a size limit.
- Pixels with missing predictors are dropped (`n_dropped`). Units outside the raster extent (VA/WV study area) will fail or return nothing, so validate the polygon against `data/aoi.shp` first.
- `ignit_grp` is checked against the levels seen in training; invalid values raise an error.
- Predictions are associations from observational burn data, not causal effects. Weather varies only between events in the training data.
- Retraining: rerun `1.0` then `2.0`. The app picks up the new `two_stage_models.rds` on restart.
- Run `4.0_predict_test.R` after changes to confirm the pipeline works end to end. It uses training burns, so agreement is in-sample.
