# Compare RAWS to on-site (local) weather observations from the burn history
# table, matching like with like: the local values describe the burn window
# (`timeframe`) on the burn date, so RAWS statistics are recomputed from the
# hourly RAWS record over that same window and station.
#
#   Tempmax_local <-> max hourly air temp in window
#   Rhmin_local   <-> min hourly RH in window
#   Rhavg_local   <-> mean hourly RH in window

source("code/00_setup.R")

# ---- 1. on-site observations ----

# "1300-1800" -> 780-1080 minutes after midnight; "1200, 1500" read as 1200-1500
parse_window <- function(x) {
  m <- str_match(x, "^\\s*(\\d{3,4})\\s*[-,]\\s*(\\d{3,4})\\s*$")
  to_min <- function(s) {
    s <- as.integer(s)
    (s %/% 100) * 60 + s %% 100
  }
  tibble(win_start = to_min(m[, 2]), win_end = to_min(m[, 3]))
}

local_obs <- read.csv("data/Rxb_unit_history_092126.csv", check.names = FALSE) %>%
  as_tibble(.name_repair = "unique_quiet") %>%
  transmute(
    fire_name  = trimws(Fire_name_fixed),
    burn_entry = as.character(burn_entry),
    date       = as.Date(date_fixed, format = "%m/%d/%Y"),
    date_confirm,
    station = toupper(trimws(RAWS_station)),
    timeframe,
    Tempmax_local = suppressWarnings(as.numeric(Tempmax_local)),
    Rhmin_local   = suppressWarnings(as.numeric(Rhmin_local)),
    Rhavg_local   = suppressWarnings(as.numeric(Rhavg_local))
  ) %>%
  bind_cols(parse_window(.$timeframe)) %>%
  filter(!if_all(c(Tempmax_local, Rhmin_local, Rhavg_local), is.na))

# Rows that cannot be matched to a RAWS window
local_obs %>%
  summarise(
    n_with_local_obs = n(),
    n_no_window      = sum(is.na(win_start)),
    n_date_unconfirmed = sum(date_confirm != "y" | is.na(date_confirm)),
    n_no_date        = sum(is.na(date))
  )

local_obs <- local_obs %>%
  filter(!is.na(win_start), !is.na(date), date_confirm == "y")

# ---- 2. RAWS hourly record over the same window ----

all.raws <- read.csv("data/RAWS/RAWS_all_stations_092126.csv") %>%
  as_tibble() %>%
  mutate(
    station = ifelse(station == "Wise", "Flatwoods", station),
    station = toupper(station),
    station = ifelse(station == "UPPER TRACT  WEST", "UPPER TRACT", station),
    date    = as.Date(date),
    minutes = as.integer(substr(time, 1, 2)) * 60 + as.integer(substr(time, 4, 5))
  ) %>%
  semi_join(local_obs, by = c("station", "date"))

raws_window <- local_obs %>%
  inner_join(all.raws, by = c("station", "date"), relationship = "many-to-many") %>%
  filter(minutes >= win_start, minutes <= win_end) %>%
  group_by(fire_name, burn_entry, station, date) %>%
  summarise(
    n_hours = n(),
    Tempmax = suppressWarnings(max(temp_air_avg, na.rm = TRUE)),
    RHmin   = suppressWarnings(min(rh, na.rm = TRUE)),
    RHavg   = mean(rh, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(across(c(Tempmax, RHmin, RHavg), ~ ifelse(is.finite(.x), .x, NA_real_)))

# ---- 3. pair ----

paired <- local_obs %>%
  inner_join(raws_window, by = c("fire_name", "burn_entry", "station", "date")) %>%
  select(fire_name, burn_entry, station, date, timeframe, n_hours,
         Tempmax_local, Tempmax, Rhmin_local, RHmin, Rhavg_local, RHavg) %>%
  pivot_longer(
    c(Tempmax_local, Tempmax, Rhmin_local, RHmin, Rhavg_local, RHavg),
    names_to = "col", values_to = "value"
  ) %>%
  mutate(
    variable = case_when(
      str_detect(col, "^Tempmax") ~ "Max temp in burn window (F)",
      str_detect(col, "^[Rr][Hh]min|^Rhmin") ~ "Min RH in burn window (%)",
      TRUE ~ "Mean RH in burn window (%)"
    ),
    source = ifelse(str_detect(col, "_local$"), "local", "raws")
  ) %>%
  select(-col) %>%
  pivot_wider(names_from = source, values_from = value) %>%
  filter(!is.na(local), !is.na(raws)) %>%
  mutate(diff = raws - local)

# ---- 4. agreement ----

agreement <- paired %>%
  group_by(variable) %>%
  summarise(
    n    = n(),
    bias = mean(diff),
    mae  = mean(abs(diff)),
    rmse = sqrt(mean(diff^2)),
    r    = cor(raws, local),
    .groups = "drop"
  )
agreement

# ---- 5. plots ----

ggplot(paired, aes(local, raws)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(alpha = 0.7) +
  facet_wrap(~variable, scales = "free") +
  labs(x = "On-site observed", y = "RAWS (same station, date, and window)")

ggplot(paired, aes(diff)) +
  geom_histogram(bins = 20) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  facet_wrap(~variable, scales = "free") +
  labs(x = "RAWS minus on-site")

# Largest disagreements, for checking station choice, date, or window errors
paired %>%
  group_by(variable) %>%
  slice_max(abs(diff), n = 5) %>%
  ungroup() %>%
  arrange(variable, desc(abs(diff)))
