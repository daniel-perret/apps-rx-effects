# Observed class transitions between consecutive burn entries (tests the "freeze" assumption)
#
# Requires `unit_sample` from 0.4_exploratory_model.R (run through section 2b):
# sf points sampled within each later-entry event, with `prev.class` taken from the
# most recent earlier-entry polygon of the same unit and `Severity_1` the current class.

library(dplyr)
library(tidyr)
library(purrr)
library(sf)

stopifnot(exists("unit_sample"))

sev_labels <- c("Closed", "Open", "Early Seral")

trans <- unit_sample %>%
  st_drop_geometry() %>%
  filter(as.numeric(burn_entry) >= 2) %>%
  mutate(cur.class = factor(sev_labels[as.integer(as.character(Severity_1)) + 1], levels = sev_labels))

# Points with no earlier-entry polygon underneath (prev.class NA)
trans %>%
  summarise(n_points = n(), n_no_prior = sum(is.na(prev.class)), n_events = n_distinct(burn_name, burn_entry))

trans <- trans %>% filter(!is.na(prev.class))

# Counts and row proportions: prior class (rows) by current class (columns)
trans_counts <- table(prior = trans$prev.class, current = trans$cur.class)
trans_counts
round(prop.table(trans_counts, margin = 1), 3)

# Events contributing to each prior class
trans %>%
  group_by(prev.class) %>%
  summarise(n_points = n(), n_events = n_distinct(burn_name, burn_entry), .groups = "drop")

# Freeze-assumption metrics, with a bootstrap over events (points within an event are not independent)
freeze_stats <- function(
    d   # data frame with prev.class and cur.class
) {
  imp <- d %>% filter(prev.class != "Closed")
  op  <- d %>% filter(prev.class == "Open")
  tibble(
    p_impacted_back_to_closed = mean(imp$cur.class == "Closed"),
    p_open_back_to_closed     = mean(op$cur.class == "Closed"),
    p_open_to_seral           = mean(op$cur.class == "Early Seral"),
    p_closed_stays_closed     = mean(d$cur.class[d$prev.class == "Closed"] == "Closed")
  )
}

observed <- freeze_stats(trans)

events <- trans %>% distinct(burn_name, burn_entry)

set.seed(6204)
boot <- map_dfr(1:1000, function(i) {
  draw <- events %>% slice_sample(prop = 1, replace = TRUE)
  trans %>%
    inner_join(draw, by = c("burn_name", "burn_entry"), relationship = "many-to-many") %>%
    freeze_stats()
})

observed %>%
  pivot_longer(everything(), names_to = "metric", values_to = "observed") %>%
  left_join(
    boot %>%
      pivot_longer(everything(), names_to = "metric") %>%
      group_by(metric) %>%
      summarise(lo = quantile(value, 0.025, na.rm = TRUE), hi = quantile(value, 0.975, na.rm = TRUE), .groups = "drop"),
    by = "metric"
  )

# Event-level spread of reversion: is it concentrated in a few events?
trans %>%
  filter(prev.class != "Closed") %>%
  group_by(burn_name, burn_entry) %>%
  summarise(n = n(), prop_back_to_closed = mean(cur.class == "Closed"), .groups = "drop") %>%
  arrange(desc(prop_back_to_closed))
