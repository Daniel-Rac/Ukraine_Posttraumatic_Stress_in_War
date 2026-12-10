# Prepare ACLED conflict events and aggregate events and fatalities by raion (adm2) and day.
#
# Input (not shared, run from the project root):
#   - ACLED events (https://acleddata.com). Any ACLED export with the standard columns works;
#     events outside Ukraine are dropped by the spatial match below. We used the ACLED data
#     downloaded on 3 May 2026.
#   - Ukraine adm2 (raion) boundaries, 2025 (ukr_admin2.shp)
# Output:
#   - data/processed/conflict_by_adm2.rds: events and fatalities per raion and day, by ACLED event type

library(tidyverse)
library(sf)

first_date = as.Date("2022-02-24") # start of the full-scale invasion
last_date = as.Date("2025-12-31")  # after the last survey date

#load conflict data (event_date as YYYY-MM-DD, as provided by the ACLED API)
conflict_df = read_csv("data/acled_events.csv") %>%
  mutate(
    event_date = as.Date(event_date),
    across(c(time_precision, geo_precision, latitude, longitude, fatalities), as.numeric)
  ) %>%
  filter(event_date >= first_date & event_date <= last_date) %>%
  select(event_id_cnty, event_date, time_precision, disorder_type, event_type,
         sub_event_type, actor1, actor2, civilian_targeting, latitude, longitude, geo_precision,
         fatalities, notes)


adm2 = st_read("data/ukr_admin_boundaries_2025/ukr_admin2.shp") %>%
  st_transform(crs = 4326) %>%
  rename(adm2_en = adm2_name) %>%
  select(adm2_en, adm2_pcode)


#match each event location to the raion it lies in; drop events outside Ukraine
event_locations = conflict_df %>%
  distinct(latitude, longitude) %>%
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326, remove = FALSE) %>%
  st_join(adm2, join = st_intersects) %>%
  st_drop_geometry()

conflict_df = conflict_df %>%
  left_join(event_locations, by = c("latitude", "longitude")) %>%
  filter(!is.na(adm2_pcode))


####
#check precision
conflict_df %>% group_by(time_precision) %>% summarise(n_events = n())
conflict_df %>% group_by(time_precision) %>% summarise((share = n() / nrow(conflict_df))*100)
#info:
#1 - day
#2 - week
#3 - month
conflict_df %>% group_by(geo_precision) %>% summarise(n_events = n())
conflict_df %>% group_by(geo_precision) %>% summarise((share = n() / nrow(conflict_df))*100)
#1 - exact town
#2 - small part of region
#3 - closest natural location or provincial capital
####

#given the shares, it makes sense to only keep time_precision = 1 (lose roughly 1% of events)
# and geo_precision <= 2 (lose roughly 3% of events)
conflict_df = conflict_df %>% filter(time_precision == 1, geo_precision <= 2)


#now aggregate conflict data by event_type by adm2 and day
conflict_by_adm2 = conflict_df %>%
  rename(date = event_date) %>%
  group_by(adm2_pcode, adm2_en, date) %>%
  summarise(n_events = n(),
            n_events_conflict = sum(event_type == "Battles" | event_type == "Violence against civilians" | event_type == "Explosions/Remote violence", na.rm = TRUE),
            n_events_battles = sum(event_type == "Battles", na.rm = TRUE),
            n_events_protests = sum(event_type == "Protests", na.rm = TRUE),
            n_events_riots = sum(event_type == "Riots", na.rm = TRUE),
            n_events_strategic = sum(event_type == "Strategic developments", na.rm = TRUE),
            n_events_civilians = sum(event_type == "Violence against civilians", na.rm = TRUE),
            n_events_remote = sum(event_type == "Explosions/Remote violence", na.rm = TRUE),
            n_fatalities = sum(fatalities, na.rm = TRUE),
            n_fatalities_battles = sum(ifelse(event_type == "Battles", fatalities, 0), na.rm = TRUE),
            n_fatalities_civilians = sum(ifelse(event_type == "Violence against civilians", fatalities, 0), na.rm = TRUE),
            n_fatalities_remote = sum(ifelse(event_type == "Explosions/Remote violence", fatalities, 0), na.rm = TRUE),
            .groups = "drop")

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
saveRDS(conflict_by_adm2, "data/processed/conflict_by_adm2.rds")
