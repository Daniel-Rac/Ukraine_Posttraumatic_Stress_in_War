# For each school and survey date, sum conflict events and fatalities in the school's
# raion (adm2) in each month before the survey.
#
# Input (not shared, run from the project root):
#   - teacher survey data (only school ID and survey date are used here)
#   - data/processed/location_schools.rds: raion (adm2_pcode) of each school, matched
#     from the school location records
#   - data/processed/conflict_by_adm2.rds from 01_prep_conflictdata.R
# Output:
#   - data/processed/school_timestamp_conflict_df_adm2.rds: one row per school and survey date,
#     with columns <feature>_month_<m>, summed over month m = 1, 2, ... before the survey

library(tidyverse)
library(haven)

war_start = as_date("2022-02-24")

features_cols = c("n_events_conflict", "n_events_civilians", "n_events_remote", "n_events_battles",
                  "n_fatalities", "n_fatalities_civilians", "n_fatalities_remote", "n_fatalities_battles")

#sum all features over events with start_date <= date < end_date
window_sum = function(data, start_date, end_date) {
  data %>%
    filter(date >= start_date, date < end_date) %>%
    summarise(across(all_of(features_cols), \(x) sum(x, na.rm = TRUE)))
}

###
#prep: all combinations of school and survey date
schoolid_timestamps = read_sav("data/20250909_Teachers_Principals_data_clean.sav") %>%
  #one school ID was entered incorrectly in the survey data; use the ID from the school location table
  mutate(t_SCHOOLID = ifelse(t_SCHOOLID == 22331, 10540, t_SCHOOLID)) %>%
  transmute(school_id = as.numeric(t_SCHOOLID), t_Timestamp = as_date(t_Timestamp)) %>%
  distinct(school_id, t_Timestamp)

location_schools = readRDS("data/processed/location_schools.rds") %>%
  mutate(school_id = as.numeric(school_id)) %>%
  #two schools are listed twice under different names, keep one row per school
  distinct(school_id, .keep_all = TRUE)

schoolid_timestamps = schoolid_timestamps %>%
  left_join(location_schools %>% select(school_id, adm2_pcode), by = "school_id") %>%
  #one school cannot be located
  filter(!is.na(adm2_pcode))

#conflict features only need to be computed once per raion and survey date
adm2_timestamps = schoolid_timestamps %>%
  distinct(t_Timestamp, adm2_pcode)

conflict_by_adm2 = readRDS("data/processed/conflict_by_adm2.rds") %>%
  filter(adm2_pcode %in% adm2_timestamps$adm2_pcode)

max_months = interval(war_start, max(schoolid_timestamps$t_Timestamp)) / months(1)

####
#for each raion and survey date, sum the features in 1-month windows before the survey
conflict_adm2_timestamps = list()

for(i in 1:nrow(adm2_timestamps)){
  current_adm2 = adm2_timestamps$adm2_pcode[i]
  current_timestamp = adm2_timestamps$t_Timestamp[i]

  current_conflict_df = conflict_by_adm2 %>%
    filter(adm2_pcode == current_adm2, date < current_timestamp)

  out = adm2_timestamps[i, ]

  for (m in 1:floor(max_months)) {
    #stop once the window lies entirely before the invasion
    if(current_timestamp %m-% months(m-1) < war_start){
      break
    }
    out = bind_cols(
      out,
      #%m-% subtracts months while handling month ends safely
      window_sum(current_conflict_df,
        start_date = current_timestamp %m-% months(m),
        end_date = current_timestamp %m-% months(m-1)
      ) %>%
      rename_with(~ paste0(.x, "_month_", m))
    )
  }

  conflict_adm2_timestamps[[i]] = out
}

school_timestamp_conflict_df = bind_rows(conflict_adm2_timestamps) %>%
  left_join(schoolid_timestamps, by = c("adm2_pcode", "t_Timestamp")) %>%
  relocate(school_id, t_Timestamp) %>%
  arrange(school_id, t_Timestamp)

saveRDS(school_timestamp_conflict_df, "data/processed/school_timestamp_conflict_df_adm2.rds")
