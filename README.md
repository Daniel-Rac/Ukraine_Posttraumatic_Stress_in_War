# The Hidden Frontline: Teacher Posttraumatic Stress in War

R code for the paper *The Hidden Frontline: Teacher Posttraumatic Stress in War* and its supplement.

## Data availability

The teacher survey, the school locations and the ACLED data cannot be shared, so the scripts cannot be run from this repository alone. The scripts document all steps from the raw data to the reported results.

| Data | Shared | Expected path |
|---|---|---|
| Ukraine raion (adm2) boundaries, 2025, from [HDX](https://data.humdata.org/) (source: geoBoundaries) | yes | `data/ukr_admin_boundaries_2025/ukr_admin2.*` |
| ACLED conflict events, downloaded 3 May 2026 ([acleddata.com](https://acleddata.com), registration required) | no | `data/acled_events.csv` |
| Teacher survey data (SPSS) | no | `data/20250909_Teachers_Principals_data_clean.sav` |
| Raion of each school (`school_id`, `adm2_pcode`), matched from school location records | no | `data/processed/location_schools.rds` |

## Scripts

Run the scripts in order from the project root. Each one starts has a short description of inputs and outputs.

| Script | What it does |
|---|---|
| `scripts/01_prep_conflictdata.R` | Matches ACLED events to raions and sums events and fatalities per raion and day, by event type |
| `scripts/02_merge_conflictdata.R` | Sums conflict events and fatalities in each month before the survey, for every school and survey date |
| `scripts/03_factor_scores.R` | Computes factor scores for the IES-6 and perceived leadership and merges them with the conflict exposure |
| `scripts/04_final_models.R` | Fits all GAMs and creates Figures 1, 2A, 2B and S1, Table 2 and all other numbers reported in the paper and supplement |
| `scripts/utils.R` | Helper functions |

Figures are written to `outputs/` and named as in the paper (`figure_1`, `figure_2a`, `figure_2b`, `figure_s1`). Tables are written to `outputs/tables/`, with `table_2.csv` matching Table 2 of the supplement. The versions reported in the paper are included.

## Requirements

R 4.5.1 with the packages `tidyverse`, `sf`, `haven`, `lavaan` and `mgcv`. 

## License

The code is released under the MIT License (see `LICENSE`). The boundary data are subject to the terms of their original source.
