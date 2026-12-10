# Factor scores for posttraumatic stress (IES-6) and perceived school leadership,
# merged with the monthly conflict exposure of each teacher's school.
#
# Input (not shared, run from the project root):
#   - teacher survey data (SPSS file)
#   - data/processed/school_timestamp_conflict_df_adm2.rds from 02_merge_conflictdata.R
# Output:
#   - data/processed/datapsconf_adm2.rds: one row per teacher, used in final_models.R
#
# Variables:
#   t_PQ6:  educational process (1 = face-to-face, 2 = mixed, 3 = remote, 4 = format changed during the year)
#   t_PQ9:  gender (1 = male, 2 = female)
#   t_PQ13: years at school (1 = first year, 2 = under 5 years, 3 = 5 to 10 years, ...)
#   t_PQ20A-F: IES-6 items
#   t_PQ44A-C: individual compassionate leadership, t_PQ44D-G: group compassionate leadership,
#   t_PQ44H-M: social justice leadership

library(haven)
library(tidyverse)
library(lavaan)

dataiesld <- read_sav("data/20250909_Teachers_Principals_data_clean.sav") %>%
  select(t_Timestamp, t_SCHOOLID, t_PQ6, t_PQ9, t_PQ13, t_PQ20A:t_PQ20F, t_PQ44A:t_PQ44M) %>%
  zap_labels() %>%
  as.data.frame()

ies_items <- c("t_PQ20A", "t_PQ20B", "t_PQ20C", "t_PQ20D", "t_PQ20E", "t_PQ20F")
leadership_items <- paste0("t_PQ44", LETTERS[1:13])

#recode IES (coded 1 = extremely ... 5 = not at all), so that higher values mean more distress
dataiesld[ies_items] <- 6 - dataiesld[ies_items]

#recode LD (coded 1 = strongly agree ... 4 = strongly disagree), so that higher values mean more agreement
dataiesld[leadership_items] <- 5 - dataiesld[leadership_items]

#compute IES factor scores and IES observed scores (average)
ies_model <- 'IES =~ t_PQ20A + t_PQ20B + t_PQ20C + t_PQ20D + t_PQ20E + t_PQ20F'
fit_ies <- cfa(model = ies_model,
                data = dataiesld)
# View summary
summary(fit_ies, fit.measures = TRUE, standardized = TRUE)

# Extract latent factor scores
dataiesld$iesFS <- as.numeric(lavPredict(fit_ies))

dataiesld$iesOS <- as.numeric(rowMeans(
  dataiesld[, ies_items],
  na.rm = TRUE))


#Leadership Scores
# Test factor structure
# Important note
## These items are ordinal categorical
## We should have taken this into account in our analyses.
## However, in R, lavaan cannot handle cluster adjustment for categorical SEM
## see: error: lavaan->lav_lavaan_step02_options():      categorical + clustered is not supported yet.
## Hence, we treat all item level data as continuous.
## Our analyses with Mplus showed that results do not change substantially when we treat them ordinal categorical.
#  Define the model syntax
cfa_syntax <- '
  # Compassionate Leadership (individual)
  CLi =~ t_PQ44A + t_PQ44B + t_PQ44C

  # Compassionate Leadership (group)
  CLg =~ t_PQ44D + t_PQ44E + t_PQ44F + t_PQ44G

  # Social Justice Leadership
  SJL =~ t_PQ44H + t_PQ44I + t_PQ44J + t_PQ44K + t_PQ44L + t_PQ44M
'

#  Fit the model treating items as continuous
# We add estimator = "MLR" to handle potential non-normality
fit_cfa_cont <- cfa(
  model = cfa_syntax,
  data = dataiesld,
  estimator = "MLR"
)

# View the results
summary(fit_cfa_cont, fit.measures = TRUE, standardized = TRUE)

# Compute the factor scores from the fitted continuous model
factor_scores <- lavPredict(fit_cfa_cont)

dataiesld$CLiFS <- factor_scores[, "CLi"]
dataiesld$CLgFS <- factor_scores[, "CLg"]
dataiesld$SJLFS <- factor_scores[, "SJL"]


# Compute observed average scores
dataiesld$CLiOS <- as.numeric(rowMeans(
  dataiesld[, c("t_PQ44A" , "t_PQ44B" , "t_PQ44C")],
  na.rm = TRUE))

dataiesld$CLgOS <- as.numeric(rowMeans(
  dataiesld[, c("t_PQ44D" , "t_PQ44E" , "t_PQ44F" , "t_PQ44G")],
  na.rm = TRUE))

dataiesld$SJLOS <- as.numeric(rowMeans(
  dataiesld[, c("t_PQ44H" , "t_PQ44I" , "t_PQ44J" , "t_PQ44K" , "t_PQ44L" , "t_PQ44M")],
  na.rm = TRUE))


############################################
# Merge conflict data
teacher_df <- dataiesld %>%
  #one school ID was entered incorrectly in the survey data; use the ID from the school location table
  mutate(t_SCHOOLID = ifelse(t_SCHOOLID == 22331, 10540, t_SCHOOLID)) %>%
  select(t_Timestamp, t_SCHOOLID, t_PQ6, t_PQ9, t_PQ13, iesFS, iesOS, CLiFS, CLgFS, SJLFS, CLiOS, CLgOS, SJLOS) %>%
  mutate(t_PQ6 = case_when(
    t_PQ6 == 1 ~ "face_to_face",
    t_PQ6 == 2 ~ "mixed",
    t_PQ6 == 3 ~ "remote",
    t_PQ6 == 4 ~ "format_changed"
  )) %>%
  mutate(t_PQ9 = case_when(
    t_PQ9 == 1 ~ "male",
    t_PQ9 == 2 ~ "female"
  )) %>%
  mutate(t_Timestamp = as.Date(t_Timestamp)) %>%
  rename(educational_process = t_PQ6, gender = t_PQ9, years_at_school = t_PQ13, school_id = t_SCHOOLID) %>%
  mutate(teacher_id = row_number()) %>%
  relocate(teacher_id)

confdata_adm2 <- readRDS("data/processed/school_timestamp_conflict_df_adm2.rds")

merged_df <- teacher_df %>%
  left_join(confdata_adm2, by = c("school_id", "t_Timestamp"))
saveRDS(merged_df, "data/processed/datapsconf_adm2.rds")
