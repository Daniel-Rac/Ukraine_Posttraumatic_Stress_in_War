#library(haven)
library(tidyverse)
library(mgcv)
source("scripts/utils.R")

data_df = readRDS("data/processed/datapsconf_adm2.rds") 

#filter out first year teachers
data_df = data_df %>% filter(years_at_school > 1)

#descriptives:
total_n = data_df %>% count()
mean(data_df$iesOS)
sd(data_df$iesOS)
data_df  %>% filter(iesOS>1.75)  %>% count() / total_n
data_df  %>% filter(iesOS>2.5)  %>% count()  / total_n

second_year = which(data_df$years_at_school == 2)

#generate all conflict exposure variables:
variable = "n_fatalities_"
max_lag = 39L

quarterly_remote <- make_quarterly_exposure(
  data = data_df,
  prefix = paste0(variable, "remote_month_"),
  max_lag = max_lag
)
lags = seq(1, length(quarterly_remote$lag))

exposure_matrix_remote = quarterly_remote$log_total
exposure_matrix_remote[second_year, lags * 3 > 12] = 0


quartely_civilians <- make_quarterly_exposure(
  data = data_df,
  prefix = paste0(variable, "civilians_month_"),
  max_lag = max_lag
)
exposure_matrix_civilians = quartely_civilians$log_total
exposure_matrix_civilians[second_year, lags * 3 > 12] = 0



quartely_battles <- make_quarterly_exposure(
  data = data_df,
  prefix = paste0(variable, "battles_month_"),
  max_lag = max_lag
)
exposure_matrix_battles = quartely_battles$log_total
exposure_matrix_battles[second_year, lags * 3 > 12] = 0




lags_matrix = matrix(lags, nrow = nrow(exposure_matrix_battles), ncol = length(lags), byrow = TRUE)

model_df = data_df %>% select(school_id, iesFS, iesOS, t_Timestamp, years_at_school, gender, educational_process, CLiFS)
model_df$CLiFS_z = as.numeric(scale(model_df$CLiFS))

model_df$gender = factor(model_df$gender)
model_df$educational_process = factor(model_df$educational_process) 
model_df$school_id = factor(model_df$school_id)

model_df$E_R = I(exposure_matrix_remote)
model_df$E_C = I(exposure_matrix_civilians)
model_df$E_B = I(exposure_matrix_battles)
model_df$L = I(lags_matrix)


#tensor product setup:
model_df$M_CLi <- I(matrix(
  model_df$CLiFS_z,
  nrow = nrow(model_df),
  ncol = ncol(model_df$L)
))

#####
#1) base models
base_model_remote = gam(
  iesFS ~
    s(L, by = E_R, bs = 'tp') + 
    s(school_id, bs = "re"),
  data = model_df,
  family = gaussian()
)
summary(base_model_remote)
plot(base_model_remote)


base_model_civilians = gam(
  iesFS ~
    s(L, by = E_C, bs = 'tp') +
    s(school_id, bs = "re"),
  data = model_df,
  family = gaussian()
)
summary(base_model_civilians)
plot(base_model_civilians)

base_model_battles = gam(
  iesFS ~
    s(L, by = E_B, bs = 'tp') + 
    s(school_id, bs = "re"),
  data = model_df,
  family = gaussian()
)
summary(base_model_battles)
plot(base_model_battles)

plot_base_conflict_lag_curves(
  base_model_remote, base_model_battles, base_model_civilians,
  output_file = "outputs/figure_s1.png",
  width = 7,
  height = 4,
)

####
#2) educational process
educ_model_dummies = gam(
  iesFS ~ 
    s(L, by = E_R, bs = 'tp') + 
    gender + 
    educational_process +
    s(school_id, bs = 're'),
  data = model_df ,
  family = gaussian()
)
summary(educ_model_dummies)
plot(educ_model_dummies)


educ_model_exposure = gam(
  iesFS ~ 
    s(L, by = E_R, bs = 'tp') + 
    gender + 
    s(school_id, bs = 're'),
  data = model_df %>% filter(educational_process == "remote"),
  family = gaussian()
)
summary(educ_model_exposure)
plot(educ_model_exposure)

educ_model_face = gam(
  iesFS ~ 
    s(L, by = E_R, bs = 'tp') + 
    gender + 
    s(school_id, bs = 're'),
  data = model_df %>% filter(educational_process == "face_to_face"),
  family = gaussian()
)
summary(educ_model_face)
plot(educ_model_face)

educ_model_changed = gam(
  iesFS ~ 
    s(L, by = E_R, bs = 'tp') + 
    gender + 
    s(school_id, bs = 're'),
  data = model_df %>% filter(educational_process == "format_changed"),
  family = gaussian()
)
summary(educ_model_changed)
plot(educ_model_changed)

educ_model_mixed = gam(
  iesFS ~ 
    s(L, by = E_R, bs = 'tp') + 
    gender + 
    s(school_id, bs = 're'),
  data = model_df %>% filter(educational_process == "mixed"),
  family = gaussian()
)
summary(educ_model_mixed)
plot(educ_model_mixed)


plot_remote_violence_by_instruction(
  output_stem = "outputs/figure_1",
  width = 6.8,
  height = 4.75,
  y_limits = c(-0.06, 0.06),
  y_ticks = seq(-0.06, 0.06, by = 0.02)
)

#3) full model - with compassionate leadership

joint_fit_surface <- gam(
  iesFS ~
    te(
      L, M_CLi,
      by = E_R,
      bs = c("tp", "tp")
    ) +
    s(CLiFS_z, bs = "tp") +
    gender +
    educational_process +
    s(school_id, bs = "re"),
  data = model_df %>% filter(educational_process != "remote"), #face_to_face, remote, mixed, format_changed
  family = gaussian()
)
summary(joint_fit_surface)


p_leadership = plot_compassionate_leadership(
  joint_fit_surface,
  leadership_limits = range(-3, 1.2)
)
p_leadership
ggsave("outputs/figure_2a.png", p_leadership, width = 8, height = 6)



conflict_leadership_surface = plot_conflict_leadership_surface(
  joint_fit_surface,
  month_tick_step = 6,
  show_zero_contour = FALSE
)
ggsave("outputs/figure_2b.png", conflict_leadership_surface, width = 8, height = 6)


####
#4) numbers reported in the paper and supplement
dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

#teachers with recorded fatalities in their raion (after zeroing exposure beyond 12 months for 1-5 year tenure)
exposure_counts = imap_dfr(
  list(remote = exposure_matrix_remote, battles = exposure_matrix_battles, civilians = exposure_matrix_civilians),
  \(exposure_matrix, exposure) tibble(
    exposure,
    n_any_quarter = sum(rowSums(exposure_matrix > 0) > 0),
    share_any_quarter = n_any_quarter / nrow(exposure_matrix),
    n_months_1_3 = sum(exposure_matrix[, 1] > 0)
  )
)
exposure_counts

#lag weights of the three base models (Figure S1)
base_lag_weights = bind_rows(
  lag_weights(base_model_remote, by = "E_R", exposure = "remote"),
  lag_weights(base_model_battles, by = "E_B", exposure = "battles"),
  lag_weights(base_model_civilians, by = "E_C", exposure = "civilians")
)
base_lag_weights %>% print(n = Inf)
write_csv(base_lag_weights, "outputs/tables/base_lag_weights.csv")

#remote violence weights at +1 SD minus -1 SD of compassionate leadership
leadership_contrast = moderator_contrast(joint_fit_surface, by = "E_R", moderator = "M_CLi", values = c(-1, 1))
leadership_contrast %>% print(n = Inf)
write_csv(leadership_contrast, "outputs/tables/leadership_contrast.csv")

#Table 2: all fitted GAMs
all_models = list(
  "Base: remote violence" = base_model_remote,
  "Base: battles" = base_model_battles,
  "Base: violence against civilians" = base_model_civilians,
  "Instructional format dummies" = educ_model_dummies,
  "Face-to-face" = educ_model_face,
  "Mixed" = educ_model_mixed,
  "Format changed" = educ_model_changed,
  "Remote" = educ_model_exposure,
  "Pooled: compassionate leadership" = joint_fit_surface
)

table_2 = imap_dfr(all_models, \(fit, model) tidy_gam(fit) %>% mutate(model = model, .before = 1)) %>%
  filter(term != "s(school_id)")
table_2 %>% print(n = Inf, width = Inf)
write_csv(table_2, "outputs/tables/table_2.csv")
