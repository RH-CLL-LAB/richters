# This script provides various sensitivity analyses for the RT-project
# Author: Andreas Katsimigas
# Sys.Date() "2025-03-25"

source("/ngc/projects2/dalyca_r/clean_r/load_dalycare_package.R")
source('/ngc/projects2/dalyca_r/andkat_r/Functions/AK_functions.R')

# BLOOD = c('#C41130', '#135284', '#36B44B', '#5C256B', '#F7901E', '#29ABE2')

library(ggpubr)
library(survminer)
library(ggplot2)
library(scales)
library(ggsurvfit)
library(survival)
library(gridExtra)
library(grid)
library(patchwork)
palette(BLOOD)
library(table1)
library(arrow)
library(glue)
library(htmltools)



# Load cleaned data
RT_clean4 <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_clean4.rds')
RT_treat <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_treat.rds')

# Define function that arranges plots
arrange_KM_tile <- function(number, title = '', tile_size = 2){
  
  # Construct names
  KM1_name <- paste0('KM_TFS_sens', number)
  KM2_name <- paste0('KM_OS_sens', number)
  tile1_name <- paste0('tile_TFS_sens', number)
  tile2_name <- paste0('tile_OS_sens', number)
  

  
  # Extract objects 
  KM1 <- get(KM1_name, envir = .GlobalEnv)
  KM2 <- get(KM2_name, envir = .GlobalEnv)
  
  P1 <- KM1$plot
  P2 <- KM2$plot
  T1 <- KM1$table
  T2 <- KM2$table
  tile1 <- get(tile1_name, envir = .GlobalEnv)
  tile2 <-get(tile2_name, envir = .GlobalEnv)
  
  comb_plot <- ((P1 / T1 / tile1) + plot_layout(heights = c(5,1,tile_size)) | (P2 / T2 / tile2) + plot_layout(heights = c(5,1,tile_size))) +
    plot_layout(heights = c(5,1,tile_size)) +
    plot_annotation(
      title = title, 
      theme = theme(plot.title = element_text(size = 30, face = 'bold'))
    )
  
  return(comb_plot)
  
}

#### Cuminc sens 1: Cuminc with concomitant included ####

# Wrapper function
AK_cuminc <- function(df, color = 'red', title = NULL, xlab = 'x_axis', ylab = 'Cumulative incidence (%)', legendlab = NULL){
  
  # Sizes
  risk_size <- 18
  small <- 5
  medium <- 20
  big <- 22
  title_size <- 20
  
  # Plot
  plot <- df %>% 
    ggcuminc() +
    aes(color = color) +
    add_risktable(
      risktable_stats = 'n.risk',
      size = small,
      theme = theme_risktable_default(axis.text.y.size = risk_size)
    ) +
    scale_color_manual(
      name = legendlab,
      values = color,
      labels = NULL
    ) +
    labs(
      title = title,
      x = xlab,
      y = ylab,
    ) +
    theme_minimal() +
    theme(
      legend.position = 'none',
      axis.line = element_line(color = 'black'),
      axis.ticks = element_line(color = 'black'),
      axis.title.x = element_text(size = big),
      axis.title.y = element_text(size = big),
      axis.text.x = element_text(size = medium),
      axis.text.y = element_text(size = medium),
      plot.title = element_text(size = title_size)
    )
  
  
  return(plot)
  
  
  
}

# CLL patients only
CLL_all <- RT_clean4 %>% 
  filter(diagnosis %in% c('CLL', 'SLL'))  


# All CLL patients
cuminc_sens_all <- tidycmprsk::cuminc(Surv(time_death_RT_fu, RT_comp) ~ 1, CLL_all)
cuminc_sens_all # the cum incs at 5 and 10 years (look under failure type '1' and estimate)

# Plot
plot_cuminc_sens_all <- cuminc_sens_all %>% 
  AK_cuminc(
    color = BLOOD[1], 
    title = 'A) All patients with CLL', 
    xlab = 'Time from CLL diagnosis (years)', ylab = 'Cumulative incidence of DLBCL-RT (%)', legendlab = 'All patients with CLL') +
  scale_x_continuous(
    limits = c(-0.085,20),
    breaks = seq(0, 20, by = 2)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.02),
    limits = c(0,0.12),
    labels = percent_format(accuracy = 1))

# Censored upon CLL treatment
cuminc_sens_untreated <- tidycmprsk::cuminc(Surv(time_CLL_treatment_RT_fu_death, event_cuminc_censor_treatment) ~ 1, CLL_all)
cuminc_sens_untreated 

# Plot
plot_cuminc_sens_untreated <- cuminc_sens_untreated %>% 
  AK_cuminc(
    color = BLOOD[2],
    title = 'B) TN-CLL',
    xlab = 'Time from CLL diagnosis (years)',
    ylab = 'Cumulative incidence of DLBCL-RT (%)'
  ) +
  scale_x_continuous(
    limits = c(-0.085,20),
    breaks = seq(0, 20, by = 2)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.02),
    limits = c(0,0.12),
    labels = percent_format(accuracy = 1)) 


plot_cuminc_sens_all <- ggsurvfit_build(plot_cuminc_sens_all) + plot_layout(heights = c(0.7, 0.1))
plot_cuminc_sens_untreated <- ggsurvfit_build(plot_cuminc_sens_untreated) + plot_layout(heights = c(0.7, 0.1))

cuminc_sens_1 <- list(
  plot_cuminc_sens_all,
  plot_cuminc_sens_untreated
) %>%
  wrap_plots() +
  plot_annotation(
    title = 'Supplemental Figure S4: Cumulative incidence of DLBCL-RT incl. concomitant disease',
    theme = theme(
      plot.title = element_text(size = 20, face = 'bold')
    )
  )

cuminc_sens_1

ggsave(filename = "cuminc_sens.svg", plot = cuminc_sens_1, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height =32, width =60, units = "cm", dpi = 300, device = "svg")





#### KM sens 1: Only those with RKKP-data ####

# LYFO data
list_LYFO <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/medicine data/data/output tables/table_treatment_clean_2025_10_16.parquet') %>% 
  filter(
    source == 'LYFO', dx_code == 'DC833', line_source == 1,
    patientid %in% RT_clean4$patientid
  ) %>% 
  collect() %>% 
  pull(patientid)

LYFO_data <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/medicine data/data/output tables/table_treatment_clean_2025_10_16.parquet') %>% 
  filter(
    patientid %in% list_LYFO,
    source == 'LYFO'
    ) %>% 
  select(patientid, date_start, line_source) %>% 
  collect()

LYFO_data2 <- LYFO_data %>% 
  left_join(
    RT_clean4 %>% select(patientid, date_lymphoma, date_death_fu),
    by = 'patientid',
    relationship = 'many-to-many'
  ) %>% 
  filter(
    date_start > date_lymphoma - days(7),
    date_start <= date_death_fu,
    date_lymphoma >= '2008-01-01'
  ) %>%
  arrange(patientid, date_start, line_source) %>% 
  group_by(patientid, line_source) %>% 
  slice(1) %>% 
  ungroup() %>% 
  mutate(
    line = paste0('date_', line_source, 'line')
  ) %>% 
  pivot_wider(
    id_cols = patientid,
    names_from = line, 
    values_from = date_start
  ) %>% 
  filter(!is.na(date_1line))


# DCLLR data
list_DCLLR <- RT_clean4 %>% filter(DCLLR == 1, RT == 1) %>% pull(patientid)

DCLLR_data <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/medicine data/data/output tables/table_treatment_clean_2025_10_16.parquet') %>% 
  filter(
    patientid %in% list_DCLLR,
    source == 'DCLLR'
  ) %>% 
  select(patientid, date_start) %>% 
  collect()


DCLLR_data2 <- DCLLR_data %>% 
  left_join(
    RT_clean4 %>% select(patientid, date_CLL, date_lymphoma, date_death_fu),
    by = 'patientid',
    relationship = 'many-to-many'
  ) %>%
  filter(
    date_start < date_lymphoma - days(7),
    date_start <= date_death_fu,
    date_start >= date_CLL
    ) %>% 
  arrange(patientid, date_start) %>% 
  group_by(patientid) %>% 
  slice(1) %>% 
  ungroup() %>% 
  transmute(
    patientid, date_CLL_treatment = date_start
  )



RKKP_cohort <- RT_clean4 %>% 
  filter(
    diagnosis == 'DLBCL' |
    (RT == 1 & DCLLR == 1)
  ) %>% 
  select(patientid, date_CLL, date_RT, diagnosis, status, date_death_fu) %>% 
  left_join(
    LYFO_data2,
    by = 'patientid'
  ) %>%
  left_join(
    DCLLR_data2, 
    by = 'patientid'
  ) 

RKKP_cohort2 <- RKKP_cohort %>% 
  mutate(
    group2_rename = case_when(
      diagnosis == 'DLBCL' ~ 'dnDLBCL',
      diagnosis %in% c('CLL', 'SLL') & is.na(date_CLL_treatment) ~ 'RT:TN-CLL',
      diagnosis %in% c('CLL', 'SLL') & !is.na(date_CLL_treatment) ~ 'RT:TE-CLL',
      T ~ NA
    ),
    group2_rename = factor(group2_rename, levels = c('dnDLBCL', 'RT:TN-CLL','RT:TE-CLL'))
  ) %>% 
  mutate(
    days_CLL_RT = abs(diff_days(date_CLL, date_RT)),
    group3_rename = case_when(
      diagnosis == 'DLBCL' ~ 'dnDLBCL',
      diagnosis %in% c('CLL', 'SLL') & is.na(date_CLL_treatment) & days_CLL_RT > 30  ~ 'RT:TN-CLL',
      diagnosis %in% c('CLL', 'SLL') & is.na(date_CLL_treatment) & days_CLL_RT <= 30  ~ 'RT:CLL-concurrent',
      diagnosis %in% c('CLL', 'SLL') & !is.na(date_CLL_treatment) ~ 'RT:TE-CLL',
    ),
    group3_rename = factor(group3_rename, levels = c('dnDLBCL', 'RT:TN-CLL', 'RT:TE-CLL', 'RT:CLL-concurrent'))
  ) %>% 
  mutate(
    event_TFS = if_else(!is.na(date_2line) | status == 1, 1, 0),
    time_TFS = if_else(!is.na(date_2line), diff_years(date_1line, date_2line), diff_years(date_1line, date_death_fu)),
    event_OS = status, 
    time_OS = diff_years(date_1line, date_death_fu)
  )

RKKP_treat <- RKKP_cohort2 %>% 
  filter(!is.na(date_1line))
  
# Used for validation
write_parquet(RKKP_cohort2, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/RKKP_validation.parquet')



# TFS
fit_KM_TFS_sens1 <- survfit(Surv(time_TFS, event_TFS) ~ group2_rename, RKKP_treat)
KM_TFS_sens1 <- KM_AK(
  RKKP_treat, fit_KM_TFS_sens1,
  title = 'A) Treatment-free survival',
  legend_labs = c("dnDLBCL","RT:TN-CLL", "RT:TE-CLL"),
  ylab = 'Probability of survival', xlab = 'Time from first-line treatment (years)', legend = 'none',
  palette = c(BLOOD[1], BLOOD[2], BLOOD[3])
)      

# Tile
tile_TFS_sens1 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_TFS, event_TFS) ~ group2_rename, 
                                                              RKKP_treat, p.adjust.method = 'none'),
                                            palette = c(1,2,3),
                                            position = 'LL')


# OS
fit_KM_OS_sens1 <- survfit(Surv(time_OS, event_OS) ~ group2_rename, RKKP_treat)
KM_OS_sens1 <- KM_AK(
  RKKP_treat, fit_KM_OS_sens1,
  title = 'B) Overall survival',
  legend_labs = c("dnDLBCL","RT:TN-CLL", "RT:TE-CLL"),
  ylab = 'Probability of survival', xlab = 'Time from first-line treatment (years)', legend = 'right',
  palette = c(BLOOD[1], BLOOD[2], BLOOD[3])
)      




# Tile (OS)
tile_OS_sens1 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_OS, event_OS) ~ group2_rename, 
                                                              RKKP_treat, p.adjust.method = 'none'),
                                            palette = c(1,2,3),
                                            position = 'LL')


KM_sens1 <- arrange_KM_tile(number = '1', title = 'Supplemental Figure S12: Treatment-free survival and overall survival restricted to patients available in RKKP')

# # Combined plots
# KM_sens1 <- KM_OS_sens1$plot / KM_OS_sens1$table / tile_OS_sens1 +
#   plot_layout(heights = c(4,1.5,3)) +
#   plot_annotation(
#     title = 'Supplemental Figure S2: Overall survival restricted to patients available in RKKP', 
#     theme = theme(plot.title = element_text(size = 30, face = 'bold'))
#   )


# Print plots
ggsave(filename = "KM_sens1.svg", plot = KM_sens1, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height =32, width =62, units = "cm", dpi = 300, device = "svg")


# TFS and OS
# TFS
# fit_KM_TFS_sens1 <- survfit(Surv(time_TFS, event_TFS) ~ group2_rename, RKKP_treat)
# KM_TFS_sens1 <- KM_AK(
#   RKKP_treat, fit_KM_TFS_sens1,
#   title = 'A) Treatment-free survival', legend_labs = c("dnDLBCL","RT:TN-CLL", "RT:TE-CLL"),
#   ylab = 'Probability of survival w/o 2nd line', xlab = 'Time from first-line treatment (years)', legend = 'none',
#   palette = c(BLOOD[1], BLOOD[2], BLOOD[3])
# )      
# 
# # Tile (TFS)
# tile_TFS_sens1 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_TFS, event_TFS) ~ group2_rename, 
#                                                                RKKP_treat, p.adjust.method = 'none'),
#                                              palette = c(1,2,3),
#                                              position = 'LL')


# KM_sens1 <- arrange_KM_tile(number = '1', title = 'Supplemental Figure S2: Treatment-free survival and overall survival restricted to RKKP')
# 
# Print plots
# ggsave(filename = "KM_sens1.svg", plot = KM_sens1, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height =32, width =62, units = "cm", dpi = 300, device = "svg")



#### KM sens 2: SP subpopulation ####

# Defining subcohort (SP-era): Region H or Sjælland, with CLL/DLBCL diagnosis after 2016/2017?
region_data <- read_csv('/ngc/projects2/dalyca_r/andkat_r/medicine data/data/loaded data/patients_first_region.csv')
list_region_h_sj <- region_data %>% 
  filter(region_id %in% c('Region Hovedstaden', 'Region Sjælland')) %>% 
  mutate(patientid = as.character(id)) %>% 
  pull(patientid)

list_SP <- RT_clean4 %>% 
  filter(
    RT == 1 | diagnosis == 'DLBCL',
    patientid %in% list_region_h_sj,
    date_CLL > '2016-01-01' | (diagnosis == 'DLBCL' & date_lymphoma > '2016-01-01')
  ) %>% 
  pull(patientid)


# CLL treatment
AT_table_SP_CLL <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/RT/Data/CLL_treatment_long.parquet') %>% 
  filter(patientid %in% list_SP) %>% 
  collect() %>% 
  group_by(patientid) %>% 
  slice(1) %>% 
  ungroup() %>% 
  select(patientid, date_CLL_1line)

AT_table_SP_CLL %>% 
  nrow_npatients()

# RT/dnDLBCL treatment
AT_table_SP_RT <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/RT/Data/treatment_DLBCL_long.parquet') %>% 
  filter(patientid %in% list_SP) %>% 
  filter(!is.na(line)) %>% 
  collect() %>% 
  select(patientid, line, date_start) %>% 
  mutate(
    line = paste0('date_', line, 'line')
  ) %>% 
  arrange(patientid, line, date_start) %>% 
  group_by(patientid, line) %>% 
  slice(1) %>% 
  ungroup() %>% 
  pivot_wider(
    id_cols = patientid,
    names_from = line,
    values_from = date_start
  )

# Cohort
SP_cohort <- RT_clean4 %>% 
  select(patientid, status, diagnosis, RT, date_CLL, date_RT, date_death_fu) %>% 
  left_join(
    AT_table_SP_CLL, 
    by = 'patientid'
  ) %>% 
  left_join(
    AT_table_SP_RT,
    by = 'patientid'
  ) %>% 
  mutate(
    event_TFS = if_else(!is.na(date_2line) | status == 1, 1, 0),
    event_OS = status,
    time_TFS = if_else(!is.na(date_2line), diff_years(date_1line, date_2line), diff_years(date_1line, date_death_fu)),
    time_OS = diff_years(date_1line, date_death_fu),
    group2_rename = case_when(
      diagnosis == 'DLBCL' ~ 'dnDLBCL',
      RT == 1 & is.na(date_CLL_1line) ~ 'RT:TN-CLL',
      RT == 1 & !is.na(date_CLL_1line) ~ 'RT:TE-CLL',
    ),
    group2_rename = factor(group2_rename, levels = c('dnDLBCL', 'RT:TN-CLL', 'RT:TE-CLL'))
  ) %>% 
  mutate(
    days_CLL_RT = abs(diff_days(date_CLL, date_RT)),
    group3_rename = case_when(
      diagnosis == 'DLBCL' ~ 'dnDLBCL',
      RT == 1 & is.na(date_CLL_1line) & days_CLL_RT > 30  ~ 'RT:TN-CLL',
      RT == 1 & is.na(date_CLL_1line) & days_CLL_RT <= 30  ~ 'RT:CLL-concurrent',
      RT == 1 & !is.na(date_CLL_1line) ~ 'RT:TE-CLL',
    ),
    group3_rename = factor(group3_rename, levels = c('dnDLBCL', 'RT:TN-CLL', 'RT:TE-CLL', 'RT:CLL-concurrent'))
  ) %>% 
  filter(
    RT == 1 | diagnosis == 'DLBCL'
  )

## Analysis
# TFS
fit_TFS_sens2 <- survfit(Surv(time_TFS, event_TFS) ~ group2_rename, SP_cohort)
KM_TFS_sens2 <- KM_AK(
  SP_cohort, fit_TFS_sens2,
  xlim = c(0,6),
  title = "A) Treatment-free survival", legend_labs = c('dnDLBCL','RT:TN-CLL', 'RT:TE-CLL'), 
  ylab = ("Probability of survival"), xlab = "Time from first-line treatment (years)", legend = 'none',
  palette = c(BLOOD[1],BLOOD[2],BLOOD[3]),
)

# OS
fit_OS_sens2 <- survfit(Surv(time_OS, event_OS) ~ group2_rename, SP_cohort)
KM_OS_sens2 <- KM_AK(
  SP_cohort, fit_OS_sens2,
  xlim = c(0,6),
  title = "B) Overall survival", legend_labs = c('dnDLBCL','RT:TN-CLL', 'RT:TE-CLL'), 
  ylab = ("Probability of survival"), xlab = "Time from first-line treatment (years)", legend = 'right',
  palette = c(BLOOD[1],BLOOD[2],BLOOD[3]),
)


# Tile (TFS)
tile_TFS_sens2 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_TFS, event_TFS) ~ group2_rename, 
                                                               SP_cohort, p.adjust.method = 'none'),
                                             palette = c(1,2,3),
                                             position = 'LL')

# Tile (OS)
tile_OS_sens2 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_OS, event_OS) ~ group2_rename, 
                                                              SP_cohort, p.adjust.method = 'none'),
                                            palette = c(1,2,3),
                                            position = 'LL')

KM_sens2 <- arrange_KM_tile(number = '2', title = 'Supplemental Figure S13: Treatment-free survival and overall survival restricted to patients available in EHR')

# Export
ggsave(filename = "KM_sens2.svg", plot = KM_sens2, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height =32, width =62, units = "cm", dpi = 300, device = "svg")

#### KM sens 3: RT patients from DANRICHT and dnDLBCL from this cohort ####
# Loads cleaned danricht
DR_clean <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/RT/Data/danricht_clean.parquet') %>% 
  filter(!is.na(date_1line_DR)) %>% 
  # select(-date_CLL_DR, -date_CLL_1line_DR, -RT_type_DR) %>% 
  collect() 


# Creates statistical variables
DR_sens <- DR_clean %>%
  left_join(
    RT_clean4 %>% select(patientid, RT),
    by = 'patientid'
    ) %>% 
  filter(RT == 1) %>% 
  dplyr::rename(
    group2_RT_denovo = group2_RT_denovo_DR,
    status = status_DR
  ) %>% 
  mutate(
    death_fu_2line = case_when(
      status == 1 | !is.na(date_2line_DR) ~ 1,
      T ~ 0
    ),
    # date_death_fu_DR = if_else(status == 1, date_death_DR, date_last_fu_DR),
    date_2line_death_fu = if_else(!is.na(date_2line_DR), date_2line_DR, date_death_fu_DR),
    time_dx_OS = diff_years(date_RT_DR, date_death_fu_DR),
    time_OS = diff_years(date_1line_DR, date_death_fu_DR),
    time_TFS = diff_years(date_1line_DR, date_2line_death_fu)
  )

# Finds relvant patients in the dalycare cohort and truncates
date_truncation_DR <- as.Date('2018-03-29')

dnDLBCL_sens <- RT_clean4 %>% 
  # Filtering
  filter(diagnosis == 'DLBCL') %>% 
  filter(date_denovo >= '2008-01-01', date_denovo  < '2018-03-29') %>% 
  filter(treatment_1line == 1) %>% 
  select(patientid, date_death_fu, status, treatment_2line, date_1line, date_2line, group2_RT_denovo) %>% 
  # Truncation and variables for survival analysis
  mutate(
    date_1line = if_else(date_1line > date_truncation_DR, NA, date_1line)
  ) %>% 
  filter(!is.na(date_1line)) %>% 
  mutate(
    status = if_else(date_death_fu > date_truncation_DR, 0, status), # OS event
    date_death_fu = if_else(date_death_fu > date_truncation_DR, date_truncation_DR, date_death_fu),
    treatment_2line = if_else(date_2line > date_death_fu | is.na(date_2line), 0, treatment_2line),
    death_fu_2line = if_else(status == 1 | treatment_2line == 1, 1, 0), # TFS event
    date_death_fu_2line = if_else(treatment_2line == 1, date_2line, date_death_fu),
    time_TFS = diff_years(date_1line, date_death_fu_2line),
    time_OS = diff_years(date_1line, date_death_fu)
  )  


# Binds to one df
comb_sens <- bind_rows(DR_sens, dnDLBCL_sens) %>% 
  mutate(
    group2_RT_denovo = factor(group2_RT_denovo, levels = c('dnDLBCL', 'RT-U', 'RT-T')),
    group2_rename = case_when(
      group2_RT_denovo == 'dnDLBCL' ~ 'dnDLBCL',
      group2_RT_denovo == 'RT-U' ~ 'RT:TN-CLL',
      group2_RT_denovo == 'RT-T' ~ 'RT:TE-CLL',
    ),
    group2_rename = factor(group2_rename, levels = c('dnDLBCL', 'RT:TN-CLL', 'RT:TE-CLL'))
  ) %>% 
  mutate(
    days_CLL_RT = abs(diff_days(date_CLL_DR, date_RT_DR)),
    group3_rename = case_when(
      group2_rename == 'dnDLBCL' ~ 'dnDLBCL',
      group2_rename == 'RT:TN-CLL' & days_CLL_RT > 30  ~ 'RT:TN-CLL',
      group2_rename == 'RT:TN-CLL' & days_CLL_RT <= 30  ~ 'RT:CLL-concurrent',
      group2_rename == 'RT:TE-CLL' ~ 'RT:TE-CLL',
    ),
    group3_rename = factor(group3_rename, levels = c('dnDLBCL', 'RT:TN-CLL', 'RT:TE-CLL', 'RT:CLL-concurrent'))
  )


# TFS
fit_TFS_sens3 <- survfit(Surv(time_TFS, death_fu_2line) ~ group2_RT_denovo, comb_sens)
KM_TFS_sens3 <- KM_AK(
  comb_sens, fit_TFS_sens3,
  title = 'A) Treatment-free survival', legend_labs = c('dnDLBCL', 'RT:TN-CLL', 'RT:TE-CLL'),
  ylab = 'Probability of survival w/o 2nd line', xlab = 'Time from first-line treatment (years)', legend = 'none',
  palette = c(BLOOD[1], BLOOD[2], BLOOD[3])
)


# OS
fit_OS_sens3 <- survfit(Surv(time_OS, status) ~ group2_RT_denovo, comb_sens)
KM_OS_sens3 <- KM_AK(
  comb_sens, fit_OS_sens3,
  title = 'B) Overall survival survival', legend_labs = c('dnDLBCL', 'RT:TN-CLL', 'RT:TE-CLL'),
  ylab = 'Probability of survival', xlab = 'Time from first-line treatment (years)', legend = 'right',
  palette = c(BLOOD[1], BLOOD[2], BLOOD[3])
)

# tile (TFS)
tile_TFS_sens3 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_TFS, death_fu_2line) ~ group2_rename, comb_sens, p.adjust.method = 'none'),
                                              palette = c(1,2,3),
                                              position = 'LL')



# Tile (OS)
tile_OS_sens3 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_OS, status) ~ group2_rename, comb_sens, p.adjust.method = 'none'),
                                             palette = c(1,2,3),
                                             position = 'LL')

# Combined plots
KM_sens3 <- arrange_KM_tile(number = '3', title = 'Supplemental Figure S11: Treatment-free survival and overall survival based on DALY-CARE and DANRICHT')

# Print plots
ggsave(filename = "KM_sens3.svg", plot = KM_sens3, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height =32, width =62, units = "cm", dpi = 300, device = "svg")

#### High validity cohort ####

# Validates the high validity cohorts:
RKKP_treat_hv_val <- RKKP_treat %>% 
  filter(!is.na(date_1line)) %>%
  select(patientid, group2_rename_RKKP = group2_rename, date_1line)

SP_cohort_hv_val <- SP_cohort %>% 
  filter(!is.na(date_1line)) %>%
  select(patientid, group2_rename_SP = group2_rename, date_1line)
  
comb_sens_hv_val <- comb_sens %>% 
  select(patientid, group2_rename_DR = group2_rename, date_1line)


hv_validity_val <- RT_clean4 %>% 
  select(patientid, diagnosis, status, date_death_fu) %>% 
  left_join(
    RKKP_treat_hv_val,
    by = 'patientid'
  ) %>% 
  left_join(
    SP_cohort_hv_val,
    by = 'patientid'
  ) %>% 
  left_join(
    comb_sens_hv_val,
    by = 'patientid'
  ) %>% 
  filter(
    !is.na(group2_rename_RKKP) | !is.na(group2_rename_SP) | !is.na(group2_rename_DR)
    )

# Results
hv_validity_val %>% 
  filter(diagnosis != 'DLBCL') %>% 
  count(group2_rename_RKKP, group2_rename_SP, group2_rename_DR)


# Creating a pooled cohort (neede for main figure 3)
RKKP_treat_hv <- RKKP_treat %>% 
  filter(!is.na(date_1line)) %>% 
  select(patientid, event_OS, event_TFS, time_OS, time_TFS, group2_rename, date_1line) %>% 
  mutate(source = 'RKKP')

SP_cohort_hv <- SP_cohort %>% 
  filter(!is.na(date_1line)) %>% 
  select(patientid, event_OS, event_TFS, time_OS, time_TFS, group2_rename, date_1line) %>% 
  mutate(source = 'SP')

comb_sens_hv <- comb_sens %>% 
  filter(group2_rename != 'dnDLBCL') %>%
  select(patientid, event_OS = status, event_TFS = death_fu_2line, time_OS, time_TFS, group2_rename, date_1line) %>% 
  mutate(source = 'DR')


hv_cohort <- bind_rows(
  RKKP_treat_hv, comb_sens_hv, SP_cohort_hv
  ) %>%  
  mutate(
    source = factor(source, levels = c('DR', 'RKKP', 'SP')) # Lists the hierarchy
  ) %>%
  group_by(patientid) %>%
  arrange(patientid, source) %>%
  slice(1) %>% 
  ungroup() %>% 
  arrange(patientid) %>% 
  left_join(RT_clean4 %>% select(patientid, age_lymphoma, sex), by = 'patientid')

# Write file for 03_RT_results (main figure 3: KM)
write_parquet(hv_cohort, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/high_validity_cohort.parquet')


#### KM sens 4: Concomitant CLL and RT are their own group ####
# Definition of subgroup
RT_treat %>% count(group3_RT_denovo)

RT_sens4 <- RT_clean4 %>%
  filter(RT == 1 | diagnosis == 'DLBCL') %>% 
  filter(treatment_1line == 1)

fit_TFS_sens4 <- survfit(Surv(time_1line_2line_death_fu, death_fu_2line) ~ group3_RT_denovo, RT_sens4)
KM_TFS_sens4 <- KM_AK(
  RT_sens4 %>% filter(treatment_1line == 1), fit_TFS_sens4,
  title = 'A) Treatment-free survival', legend_labs = c('dnDLBCL', 'RT:TN-CLL', 'RT:TE-CLL', 'Concomitant CLL/RT'),
  xlab = 'Time from first-line treatment (years)', ylab = 'Probability of survival w/o 2nd line', legend = 'none',
  palette = c(BLOOD[1], BLOOD[2], BLOOD[3], BLOOD[4])
)



# KM OS
fit_OS_sens4 <- survfit(Surv(time_treatment_death_fu, status) ~ group3_RT_denovo, RT_sens4)
KM_OS_sens4 <- KM_AK(
  RT_sens4 %>% filter(treatment_1line == 1), fit_OS_sens4,
  title = 'B) Overall survival', legend_labs = c('dnDLBCL', 'RT:TN-CLL', 'RT:TE-CLL', 'Concomitant CLL/RT'),
  ylab = ("Probability of survival"), xlab = "Time from first-line treatment (years)", legend = 'right',
  palette = c(BLOOD[1], BLOOD[2], BLOOD[3], BLOOD[4])
)


# Tile (TFS)
tile_TFS_sens4 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_1line_2line_death_fu, death_fu_2line) ~ group3_RT_denovo, 
                                                           RT_sens4, p.adjust.method = 'none'),
                                         palette = c(1,2,3,4),
                                         size = 4.5,
                                         position = 'LL')


# Tile (OS)
tile_OS_sens4 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_treatment_death_fu, status) ~ group3_RT_denovo, 
                                                          RT_sens4, p.adjust.method = 'none'),
                                        palette = c(1,2,3,4),
                                        size = 4.5,
                                        position = 'LL')

# Combine plots
KM_sens4 <- arrange_KM_tile(number = '4', title = 'Supplemental Figure S5: Treatment-free survival and overall survival, with concomitant disease in their own group')

# Export
ggsave(filename = "KM_sens4.svg", plot = KM_sens4, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height =32, width =62, units = "cm", dpi = 300, device = "svg")


#### KM sens 5: Only patients treated with CHOP-like treatment ####

# Definition of subgroup
RT_sens5 <- RT_clean4 %>%
  filter(RT == 1 | diagnosis == 'DLBCL') %>% 
  filter(
    grepl('chop|choep|maxichop', regimen_1line), 
    grepl('cd20 antibody', regimen_1line)
  )

RT_sens5 %>% count(group2_rename)

fit_TFS_sens5 <- survfit(Surv(time_1line_2line_death_fu, death_fu_2line) ~ group2_RT_denovo, RT_sens5 %>% filter(treatment_1line == 1))
KM_TFS_sens5 <- KM_AK(
  RT_sens5 %>% filter(treatment_1line == 1), fit_TFS_sens5,
  title = "A) Treatment-free survival", legend_labs = c('dnDLBCL','RT:TN-CLL', 'RT:TE-CLL'),
  ylab = "Probability of survival w/o 2nd line", xlab = "Time from first-line treatment (years)", legend = 'none',
  palette = c(BLOOD[1],BLOOD[2],BLOOD[3])
) 


# KM OS
fit_OS_sens5 <- survfit(Surv(time_treatment_death_fu, status) ~ group2_RT_denovo, RT_sens5 %>% filter(treatment_1line == 1))
KM_OS_sens5 <- KM_AK(
  RT_sens5 %>% filter(treatment_1line == 1), fit_OS_sens5,
  title = "B) Overall survival", legend_labs = c('dnDLBCL','RT:TN-CLL', 'RT:TE-CLL'),
  ylab = "Probability of survival",  xlab = "Time from first-line treatment (years)", legend = 'right',
  palette = c(BLOOD[1],BLOOD[2],BLOOD[3])
)



# Tile (TFS)
tile_TFS_sens5 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_1line_2line_death_fu, death_fu_2line) ~ group2_rename, 
                                                               RT_sens5 %>% filter(treatment_1line == 1), p.adjust.method = 'none'),
                                             palette = c(1,2,3),
                                             position = 'LL')



# Tile (OS)
tile_OS_sens5 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_treatment_death_fu, status) ~ group2_rename, 
                                                              RT_sens5 %>% filter(treatment_1line == 1), p.adjust.method = 'none'),
                                            palette = c(1,2,3),
                                            position = 'LL')

# Combine plots
KM_sens5 <- arrange_KM_tile(number = '5', title = 'Supplemental Figure S6: Treatment-free survival and overall survival, \nrestricted to patients treated with R-CHOP-like therapy')

# Export
ggsave(filename = "KM_sens5.svg", plot = KM_sens5, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height =32, width =62, units = "cm", dpi = 300, device = "svg")


#### KM sens 6: Remove suspected MBL #### 
# This analysis aims to exclude all patients with suspected MBL (meaning lymphocytes + smudge + blasts < 5 x 10⁹ /L)

# Loads labbs for all patients with CLL/SLL 
list_CLL <- RT_clean4 %>% filter(diagnosis %in% c('CLL', 'SLL')) %>% pull(patientid)
load_dataset('laboratorymeasurements', value = list_CLL, column = "patientid")



# NPU codes that should be counted
list_lab_lymph <- c(
  'NPU02636', 'NPU21819', # lymphocytes
  'NPU03972', # blasts
  'NPU18901', # leukoblasts?
  'NPU17597' # smudge cells/ nøgne kerner
)

# Extracts dates for CLL and RT/end of follow up used to exclude measurements later
CLL_date_lab <- RT_clean4 %>% 
  filter(diagnosis %in% c('CLL', 'SLL')) %>% 
  select(patientid, date_CLL, date_death_fu_RT)

# Main chunk: Filters relevant measurements, cleans the values column, calculates a total_count for each blood draw,
# finds the maximum total_count for each patient and assigns 1: MBL, 0: CLL/SLL based on if the total_count is <5 or >=5 x 10⁹/L
lab_lymph <- laboratorymeasurements_subset %>% 
  # Filters relevant analyses codes
  filter(analysiscode %in% list_lab_lymph) %>%
  # Filters relevant analysis dates (between CLL diagnosis and RT or end of follow up)
  left_join(
    CLL_date_lab,
    by = 'patientid',
    relationship= 'many-to-many'
  ) %>% 
  filter(
    samplingdate >= date_CLL,
    samplingdate < date_death_fu_RT
  ) %>% 
  # Adds corresponding analysis names to NPU codes
  mutate(
    name = case_when(
      analysiscode %in% c('NPU02636', 'NPU21819')  ~ 'lymphocytes',
      analysiscode == 'NPU03972' ~ 'blasts', # blasts
      analysiscode == 'NPU18901' ~ 'leukoblasts', # leukoblasts?
      analysiscode == 'NPU17597' ~ 'smudge' # smudge cells/ nøgne kerner
    ),
    # Cleans value
    value = gsub('[A-Za-z]', '', value),
    value = gsub('=|<|>|Æ|æ|Ø|ø|Å|å| |^\\.|\\.$', '', value),
    value = gsub(',', '\\.', value),
    value = if_else(value == '', NA_character_, value),
    value = as.integer(value)
  ) %>% 
  filter(!is.na(value)) %>% 
  select(patientid, date = samplingdate, time = samplingtime, name, value, date_CLL) %>% 
  # Picks the maximum value for each measurement if multiples exist
  group_by(patientid, date, time, name) %>% 
  mutate(
    value = max(value)
  ) %>% 
  ungroup() %>% 
  distinct() %>% 
  # Calculates the total count
  group_by(patientid, date, time) %>% 
  mutate(
    total_count = sum(value, na.rm = T)
  ) %>% 
  # Picks the highest count for each patient
  group_by(patientid) %>% 
  slice_max(total_count, n = 1, with_ties = F) %>% 
  ungroup() %>% 
  transmute(
    patientid, 
    total_count,
    MBL = if_else(total_count < 5, 1, 0)
  )


lab_lymph %>% 
  count(MBL)

RT_treat %>% count(diagnosis)


# Number of potential MBL cases per group
RT_treat %>% 
  left_join(
    lab_lymph, 
    by = 'patientid'
  ) %>%  
  filter(diagnosis %in% c('SLL', 'CLL')) %>% 
  count(group2_rename, MBL) %>% 
  mutate(
    MBL = as.character(MBL),
    MBL = case_when(
      is.na(MBL) ~ 'Missing',
      MBL == '1' ~ '< 5 x 10⁹',
      MBL == '0' ~ '\u2265 5 x 10⁹',
      T ~ NA
    )
  ) %>% 
  dplyr::rename(`Lymphocyte count` = MBL) %>% 
  pivot_wider(
    names_from = 'group2_rename',
    values_from = 'n')


#
RT_MBL_ex <- RT_treat %>% 
  left_join(
    lab_lymph, 
    by = 'patientid'
  ) %>%  
  # filter(RT == 1, is.na(MBL)) %>% 
  # count(group2_RT_denovo)
  filter(MBL == 0 | diagnosis == 'DLBCL')


# The much lower number of patients is due to a large number of patients without data available
RT_MBL_ex %>% count(group2_RT_denovo)

# TFS
fit_TFS_sens6 <- survfit(Surv(time_1line_2line_death_fu, death_fu_2line) ~ group2_RT_denovo, RT_MBL_ex)
KM_TFS_sens6 <- KM_AK(
  RT_MBL_ex, fit_TFS_sens6,
  title = "A) Treatment-free survival", legend_labs = c("dnDLBCL","RT:TN-CLL", "RT:TE-CLL"),
  palette = c(BLOOD[1],BLOOD[2],BLOOD[3]),
  ylab = "Probability of survival w/o 2nd line", xlab = "Time from first-line treatment (years)", legend = 'none'
)

#KM OS (from 1line)
fit_OS_sens6 <- survfit(Surv(time_treatment_death_fu, status) ~ group2_RT_denovo, RT_MBL_ex)
KM_OS_sens6 <- KM_AK(
  RT_MBL_ex, fit_OS_sens6,
  title = "B) Overall survival",
  legend_labs = c("dnDLBCL","RT:TN-CLL", "RT:TE-CLL"),
  palette = c(BLOOD[1],BLOOD[2],BLOOD[3]),
  ylab = ("Probability of survival"),  xlab = "Time from first-line treatment (years)", legend = 'right'
)


# Tile (TFS)
tile_TFS_sens6 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_1line_2line_death_fu, death_fu_2line) ~ group2_rename, 
                                                               RT_MBL_ex, p.adjust.method = 'none'),
                                             palette = c(1,2,3),
                                             position = 'LL')

# Tile (OS)
tile_OS_sens6 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_treatment_death_fu, status) ~ group2_rename, 
                                                              RT_MBL_ex, p.adjust.method = 'none'),
                                            palette = c(1,2,3),
                                            position = 'LL')


# Combine plots
KM_sens6 <- arrange_KM_tile(number = '6', title =  'Supplemental Figure S9: Treatment-free survival and overall survival, \nrestricting the analysis to patients with proven lymphocytosis')



# Export
ggsave(filename = "KM_sens6.svg", plot = KM_sens6, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height =32, width =62, units = "cm", dpi = 300, device = "svg")


#### KM sens 7: Exclude RT-patients with indolent lymphoma before RT #### 

# Load diagnoses
first_hem_diagnosis <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/RT/Data/first_hem_diagnosis.parquet') %>% collect()

RT_sens7 <- RT_treat %>% 
  left_join(
    first_hem_diagnosis, 
    by = 'patientid'
  ) %>%
  filter(dx_first_hem == 'DLBCL' | is.na(dx_first_hem))


fit_TFS_sens7 <- survfit(Surv(time_1line_2line_death_fu, death_fu_2line) ~ group2_rename, RT_sens7)
KM_TFS_sens7 <- KM_AK(
  RT_sens7, fit_TFS_sens7,
  title = "A) Treatment-free survival",
  legend_labs = c("dnDLBCL","RT:TN-CLL", "RT:TE-CLL"), legend = 'none',
  palette = c(BLOOD[1],BLOOD[2],BLOOD[3]),
  ylab = "Probability of survival w/o 2nd line",
  xlab = "Time from first-line treatment (years)"
)


#KM OS
fit_OS_sens7 <- survfit(Surv(time_treatment_death_fu, status) ~ group2_rename, RT_sens7)
KM_OS_sens7 <- KM_AK(
  RT_sens7, fit_OS_sens7,
  title = "B) Overall survival",
  legend_labs = c("dnDLBCL","RT:TN-CLL", "RT:TE-CLL"), legend = 'right',
  palette = c(BLOOD[1],BLOOD[2],BLOOD[3]),
  ylab = ("Probability of survival"),
  xlab = "Time from first-line treatment (years)"
)


# Tile (TFS)
tile_TFS_sens7 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_1line_2line_death_fu, death_fu_2line) ~ group2_rename, 
                                                               RT_sens7, p.adjust.method = 'none'),
                                             palette = c(1,2,3),
                                             position = 'LL')



# Tile (OS)
tile_OS_sens7 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_treatment_death_fu, status) ~ group2_rename, 
                                                              RT_sens7, p.adjust.method = 'none'),
                                            palette = c(1,2,3),
                                            position = 'LL')


# Combine plots
KM_sens7 <- arrange_KM_tile(number = '7', title = 'Supplemental Figure S8: Treatment-free survival and overall survival, \nexcluding patients with indolent lymphoma before DLBCL-RT')


# Export
ggsave(filename = "KM_sens7.svg", plot = KM_sens7, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height =32, width =62, units = "cm", dpi = 300, device = "svg")

#### KM sens 8: Exclude solid cancers before dnDLBCL/RT ####
RT_other_cancer <- RT_treat %>% 
  filter(other_cancer_before_lymphoma == 'no')


fit_TFS_sens8 <- survfit(Surv(time_1line_2line_death_fu, death_fu_2line) ~ group2_rename, RT_other_cancer)
KM_TFS_sens8 <- KM_AK(
  RT_other_cancer, fit_TFS_sens8,
  title = "A) Treatment-free survival",
  legend_labs = c("dnDLBCL","RT:TN-CLL", "RT:TE-CLL"), legend = 'none',
  palette = c(BLOOD[1],BLOOD[2],BLOOD[3]),
  ylab = "Probability of survival w/o 2nd line",
  xlab = "Time from first-line treatment (years)"
)


#KM OS
fit_OS_sens8 <- survfit(Surv(time_treatment_death_fu, status) ~ group2_rename, RT_other_cancer)
KM_OS_sens8 <- KM_AK(
  RT_other_cancer, fit_OS_sens8,
  title = "B) Overall survival",
  legend_labs = c("dnDLBCL","RT:TN-CLL", "RT:TE-CLL"), legend = 'right',
  palette = c(BLOOD[1],BLOOD[2],BLOOD[3]),
  ylab = ("Probability of survival"),
  xlab = "Time from first-line treatment (years)"
)


# Tile (TFS)
tile_TFS_sens8 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_1line_2line_death_fu, death_fu_2line) ~ group2_rename, 
                                                               RT_other_cancer, p.adjust.method = 'none'),
                                             palette = c(1,2,3),
                                             position = 'LL')



# Tile (OS)
tile_OS_sens8 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_treatment_death_fu, status) ~ group2_rename, 
                                                              RT_other_cancer, p.adjust.method = 'none'),
                                            palette = c(1,2,3),
                                            position = 'LL')


# Combine plots
KM_sens8 <- arrange_KM_tile(number = '8', title = 'Supplemental Figure S7: Treatment-free survival and overall survival, \nexcluding patients with non-hematological cancer before DLBCL-RT/dnDLBCL')


# Export
ggsave(filename = "KM_sens8.svg", plot = KM_sens8, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height =32, width =62, units = "cm", dpi = 300, device = "svg")


#### KM sens 9: Original cohort, OS from dx incl. untreated ####

RT_clean4 %>% 
  count(group4_RT_denovo)
  
# OS (from dx)
fit_OS_sens9_dx <- survfit(Surv(time_lymphoma_death_fu, status) ~ group4_RT_denovo, RT_clean4 %>% filter(!is.na(group4_RT_denovo)))

KM_OS_sens9_dx <- KM_AK(
  RT_clean4 %>% filter(!is.na(group4_RT_denovo)), fit_OS_sens9_dx,
  # title = "Overall survival from diagnosis",
  legend_labs = c(
    'dnDLBCL (treated)', 'RT:TN-CLL (treated)', 'RT:TE-CLL (treated)',
    'dnDLBCL (untreated)', 'RT:TN-CLL (untreated)', 'RT:TE-CLL (untreated)'
  ), 
  ylab = ("Probability of survival"), xlab = "Time from DLBCL-RT/dnDLBCL diagnosis (years)", legend = 'right',
  palette = c(BLOOD[1],BLOOD[2],BLOOD[3],BLOOD[4],BLOOD[5],BLOOD[6])
) 
KM_OS_sens9_dx

summary(fit_OS_sens9_dx, times = 0.5)


# Tile (OS)
tile_OS_sens9 <- tile_pairwise_survdiff_mod(pairwise_survdiff(Surv(time_lymphoma_death_fu, status) ~ group4_RT_denovo, 
                                                              RT_clean4 %>% filter(!is.na(group4_RT_denovo)), p.adjust.method = 'none'),
                                            palette = c(1,2,3,4,5,6),
                                            size = 6,
                                            position = 'LL')

pairwise_survdiff(Surv(time_lymphoma_death_fu, status) ~ group4_RT_denovo, 
                  RT_clean4 %>% filter(!is.na(group4_RT_denovo)), p.adjust.method = 'none')

# Combine plots
KM_sens9 <- KM_OS_sens9_dx$plot / KM_OS_sens9_dx$table / tile_OS_sens9 +
  plot_layout(heights = c(4,1.5,3)) +
  plot_annotation(
    title = 'Supplemental Figure S10: Overall survival from time of DLBCL-RT/dnDLBCL diagnosis incl. untreated patients', 
    theme = theme(plot.title = element_text(size = 30, face = 'bold'))
  )


# Export
ggsave(filename = "KM_sens9.svg", plot = KM_sens9, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height = 40, width = 60, units = "cm", dpi = 300, device = "svg")








#### TABLE S8: Baseline characteristics CLL treated ####

# Only CLL patients
CLL_TE <- RT_clean4 %>% 
  filter(diagnosis %in% c('CLL', 'SLL'), CLL_treatment_and_type != 'Untreated') %>% 
  mutate(CLL_treatment_and_type = 'TE-CLL')
  
df_CLL <- RT_clean4 %>% 
  filter(diagnosis %in% c('CLL', 'SLL')) %>% 
  filter(group3_RT_denovo != 'Concomitant CLL/RT' | RT == 0) %>%
  bind_rows(CLL_TE) %>% 
  mutate(
    CLL_treatment_and_type = if_else(CLL_treatment_and_type == 'Untreated', 'TN-CLL', CLL_treatment_and_type),
    CLL_treatment_and_type = factor(CLL_treatment_and_type, levels = c('TN-CLL', 'TE-CLL', 'Non-fludarabine CIT', 'Fludarabine-based CIT', 'Targeted agents (no CIT)')),
    header = if_else(CLL_treatment_and_type %in% c('TE-CLL', 'TN-CLL'), 'CLL treatment status', 'CLL treatment type')
  )



# Adjusts categorical variables to not include missing in percentage calculations and remove the percentage from the Missing rows.
rndr_cat <- function(x, ...) render.categorical.default(x, ..., na.is.category = F)
# rndr_missing <- function(x, ...) c('Missing' = sum(is.na(x)))
rndr_missing <- function(x, ...){
  n <- sum(is.na(x))
  pct <- round(n / length(x) * 100, 1)
  c('Missing' = paste0(sum(is.na(x)), ' (', pct, '%)'))
} 

#Adjusts continuous variables to only include Median and [IQR1,IQR3]
rndr_cont <- c('Median [IQR]' = 'Median [Q1;Q3]')

# Adjust labels
label(df_CLL$age_CLL) <- 'Age at CLL diagnosis (years)'
label(df_CLL$sex) <- 'Sex, n (%)'
label(df_CLL$CLL_binet) <- 'Binet stage, n (%)'
label(df_CLL$CLL_IGHV) <- 'IGHV status, n (%)'
label(df_CLL$CLL_FISH) <- 'FISH, n (%)'
label(df_CLL$CLL_tp53_mut) <- 'TP53 mutation, n (%)'
label(df_CLL$CLL_tp53_ab) <- 'TP53 aberration, n (%)'


# Create table
table_CLL_treatment <- table1(
  ~ age_CLL + sex + CLL_binet+CLL_IGHV+CLL_FISH+CLL_tp53_mut+CLL_tp53_ab | 
    header * CLL_treatment_and_type, overall = F, 
  # topclass = 'Rtable1-zebra',
  render.categorical = rndr_cat, render.missing = rndr_missing, render.continuous = rndr_cont,
  df_CLL
  )  

# Print
table_CLL_treatment
  
save_html(table_CLL_treatment, '/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/tabel_baseline_CLL.html')


#### TABLE S9: 1st line RT/dnDLBCL treatment ####
# The purpose of this chunk is to collect 1st and 2nd line treatment in table 2.

# Converts all treatments in one longformat table
tx_descriptive_lymphoma <- RT_clean4 %>% 
  select(patientid, group2_RT_denovo, regimen_1line, regimen_2line) %>%  
  pivot_longer(
    cols = matches('^regimen_.line$'),
    values_to = 'chemo', 
    names_to = 'regimen'
  ) %>% 
  filter(!is.na(chemo)) %>% 
  mutate(
    line = case_when(str_detect(regimen, '1line$') ~ '1',
                     str_detect(regimen, '2line$') ~ '2')
  ) %>% 
  separate_rows(chemo, sep = '-') %>% 
  select(-regimen) %>% 
  # Makes treatment names pretty and combines CD20 antibodies, rituximab and obi to one category
  mutate(
    chemo = str_to_sentence(chemo),
    chemo = if_else(chemo %in% c('Rituximab', 'Obinutuzumab', 'Cd20 antibody'), 'CD20 antibody', chemo),
    chemo = if_else(chemo == 'Itbehandling', 'Other CNS treatment', chemo),
    chemo = if_else(chemo %in% c('Cope', 'Choep', 'Chop', 'Cope', 'Ice', 'Dhap', 'Ccop', 'Ccvp','Cop', 'Gdp','Peben', 'Gemox', 'Vim', 'Abvd', 'Cvbp', 'Beacopp', 'Asct'), toupper(chemo), chemo),
    chemo = if_else(chemo == 'Minichop', 'Mini CHOP', chemo),
    chemo = if_else(chemo == 'Cns_matrix', 'MATRIX', chemo),
    chemo = if_else(chemo == 'Cns_mvp', 'MVP', chemo),
    chemo = if_else(chemo == 'Minibeam', 'Mini BEAM', chemo),
    chemo = if_else(chemo == 'Pdl1', 'PD-L1 inhibitor', chemo),
  ) %>% 
  distinct() 



# 1st line
# Creates group totals according to group2_RT_denovo
group_totals_1line <- RT_treat %>% 
  filter(treatment_1line == 1) %>% 
  count(group2_RT_denovo, name = 'group_total')

# Selects relevant treatment rows (1st line, has RT og dnDLBCL and removes doublets)
table_1line_lymphoma_raw <- tx_descriptive_lymphoma %>% 
  # filters down 
  filter(!is.na(group2_RT_denovo)) %>% 
  filter(line == '1') %>% 
  distinct(patientid, chemo, group2_RT_denovo) %>% 
  # Creates the count for each groups and treatment
  count(chemo, group2_RT_denovo, name = 'n') %>% 
  # joins on totals for each group
  left_join(
    group_totals_1line,
    by = 'group2_RT_denovo',
    relationship = 'many-to-many'
  ) %>% 
  mutate(pct = round(100 * n / group_total, 1))

# Groups the rarest treatments together as 'other'
treatment_rare_1line <- table_1line_lymphoma_raw %>% 
  group_by(chemo) %>% 
  summarise(all_below = all(pct < 2)) %>% 
  filter(all_below) %>% 
  pull(chemo) %>% 
  c('Basic cytostatic treatment', 'Complex cytostatic treatment')

table_1line_lymphoma <- table_1line_lymphoma_raw %>% 
  mutate(chemo = if_else(chemo %in% treatment_rare_1line, 'Other treatment', chemo)) %>%
  group_by(group2_RT_denovo, chemo, group_total) %>% 
  summarise(n = sum(n), .groups = 'drop') %>% 
  # Changes column names
  mutate(
    group2_RT_denovo = case_when(
      group2_RT_denovo == 'RT-T' ~ 'RT:TE-CLL',
      group2_RT_denovo == 'RT-U' ~ 'RT:TN-CLL',
      T ~ group2_RT_denovo,
    ),
    pct = round(n / group_total * 100, 1),
    n = format(n, big.mark = ',', scientific = F),
    group_total = format(group_total, big.mark = ',', scientific = F)
  ) %>% 
  # creates the format in each cell (n (%)) as well as the head for each column (group n = x))
  mutate(
    label = paste0(n, ' (', pct, '%)'), #glue('{n} ({round(100 * n / group_total, 1)}%)'),
    group_label = paste0(group2_RT_denovo, '(n = ', group_total, ')') #glue('{group2_RT_denovo} (n = {group_total})')
  ) %>% 
  arrange(desc(n)) %>% 
  select(-n, -group_total, -group2_RT_denovo, -pct) %>% 
  pivot_wider(
    names_from = group_label,
    values_from = label,
    values_fill = '0 (0%)'
  ) %>% 
  # Reorders some rows
  mutate(
    row_order = if_else(chemo %in% c('Ibrutinib', 'CD20 antibody', 'Zanubrutinib', 'Tislelizumab'), 1, 0)
  ) %>% 
  arrange(row_order) %>% 
  select(-row_order)

table_1line_lymphoma

# Writes file
write_csv(table_1line_lymphoma, '/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/table_S9_1line.csv')

# R-CHOP
RT_clean4 %>%
  filter(RT == 1 | diagnosis == 'DLBCL') %>% 
  filter(
    grepl('chop', regimen_1line), 
    grepl('cd20 antibody', regimen_1line)
  ) %>% 
  count(group2_rename) %>% 
  left_join(
    RT_clean4 %>% filter(treatment_1line == 1) %>%  count(group2_rename) %>% dplyr::rename(total = n) ,
    by = 'group2_rename'
    ) %>% 
  mutate(
    pct = round(n /total * 100, 1)
  )



# How many RT/dnDLBCL patients received CD20 antibody (R) + CHOP as 1st line therapy
tx_descriptive_lymphoma %>% 
  filter(line == '1') %>% 
  filter(chemo %in% c('CHOP', 'CD20 antibody')) %>% 
  pivot_wider(
    id_cols = c('patientid', 'group2_RT_denovo'),
    names_from = 'chemo',
    values_from = 'line'
  ) %>% 
  filter(CHOP == '1', `CD20 antibody`== '1') %>% 
  count(group2_RT_denovo) %>% 
  left_join(
    group_totals_1line, 
    by = 'group2_RT_denovo'
  ) %>% 
  mutate(
    pct_R_CHOP = n / group_total * 100
  )


#### TABLE S8: Baseline high-validity (dnDLBCL, RT:TN-CLL, RT:TE-CLL) ####
# HIGH VALIDITY (run script "06_RT_sensitivity analyses" first)
hv_cohort <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/RT/Data/high_validity_cohort.parquet') %>% collect()

df_table_x3 <- hv_cohort %>% 
  left_join(
    RT_clean4 %>% select(patientid, LDH_diagnosis, years_CLL_RT, age_lymphoma, group_years, CCI_cat, age_CLL, sex, CLL_binet, CLL_IGHV, CLL_FISH, CLL_tp53_mut, CLL_tp53_ab, CLL_treatment_and_type),
    by = 'patientid'
  )

# Adjusts categorical variables to not include missing in percentage calculations and remove the percentage from the Missing rows.
rndr_cat <- function(x, ...) render.categorical.default(x, ..., na.is.category = F)
rndr_missing <- function(x, ...){
  n <- sum(is.na(x))
  pct <- n / length(x) * 100
  c('Missing' = paste0(sum(is.na(x)), ' (', sprintf('%.1f', pct), '%)'))
} 

#Adjusts continuous variables to only include Median and [IQR1,IQR3]
rndr_cont <- c('Median [IQR]' = 'Median [Q1;Q3]')
# Adjusts labels
{
  label(df_table_x3$LDH_diagnosis) <- 'LDH (U/L)'
  label(df_table_x3$years_CLL_RT) <- 'Time from CLL to DLBCL-RT diagnosis (years)'
  label(df_table_x3$age_lymphoma) <- 'Age at DLBCL-RT/dnDLBCL diagnosis'
  label(df_table_x3$group_years) <- 'Year of DLBCL-RT/dnDLBCL diagnosis, n (%)'
  label(df_table_x3$CCI_cat) <- 'CCI, n (%)'
  label(df_table_x3$age_CLL) <- 'Age at CLL diagnosis'
  label(df_table_x3$sex) <- 'Sex, n (%)'
  label(df_table_x3$CLL_binet) <- 'Binet stage, n (%)'
  label(df_table_x3$CLL_IGHV) <- 'IGHV status, n (%)'
  label(df_table_x3$CLL_FISH) <- 'FISH, n (%)'
  label(df_table_x3$CLL_tp53_mut) <- 'TP53 mutation, n (%)'
  label(df_table_x3$CLL_tp53_ab) <- 'TP53 aberration, n (%)'
  # label(df_table_x3$PS_dia_cat) <- 'ECOG performance status, n (%)'
  # label(df_table_x3$NMI_cat) <- 'NMI, n(%)'
  # label(df_table_x3$AA_stage_diagnosis) <- 'Ann Arbor stage, n (%)'
  # label(df_table_x3$HB_gdL_dia_cat) <- 'Hemoglobin (g/dL), n (%)'
  # label(df_table_x3$B2M_dia_cat) <- 'Beta-2-micoglobulin (mg/L), n(%)'
  # label(df_table_x3$WBC_dia_cat) <- 'WBC (x 10⁹), n (%)'
  # label(df_table_x3$TRC_dia_cat) <- 'Platelets (x 10⁹), n (%)'
  # label(df_table_x3$IgA_dia_cat) <- 'IgA (g/L), n (%)'
  # label(df_table_x3$IgG_dia_cat) <- 'IgG (g/L), n (%)'
  # label(df_table_x3$IgM_dia_cat) <- 'IgM (g/L), n (%)'
  # label(df_table_x3$n_nodal_dia_cat) <- 'Extranodal areas, n (%)'
  # label(df_table_x3$n_extranodal_dia_cat) <- 'Extranodal areas, n (%)'
  # label(df_table_x3$largest_tumor_dia_cat) <- 'Largest tumor (cm), n (%)'
  label(df_table_x3$CLL_treatment_and_type) <- 'CLL treatment type, n (%)'
}


table_x3 <- table1(
  ~ age_lymphoma+age_CLL+sex+years_CLL_RT+
    group_years+CCI_cat++LDH_diagnosis+
    CLL_binet+CLL_IGHV+CLL_FISH+CLL_tp53_mut+CLL_tp53_ab+CLL_treatment_and_type
  | group2_rename, overall = F,
  render.categorical = rndr_cat, render.missing = rndr_missing, render.continuous = rndr_cont,
  df_table_x3
)

table_x3

save_html(table_x3, '/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/tabel_baseline_high_validity.html')


df_table_x3 %>% 
  # filter(group2_rename == 'RT:TN-CLL') %>% 
  group_by(group2_rename) %>% 
  summarise(
    time_CLL_RT = median(years_CLL_RT, na.rm = T),
    time_CLL_RT_iqr_lower = quantile(years_CLL_RT, 0.25, na.rm = T),
    time_CLL_RT_iqr_upper = quantile(years_CLL_RT, 0.75, na.rm = T),
    .groups = 'drop'
  )

df_table_x3 %>% filter(group2_rename == 'RT:TN-CLL') %>% select(years_CLL_RT) %>% arrange(years_CLL_RT) %>% View

#### 1st line RT/dnDLBCL treatment####


# 2nd line
# Creates group totals according to group2_RT_denovo
group_totals_2line <- RT_treat %>% 
  filter(treatment_2line == 1) %>% 
  count(group2_RT_denovo, name = 'group_total')

# Selects relevant treatment rows (1st line, has RT og dnDLBCL and removes doublets)
table_2line_lymphoma_raw <- tx_descriptive_lymphoma %>% 
  filter(!is.na(group2_RT_denovo)) %>% 
  filter(line == '2') %>% 
  distinct(patientid, chemo, group2_RT_denovo) %>% 
  count(chemo, group2_RT_denovo, name = 'n') %>% 
  left_join(
    group_totals_2line,
    by = 'group2_RT_denovo',
    relationship = 'many-to-many'
  ) %>% 
  mutate(pct = round(100 * n / group_total, 2))

# Creates a list of rare treatments
treatment_rare_2line <- table_2line_lymphoma_raw %>% 
  group_by(chemo) %>% 
  summarise(all_below = all(pct < 2)) %>% 
  filter(all_below) %>% 
  pull(chemo)


ad_table_2line_lymphoma <- table_2line_lymphoma_raw %>% 
  # Converts rare treatments to 'other'
  mutate(chemo = if_else(chemo %in% treatment_rare_2line, 'Other treatment', chemo)) %>%
  group_by(group2_RT_denovo, chemo, group_total) %>% 
  summarise(n = sum(n), .groups = 'drop') %>% 
  # creates the format in each cell (n (%)) as well as the head for each column (group n = x))
  mutate(
    label = glue('{n} ({round(100 * n / group_total, 2)})'),
    group_label = glue('{group2_RT_denovo} (n = {group_total})')
  ) %>% 
  arrange(desc(n)) %>% 
  select(-n, -group_total, -group2_RT_denovo) %>% 
  pivot_wider(
    names_from = group_label,
    values_from = label,
    values_fill = '0 (0)'
  ) %>% 
  mutate(
    row_order = if_else(chemo %in% c('CD20 antibody', 'Lenalidomide', 'Ibrutinib', 'Bortezomib', 'Glofitamab', 'PD-L1 inhibitor', 'Mabcampath', 'Venetoclax', 'Temozolomide'), 1, 0)
  ) %>% 
  arrange(row_order) %>% 
  select(-row_order)

ad_table_2line_lymphoma %>% print(n = 50)

# Writes file
write_csv(ad_table_2line_lymphoma, '/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/genmab/ad_table_2line.csv')

