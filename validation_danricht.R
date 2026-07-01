# Validation of RT project when compared to manually reveiwed patient records (Danricht)
# Author: Andreas Katsimigas
# Sys.Date() "2025-10-17"

library(patchwork)
library(arrow)
source("/ngc/projects2/dalyca_r/clean_r/load_dalycare_package.R")
source('/ngc/projects2/dalyca_r/andkat_r/Functions/AK_functions.R')

# Load relevant data
# load_dataset('PATIENT_clean')
patient <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/patient_oct25.rds')
RT_cohorte_val <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_cohorte.rds') %>% mutate(cohort = 1)
RT_clean4_val <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_clean4.rds') %>% mutate(clean = 1)
danricht <- fread('/ngc/projects2/dalyca_r/casfre_r/danricht/DANRICHT_20240412.csv')
t_dalycare_diagnoses <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/t_dalycare_diagnoses_oct25.rds')
tt_DLBCL <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/RT/Data/treatment_DLBCL_long.parquet') %>% collect() # DLBCL/RT treatment in long format with 1st and 2nd line assigned


date_CLL_DCLLR <- t_dalycare_diagnoses %>% 
  filter(diagnosis == 'DC911') %>%
  filter(tablename == 'RKKP_CLL') %>% 
  select(patientid, date_CLL_DCLLR = date_diagnosis)


tt_all <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/medicine data/data/output tables/table_treatment_clean_2025_10_16.parquet') %>% 
  filter(patientid %in% RT_clean4_val$patientid) %>% 
  collect()

#### CLEANING Danricht ####
# Cleaning danricht and selects relevant variables
DR <- danricht %>% 
  mutate(
    Date_Treatment = if_else(CLL.T1.immuno == 'Rituximab' & (is.na(CLL.T1.chemo) | CLL.T1.chemo == '0'), NA, Date_Treatment)
  ) %>% 
  select(
    patientid = PATIENTID,
    date_CLL_DR = Date_CLL,
    date_CLL_1line_DR = Date_Treatment,
    date_RT_DR = Date_RT, 
    RT_type_DR = TYPE_RT, 
    date_1line_DR = RT.T1.date,
    date_2line_DR = RT.T2.date,
    # status_DR = deathstatus,
    # date_death_DR = cprdeathdate,
    date_fu_DR = followup,
    RT_1line_chemo_DR = RT.T1.chemo,
    RT_1line_immuno_DR = RT.T1.immuno,
    RT_1line_SCT_DR = RT.T1.SCT,
    RT_2line_chemo_DR = RT.T2.chemo,
    RT_2line_immuno_DR = RT.T2.immuno,
    RT_2line_SCT_DR = RT.T2.SCT
  ) %>% 
  left_join(
    patient %>% select(patientid, status_p = status, date_death_fu_p = date_death_fu),
    by = 'patientid'
  ) %>% 
  mutate(
    # status_DR = if_else(is.na(status_DR), 0, status_DR),
    # date_death_last_fu_DR = if_else(status_DR == 1, date_death_DR, date_fu_DR),
    date_CLL_1line_DR = if_else(date_CLL_1line_DR == '', NA, date_CLL_1line_DR),
    across(starts_with('date_'),  ~ as.Date(., format = '%d-%m-%Y')),
    status_DR = if_else(date_death_fu_p > date_fu_DR, 0, status_p),
    date_death_fu_DR = if_else(date_death_fu_p > date_fu_DR, date_fu_DR, date_death_fu_p),
    days_CLL_treat_RT = diff_days(date_CLL_1line_DR, date_RT_DR),
    # date_CLL_1line_DR = if_else(days_CLL_treat_RT <= 0, NA, date_CLL_1line_DR),
    date_CLL_1line_DR = if_else(days_CLL_treat_RT <= 7, NA, date_CLL_1line_DR),
    CLL_treatment_DR = if_else(is.na(date_CLL_1line_DR), 0, 1),
    group2_RT_denovo_DR = if_else(CLL_treatment_DR == 1, 'RT-T', 'RT-U'),
    DR = 1
  ) %>% 
  filter(
    (date_1line_DR < date_death_fu_DR | is.na(date_1line_DR)), # Excludes patients with 1line treatment after death or end of fu
    (date_1line_DR < date_2line_DR | is.na(date_1line_DR) | is.na(date_2line_DR)) # Excludes patients with 1line after 2line
    )

# danricht %>% 
#   filter(TYPE_RT == 'DLBCL') %>% 
#   filter(!is.na(Date_Treatment), Date_Treatment != '') %>% 
#   filter(is.na(CLL.T1.chemo) | CLL.T1.chemo == '0') %>% 
#   filter(!is.na(CLL.T1.immuno))

# Focusing on DLBCL
DR_DLBCL <- DR %>% 
  filter(RT_type_DR == 'DLBCL')

DR_DLBCL %>% 
  filter(!is.na(date_1line_DR)) %>% 
  nrow

# Save files for sensitivity analysis
write_parquet(DR_DLBCL, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/danricht_clean.parquet')
# DR_DLBCL <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/RT/Data/danricht_clean.parquet') %>% collect()

# Creation of a common df with both dalycare and danricht
summary(DR_DLBCL$date_fu_DR) # Median follow up date is 2018-03-29
summary(DR_DLBCL$date_RT_DR) # Last RT case was 2018-01-09

# Join with RT_clean4_val to compare 
DR_clean4 <- RT_clean4_val %>% 
  left_join(
    date_CLL_DCLLR,
    by = 'patientid'
  ) %>% 
  filter((date_CLL_DCLLR > '2008-01-01' | date_CLL > '2008-01-01'), (date_CLL_DCLLR < '2016-12-31' | date_CLL < '2016-12-31')) %>%
  filter(date_RT <= '2018-03-29') %>% 
  select(
    patientid, diagnosis, RT, date_CLL, date_RT, date_CLL_1line, date_1line, date_2line, group2_RT_denovo, clean, DCLLR
    # RT_1line_chemo_DR, RT_1line_immuno_DR, RT_1line_SCT_DR, RT_2line_chemo_DR, RT_2line_immuno_DR, RT_2line_SCT_DR
    ) %>% 
  full_join(DR_DLBCL, by = 'patientid') %>% 
  # enforces DR follow up on the RT_clean4_val cohort (it does not make a difference)
  mutate(
    across(c(date_1line, date_2line), ~ if_else(. <= date_fu_DR, ., NA))
  ) %>% 
  # treatment status
  mutate(
    CLL_treatment = if_else(!is.na(date_CLL_1line), 'TE-CLL', 'TN-CLL'),
    CLL_treatment_DR = if_else(!is.na(date_CLL_1line_DR), 'TE-CLL', 'TN-CLL'),
    treatment_1line = if_else(!is.na(date_1line), 'Treated', 'Untreated'),
    treatment_1line_DR = if_else(!is.na(date_1line_DR), 'Treated', 'Untreated'), 
    treatment_2line = if_else(!is.na(date_2line), 'Treated', 'Untreated'),
    treatment_2line_DR = if_else(!is.na(date_2line_DR), 'Treated', 'Untreated') 
  ) %>% 
  # Diff days
  mutate(
    diff_date_CLL = diff_days(date_CLL, date_CLL_DR),
    diff_date_CLL_1line = diff_days(date_CLL_1line, date_CLL_1line_DR),
    diff_date_RT = diff_days(date_RT, date_RT_DR),
    diff_date_1line = diff_days(date_1line, date_1line_DR),
    diff_date_2line = diff_days(date_2line, date_2line_DR)
  ) %>% 
  # Inclusion status
  mutate(
    inclusion_status_clean = case_when(
      clean == 1 ~ 'DLBCL-RT diagnosis', 
      is.na(clean) ~'No DLBCL-RT diagnosis'),
    inclusion_status_DR = case_when(
      DR == 1 ~ 'DLBCL-RT diagnosis', 
      is.na(DR) ~'No DLBCL-RT diagnosis'),
  ) %>% 
  mutate(
    year_2line_DR = year(date_2line_DR)
  ) 


DR_clean4_ex <- DR_clean4 %>% 
  filter(DR == 1, clean == 1)

#### CONFUSION MATRIX: INCLUSION ####
plot_confusion_inclusion_status_DR <- confusion_matrix(
  DR_clean4 %>% filter(DCLLR == 1 | is.na(DCLLR)), # Removes patients not in the DCLLR from the analysis
  x = inclusion_status_clean, y = inclusion_status_DR, type = 'combined', 
  title = 'B) DLBCL-RT diagnosis',
  xlabs = 'DALY-CARE (registry data)',
  ylabs = 'DANRICHT (manually reviewed)'
  )

plot_confusion_inclusion_status_DR

# % concordance
round(DR_clean4 %>% filter(inclusion_status_clean == inclusion_status_DR) %>% nrow() / DR_clean4 %>% nrow() * 100, 1)

# These 11 patients were missing from the DALY-CARE cohort
list_missing_pt <- DR_clean4 %>% 
  filter(inclusion_status_clean == 'No DLBCL-RT diagnosis', inclusion_status_DR == 'DLBCL-RT diagnosis') %>% 
  pull(patientid)
length(list_missing_pt)

# Excluded because of death before RT: 1
RT_cohorte_val %>% 
  filter(patientid %in% list_missing_pt) %>% 
  filter(RT == 1) %>% 
  # filter(other_cancer_before_RT == 'no') %>% 
  filter(date_RT > date_death_fu)

# Excluded because of no biopsy with DLBCL: 10
list_missing_pt_not_RT <- RT_cohorte_val %>% 
  filter(patientid %in% list_missing_pt) %>% 
  filter(RT == 0) %>% 
  pull(patientid)

t_dalycare_diagnoses %>% 
  filter(patientid %in% list_missing_pt_not_RT) %>% 
  filter(tablename == 't_pato') %>% # off: to view number with non-patho diagnses of DLBCL (it's 6, meaning for 4 we have no record of DLBCL)
  filter(diagnosis == 'DC833') %>% 
  distinct(patientid) %>% 
  nrow()

length(list_missing_pt_not_RT)

# Patients not included in DR but included in this study
list_RT_clean_incl <- DR_clean4 %>% 
  filter(clean == 1, is.na(DR)) %>% 
  pull(patientid)

# Of the 116 patients:
# 5 were in the DCLLR, 111 were not
RT_clean4_val %>% 
  filter(patientid %in% list_RT_clean_incl) %>% 
  count(DCLLR) 
  
# No good explanation for the 5
RT_clean4_val %>% 
  filter(patientid %in% list_RT_clean_incl) %>% 
  filter(DCLLR == 1) %>% 
  select(diagnosis, date_CLL, date_RT)

# Of those 111 only 13 had neither concomitant CLL/RT or SLL. 
RT_clean4_val %>% 
  filter(patientid %in% list_RT_clean_incl) %>% 
  filter(DCLLR == 0) %>% 
  count(diagnosis, group3_RT_denovo)

RT_clean4_val %>% 
  filter(patientid %in% list_RT_clean_incl) %>% 
  filter(DCLLR == 0, diagnosis == 'CLL', group3_RT_denovo != 'Concomitant CLL/RT') %>% 
  select(diagnosis, group3_RT_denovo, date_CLL, date_RT)


#### CONFUSION MATRIX: CLL treatment status ####
plot_confusion_CLL_treatment_status_DR <- confusion_matrix(
  DR_clean4_ex, x = CLL_treatment, y = CLL_treatment_DR, type = 'combined',
  title = 'A) CLL treatment status',
  xlabs = 'DALY-CARE (registry data)',
  ylabs = 'DANRICHT (manually reviewed)',
  legend_pos = 'none'
  )

plot_confusion_CLL_treatment_status_DR

# % concordance
round(DR_clean4_ex %>% filter(CLL_treatment == CLL_treatment_DR) %>% nrow() / DR_clean4_ex %>% nrow() * 100, 1)

# These 5 patients were classified as untreated in DALY-CARE but treated in DANRICHT (CLL treatment)
list_untreated_CLL <- DR_clean4_ex %>% 
  filter(CLL_treatment == 'TN-CLL', CLL_treatment_DR == 'TE-CLL') %>% 
  pull(patientid)


# Received CLL treatment after RT: 3
# Received CLL treatment 7 days before RT: 1
DR_clean4_ex %>% 
  filter(patientid %in% list_untreated_CLL) %>% 
  select(patientid, date_CLL_1line_DR, date_RT_DR)

# Treated with R-mono only: 1
list_untreated_CLL_before <- DR_clean4_ex %>% 
  filter(patientid %in% list_untreated_CLL) %>% 
  filter(diff_days(date_CLL_1line_DR, date_RT_DR) > 7) %>% 
  pull(patientid)

danricht %>% 
  filter(PATIENTID %in% list_untreated_CLL_before)



#### CONFUSION MATRIX: RT treatment 1st line status ####
# 1line
plot_confusion_1line_treatment_status_DR <- confusion_matrix(
  DR_clean4_ex, x = treatment_1line, y = treatment_1line_DR, type = 'combined',
  title = 'C) First-line DLBCL-RT treatment status',
  xlabs = 'DALY-CARE (registry data)',
  ylabs = 'DANRICHT (manually reviewed)',
  legend_pos = 'none'
)

plot_confusion_1line_treatment_status_DR

# % concordance
round(DR_clean4_ex %>% filter(treatment_1line == treatment_1line_DR) %>% nrow() / DR_clean4_ex %>% nrow() * 100, 1)

#
list_1line_untreated <- DR_clean4_ex %>% 
  filter(treatment_1line == 'Untreated' & treatment_1line_DR == 'Treated') %>% 
  pull(patientid)


# Patients with longer than 60 days between RT and treatment initiation: 3 (danricht - date_RT_DR), or 4 (DALY-CARE - date_RT)
missing_1line <- DR_clean4_ex %>% 
  filter(patientid %in% list_1line_untreated) %>% 
  mutate(
    days_RT_1line_DR = diff_days(date_RT_DR, date_1line_DR),
    days_RT_1line = diff_days(date_RT, date_1line_DR),
  ) 

missing_1line %>% select(days_RT_1line_DR) %>% arrange(days_RT_1line_DR)

missing_1line %>% 
  filter(days_RT_1line_DR > 60) %>% 
  nrow()

# Reviewing the all available treatment data:
list_missing_1line_treated_within_60 <- missing_1line %>% 
  filter(days_RT_1line_DR <= 60) %>%
  pull(patientid)

tt_missing_1line_treated_within_60 <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/medicine data/data/output tables/table_treatment_clean_2025_10_16.parquet') %>%
  filter(patientid %in% list_missing_1line_treated_within_60) %>% 
  select(patientid, tx_text, date_start) %>% 
  collect() %>% 
  left_join(
    missing_1line %>% select(patientid, date_RT, date_RT_DR, RT_1line_chemo_DR, RT_1line_immuno_DR, RT_1line_SCT_DR)
  ) %>% 
  group_by(patientid) %>% 
  nest()

# Patients treated with ibrutinib mono-therapy: 1
tt_missing_1line_treated_within_60$data[[1]]

# Patient with disagreed upon date of RT and therefore >60 days to 1st line therapy according to daly-care data.
tt_missing_1line_treated_within_60$data[[2]]


#### CONFUSION MATRIX: RT treatment 2nd line status ####
# 2line
plot_confusion_2line_treatment_status_DR <- confusion_matrix(
  DR_clean4_ex, x = treatment_2line, y = treatment_2line_DR, type = 'combined',
  title = 'D) Second-line DLBCL-RT treatment status',
  xlabs = 'DALY-CARE (registry data)',
  ylabs = 'DANRICHT (manually reviewed)',
  legend_pos = 'none'
) 

plot_confusion_2line_treatment_status_DR

# Concordance
round(DR_clean4_ex %>% filter(treatment_2line == treatment_2line_DR) %>% nrow() / DR_clean4_ex %>% nrow() * 100, 1)

# DALY-CARE patients who were untreated  
list_2line_untreated <- DR_clean4_ex %>% 
  filter(treatment_2line == 'Untreated' & treatment_2line_DR == 'Treated') %>% 
  filter(!(patientid %in% list_1line_untreated)) %>% 
  pull(patientid)

# Patients who where did not have 1st line and there could not have 2nd line: 3 (11 - 8 = 3)
length(list_2line_untreated)

# Bigger version of the table
AT_2line <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/medicine data/data/output tables/table_treatment_clean_2025_10_16.parquet') %>%
  filter(patientid %in% list_2line_untreated) %>%
  collect()

tt_2line_DR <- AT_2line %>% 
  # filter(tx_code %in% c(SKS.RT, ATC.RT) | source %in% c('SP beh', 'LYFO')) %>%
  left_join(
    RT_clean4_val %>%  select(patientid, diagnosis, date_lymphoma, date_death_fu),
    by = 'patientid'
  ) %>%
  mutate(
    days_lymphoma_treat = diff_days(date_lymphoma, date_start),
   ) %>% 
  filter(days_lymphoma_treat >= -7) %>% 
  filter(date_start <= date_death_fu) %>% # Also truncates
  arrange(patientid, date_start) %>% 
  select(patientid, tx_text, date_start) %>% 
  left_join(
    DR_clean4_ex %>% select(patientid, date_RT, date_1line_DR, date_2line_DR, date_death_fu_DR, RT_2line_chemo_DR, RT_2line_immuno_DR, RT_2line_SCT_DR),
    by = 'patientid'
  ) %>% 
  left_join(
    tt_DLBCL %>% select(patientid, tx_text, date_start, line),
    by = c('patientid', 'tx_text', 'date_start'),
    relationship = 'many-to-many'
    ) %>%
  group_by(patientid) %>% 
  nest()

tt_2line_DR$data[[6]] %>% 
  print(n = 300)


# 1: BEAM/ASCT
# 2: ALLO
# 3: BEAM/ASCT
# 4: CD20 mono
# 5: quick shift (<60 days) to alemtuzumab after chop
# 6: Danricht lists CCOP as 2nd line which we have no record of. We only have R-CHOP
# 7: Allo 
# 8: CD20 mono


#### Combining confusion matrixes ####
conf_DR <- (plot_confusion_CLL_treatment_status_DR | plot_confusion_inclusion_status_DR) / (plot_confusion_1line_treatment_status_DR | plot_confusion_2line_treatment_status_DR) +
  plot_annotation(
    title = 'Supplemental Figure S3: DALY-CARE vs. DANRICHT', 
    theme = theme(plot.title = element_text(size = 30, face = 'bold'))
  )

ggsave(filename = "conf_DR.svg", plot = conf_DR, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height =41, width =40, units = "cm", dpi = 300, device = "svg")

#### BOX PLOTS: Dates ####
plot_dates_diff <- DR_clean4_ex %>% 
  select(starts_with('diff_')) %>% 
  pivot_longer(
    cols = everything(),
    names_to = 'category',
    values_to = 'value'
  ) %>% 
  mutate(
    category = gsub('diff_date_', '', category),
    category = case_when(
      category == 'CLL' ~ 'Date of CLL diagnosis',
      category == 'CLL_1line' ~ 'Date of first CLL-directed therapy',
      category == 'RT' ~ 'Date of DLBCL-RT diagnosis',
      category == '1line' ~ 'First-line DLBCL-RT treatment',
      category == '2line' ~ 'Second-line DLBCL-RT treatment'
    ),
    category = factor(category, levels = c('Date of CLL diagnosis', 'Date of first CLL-directed therapy', 'Date of DLBCL-RT diagnosis', 'First-line DLBCL-RT treatment', 'Second-line DLBCL-RT treatment'))
  ) %>% 
  filter(!is.na(value))

# boxplot
plot_box_dates_DR <- ggplot(plot_dates_diff, aes(x = category, y = value, color = category)) +
  # geom_hline(yintercept = 0, linetype = 'dashed', linewidth = 1, color = 'grey') +
  geom_boxplot(color = c(BLOOD[1], BLOOD[2], BLOOD[3], BLOOD [4], BLOOD[5])) +
  labs(
    title = 'Figure S15: Difference in days between events (DALY-CARE vs. DANRICHT)',
    y = 'Difference in days',
    x = '',
    color = 'Events'
  ) +
  ylim(-100, 100) +
  theme_minimal()+
  theme(
    plot.title = element_text(size = 25, face = 'bold'),
    axis.title.y = element_text(size = 15),
    axis.title.x = element_text(size = 15),
    axis.text.y = element_text(size = 15),
    axis.text.x = element_text(size = 15)
  )
  

plot_box_dates_DR

ggsave(filename = "box_DR.svg", plot = plot_box_dates_DR, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height =30, width =50, units = "cm", dpi = 300, device = "svg")

plot_dates_diff %>% 
  filter(value > 100 | value < -100) %>% 
  arrange(category)

# Median difference as well as IQR
plot_dates_diff %>% 
  group_by(category) %>% 
  summarise(
    median = median(value, na.rm = T),
    iqr_lower = quantile(value, 0.25, na.rm = T),
    iqr_upper = quantile(value, 0.75, na.rm = T),
    .groups = 'drop'
  )


# Number of outliers
plot_dates_diff %>% 
  filter(value > 100 | value < -100) %>%
  count(category)
