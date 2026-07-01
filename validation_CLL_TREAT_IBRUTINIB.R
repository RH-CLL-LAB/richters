# Validates the DALY-CARE RT cohort against CLL TREAT IBRUTINIB (manually reviewed patients records nationwide on patients treated with ibrutinib)
# Author: Andreas Katsimigas
# > Sys.Date() "2025-10-24"


source("/ngc/projects2/dalyca_r/clean_r/load_dalycare_package.R")
source('/ngc/projects2/dalyca_r/andkat_r/Functions/AK_functions.R')


# Load data
load_dataset('CLL_TREAT_IBRUTINIB')

RT_clean4 <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_clean4.rds')
CLL_all <- RT_clean4 %>% 
  filter(diagnosis %in% c('CLL', 'SLL'))  

CLL_tt <- CLL_all %>% 
  select(patientid, diagnosis, date_CLL, RT, date_RT, date_death_fu)

#### CLEANING CLL_TREAT_IBRUTINIB ####
CLL_TREAT_IBRUTINIB %>% select(Notater) %>% filter(!is.na(Notater))
CLL_TREAT_IBRUTINIB <- CLL_TREAT_IBRUTINIB %>% 
  mutate(patientid = as.numeric(patientid))

IB1 <- CLL_TREAT_IBRUTINIB %>% 
  select(patientid, date_CLL_IB = date_diagnosis, matches('^\\d+_treatment$'), matches('^\\d+_treatment_date$'), Notater, end_of_follow_up_or_death) %>% 
  pivot_longer(
    cols = matches('^\\d+_treatment$|^\\d+_treatment_date$'),
    names_to = c('n', '.value'),
    names_pattern = '(\\d+)_(.*)',
  ) %>% 
  # Extracts relevant data from Notater, which is a free text column with data on treatment occasionally 
  mutate(
    notes_str = str_extract(Notater, '\\b\\d\\s*[:=]'),
    notes_str = str_extract(notes_str, '\\d'),
    tx_IB = if_else(notes_str == n, paste(treatment, Notater, sep = '-'), treatment),
    tx_IB = if_else(is.na(tx_IB), treatment, tx_IB)
  ) %>% 
  select(patientid, date_CLL_IB, tx_IB, date_start_IB = treatment_date, date_last_fu_IB = end_of_follow_up_or_death) %>% 
  filter(!is.na(tx_IB)) %>% 
  separate_rows(tx_IB, sep = '\\+') %>% 
  mutate(
    tx_IB = tolower(tx_IB),
    tx_IB = trim_ws(tx_IB),
    type_IB = if_else(grepl('fc', tx_IB) | tx_IB == 'f', 'Fludarabine-based CIT', NA),
    type_IB = if_else(is.na(type_IB) & grepl('obinutuzumab|rituximab|ofatum', tx_IB), 'Immnuotherapy', type_IB),
    type_IB = if_else(is.na(type_IB) & grepl('alemtuzumab|\\bb\\b|\\bbr\\b|chlor|chop|cvp|chemo|hct|abvd|allo', tx_IB), 'Non-fludarabine-based CIT', type_IB),
    type_IB = if_else(is.na(type_IB) & grepl('ibrutinib|venetoclax|idelisib|idealisib', tx_IB), 'Targeted', type_IB),
  ) %>% 
  # Removes treatments given after RT
  left_join(
    CLL_tt,
    by = 'patientid',
    relationship = 'many-to-many'
  ) %>% 
  mutate(days_RT_tx = diff_days(date_RT, date_start_IB)) %>% 
  filter(
    # date_start_IB > date_CLL, 
    (days_RT_tx < -7 | is.na(date_RT)), date_start_IB <= date_death_fu) %>% 
  group_by(patientid) %>% 
  mutate(
    date_CLL_1line_IB = min(date_start_IB)
  ) %>%
  ungroup() %>% 
  group_by(patientid, date_CLL_IB, date_CLL_1line_IB, date_last_fu_IB) %>%
  summarize(
    tx_IB = paste(tx_IB, collapse = '|'),
    type_IB = paste(type_IB, collapse = '|'),
    .groups = 'drop'
  ) %>% 
  mutate(
    type_IB = case_when(
      grepl('Fludarabine-based CIT', type_IB) ~ 'Fludarabine-based CIT',
      grepl('Non-fludarabine-based CIT', type_IB) ~ 'Non-fludarabine CIT',
      grepl('Targeted', type_IB) ~ 'Targeted agents (no CIT)',
    )
  )

#### CLEANING: DALY-CARE ####
IB_fu <- CLL_TREAT_IBRUTINIB %>% 
  select(patientid, date_last_fu_IB = opslags_dato)

tt_CLL2 <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/RT/Data/CLL_treatment_long.parquet') %>% 
  collect()


tt_clean <- tt_CLL2 %>% 
  left_join(
    IB_fu,
    by = 'patientid'
  ) %>% 
  filter(
    date_start <= date_last_fu_IB
  ) %>% 
  group_by(patientid) %>% 
  group_by(patientid, type) %>% 
  mutate(
    date_start = min(date_start, na.rm = T)
  ) %>% 
  group_by(patientid, date_CLL_1line, type, date_start) %>% 
  summarise(
    tx_text = paste0(tx_text, collapse = '-'), .groups = 'drop'
  ) %>% 
  pivot_wider(
    id_cols = c('patientid', 'date_CLL_1line'),
    names_from = 'type',
    values_from = 'tx_text'
  ) %>% 
  mutate(
    type = case_when(
      !is.na(fludara_CLL) ~ 'Fludarabine-based CIT',
      (!grepl('fludara', chemo_CLL) & !is.na(chemo_CLL)) | grepl('alemtuzumab', immuno_CLL) ~ 'Non-fludarabine CIT',
      !is.na(targeted_CLL) & is.na(chemo_CLL) & !grepl('alemtuzumab', immuno_CLL) ~ 'Targeted agents (no CIT)',
      T ~ 'Non-fludarabine CIT'
    )
  )





#### Creation of final dataframe ####  
IB_val <- CLL_TREAT_IBRUTINIB %>%
  select(patientid) %>% 
  left_join(
    CLL_all %>% select(patientid, date_CLL),
    by = 'patientid'
  ) %>% 
  left_join(
    IB1 %>% select(patientid, date_CLL_IB, date_CLL_1line_IB, type_IB),
    by = 'patientid'
  ) %>% 
  left_join(
    tt_clean %>% select(patientid, date_CLL_1line, type),
    by = 'patientid'
  ) %>% 
  mutate(
    across(c(type, type_IB), ~ if_else(is.na(.), 'TN-CLL', .)),
    diff_date_CLL = diff_days(date_CLL, date_CLL_IB),
    diff_date_CLL_treatment = diff_days(date_CLL_1line, date_CLL_1line_IB),
    treatment_status_IB = if_else(!is.na(date_CLL_1line_IB), 'TE-CLL', 'TN-CLL'),
    treatment_status = if_else(!is.na(date_CLL_1line), 'TE-CLL', 'TN-CLL')
  )



IB_val %>% head2
  

#### BOXPLOTS: Validation of dates ####
plot_dates_diff_CLL_IB <- IB_val %>% 
  select(starts_with('diff_')) %>% 
  pivot_longer(
    cols = everything(),
    names_to = 'category',
    values_to = 'value'
  ) %>% 
  mutate(
    category = gsub('diff_date_', '', category),
    category = case_when(category == 'CLL' ~ 'Date of CLL diagnosis', category == 'CLL_treatment' ~ 'Date first CLL-directed therapy'),
    category = factor(category, levels = c('Date of CLL diagnosis', 'Date first CLL-directed therapy'))
  ) %>% 
  filter(!is.na(value))

# boxplot
# plot_box_dates_IB <- ggplot(plot_dates_diff_CLL_IB, aes(x = category, y = value, color = category)) +
#   geom_boxplot(color = c(BLOOD[1], BLOOD[2])) +
#   ylim(-100,100) +
#   labs(
#     title = 'Figure S14: Difference in days between events \n(DALY-CARE vs. CLL_TREAT_IBRUTINIB)',
#     x = '',
#     y = 'Difference in days') +
#   theme_minimal()+
#   theme(
#     plot.title = element_text(size = 20, face = 'bold'),
#     axis.title.y = element_text(size = 15),
#     axis.title.x = element_text(size = 15),    
#     axis.text.y = element_text(size = 15),
#     axis.text.x = element_text(size = 15),
#   )
# 
# plot_box_dates_IB
# 
# ggsave(filename = "box_IB.svg", plot = plot_box_dates_IB, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height =30, width =25, units = "cm", dpi = 300, device = "svg")

plot_dates_diff_CLL_IB %>% 
  filter(value > 100 | value < -100) %>% 
  arrange(category, value) %>% 
  print(n = 100)

# Median and IQR
plot_dates_diff_CLL_IB %>% 
  group_by(category) %>% 
  summarise(
    median = median(value, na.rm = T),
    iqr_lower = quantile(value, 0.25, na.rm = T),
    iqr_upper = quantile(value, 0.75, na.rm = T),
    .groups = 'drop'
  )

# Number of outliers
plot_dates_diff_CLL_IB %>% 
  filter(value > 100 | value < -100) %>%
  count(category)



#### CONFUSION MATRIXES: Validation of categories ####

# CLL treatment status
plot_confusion_treatment_status_IB <- confusion_matrix(
  IB_val, x = treatment_status, y = treatment_status_IB, type = 'combined',
  title = 'A) CLL treatment status',
  xlab = 'DALY-CARE (registry data)',
  ylab = 'CLLT_TREAT_IBRUTINIB (manually reviewed)',
  legend_pos = 'none'
) 

plot_confusion_treatment_status_IB

# % concordance
round(IB_val %>% filter(treatment_status == treatment_status_IB) %>% nrow() / IB_val %>% nrow() * 100, 1)

# CLL treatment type
plot_confusion_treatment_type_IB <- confusion_matrix(
  IB_val, x = type, y = type_IB, type = 'combined',
  title = 'B) CLL treatment type',
  xlab = 'DALY-CARE (registry data)',
  ylab = 'CLL_TREAT_IBRUTINIB (manually reviewed)'
)

plot_confusion_treatment_type_IB

# % concordance
round(IB_val %>% filter(type == type_IB) %>% nrow() / IB_val %>% nrow() * 100, 1)

#### Combining confusion matrixes ####
conf_IB <- (plot_confusion_treatment_status_IB  | plot_confusion_treatment_type_IB) +
  plot_annotation(
    title = 'Supplemental Figure S2: DALY-CARE vs. CLL_TREAT_IBRUTINIB', 
    theme = theme(plot.title = element_text(size = 30, face = 'bold'))
  )

ggsave(filename = "conf_IB.svg", plot = conf_IB, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height =30, width =60, units = "cm", dpi = 300, device = "svg")
