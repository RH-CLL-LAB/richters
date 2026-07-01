# Validates the DALY-CARE RT cohort against CLL TREAT (manually reviewed patients records in East Denmark and Odense)
# Author: Andreas Katsimigas
# > Sys.Date() "2025-10-24"


library(arrow)
source("/ngc/projects2/dalyca_r/clean_r/load_dalycare_package.R")
source('/ngc/projects2/dalyca_r/andkat_r/Functions/AK_functions.R')
load_dataset('CLL_TREAT')

tt_CLL2 <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/RT/Data/CLL_treatment_long.parquet') %>% collect()

#### Load data sets ####
RT_clean4 <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_clean4.rds')
CLL_all <- RT_clean4 %>% 
  filter(diagnosis %in% c('CLL', 'SLL'))  


#!!! obs behandling, men ingen gruppe tildelt.
CLL_all %>% filter(CLL_treatment == 1, is.na(group_CLL_treatment)) %>% select(patientid, chemo_CLL, immuno_CLL, targeted_CLL, group_CLL_treatment, CLL_treatment)

CLL_tt <- CLL_all %>% 
  select(patientid, diagnosis, date_CLL, RT, date_RT, date_death_fu)


#### Cleaning of CLL_TREAT ####
CLL_TREAT <- CLL_TREAT %>% 
  mutate(
    patientid = as.numeric(patientid)
  )

treat <- CLL_TREAT %>% 
  select(patientid, date_CLL_treat = Correct_diagdate, matches('DATE\\d+LINE'), starts_with('KEMO'), starts_with('IMMTERAPI')) %>% 
  select(-starts_with('KEMOIMM')) %>%
  mutate(
    across(matches('DATE\\d+LINE'), ~ as.Date(.)),
  ) %>% 
  # Pivot to long format to remove observations after RT
  pivot_longer(
    cols = matches('KEMO\\d+|IMMTERAPI\\d+|DATE\\d+LINE'),
    names_to = c('.value', 'time'),
    names_pattern = '^(KEMO|IMMTERAPI|DATE)(\\d)'
  ) %>% 
  mutate(
    across(c('KEMO', 'IMMTERAPI'), ~ tolower(.)),
    across(c('KEMO', 'IMMTERAPI'), ~ gsub('ingen kemoterapi|ingen immunterapi', '', .)),
  ) %>% 
  filter(!is.na(DATE)) %>% 
  left_join(
    CLL_tt, 
    by = 'patientid',
    relationship = 'many-to-many'
  ) %>% 
  mutate(days_RT_tx = diff_days(date_RT, DATE)) %>% 
  filter(
    # DATE > date_CLL, 
    (days_RT_tx < -7 | is.na(date_RT)), 
    DATE <= date_death_fu) %>% 
  # Removes treatment that can not be considered CLL treatment
  mutate(
    across(c('KEMO', 'IMMTERAPI'), ~ if_else(. == '', NA, .)),
    IMMTERAPI = if_else(IMMTERAPI %in% c('rituximab', 'ofatumumab') & is.na(KEMO), NA, IMMTERAPI)
  )

treat %>% 
  filter(IMMTERAPI %in% c('rituximab', 'ofatumumab')) %>% 
  count(KEMO, IMMTERAPI)

# "Stack" KEMO and IMMTERAPI to achieve long format and more cleaning
treat_kemo <- treat %>% 
  select(-IMMTERAPI) %>%
  dplyr::rename(tx_treat = KEMO)
  
treat_immuno <- treat %>% 
  select(-KEMO) %>%
  dplyr::rename(tx_treat = IMMTERAPI)

treat2 <- bind_rows(
    treat_kemo, treat_immuno
  ) %>% 
  filter(
    !(tx_treat %in% c('rasburikase', 'dexamethason', 'azathioprin', 'glivec', 'hydrea', 'azathioprin', 'lenalidomid', 'ingen imm.terapi'))
    ) %>%
  filter(!is.na(tx_treat)) %>% 
  mutate(
    tx_treat = if_else(tx_treat == 'obinutuzumab-leukeran', 'obinutuzumab/leukeran', tx_treat)
  ) %>% 
  separate_rows(tx_treat, sep = '/') %>%
    # Creates types to 
  mutate(
    type_treat = if_else(grepl('fc|fluda|fludo|r-f', tx_treat), 'Fludarabine-based CIT', NA),
    type_treat = if_else(is.na(type_treat) & grepl('ibrutinib|acalabrutinib|acalabrutnib|idealisib|idelalisib|venetoclax|epcoritamab c2d8', tx_treat), 'Targeted', type_treat),
    type_treat = if_else(is.na(type_treat) & grepl('rituximab|ofatumumab|obinutuzumab', tx_treat), 'Immunotherapy', type_treat),
    type_treat = if_else(is.na(type_treat), 'Non-fludarabine CIT', type_treat)
    ) %>% 
  group_by(patientid) %>%
  mutate(
    date_CLL_1line_treat = min(DATE)
  )  %>% 
  group_by(patientid, date_CLL_treat, date_CLL_1line_treat) %>%
  summarize(
    tx_treat = paste(tx_treat, collapse = '|'),
    type_treat = paste(type_treat, collapse = '|'),
    .groups = 'drop'
  ) %>% 
  mutate(
    type_treat = case_when(
      grepl('Fludarabine-based CIT', type_treat) ~ 'Fludarabine-based CIT',
      grepl('Non-fludarabine CIT', type_treat) ~ 'Non-fludarabine CIT',
      grepl('Targeted', type_treat) ~ 'Targeted agents (no CIT)',
    ),
    across(c(date_CLL_1line_treat, tx_treat, type_treat), ~ if_else(type_treat == 'Immunotherapy' & tx_treat != 'alemtuzumab', NA, .))
  )

treat2 %>% 
  count(tx_treat, type_treat)

treat2 %>% count(type_treat)  
treat2 %>% filter(is.na(type_treat))

# Remove observations after CLL_TREAT end of fu
treat_clean <- treat2 %>% 
  select(patientid, date_CLL_treat, date_CLL_1line_treat, type_treat) %>% 
  group_by(patientid) %>% 
  slice(1) %>% 
  ungroup()

#### Cleaning DALYCARE and combining dfs ####
TREAT_fu <- CLL_TREAT %>% 
  select(patientid, date_last_fu_treat = opslagsdato)


treat_val <- tt_CLL2 %>% 
  left_join(
    TREAT_fu,
    by = 'patientid',
    relationship = 'many-to-many'
  ) %>% 
  filter(date_start <= date_last_fu_treat) %>% 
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
  ) %>% 
  left_join(
    treat_clean,
    by = 'patientid'
  ) %>% 
  select(patientid, date_CLL_treat, date_CLL_1line_treat, date_CLL_1line, type, type_treat)
  
# Joins on the original dataset in order to keep patients who have lost treatment status
treat_val2 <- CLL_TREAT %>%
  select(patientid) %>% 
  left_join(
    treat_val,
    by= 'patientid'
  ) %>% 
  left_join(
    CLL_all %>% select(patientid, date_CLL),
    by = 'patientid'
  ) %>% 
  mutate(
    diff_date_CLL = diff_days(date_CLL, date_CLL_treat),
    diff_date_CLL_treatment = diff_days(date_CLL_1line, date_CLL_1line_treat),
    treatment_status_treat = if_else(!is.na(date_CLL_1line_treat), 'TE-CLL', 'TN-CLL'),
    treatment_status = if_else(!is.na(date_CLL_1line), 'TE-CLL', 'TN-CLL'),
    type = if_else(treatment_status == 'TN-CLL', 'TN-CLL', type),
    type_treat = if_else(treatment_status_treat == 'TN-CLL', 'TN-CLL', type_treat)
  )

#### BOXPLOTS: Validation of dates ####
plot_dates_diff_CLL_TREAT <- treat_val2 %>% 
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
# plot_box_dates_TREAT <- ggplot(plot_dates_diff_CLL_TREAT, aes(x = category, y = value, color = category)) +
#   geom_boxplot(color = c(BLOOD[1], BLOOD[2])) +
#   ylim(-100,100) +
#   labs(
#     title = 'Figure S13: Difference in days between events \n(DALY-CARE vs. CLL TREAT)',
#     x = '',
#     y = 'Difference in days') +
#   theme_minimal() +
#   theme(
#     plot.title = element_text(size = 20, face = 'bold'),
#     axis.title.y = element_text(size = 15),
#     axis.title.x = element_text(size = 15),
#     axis.text.y = element_text(size = 15),
#     axis.text.x = element_text(size = 15)
#   )
# 
# plot_box_dates_TREAT
# 
# ggsave(filename = "box_treat.svg", plot = plot_box_dates_TREAT, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height =30, width =25, units = "cm", dpi = 300, device = "svg")


# hist
ggplot(plot_dates_diff_CLL_TREAT, aes(x = value, fill = category)) +
  geom_histogram(binwidth = 10, position = 'dodge') + 
  xlim(-100, 100) +
  facet_wrap(~ category)



# Median and IQR
plot_dates_diff_CLL_TREAT %>% 
  group_by(category) %>% 
  summarise(
    median = median(value, na.rm = T),
    iqr_lower = quantile(value, 0.25, na.rm = T),
    iqr_upper = quantile(value, 0.75, na.rm = T),
    .groups = 'drop'
  )

# Number of outliers
plot_dates_diff_CLL_TREAT %>% 
  filter(value > 100 | value < -100) %>%
  count(category)

#
plot_dates_diff_CLL_TREAT %>% 
  filter(value < 30 & value > -30) %>% 
  count(category) %>% 
  dplyr::rename(n_fil = n) %>% 
  left_join(
    plot_dates_diff_CLL_TREAT %>% count(category),
    by = 'category'
  ) %>% 
  mutate(
    count = n_fil / n * 100
  )

plot_dates_diff_CLL_TREAT %>% count(category)


#### CONFUSION MATRIXES: Validation of Categories ####
# CLL treatment status
plot_confusion_treatment_status_treat <- confusion_matrix(
  treat_val2, x = treatment_status, y = treatment_status_treat, type = 'combined',
  title = 'A) CLL treatment status',
  xlab = 'DALY-CARE (registry data)',
  ylab = 'CLL_TREAT (manually reviewed)',
  legend_pos = 'none'
) 

# plot_confusion_treatment_status_treat


# Concordance
round(treat_val2 %>% filter(treatment_status == treatment_status_treat) %>% nrow() / treat_val2 %>% nrow() * 100, 1)

# Confusion matrix: treatment type
plot_confusion_treatment_type_treat <- confusion_matrix(
  treat_val2, x = type, y = type_treat, type = 'combined',
  title = 'B) CLL treatment type',
  xlab = 'DALY-CARE (registry data)',
  ylab = 'CLL_TREAT (manually reviewed)'
)

# plot_confusion_treatment_type_treat

# Concordance
round(treat_val2 %>% filter(type == type_treat) %>% nrow() / treat_val2 %>% nrow() * 100, 1)

#### Combining confusion matrixes ####

conf_treat <- (plot_confusion_treatment_status_treat  | plot_confusion_treatment_type_treat) +
  plot_annotation(
    title = 'Supplemental Figure S1: DALY-CARE vs. CLL_TREAT', 
    theme = theme(plot.title = element_text(size = 30, face = 'bold'))
  )

# conf_treat

ggsave(filename = "conf_treat.svg", plot = conf_treat, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/", height =30, width =60, units = "cm", dpi = 300, device = "svg")
