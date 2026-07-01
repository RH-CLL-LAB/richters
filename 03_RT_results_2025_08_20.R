# This script creates a table 1 and analyses the final RT and dnDLBCL cohort using Kaplan-Meier, cum inc, cox etc.
# Auhtor: Andreas Katsimigas
# Sys.Date() "2025-03-25"

setwd("/ngc/projects2/dalyca_r/andkat_r")
source('/ngc/projects2/dalyca_r/andkat_r/Functions/AK_functions.R')
source("/ngc/projects2/dalyca_r/clean_r/load_dalycare_package.R")

library(ggsurvfit)
library(ggpubr)
library(survminer)
library(survival)
library(ggplot2)
library(scales)
library(gridExtra)
library(grid)
library(patchwork)
palette(BLOOD)
library(knitr)
library(glue)
library(table1)
library(htmltools)
library(arrow)

# Load relevant data
RT_clean4 <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_clean4.rds')
RT_treat <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_treat.rds')


#### Median follow-up time and median time to RT ####
# Median FU from time of CLL (excluding concurrent)
RT_clean4 %>% 
  filter(diagnosis %in% c('CLL', 'SLL')) %>% 
  filter(group3_RT_denovo != 'Concurrent CLL/RT' | RT == 0) %>% 
  mutate(
    time_CLL_death_fu = diff_years(date_CLL, date_death_fu_RT) # RT censors because patients are no longer at risk of an event after that. 
  ) %>% 
  summarise(
    fu_median_CLL_death_fu = median(time_CLL_death_fu, na.rm = T),
    fu_iqr_lower = quantile(time_CLL_death_fu, 0.25, na.rm = T),
    fu_iqr_upper = quantile(time_CLL_death_fu, 0.75, na.rm = T),
    .groups = 'drop'
  )

# Median FU from time of 1st line (DLBCL-RT/dnDLBCL)
RT_treat %>% 
  # group_by(group2_RT_denovo) %>%
  summarise(
    fu_median_1line_death_fu = median(time_treatment_death_fu, na.rm = T),
    fu_iqr_lower = quantile(time_treatment_death_fu, 0.25, na.rm = T),
    fu_iqr_upper = quantile(time_treatment_death_fu, 0.75, na.rm = T),
    .groups = 'drop'
  )


# KM_AK(
#   RT_treat, fit_fu, 
#   title = 'Follow-up', legend_labs = c("dnDLBCL","RT:CLL-untreated", "RT:CLL-treated"), 
#   ylab = 'Probability of being followed', xlab = 'Time from first-line treatment (years)', legend = 'none',
#   palette = c(BLOOD[1], BLOOD[2], BLOOD[3])
# )


# CLL + RT group
quantile(prodlim(Hist(time_CLL_death_fu, status) ~ 1,
                 data = RT_clean4 %>% filter(diagnosis %in% c('CLL', 'SLL') | RT == 1),
                 reverse=TRUE)) #<- Median FU time (years)


# UNTREATED + TREATED
# From: CLL/SLL
quantile(prodlim(Hist(time_CLL_death_fu, status) ~ group2_CLL,
                 data = RT_clean4,
                 reverse=TRUE)) #<- Median FU time (years)

# From: RT/dnDLBCL combined group
quantile(prodlim(Hist(time_lymphoma_death_fu, status) ~ 1,
                 data = RT_clean4,
                 reverse=TRUE)) #<- Median FU time (years)

# From: RT/dnDLBCL subgroups 
quantile(prodlim(Hist(time_lymphoma_death_fu, status) ~ group2_RT_denovo,
                 data = RT_clean4,
                 reverse=TRUE)) #<- Median FU time (years)


# TREATED only
# From: CLL/SLL
quantile(prodlim(Hist(time_CLL_death_fu, status) ~ group2_CLL,
                 data = RT_treat,
                 reverse=TRUE)) #<- Median FU time (years)

# From: RT/dnDLBCL combined group
quantile(prodlim(Hist(time_lymphoma_death_fu, status) ~ 1,
                 data = RT_treat,
                 reverse=TRUE)) #<- Median FU time (years)

#From: RT/dnDLBCL subgroups
quantile(prodlim(Hist(time_lymphoma_death_fu, status) ~ group2_RT_denovo,
                 data = RT_treat,
                 reverse=TRUE)) #<- Median FU time (years)



# Why is the follow up so long for RT patients? Doesnt really make sense when looking at the data
RT_clean4 %>% 
  filter(group2 == 'RT-T', treatment_1line == 1) %>% 
  select(group2, date_RT, date_lymphoma, date_death_fu, time_lymphoma_death_fu, status, date_death) %>% 
  arrange(desc(time_lymphoma_death_fu))



# Median time to RT from CLL treatment

RT_clean4 %>% 
  filter(group2_RT_denovo == 'RT-T') %>% 
  mutate(
    days_CLL_treatment_RT = diff_days(date_CLL, date_RT),
    years_CLL_treatment_RT = diff_years(date_CLL, date_RT),
  ) %>% 
  summarise(
    median = mean(years_CLL_treatment_RT, na.rm = T),
    Q1 = quantile(years_CLL_treatment_RT, 0.25),
    Q3 = quantile(years_CLL_treatment_RT, 0.75)
  )
           

#### TABLE old: Baseline characteristics ####
# Table 1 at DLBCL/RT diagnosis and a few variables at CLL-diagnosis (prefix 'CLL_') for all included patients
RT_as_CLL <- RT_clean4 %>%
  filter(RT == 1) %>%
  mutate(
    group_table1 = 'CLL-NoRT',
    treatment_status_table1 = '') %>%
  select(patientid, age_CLL, sex, CLL_binet, CLL_IGHV, CLL_FISH, CLL_tp53_mut, group_table1, treatment_status_table1)


df_table1 <- RT_clean4 %>%
  # bind_rows(RT_as_CLL) %>%
  mutate(
    group_table1 = case_when(
      group_table1 == 'CLL-NoRT' & CLL_treatment == 1 ~ 'TE-CLL',
      group_table1 == 'CLL-NoRT' & CLL_treatment == 0 ~ 'TN-CLL',
      T ~ group_table1),
    treatment_status_table1 = if_else(group_table1 %in% c('TN-CLL', 'TE-CLL'), 'CLL-NoRT', treatment_status_table1),
    group_table1 = factor(group_table1, levels = c('dnDLBCL', 'RT:TN-CLL', 'RT:TE-CLL', 'TN-CLL', 'TE-CLL')),
    treatment_status_table1 = factor(treatment_status_table1, levels = c('Treated DLBCL-RT/dnDLBCL', 'Untreated DLBCL-RT', 'CLL-NoRT'))
  )

# Adjusts categorical variables to not include missing in percentage calculations and remove the percentage from the Missing rows.
rndr_cat <- function(x, ...) render.categorical.default(x, ..., na.is.category = F)
rndr_missing <- function(x, ...) c('Missing' = sum(is.na(x)))
#Adjusts continuous variables to only include Median and [IQR1,IQR3]
rndr_cont <- c('Median [IQR]' = 'Median [Q1;Q3]')
# Adjusts labels
{
  label(df_table1$LDH_diagnosis) <- 'LDH (U/L)'
  label(df_table1$years_CLL_RT) <- 'Time from CLL to RT (years)'
  label(df_table1$age_lymphoma) <- 'Age at RT/dnDLBCL diagnosis'
  label(df_table1$group_years) <- 'Year of RT/dnDLBCL diagnosis, n (%)'
  label(df_table1$CCI_cat) <- 'CCI, n (%)'
  label(df_table1$age_CLL) <- 'Age at CLL diagnosis'
  label(df_table1$sex) <- 'Sex, n (%)'
  label(df_table1$CLL_binet) <- 'Binet stage, n (%)'
  label(df_table1$CLL_IGHV) <- 'IGHV status, n (%)'
  label(df_table1$CLL_FISH) <- 'FISH, n (%)'
  label(df_table1$CLL_tp53_mut) <- 'TP53 mutation, n (%)'
  label(df_table1$CLL_tp53_ab) <- 'TP53 aberration, n (%)'
  label(df_table1$PS_dia_cat) <- 'ECOG performance status, n (%)'
  # label(df_table1$NMI_cat) <- 'NMI, n(%)'
  label(df_table1$AA_stage_diagnosis) <- 'Ann Arbor stage, n (%)'
  label(df_table1$HB_gdL_dia_cat) <- 'Hemoglobin (g/dL), n (%)'
  label(df_table1$B2M_dia_cat) <- 'Beta-2-micoglobulin (mg/L), n(%)'
  label(df_table1$WBC_dia_cat) <- 'WBC (x 10⁹), n (%)'
  label(df_table1$TRC_dia_cat) <- 'Platelets (x 10⁹), n (%)'
  label(df_table1$IgA_dia_cat) <- 'IgA (g/L), n (%)'
  label(df_table1$IgG_dia_cat) <- 'IgG (g/L), n (%)'
  label(df_table1$IgM_dia_cat) <- 'IgM (g/L), n (%)'
  label(df_table1$n_nodal_dia_cat) <- 'Extranodal areas, n (%)'
  label(df_table1$n_extranodal_dia_cat) <- 'Extranodal areas, n (%)'
  label(df_table1$largest_tumor_dia_cat) <- 'Largest tumor (cm), n (%)'
  label(df_table1$CLL_treatment_and_type) <- 'CLL treatment across all lines, n (%)'
}


table_1 <- table1(
  ~ age_lymphoma+age_CLL+sex+years_CLL_RT+
    group_years+CCI_cat++LDH_diagnosis+
    CLL_binet+CLL_IGHV+CLL_FISH+CLL_tp53_mut+CLL_tp53_ab+CLL_treatment_and_type
  | treatment_status_table1*group_table1, overall = F,
  render.categorical = rndr_cat, render.missing = rndr_missing, render.continuous = rndr_cont,
  df_table1 %>% filter(!is.na(group6_all))
)

table_1

save_html(table_1, '/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/table_1.html')


# Table 1 long
table_1_long <- table1(
  ~ age_lymphoma+age_CLL+sex+years_CLL_RT+
    group_years+CCI_cat++LDH_diagnosis+
    CLL_binet+CLL_IGHV+CLL_FISH+CLL_tp53_mut + CLL_treatment_and_type+
    PS_dia_cat + AA_stage_diagnosis + n_nodal_dia_cat + n_extranodal_dia_cat + n_extranodal_dia_cat + largest_tumor_dia_cat+
    HB_gdL_dia_cat + WBC_dia_cat + TRC_dia_cat + IgA_dia_cat + IgG_dia_cat + IgM_dia_cat + B2M_dia_cat
  | treatment_status_table1*group_table1, overall = F,
  # topclass = 'Rtable1-zebra',
  render.categorical = rndr_cat, render.missing = rndr_missing, render.continuous = rndr_cont,
  df_table1 %>% filter(!is.na(group6_all))
)

table_1_long

save_html(table_1_long, '/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/table_1_long.html')




#### TABLE 1: Baseline (CLL-NoRT vs. DLBCL-RT) ####
RT_as_CLL <- RT_clean4 %>%
  filter(RT == 1) %>% 
  mutate(
    group_table1 = 'CLL-NoRT',
    treatment_status_table1 = 'DLBCL-RT') %>%
  select(patientid, age_CLL, sex, CLL_binet, CLL_IGHV, CLL_FISH, CLL_tp53_mut, group_table1, treatment_status_table1)


df_table_x1 <- RT_clean4 %>%
  filter(RT == 1 | diagnosis %in% c('SLL', 'CLL')) %>% 
  filter(group3_RT_denovo != 'Concurrent CLL/RT' | is.na(group3_RT_denovo)) %>% 
  # bind_rows(RT_as_CLL) %>%
  mutate(
    overgroup_table1 = if_else(RT == 1, 'DLBCL-RT', 'CLL-NoRT'),
    group_table1 = case_when(
      overgroup_table1 == 'CLL-NoRT' & CLL_treatment == 1 ~ 'TE-CLL',
      overgroup_table1 == 'CLL-NoRT' & CLL_treatment == 0 ~ 'TN-CLL',
      group2_rename == 'RT:TN-CLL' ~ 'RT:TN-CLL',
      group2_rename == 'RT:TE-CLL' ~ 'RT:TE-CLL',
      T ~ NA),
    group_table1 = factor(group_table1, levels = c('TN-CLL', 'TE-CLL', 'RT:TN-CLL', 'RT:TE-CLL')),
    overgroup_table1 = factor(overgroup_table1, levels = c('CLL-NoRT', 'DLBCL-RT'))
  )

# Adjusts categorical variables to not include missing in percentage calculations and remove the percentage from the Missing rows.
rndr_cat <- function(x, ...) render.categorical.default(x, ..., na.is.category = F)
# rndr_missing <- function(x, ...) c('Missing' = sum(is.na(x))) # without pct begind the number
rndr_missing <- function(x, ...){
  n <- sum(is.na(x))
  pct <- round(n / length(x) * 100, 1)
  c('Missing' = paste0(sum(is.na(x)), ' (', pct, '%)'))
  } 
#Adjusts continuous variables to only include Median and [IQR1,IQR3]
rndr_cont <- c('Median [IQR]' = 'Median [Q1;Q3]')
# Adjusts labels
{
  label(df_table_x1$LDH_diagnosis) <- 'LDH (U/L)'
  label(df_table_x1$years_CLL_RT) <- 'Time from CLL to RT (years)'
  label(df_table_x1$age_lymphoma) <- 'Age at RT/dnDLBCL diagnosis'
  label(df_table_x1$group_years) <- 'Year of RT/dnDLBCL diagnosis, n (%)'
  label(df_table_x1$CCI_cat) <- 'CCI, n (%)'
  label(df_table_x1$age_CLL) <- 'Age at CLL diagnosis'
  label(df_table_x1$sex) <- 'Sex, n (%)'
  label(df_table_x1$CLL_binet) <- 'Binet stage, n (%)'
  label(df_table_x1$CLL_IGHV) <- 'IGHV status, n (%)'
  label(df_table_x1$CLL_FISH) <- 'FISH, n (%)'
  label(df_table_x1$CLL_tp53_mut) <- 'TP53 mutation, n (%)'
  label(df_table_x1$CLL_tp53_ab) <- 'TP53 aberration, n (%)'
  label(df_table_x1$PS_dia_cat) <- 'ECOG performance status, n (%)'
  # label(df_table_x1$NMI_cat) <- 'NMI, n(%)'
  label(df_table_x1$AA_stage_diagnosis) <- 'Ann Arbor stage, n (%)'
  label(df_table_x1$HB_gdL_dia_cat) <- 'Hemoglobin (g/dL), n (%)'
  label(df_table_x1$B2M_dia_cat) <- 'Beta-2-micoglobulin (mg/L), n(%)'
  label(df_table_x1$WBC_dia_cat) <- 'WBC (x 10⁹), n (%)'
  label(df_table_x1$TRC_dia_cat) <- 'Platelets (x 10⁹), n (%)'
  label(df_table_x1$IgA_dia_cat) <- 'IgA (g/L), n (%)'
  label(df_table_x1$IgG_dia_cat) <- 'IgG (g/L), n (%)'
  label(df_table_x1$IgM_dia_cat) <- 'IgM (g/L), n (%)'
  label(df_table_x1$n_nodal_dia_cat) <- 'Extranodal areas, n (%)'
  label(df_table_x1$n_extranodal_dia_cat) <- 'Extranodal areas, n (%)'
  label(df_table_x1$largest_tumor_dia_cat) <- 'Largest tumor (cm), n (%)'
  label(df_table_x1$CLL_treatment_and_type) <- 'CLL treatment across all lines, n (%)'
}


table_x1 <- table1(
  ~ age_CLL+sex+
    CLL_binet+CLL_IGHV+CLL_FISH+CLL_tp53_mut+CLL_tp53_ab+CLL_treatment_and_type
  | overgroup_table1*group_table1, overall = F,
  render.categorical = rndr_cat, render.missing = rndr_missing, render.continuous = rndr_cont,
  df_table_x1
)

table_x1

save_html(table_x1, '/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/table_1_cuminc.html')

#### TABLE 2: Baseline (dnDLBCL, RT:TN-CLL, RT:TE-CLL) ####
df_table_x2 <- RT_treat %>% 
  filter(!is.na(group2_rename))
  

# Adjusts categorical variables to not include missing in percentage calculations and remove the percentage from the Missing rows.
rndr_cat <- function(x, ...) render.categorical.default(x, ..., na.is.category = F)

# rndr_missing <- function(x, ...) c('Missing' = sum(is.na(x))) # without pct begind the number
rndr_missing <- function(x, ...){
  n <- sum(is.na(x))
  pct <- n / length(x) * 100
  c('Missing' = paste0(sum(is.na(x)), ' (', sprintf('%.1f', pct), '%)'))
} 

#Adjusts continuous variables to only include Median and [IQR1,IQR3]
rndr_cont <- c('Median [IQR]' = 'Median [Q1;Q3]')
# Adjusts labels
{
  label(df_table_x2$LDH_diagnosis) <- 'LDH (U/L)'
  label(df_table_x2$years_CLL_RT) <- 'Time from CLL to DLBCL-RT diagnosis (years)'
  label(df_table_x2$age_lymphoma) <- 'Age at DLBCL-RT/dnDLBCL diagnosis (years)'
  label(df_table_x2$group_years) <- 'Year of DLBCL-RT/dnDLBCL diagnosis, n (%)'
  label(df_table_x2$CCI_cat) <- 'CCI, n (%)'
  label(df_table_x2$age_CLL) <- 'Age at CLL diagnosis (years)'
  label(df_table_x2$sex) <- 'Sex, n (%)'
  label(df_table_x2$CLL_binet) <- 'Binet stage, n (%)'
  label(df_table_x2$CLL_IGHV) <- 'IGHV status, n (%)'
  label(df_table_x2$CLL_FISH) <- 'FISH, n (%)'
  label(df_table_x2$CLL_tp53_mut) <- 'TP53 mutation, n (%)'
  label(df_table_x2$CLL_tp53_ab) <- 'TP53 aberration, n (%)'
  label(df_table_x2$PS_dia_cat) <- 'ECOG performance status, n (%)'
  # label(df_table_x2$NMI_cat) <- 'NMI, n(%)'
  label(df_table_x2$AA_stage_diagnosis) <- 'Ann Arbor stage, n (%)'
  label(df_table_x2$HB_gdL_dia_cat) <- 'Hemoglobin (g/dL), n (%)'
  label(df_table_x2$B2M_dia_cat) <- 'Beta-2-micoglobulin (mg/L), n(%)'
  label(df_table_x2$WBC_dia_cat) <- 'WBC (x 10⁹), n (%)'
  label(df_table_x2$TRC_dia_cat) <- 'Platelets (x 10⁹), n (%)'
  label(df_table_x2$IgA_dia_cat) <- 'IgA (g/L), n (%)'
  label(df_table_x2$IgG_dia_cat) <- 'IgG (g/L), n (%)'
  label(df_table_x2$IgM_dia_cat) <- 'IgM (g/L), n (%)'
  label(df_table_x2$n_nodal_dia_cat) <- 'Extranodal areas, n (%)'
  label(df_table_x2$n_extranodal_dia_cat) <- 'Extranodal areas, n (%)'
  label(df_table_x2$largest_tumor_dia_cat) <- 'Largest tumor (cm), n (%)'
  label(df_table_x2$CLL_treatment_and_type) <- 'CLL treatment type, n (%)'
}


table_x2 <- table1(
  ~ age_lymphoma+age_CLL+sex+years_CLL_RT+
    group_years+CCI_cat++LDH_diagnosis+
    CLL_binet+CLL_IGHV+CLL_FISH+CLL_tp53_mut+CLL_tp53_ab+CLL_treatment_and_type
  | group2_rename, overall = F,
  render.categorical = rndr_cat, render.missing = rndr_missing, render.continuous = rndr_cont,
  df_table_x2
)

table_x2

save_html(table_x2, '/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/tabel_baseline_DLBCL.html')

# Median time from CLL to RT excluding concurrent
RT_treat %>% 
  filter(diagnosis != 'DLBCL') %>% 
  group_by(group3_RT_denovo) %>%
  # group_by(group2_rename) %>% 
  summarise(
    median = mean(years_CLL_RT, na.rm = T),
    Q1 = quantile(years_CLL_RT, 0.25),
    Q3 = quantile(years_CLL_RT, 0.75)
  )





#### TABLE 2: CLL treatment ####
RT_clean4 <- RT_clean4 %>% 
  mutate(
    group_CLL_tx = case_when(
      group2_CLL == 'CLL -RT' ~ 'CLL-NoRT',
      group2_CLL == 'RT-T' ~ 'RT:TE-CLL',
      T ~ NA
    )
  ) 

# CLL treatment
group_totals_CLL <- RT_clean4 %>% 
  filter(CLL_treatment == 1) %>% 
  count(group_CLL_tx, name = 'group_total') 


table_tx_CLL_raw <- RT_clean4 %>% 
  filter(!is.na(group_CLL_tx)) %>% 
  filter(CLL_treatment == 1) %>% 
  select(patientid, group_CLL_tx, chemo_CLL, targeted_CLL, immuno_CLL) %>% 
  mutate(
    CLL_tx = paste(chemo_CLL, targeted_CLL, immuno_CLL, sep = '-'),
    CLL_tx = gsub('-NA|NA-', '',CLL_tx),
    CLL_tx = gsub('high-dose methotrexate', 'high dose methotrexate', CLL_tx),
    CLL_tx = gsub('fcd', 'fludarabine-cyclophosphamide', CLL_tx),
    # FC = if_else(grepl('fludarabine', CLL_tx) & grepl('cyclophosphamide', CLL_tx), 'fc', NA),
    # CLL_tx = ifelse(!is.na(FC), gsub('-fludarabine|fludarabine-|-cyclophosphamide|cyclophosphamide-', '', CLL_tx), CLL_tx),
    # CLL_tx = ifelse(!is.na(FC), paste(CLL_tx, FC, sep = '-'), CLL_tx)
    ) %>% 
  separate_rows(CLL_tx, sep = '-') %>% 
  separate_rows(CLL_tx, sep = '\\+') %>% 
  mutate(CLL_tx = if_else(CLL_tx == 'NA', NA, CLL_tx)) %>% 
  filter(!is.na(CLL_tx)) %>% 
  distinct(patientid, CLL_tx, group_CLL_tx) %>% 
  # Fixing treatment names
  mutate(
    CLL_tx = str_to_sentence(CLL_tx),
    CLL_tx = if_else(CLL_tx %in% c('Rituximab', 'Obinutuzumab', 'Cd20 antibody'), 'Anti-CD20 antibody', CLL_tx),
    CLL_tx = if_else(CLL_tx %in% c('Cop', 'Chop', 'Fc', 'Bfm', 'Asct'), toupper(CLL_tx), CLL_tx)
  ) %>% 
  count(CLL_tx, group_CLL_tx, name = 'n') %>% 
  left_join(
    group_totals_CLL,
    by = 'group_CLL_tx',
    relationship = 'many-to-many'
  ) %>% 
  mutate(
    pct = round(100 * n / group_total, 2)
  ) 
 

treatment_rare_CLL <- table_tx_CLL_raw %>% 
  group_by(CLL_tx) %>% 
  summarise(all_below = all(pct < 2)) %>% 
  filter(all_below) %>% 
  pull(CLL_tx)


table_2_CLL_treatment <- table_tx_CLL_raw %>% 
  # Converts rare treatments to 'other'
  mutate(CLL_tx = if_else(CLL_tx %in% c(treatment_rare_CLL, 'Other_chemo', 'Other_immunotherapy', 'Basic cytostatic treatment'), 'Other treatment', CLL_tx)) %>%
  group_by(group_CLL_tx, CLL_tx, group_total) %>% 
  summarise(n = sum(n), .groups = 'drop') %>% 
  # Creates the format in each cell (n (%)) as well as the head for each column (group n = x))
  mutate(
    pct = round(100 * n / group_total, 1),
    pct_char = if_else(pct %% 1 == 0, paste0(pct, '.0'), as.character(pct)),
    n = format(n, big.mark = ',', scientific = F),
    label = paste0(n, ' (', pct_char, '%)'),
    group_total = format(group_total, big.mark = ',', scientific = F),
    group_total = str_trim(group_total),
    group_label = glue('{group_CLL_tx} (n = {group_total})')
  ) %>% 
  arrange(desc(n)) %>% 
  select(-n, -group_total, -group_CLL_tx, -pct, -pct_char) %>% 
  pivot_wider(
    names_from = group_label,
    values_from = label,
    values_fill = '0 (0.0)'
  ) %>% 
  mutate(
    row_order = if_else(CLL_tx %in% c('Ibrutinib', 'Anti-CD20 antibody', 'Idelalisib', 'Alemtuzumab', 'Venetoclax'), 1, 0)
  ) %>% 
  arrange(row_order) %>% 
  select(-row_order)

table_2_CLL_treatment 


# Writes file
write_csv(table_2_CLL_treatment, '/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/supplementary/table_CLL_treatment.csv')


#### FIGURE 3: Kaplan-Meier curve (TFS/OS) ####

# MAIN COHORT
# KM TFS
fit_TFS <- survfit(Surv(time_1line_2line_death_fu, death_fu_2line) ~ group2_rename, RT_treat)
pairwise_survdiff(Surv(time_1line_2line_death_fu, death_fu_2line) ~ group2_RT_denovo, 
                  RT_treat, p.adjust.method = 'none')

KM_TFS <- KM_AK(
  RT_treat, fit_TFS, 
  title = 'A) Treatment-free survival (main cohort)', 
  legend_labs = c("dnDLBCL","RT:TN-CLL", "RT:TE-CLL"),
  ylab = 'Probability of survival w/o second-line', xlab = 'Time from first-line treatment (years)', legend = 'none',
  palette = c(BLOOD[1], BLOOD[2], BLOOD[3])
)


# KM OS
fit_OS <- survfit(Surv(time_treatment_death_fu, status) ~ group2_RT_denovo, RT_treat)
pairwise_survdiff(Surv(time_treatment_death_fu, status) ~ group2_rename, 
                  RT_treat, p.adjust.method = 'none')

KM_OS <- KM_AK(
  RT_treat, fit_OS, 
  title = 'B) Overall survival (main cohort)', 
  legend_labs = c("dnDLBCL","RT:TN-CLL", "RT:TE-CLL"),
  ylab = 'Probability of survival', xlab = 'Time from first-line treatment (years)', legend = 'right',
  palette = c(BLOOD[1], BLOOD[2], BLOOD[3])
) 


# HIGH VALIDITY (run script "06_RT_sensitivity analyses" first)
hv_cohort <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/RT/Data/high_validity_cohort.parquet') %>% collect()

# TFS
fit_TFS_hv <- survfit(Surv(time_TFS, event_TFS) ~ group2_rename, hv_cohort)
pairwise_survdiff(Surv(time_TFS, event_TFS) ~ group2_rename, hv_cohort, p.adjust.method = 'none')

KM_TFS_hv <- KM_AK(
  hv_cohort, fit_TFS_hv,
  title = 'C) Treatment-free survival (high validity)',
  legend_labs = c("dnDLBCL","RT:TN-CLL", "RT:TE-CLL"),
  ylab = 'Probability of survival w/o second-line', xlab = 'Time from first-line treatment (years)', legend = 'none',
  palette = c(BLOOD[1], BLOOD[2], BLOOD[3])
)


# OS
fit_OS_hv <- survfit(Surv(time_OS, event_OS) ~ group2_rename, hv_cohort)
pairwise_survdiff(Surv(time_OS, event_OS) ~ group2_rename, hv_cohort, p.adjust.method = 'none')

KM_OS_hv <- KM_AK(
  hv_cohort, fit_OS_hv,
  title = 'D) Overall survival (high validity)',
  legend_labs = c("dnDLBCL","RT:TN-CLL", "RT:TE-CLL"),
  ylab = 'Probability of survival', xlab = 'Time from first-line treatment (years)', legend = 'none',
  palette = c(BLOOD[1], BLOOD[2], BLOOD[3])
)


# Combination of plots
figure_3_KM <- (
  (KM_TFS$plot / KM_TFS$table / KM_TFS_hv$plot / KM_TFS_hv$table) + plot_layout(heights = c(5,1,5,1)) |
    (KM_OS$plot / KM_OS$table /  KM_OS_hv$plot / KM_OS_hv$table)  +  plot_layout(heights = c(5,1,5,1))
) +
  plot_annotation(
    title = 'Figure 3: Overall survival and treatment-free survival after first-line treatment', 
    theme = theme(plot.title = element_text(size = 30, face = 'bold'))
  )

# Export
ggsave(filename = "figure_3_KM.tiff", plot = figure_3_KM, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/", height = 40, width = 62, units = "cm", dpi = 300, device = "tiff", compression = 'lzw')
ggsave(filename = "figure_3_KM.svg", plot = figure_3_KM, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/", height = 40, width = 62, units = "cm", dpi = 300, device = "svg")

#### FIGURE 4: COX ####
# Cox for high-validitty cohort adjusted for age and sex
cox_OS_hv <- coxph(Surv(time_OS, event_OS) ~ group2_rename + age_lymphoma + sex, hv_cohort)
summary(cox_OS_hv)

# Schoenfeld residuals did not really show any serious probllems. 

cox_TFS_hv <- coxph(Surv(time_TFS, event_TFS) ~ group2_rename + age_lymphoma + sex, hv_cohort)
summary(cox_TFS_hv)

# COX TFS
# Original model
# cox_TFS_og <- coxph(Surv(time_1line_2line_death_fu, death_fu_2line) ~ group2_rename + age_lymphoma_cat + sex + group_years + CCI_cat + LDH_scaled, RT_treat)
# 
# # Schoenfeld residuals
# cox.zph(cox_TFS_og)
# ggcoxzph(cox.zph(cox_TFS_og), point.size = 0.1)

# Adjusted model
cox_TFS <- coxph(Surv(time_1line_2line_death_fu, death_fu_2line) ~ group2_rename + tt(age_lymphoma) + sex + group_years + strata(CCI_cat) + LDH_scaled, RT_treat,
                 tt = function(x, t, ...){
                   cbind(x,
                         x * t,
                         x * t^2
                   )
                 }
)

summary(cox_TFS)

# Comparison of models (lower is better)
# AIC(cox_TFS_og, cox_TFS)



# COX OS
# Original model
# cox_OS_og <- coxph(Surv(time_treatment_death_fu, status) ~ group2_rename + sex + age_lymphoma_cat + group_years + CCI_cat + LDH_scaled, RT_treat)
# 
# # Schoenfeld residuals
# cox.zph(cox_OS_og)
# ggcoxzph(cox.zph(cox_OS_og), point.size = 0.1)

# Adjusted model:
cox_OS <- coxph(Surv(time_treatment_death_fu, status) ~ group2_rename + tt(age_lymphoma) + sex + strata(group_years) + strata(CCI_cat) + LDH_scaled, RT_treat,
                tt = function(x, t, ...){
                  cbind(x, 
                        x * t, 
                        x * t^2
                  )
                }
)

summary(cox_OS)

# Comparison of models (lower is better)
# AIC(cox_OS_og, cox_OS)


#### FIGURE 4: Forest TFS ####
# Forest plot:
# Step 1: Create a table based on the cox regresion table
cox_TFS_table <- publish(cox_TFS)$regressionTable %>% as.data.frame()

# Step 2: Generate counts (n = xx)
# Function that extracts counts for each variable
generate_count <- function(data, col){
  df <- data.frame(Units = character(), n = integer(), stringsAsFactors = F)
  for (item in col){
    df_count <- data %>%
      count(.data[[item]]) %>%
      dplyr::rename(Units = 1) %>%
      mutate(
        Units = as.character(Units)
      )
    df <- df %>% bind_rows(df_count)
  }
  return(df)
}

forest_counts <- RT_treat %>%
  filter(!is.na(LDH_diagnosis)) %>%
  mutate(
    LDH_scaled = if_else(!is.na(LDH_scaled), 'LDH_scaled', NA)
  ) %>%
  generate_count(col = c('group2_rename', 'sex', 'LDH_scaled', 'group_years'))


# Step 3: Adjust table to fit and add counts
cox_TFS_table2 <- cox_TFS_table %>%
  mutate(
    Units = if_else(Variable == 'LDH_scaled', 'LDH_scaled', Units),
  ) %>%
  left_join(
    forest_counts,
    by = 'Units'
  ) %>%
  mutate(
    n = format(n, big.mark = ',', scientific = F),
    n = as.character(n),
    n = trim_ws(n),
    Units = if_else(Units == 'LDH_scaled', '', Units),
    Units = paste0(Units, ' (n = ', n, ')'),
    HR = HazardRatio,
    CI =  gsub('\\[|\\]', '', CI.95),
    lower = str_split_fixed(CI, ';', 2)[,1],
    upper =  str_split_fixed(CI, ';', 2)[,2],
    across(c(HR, lower, upper), ~ as.numeric(.)),
    across(c(HR, lower, upper), ~ if_else(is.na(.), 1, .)),
    p = `p-value`
  ) %>%
  filter(!grepl('age', Variable)) %>%
  mutate(
    Variable = case_when(
      Variable == 'group2_rename' ~ 'Group',
      Variable == 'sex' ~ 'Sex',
      Variable == 'group_years' ~ 'Year',
      Variable == 'LDH_scaled' ~ 'LDH',
      T ~ ''
    )
  ) %>%
  # Estimate
  mutate(
    p = gsub('[^0-9.]', '', p),
    p = as.numeric(p),
    p = round(p, 3),
    p = as.character(p),
    p = if_else(p == '0.001', '< 0.001', p),
    CI.95 = gsub('\\[', '(', CI.95),
    CI.95 = gsub('\\]', ')', CI.95),
    CI.95 = gsub(';', '-', CI.95),
    value_conc = paste0(HazardRatio, ' ', CI.95),
    value_conc = if_else(grepl('Ref', value_conc), 'Reference', value_conc)
  ) %>% 
  mutate(
    order = row_number(),
    order = factor(order, levels = order),
    order = fct_rev(order)
  )

# Adds a row in the df which will serve as headers
cox_TFS_table3 <- bind_rows(
  data.frame(
    Variable = 'Variable',
    Units = 'Levels',
    value_conc = 'HR (CI)',
    p = 'p-value'
  ),
  cox_TFS_table2
)

# Constructing the plot in 3 parts
p_TFS_mid <- cox_TFS_table3 %>% 
  ggplot(aes(y = order)) +
  theme_classic() +
  geom_point(aes(x = HR), shape = 15, size = 3) +
  geom_linerange(aes(xmin = lower, xmax = upper)) +
  geom_vline(xintercept = 1, linetype = 'dashed') +
  labs(x = 'Hazard ratio', y = '') +
  coord_cartesian(xlim = c(0, 5)) +
  theme( # Removes the y-axis
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    axis.title.y = element_blank()
  )

# Spacing the left part
size_units <- 0.6
size_value_conc <- size_units + 1.5


p_TFS_left <- cox_TFS_table3 %>% 
  ggplot(aes(y = order)) +
  geom_text(aes(x = 0, hjust = 0, label = Variable), fontface = if_else(cox_TFS_table3$Variable == 'Variable', 'bold', 'plain')) +
  geom_text(aes(x = size_units, hjust = 0, label = Units), fontface = if_else(cox_TFS_table3$Units == 'Levels', 'bold', 'plain')) +
  geom_text(aes(x = size_value_conc, hjust = 0, label = value_conc), fontface = if_else(cox_TFS_table3$value_conc == 'HR (CI)', 'bold', 'plain')) +
  theme_void() +
  coord_cartesian(xlim = c(0,5))

p_TFS_right <- cox_TFS_table3 %>% 
  ggplot(aes(y = order)) +
  geom_text(aes(x = 0, hjust = 0, label = p), fontface = if_else(cox_TFS_table3$p == 'p-value', 'bold', 'plain')) +
  theme_void() +
  coord_cartesian(xlim = c(0,5)) 


# Spacing the plot
size_left <- 55
size_mid <- 20
size_right <- 5

layout_forest <- c(
  area(t = 0, l = 0, b = 30, r = size_left),
  area(t = 1, l = 35 , b = 30, r = size_left + 1 + size_mid),
  area(t = 0, l = size_left + 1 + size_mid + 2, b = 30, r = size_left + 1 + size_mid + 1 + size_right)
)

# Combining to create the TFS plot
p_forest_TFS <- p_TFS_left + p_TFS_mid + p_TFS_right + 
  plot_layout(design = layout_forest) +
  plot_annotation(
    title = 'A) Treatment-free survival'
  ) &
  theme(
    plot.title = element_text(size = 14, face  = 'bold'),
  )


#### FIGURE 4: Forest OS ####
# Forest plot:
# Step 1: Create a table based on the cox regresion table
cox_OS_table <- publish(cox_OS)$regressionTable %>% as.data.frame()

# Step 3: Adjust table to fit "plotConfidence" and add counts
cox_OS_table2 <- cox_OS_table %>%
  mutate(
    Units = if_else(Variable == 'LDH_scaled', 'LDH_scaled', Units),
  ) %>%
  left_join(
    forest_counts,
    by = 'Units'
  ) %>%
  mutate(
    n = format(n, big.mark = ',', scientific = F),
    n = as.character(n),
    n = trim_ws(n),
    Units = if_else(Units == 'LDH_scaled', '', Units),
    Units = paste0(Units, ' (n = ', n, ')'),
    HR = HazardRatio,
    CI =  gsub('\\[|\\]', '', CI.95),
    lower = str_split_fixed(CI, ';', 2)[,1],
    upper =  str_split_fixed(CI, ';', 2)[,2],
    across(c(HR, lower, upper), ~ as.numeric(.)),
    across(c(HR, lower, upper), ~ if_else(is.na(.), 1, .)),
    p = `p-value`
  ) %>%
  filter(!grepl('age', Variable)) %>%
  mutate(
    Variable = case_when(
      Variable == 'group2_rename' ~ 'Group',
      Variable == 'sex' ~ 'Sex',
      Variable == 'LDH_scaled' ~ 'LDH',
      T ~ ''
    )
  ) %>%
  # Estimate
  mutate(
    p = gsub('[^0-9.]', '', p),
    p = as.numeric(p),
    p = round(p, 3),
    p = as.character(p),
    p = if_else(p == '0.001', '< 0.001', p),
    CI.95 = gsub('\\[', '(', CI.95),
    CI.95 = gsub('\\]', ')', CI.95),
    CI.95 = gsub(';', '-', CI.95),
    value_conc = paste0(HazardRatio, ' ', CI.95),
    value_conc = if_else(grepl('Ref', value_conc), 'Reference', value_conc),
  ) %>% 
  mutate(
    order = row_number(),
    order = factor(order, levels = order),
    order = fct_rev(order)
  )


# Adds a row in the df which will serve as headers
cox_OS_table3 <- bind_rows(
  data.frame(
    Variable = 'Variable',
    Units = 'Levels',
    value_conc = 'HR (CI)',
    p = 'p-value'
  ),
  cox_OS_table2
)


# Build plot
p_OS_mid <- cox_OS_table3 %>% 
  ggplot(aes(y = order)) +
  theme_classic() +
  geom_point(aes(x = HR), shape = 15, size = 3) +
  geom_linerange(aes(xmin = lower, xmax = upper)) +
  geom_vline(xintercept = 1, linetype = 'dashed') +
  labs(x = 'Hazard ratio', y = '') +
  coord_cartesian(xlim = c(0, 5)) +
  theme( # Removes the y-axis
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    axis.title.y = element_blank()
  )



p_OS_left <- cox_OS_table3 %>% 
  ggplot(aes(y = order)) +
  geom_text(aes(x = 0, hjust = 0, label = Variable), fontface = if_else(cox_OS_table3$Variable == 'Variable', 'bold', 'plain')) +
  geom_text(aes(x = size_units, hjust = 0, label = Units), fontface = if_else(cox_OS_table3$Units == 'Levels', 'bold', 'plain')) +
  geom_text(aes(x = size_value_conc, hjust = 0, label = value_conc), fontface = if_else(cox_OS_table3$value_conc == 'HR (CI)', 'bold', 'plain')) +
  theme_void() +
  coord_cartesian(xlim = c(0,5))

p_OS_right <- cox_OS_table3 %>% 
  ggplot(aes(y = order)) +
  geom_text(aes(x = 0, hjust = 0, label = p), fontface = if_else(cox_OS_table3$p == 'p-value', 'bold', 'plain')) +
  theme_void() +
  coord_cartesian(xlim = c(0,5)) 


p_forest_OS <- p_OS_left + p_OS_mid + p_OS_right + 
  plot_layout(design = layout_forest) +
  plot_annotation(
    title = 'B) Overall survival'
  ) &
  theme(
    plot.title = element_text(size = 14, face  = 'bold'),
  )


#### FIGURE 4: Final plot ####
# Combining to create the OS plot

figure_4_forest <- wrap_elements(p_forest_TFS) / wrap_elements(p_forest_OS) +
  plot_layout(
    heights = c(nrow(cox_TFS_table3), nrow(cox_OS_table3)) 
  ) +
  plot_annotation(
    title = 'Figure 4: Multivariable treatment-free survival and overall survival', 
    theme = theme(plot.title = element_text(size = 20, face = 'bold'))
  )

ggsave(filename = "figure_4_forest.tiff", plot = figure_4_forest, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/", height = 30, width = 35, units = "cm", dpi = 300, device = "tiff", compression = 'lzw')
ggsave(filename = "figure_4_forest.svg", plot = figure_4_forest, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/", height = 30, width = 35, units = "cm", dpi = 300, device = "svg")