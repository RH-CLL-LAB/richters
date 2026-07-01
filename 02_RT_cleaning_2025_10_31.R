# The aim of this script is to clean the cohorts before analysis.
# Author: Andreas Katsimigas
# Sys.Date() "2025-03-24"

source("/ngc/projects2/dalyca_r/clean_r/load_dalycare_package.R")
library(arrow)

#### CLL treatment ####
# Definint CLL treatment based on the treatment table
source('/ngc/projects2/dalyca_r/andkat_r/RT/Scripts/source_CLL_treatment_table_2025_10_31.R')
RT_combined2 <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_combined2.parquet') %>% collect()

#### Cleaning LYFO treatments ####
RT_combined2 <- RT_combined2 %>%
  # Definition of treamtent timings
  mutate(
    days_CLL_lymphoma = diff_days(date_CLL, date_lymphoma),
    date_1line = pmin(date_chemo_start_1st_line, date_immuno_start_1st_line, na.rm = T),
    date_1line_end = pmax(date_chemo_end_1st_line, date_immuno_end_1st_line, na.rm = T),
    date_2line = pmin(date_chemo_start_2nd_line, date_immuno_start_2nd_line, na.rm = T),
    date_2line_end =  pmax(date_chemo_end_2nd_line, date_immuno_end_2nd_line, na.rm = T),
    days_lymphoma_1line = diff_days(date_lymphoma, date_1line),
    days_lymphoma_1line_end = diff_days(date_lymphoma, date_1line_end),
    days_lymphoma_2line = diff_days(date_lymphoma, date_2line),
    days_lymphoma_2line_end = diff_days(date_lymphoma, date_2line_end)
  ) %>% 
  mutate(
    lymphoma_timing = case_when(
      RT == 0 & diagnosis != 'DLBCL' ~ 1, # 1: No lymphoma
      days_lymphoma_1line >= -7 ~ 2, # 2: Lymphoma before 1st line (up to 7 days into 1st line)
      days_lymphoma_1line < -7 & days_lymphoma_1line_end >= 30 ~ 3, # 3: Lymphoma during 1st line (except the first 7 days)
      days_lymphoma_1line_end < 0 & (days_lymphoma_2line >= -7 | is.na(days_lymphoma_2line)) ~ 4, # 4: Lymphoma between 1st and 2nd line (up to 7 days into 2nd line)
      days_lymphoma_2line < -7 & days_lymphoma_2line_end >= 30 ~ 5, # 5: Lymphoma during 2nd line treatment (except the first 7 days)
      days_lymphoma_2line_end < 0 ~ 6, # 6: Lymphoma after 2nd line
      T ~ 7 # 7: Added to avoid weird bug later
    )
  )
# The work begins: Columns are adjusted according to when RT occourred.
RT_master <- RT_combined2 %>%
  # CLL/SLL treatment salvaged from LYFO before cleaning
  # LYFO data is removed for all (diagnosis, 1st line and 2nd line) for those with no lymphoma diagnosis
  mutate(
    across(ends_with(c('_diagnosis', '_1st_line', '_2nd_line')), ~ if_else(lymphoma_timing == 1, NA, .))
  ) %>%
  # 2: Lymphoma before 1st line (up to 7 days into 1st line) - No changes
  # 3: Lymphoma during 1st line (except the first 7 days) - Inserts date lymphoma as date of treatment start
  mutate(
    across(c(date_chemo_start_1st_line, date_immuno_start_1st_line), ~ if_else(lymphoma_timing == 3, date_lymphoma, .))
  ) %>%
  # 4: Lymphoma between 1st and 2nd line (up to 7 days into 2nd line)
  # Clears data from LYFO (1st line)
  mutate(
    across(ends_with('_1st_line'), ~ if_else(lymphoma_timing == 4, NA, .))
  ) %>%
  # Clears data from LYFO (2nd line)
  mutate(
    across(ends_with('_2nd_line'), ~ if_else(lymphoma_timing == 4, NA, .))
  ) %>%
  # 5: Lymphoma during 2nd line treatment (except the first 7 days)
  # Clears data from LYFO (1st)
  mutate(
    across(ends_with('_1st_line'), ~ if_else(lymphoma_timing == 5, NA, .))
  ) %>%
  # Clears LYFO data (2nd line)
  mutate(
    across(ends_with('_2nd_line'), ~ if_else(lymphoma_timing == 5, NA, .))
  ) %>%
  mutate(
    across(c(date_chemo_start_1st_line, date_immuno_start_1st_line), ~ if_else(lymphoma_timing == 5, date_lymphoma, .))
  ) %>%
  # 6: Lymphoma after 2nd line
  # Clears data from LYFO (1st line and 2nd line).
  mutate(
    across(ends_with(c('_1st_line', '_2nd_line')), ~ if_else(lymphoma_timing == 6, NA, .))
  ) %>%
  # Other cleaning
  # Cleans data on diagnosis from LYFO where DLBCL is not listed as the subtype.
  mutate(
    across(ends_with('_diagnosis'), ~ if_else(subtype != 'DLBCL', NA, .))
  ) %>%
  # Removes data in DCLLR for DLBCL patients
  mutate(
    across(starts_with('CLL_'), ~ if_else(diagnosis == 'DLBCL', NA, .))
  ) %>%
  # Clears LYFO data (1/2line) for pt.'s that have a long time to 1line treatment
  mutate(
    date_1line = pmin(date_chemo_start_1st_line, date_immuno_start_1st_line, na.rm = T),
    date_treamtment_2line = pmin(date_chemo_start_2nd_line, date_immuno_start_2nd_line, na.rm = T),
    days_lymphoma_1line = diff_days(date_lymphoma, date_1line)
  ) %>%
  mutate(
    across(ends_with(c('_1st_line', '_2nd_line')), ~ if_else(days_lymphoma_1line > 30, NA, .))
  ) %>%
  # Resetting of date of 1/2 line treatment with adjusted dataset.
  mutate(
    date_1line = pmin(date_chemo_start_1st_line, date_immuno_start_1st_line, na.rm = T),
    date_2line = pmin(date_chemo_start_2nd_line, date_immuno_start_2nd_line, na.rm = T),
    days_lymphoma_1line = diff_days(date_lymphoma, date_1line)
  )

RT_master %>% filter(date_CLL_1line > date_death_fu) %>% nrow

#### CREATION OF GROUP VARIABLES ####
#Opstilling af diverse variable til adskillelse af grupper.
RT_clean <- RT_master %>% 
  mutate(
    year_diagnosis = case_when( #År for RT/de novo diagnose.
      !is.na(date_RT) ~ format(date_RT, "%Y"), 
      !is.na(date_denovo) ~ format(date_denovo, "%Y"),
      # is.na(date_RT) & !is.na(date_CLL) ~ format(date_CLL, "%Y")
      T ~ NA
      ),
    group_years = case_when(
      year_diagnosis >= "2002" & year_diagnosis <= "2007" ~ "2002-2007",
      year_diagnosis >= "2008" & year_diagnosis <= "2013" ~ "2008-2013",
      year_diagnosis >= "2014" & year_diagnosis <= "2019" ~ "2014-2019",
      year_diagnosis >= "2020" ~ "2020-2022"),
    group_years = factor(group_years, levels = c("2020-2022", "2014-2019" , "2008-2013", "2002-2007")),
    age_diagnosis = case_when(
      RT == 1 ~ diff_years(date_birth, date_RT),
      diagnosis == 'DLBCL' ~ diff_years(date_birth, date_denovo)
      )
  ) %>% 
  mutate(
    dx_relaps_LYFO = case_when( #type af lymfom ved relaps
      WHOhistology_code_2nd_line %in% c("9650", "9651", "9652", "9659", "9663") ~ "HL",
      WHOhistology_code_2nd_line %in% c("9679", "9680", '968I', '9735') ~ "DLBCL",
      WHOhistology_code_2nd_line == '9728' ~ 'Prækursor B lymfoblast lymfom',
      WHOhistology_code_2nd_line == '9687' ~ 'BL',
      is.na(WHOhistology_code_2nd_line) & !is.na(date_relapse_confirmed_2nd_line) ~ 'Unknown'),
    date_relapse = date_relapse_confirmed_2nd_line
  ) %>% 
  mutate(
    days_dia_relapse = diff_days(date_lymphoma, date_relapse),
    date_relapse = if_else(days_dia_relapse < 60, NA, date_relapse)
  ) 

write_parquet(RT_clean, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_clean.parquet')

#Antal i hver gruppe ift. denovo/RT
RT_clean %>% 
  filter() %>% 
  group_by(group_years, RT) %>%
  summarise(n = n())


#### Adding RT/DLBCL treatment ####
# Added treatment data from antineoplastic table defining both treatment and relapse
source('/ngc/projects2/dalyca_r/andkat_r/RT/Scripts/source_RT_treatment_table_DLBCL_RT_2025_10_31.R')
RT_clean3 <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_clean3.parquet') %>% collect()

#### Lab values ####
# The purpose of this code is to extract lab values from just before 1st line treatment in order to supplement the baseline characteristics

# Loads lab values for patients with DLBCL/RT
# list_RT_dnDLBCL <- RT_combined %>% filter(RT == 1 | diagnosis == 'DLBCL') %>% pull(patientid)
# load_dataset('laboratorymeasurements', value = list_RT_dnDLBCL, column = "patientid")
# 
# 
# # Cleans the lab df: Selects relevant variables, relevant analyses, removes inconclusive results.
# lab <- laboratorymeasurements_subset %>% 
#   select(patientid, value, samplingdate, analysiscode) %>% 
#   filter(analysiscode %in% c(
#     'NPU02319', # hgb
#     'NPU02593', 'NPU17053', 'NPU17579', # white blood count
#     'NPU03568', # thrombocytes
#     'NPU19857', # beta-2 microglobulin
#     'NPU19795', # IgA
#     'NPU19814', # IgG
#     'NPU19825', # IgM
#     'NPU19658'  # LDH
#   )) %>% 
#   filter(!(grepl('[a-zA-Z]', value))) %>% # Removes answers like: "cancelled" or "error"
#   mutate(
#     analysis = case_when(
#       analysiscode == 'NPU02319' ~ 'hgb',
#       analysiscode %in% c('NPU02593', 'NPU17053', 'NPU17579') ~ 'wbc',
#       analysiscode == 'NPU03568' ~ 'trc',
#       analysiscode == 'NPU19857' ~ 'b2m',
#       analysiscode == 'NPU19795' ~ 'IgA',
#       analysiscode == 'NPU19814' ~ 'IgG',
#       analysiscode == 'NPU19825' ~ 'IgM',
#       analysiscode == 'NPU19658' ~ 'LDH',
#       T ~ NA
#     )
#   ) %>% 
#   left_join(
#     RT_clean3 %>% select(patientid, date_1line),
#     by = 'patientid',
#     relationship = 'many-to-many'
#   ) %>% 
#   filter(!is.na(date_1line)) %>% 
#   filter(!(grepl('[a-zA-Z]', value))) %>% # Removes answers like: "cancelled" or "error"
#   mutate(
#     days_from_1line = diff_days(date_1line, samplingdate),
#     value = gsub('<|>', '', value),
#     value = as.integer(value)
#   )
# 
# saveRDS(lab, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/lab.rds')

lab <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/lab.rds')

# Function that calculates mean, min, max or picks the lab value  closest to a certain date.
extract_lab_values <- function(data, type, days_to_start, days_to_end, mode){
  
  # Filters data so correct analysis and period is selected
  data1 <- data %>% 
    filter(type == analysis) %>%
    filter(days_from_1line >= days_to_start) %>% 
    filter(days_from_1line <= days_to_end) %>% 
    group_by(patientid)
  
  # Calculates the mean value
  if (mode == 'mean'){
    data2 <- data1 %>% 
      mutate(
        calc = mean(value, na.rm = T)
      ) 
  }
  
  # Finds the maximum value
  else if (mode == 'max'){
    data2 <- data1 %>% 
      mutate(
        calc = max(value, na.rm = T) 
      ) 
  }
  # Finds the minimum value
  else if (mode == 'min'){
    data2 <- data1 %>% 
      mutate(
        calc = min(value, na.rm = T) 
      ) 
  }
  # Finds the value closest to the selected date
  else if (mode == 'closest'){
    data2 <- data1 %>% 
      mutate(calc = value)
  }
  # Stops the code if an invalid mode is chosen
  else {
    stop('Invalid, please choose "mean", "max", "min" or "closest".')
  }
  
  # Used to generate names dynamically
  col_name <- paste0(type, '_', mode, '_lab')
  
  # Locates the row with the date closest to the selected date along with the calculated column (e.g. hgb_mean_lab)
  data_results <- data2 %>% 
    mutate(
      days_from_1line_abs = abs(days_from_1line)
    ) %>% 
    slice_min(days_from_1line_abs, with_ties = F) %>% 
    ungroup() %>% 
    select(patientid, calc) %>% 
    dplyr::rename(
      !!col_name := calc
    )
  
  return(data_results)  
  
}

# Calculate values
lab_hgb <- lab %>% 
  extract_lab_values(type = 'hgb', days_to_start = -30, days_to_end = 0, mode = 'mean')

lab_wbc <- lab %>% 
  extract_lab_values(type = 'wbc', days_to_start = -30, days_to_end = 0, mode = 'mean')

lab_trc <- lab %>% 
  extract_lab_values(type = 'trc', days_to_start = -30, days_to_end = 0, mode = 'mean')

lab_b2m <- lab %>% 
  extract_lab_values(type = 'b2m', days_to_start = -30, days_to_end = 0, mode = 'mean')

lab_IgA <- lab %>% 
  extract_lab_values(type = 'IgA', days_to_start = -30, days_to_end = 0, mode = 'mean')

lab_IgG <- lab %>% 
  extract_lab_values(type = 'IgG', days_to_start = -30, days_to_end = 0, mode = 'mean')

lab_IgM <- lab %>% 
  extract_lab_values(type = 'IgM', days_to_start = -30, days_to_end = 0, mode = 'mean')

lab_LDH <- lab %>% 
  extract_lab_values(type = 'LDH', days_to_start = -30, days_to_end = -1, mode = 'closest')

# IGHV, TP53 and FISH
# IGHV
load_dataset('LAB_IGHVIMGT')

list_CLL_IGHV_missing <- RT_clean3 %>% 
  filter(
    diagnosis %in% c('CLL', 'SLL'),
    is.na(CLL_IGHV)
  ) %>% 
  pull(patientid)

lab_IGHV <- LAB_IGHVIMGT %>% 
  left_join(RT_clean3 %>% select(patientid, date_truncation), by = 'patientid') %>% 
  filter(date_sample <= date_truncation) %>% 
  arrange(patientid, date_sample) %>% 
  group_by(patientid) %>% 
  slice(1) %>% 
  ungroup() %>% 
  filter(
    patientid %in% list_CLL_IGHV_missing
  ) %>% 
  select(patientid, CLL_IGHV_lab = ighv)


# TP53
load_dataset('LAB_TP53_Clinical_genetics_MKA_20241113')

list_CLL_TP53_missing <- RT_clean3 %>% 
  filter(
    diagnosis %in% c('CLL', 'SLL'),
    is.na(CLL_tp53_mut)
  ) %>% 
  pull(patientid)

lab_TP53 <- LAB_TP53_Clinical_genetics_MKA_20241113 %>% 
  left_join(RT_clean3 %>% select(patientid, date_truncation), by = 'patientid') %>% 
  filter(date <= date_truncation) %>% 
  arrange(patientid, date) %>% 
  group_by(patientid) %>% 
  slice(1) %>% 
  ungroup() %>% 
  filter(patientid %in% list_CLL_TP53_missing) %>%
  select(patientid, CLL_tp53_mut_lab = mutated)



# Creates a single df with the results to join on to the main df
lab_calculated <- RT_clean3 %>% 
  select(patientid) %>% 
  left_join(
    lab_hgb, 
    by = 'patientid'
  ) %>% 
  left_join(
    lab_wbc,
    by = 'patientid'
  ) %>% 
  left_join(
    lab_trc,
    by = 'patientid'
  ) %>% 
  left_join(
    lab_b2m,
    by = 'patientid'
  ) %>% 
  left_join(
    lab_IgA,
    by = 'patientid'
  ) %>% 
  left_join(
    lab_IgG,
    by = 'patientid'
  ) %>% 
  left_join(
    lab_IgM,
    by = 'patientid'
  ) %>% 
  left_join(
    lab_LDH,
    by = 'patientid'
  ) %>% 
  left_join(
    lab_IGHV,
    by = 'patientid'
  ) %>% 
  left_join(
    lab_TP53,
    by = 'patientid'
  )

rm(laboratorymeasurements_subset)


#### STATISTISKE VARIABLE ####
RT_clean4 <- RT_clean3 %>%
  as.data.frame() %>% 
  mutate(
    date_relapse_death_fu = if_else(!is.na(date_relapse), date_relapse, date_death_fu), #Varibles for DOR time to relapse/death
    time_treatment_death_relapse_fu = diff_years(date_1line, date_relapse_death_fu),
    relapse_death = ifelse(status == 1 | !is.na(date_relapse), 1, 0)
  ) %>%
  # Cleans data for patients with relapse before 1line.
  mutate(
    across(ends_with(c('_1st_line', '_2nd_line', 'date_relapse')), ~ if_else(time_treatment_death_relapse_fu < 0, NA, .))
  ) %>%
  # Redefines treatment 1line and so on
  mutate(
    days_lymphoma_1line = diff_days(date_lymphoma, date_1line),
    time_treatment_death_relapse_fu = diff_years(date_1line, date_relapse_death_fu),
    ) %>%
  # More variables
  mutate(
    days_death_RT_fu = diff_days(date_CLL, date_death_fu_RT),
    time_lymphoma_death_fu = diff_years(date_lymphoma, date_death_fu),
    time_CLL_death_fu = diff_years(date_CLL, date_death_fu),
    date_2line_death_fu = if_else(!is.na(date_2line), date_2line, date_death_fu), #variables for TTNT
    time_1line_2line_death_fu = diff_years(date_1line, date_2line_death_fu),
    death_fu_2line = ifelse(status == 1 | treatment_2line == 1, 1, 0), # TFS
    competing_death_fu_2line = case_when( # TTNT (with competing risk)
      status == 0 & treatment_2line == 0 ~ 0,
      treatment_2line == 1 ~ 1,
      status == 1 & treatment_2line == 0 ~ 2),
    time_birth_death_fu_RT = if_else(diagnosis %in% c('CLL', 'SLL'), diff_years(date_birth, date_death_fu_RT), NA),
    time_treatment_death_fu = diff_years(date_1line, date_death_fu) #variable for OS
  ) %>%
  mutate(
    time_CLL_RT = abs(diff_years(date_CLL, date_RT)), #CLL/SLL og RT indenfor 3 mdr.
    CLL_RT_3months = ifelse(time_CLL_RT <= 0.25, 1, 0) 
  ) %>% 
  mutate(
    group = case_when(
      diagnosis %in% c("CLL", "SLL") & RT == 0 ~ "CLL -RT", #: CLL/SLL -RT
      diagnosis %in% c("CLL", "SLL") & is.na(date_CLL_1line) & RT == 1 & CLL_RT_3months == 0 ~ "RT-U", #1: CLL/SLL -behandling
      diagnosis %in% c("CLL", "SLL") & !is.na(date_CLL_1line) & RT == 1 & CLL_RT_3months == 0 ~ "RT-T", #2: CLL/SLL +behandling
      CLL_RT_3months == 1 ~ "CLL+RT <3m",
      diagnosis == "DLBCL" ~ "dnDLBCL"
    )
  ) %>% 
  mutate(
    group2 = case_when(
      diagnosis %in% c("CLL", "SLL") & RT == 0 ~ "CLL -RT", #CLL/SLL -RT
      diagnosis %in% c("CLL", "SLL") & is.na(date_CLL_1line) & RT == 1 ~ "RT-U", #CLL/SLL -behandling
      diagnosis %in% c("CLL", "SLL") & !is.na(date_CLL_1line) & RT == 1 ~ "RT-T", #CLL/SLL +behandling
      diagnosis == "DLBCL" ~ "dnDLBCL", #denovo
    )
  ) %>% 
  mutate(
    diagnosis2 = case_when(
      RT == 1 ~ "RT",
      diagnosis == "DLBCL" ~ "DLBCL"
    )
  ) %>%
  # Opstiller grupper/variable til tabel 1
  mutate(
    group_CLL = if_else(group %in% c("CLL -RT", "RT-U", "RT-T", "CLL+RT <3m"), group, NA), #groups for all CLL's
    group_RT_denovo = if_else(group %in% c("dnDLBCL", "RT-U", "RT-T", "CLL+RT <3m"), group, NA), #groups for all RT/de novo
    group2_CLL = if_else(group2 %in% c('CLL -RT', 'RT-U', 'RT-T'), group2, NA),
    group2_RT_denovo = if_else(group2 %in% c('dnDLBCL', 'RT-U', 'RT-T'), group2, NA),
    group2_RT_denovo = factor(group2_RT_denovo, levels = c('dnDLBCL', 'RT-U', 'RT-T'))
  ) %>%
  # Group 2 with better names
  mutate(
    group2_rename = case_when(
      group2 == 'RT-T' ~ 'RT:TE-CLL',
      group2 == 'RT-U' ~ 'RT:TN-CLL',
      group2 == 'dnDLBCL' ~ 'dnDLBCL',
      T ~ NA
    ),
    group2_rename = factor(group2_rename, levels = c('dnDLBCL', 'RT:TN-CLL', 'RT:TE-CLL'))
  ) %>% 
  mutate(
    group3_RT_denovo = case_when(
      RT == 1 & CLL_treatment == 1 ~ 'RT:TE-CLL',
      RT == 1 & CLL_treatment == 0 & days_CLL_RT > 30 ~ 'RT:TN-CLL',
      RT == 1 & CLL_treatment == 0 & days_CLL_RT <= 30 ~ 'Concomitant CLL/RT',
      diagnosis == 'DLBCL' ~ 'dnDLBCL'
    ),
    group3_RT_denovo = factor(group3_RT_denovo, levels = c('dnDLBCL', 'RT:TN-CLL', 'RT:TE-CLL', 'Concomitant CLL/RT'))
  ) %>% 
  mutate(
    group4_RT_denovo = case_when(
      diagnosis == 'DLBCL' & treatment_1line == 0 ~ 'dnDLBCL (untreated)',
      diagnosis == 'DLBCL' & treatment_1line == 1 ~ 'dnDLBCL (treated)',
      RT == 1 & CLL_treatment == 0 & treatment_1line == 0 ~ 'RT:TN-CLL (untreated)',
      RT == 1 & CLL_treatment == 0 & treatment_1line == 1 ~ 'RT:TN-CLL (treated)',
      RT == 1 & CLL_treatment == 1 & treatment_1line == 0 ~ 'RT:TE-CLL (untreated)',
      RT == 1 & CLL_treatment == 1 & treatment_1line == 1 ~ 'RT:TE-CLL (treated)',
      T ~ NA
    ),
    group4_RT_denovo = factor(group4_RT_denovo, levels = c(
      'dnDLBCL (treated)', 'RT:TN-CLL (treated)', 'RT:TE-CLL (treated)', 'dnDLBCL (untreated)', 'RT:TN-CLL (untreated)', 'RT:TE-CLL (untreated)'
      ))
  ) %>% 
  mutate(
    group5_RT_denovo = case_when(
      diagnosis == 'DLBCL' & treatment_1line == 0 ~ 'dnDLBCL-',
      diagnosis == 'DLBCL' & treatment_1line == 1 ~ 'dnDLBCL+',
      RT == 1 & CLL_treatment == 0 & treatment_1line == 0 & days_CLL_RT > 30  ~ 'CLL- RT-',
      RT == 1 & CLL_treatment == 0 & treatment_1line == 0 & days_CLL_RT <= 30  ~ 'CLL- RT- concomitant',
      RT == 1 & CLL_treatment == 0 & treatment_1line == 1 & days_CLL_RT > 30 ~ 'CLL- RT+',
      RT == 1 & CLL_treatment == 0 & treatment_1line == 1 & days_CLL_RT <= 30 ~ 'CLL- RT+ concomitant',
      RT == 1 & CLL_treatment == 1 & treatment_1line == 0 ~ 'CLL+ RT-',
      RT == 1 & CLL_treatment == 1 & treatment_1line == 1 ~ 'CLL+ RT+',
      T ~ NA
    ),
    group5_RT_denovo = factor(group5_RT_denovo, levels = c('dnDLBCL-', 'dnDLBCL+', 'CLL- RT-', 'CLL- RT- concomitant', 'CLL- RT+', 'CLL- RT+ concomitant', 'CLL+ RT-', 'CLL+ RT+'))
  ) %>% 
  mutate(
    group6_all = case_when(
      diagnosis == 'DLBCL' & treatment_1line == 1 ~ 'dnDLBCL, treated',
      RT == 1 & CLL_treatment == 0 & treatment_1line == 1 ~ 'RT:TN-CLL, treated',
      RT == 1 & CLL_treatment == 0 & treatment_1line == 0 ~ 'RT:TN-CLL, untreated',
      RT == 1 & CLL_treatment == 1 & treatment_1line == 1 ~ 'RT:TE-CLL, treated',
      RT == 1 & CLL_treatment == 1 & treatment_1line == 0 ~ 'RT:TE-CLL, untreated',
      diagnosis %in% c('CLL', 'SLL') & RT == 0 & CLL_treatment == 1 ~ 'CLL-NoRT, treated',
      diagnosis %in% c('CLL', 'SLL') & RT == 0 & CLL_treatment == 0 ~ 'CLL-NoRT, untreated',
      T ~ NA
    ),
    group6_all = factor(group6_all, levels = c(
      'dnDLBCL, treated', 
      'RT:TN-CLL, treated', 'RT:TN-CLL, untreated', 
      'RT:TE-CLL, treated', 'RT:TE-CLL, untreated', 
      'CLL-NoRT, untreated', 'CLL-NoRT, treated')
    )
  ) %>% 
  # Variables for table 1
  mutate(
    # Sex
    sex = as.factor(sex),
    # Age at CLL and RT/dnDLBCL
    age_CLL = diff_years(date_birth, date_CLL),
    age_CLL_cat = case_when(
      age_CLL < 65 ~ '<65 years',
      age_CLL >= 65 & age_CLL <= 75 ~ '65-75 years',
      age_CLL > 75 ~ '>75 years'
    ),
    age_CLL_cat = factor(age_CLL_cat, levels = c('<65 years', '65-75 years', '>75 years')),
    age_lymphoma = diff_years(date_birth, date_lymphoma),
    age_lymphoma_cat = case_when(
      age_lymphoma < 65 ~ '<65 years',
      age_lymphoma >= 65 & age_lymphoma <= 75 ~ '65-75 years',
      age_lymphoma > 75 ~ '>75 years',
      T ~ NA),
    age_lymphoma_cat = factor(age_lymphoma_cat, levels = c('<65 years', '65-75 years','>75 years')),
    # Performance status
    PS_dia_cat = case_when(
      PS_diagnosis == 0 ~ '0',
      PS_diagnosis == 1 | PS_diagnosis == 2 ~ '1-2',
      PS_diagnosis == 3 | PS_diagnosis == 4 ~ '>=3',
      T ~ PS_diagnosis
    ),
    PS_dia_cat = factor(PS_dia_cat, levels = c('0', '1-2', '>=3')),
    # Ann Arbor stage at RT/dnDLBCL
    AA_stage_diagnosis = as.factor(AA_stage_diagnosis)
  ) %>% 
  # Adding missing lab values
  left_join(
    lab_calculated,
    by = 'patientid'
  ) %>% 
  mutate(
    # LDH
    LDH_diagnosis = if_else(is.na(LDH_diagnosis), LDH_closest_lab, LDH_diagnosis),
    LDH_ULN = case_when(
      is.na(age_lymphoma) ~ NA,
      age_lymphoma >= 70 ~ 255,
      age_lymphoma < 70 ~ 205,
    ),
    LDH_diagnosis_cat = cut(LDH_diagnosis, c(0, 205, Inf), right = T, labels = c('<=205', '>205')),
    LDH_ratio_diagnosis = LDH_diagnosis / LDH_ULN,
    LDH_ratio_diagnosis_cat = cut(LDH_ratio_diagnosis, c(-Inf,1,3,Inf), right = T, labels = c('\u22641 ULN ratio', '1-3 ULN ratio', '>3 ULN ratio')),
    LDH_scaled = (LDH_diagnosis - mean(LDH_diagnosis, na.rm = T)) / sd(LDH_diagnosis, na.rm = T),
    # Hemoglobin
    HB_diagnosis = if_else(is.na(HB_diagnosis), hgb_mean_lab, HB_diagnosis),
    HB_gdL_dia = HB_diagnosis*1.61,
    HB_gdL_dia_cat = cut(HB_gdL_dia, c(0,10,Inf), right = F, labels = c('<10', '>=10')),
    # Beta-2-microglobulin
    B2M_diagnosis = if_else(is.na(B2M_diagnosis), b2m_mean_lab, B2M_diagnosis),
    B2M_dia_cat = cut(B2M_diagnosis, c(0, 4, Inf), right = F, include.lowest = T, labels = c('<4', '>=4')),
    # White blood count
    WBC_diagnosis = if_else(is.na(WBC_diagnosis), wbc_mean_lab, WBC_diagnosis),
    WBC_dia_cat = cut(WBC_diagnosis, c(0, 8.8, Inf), right = T, include.lowest = T, labels = c('<=8.8', '>8.8')),
    # Thrombocyte
    TRC_diagnosis = if_else(is.na(TRC_diagnosis), trc_mean_lab, TRC_diagnosis),
    TRC_dia_cat = cut(TRC_diagnosis, c(0, 100, Inf), right = F, include.lowest = T, labels = c('<100', '>=100')),
    # Immunoglobulins
    IgA_gL_diagnosis = if_else(is.na(IgA_gL_diagnosis), IgA_mean_lab, IgA_gL_diagnosis),
    IgA_dia_cat = cut(IgA_gL_diagnosis, c(0, 0.8, Inf), right = F, include.lowest = T, labels= c('<0.8', '>=0.8')),
    IgG_gL_diagnosis = if_else(is.na(IgG_gL_diagnosis), IgG_mean_lab, IgG_gL_diagnosis),
    IgG_dia_cat = cut(IgG_gL_diagnosis, c(0, 6.1, Inf), right = F, include.lowest = T, labels= c('<6.1', '>=6.1')),
    IgM_gL_diagnosis = if_else(is.na(IgM_gL_diagnosis), IgM_mean_lab, IgM_gL_diagnosis),
    IgM_dia_cat = cut(IgM_gL_diagnosis, c(0, 0.39, Inf), right = F, include.lowest = T, labels= c('<0.39', '>=0.39')),
    # Number of involved lymph nodes
    n_nodal_dia_cat = case_when(
      n_regions_diagnosis == 0 ~ '0',
      n_regions_diagnosis == 1 | n_regions_diagnosis == 2 ~ '1-2',
      n_regions_diagnosis == 3 ~ '3',
      n_regions_diagnosis >= 4 ~ '4-5',
      T ~ NA
    ),
    n_nodal_dia_cat = factor(n_nodal_dia_cat, levels = c('0', '1-2', '3', '4-5')),
    # Number of involved extranodal areas
    n_extranodal_dia_cat = case_when(
      n_extranodal_regions_diagnosis <= 1 ~ '0-1',
      n_extranodal_regions_diagnosis == 2 | n_extranodal_regions_diagnosis == 3 ~ '2-3',
      n_extranodal_regions_diagnosis >= 4 ~ '>=4',
      T ~ NA
    ),
    # Largest tumor diameter
    largest_tumor_dia_cat = case_when(
      max_tumor_diameter_diagnosis < 1 ~ '<1',
      max_tumor_diameter_diagnosis >= 1 & max_tumor_diameter_diagnosis < 5 ~ '1-5',
      max_tumor_diameter_diagnosis >= 5 & max_tumor_diameter_diagnosis < 10 ~ '5-10',
      max_tumor_diameter_diagnosis >= 10 ~ '>10'
    ),
    largest_tumor_dia_cat = factor(largest_tumor_dia_cat, levels = c('<1', '1-5', '5-10', '>10')),
    # Years from CLL to RT
    years_CLL_RT = diff_years(date_CLL, date_RT),
    # NMI scores
    # NMI_cat = case_when(
    #   NMI <= 0 ~ '<1',
    #   NMI >= 1 & NMI <= 7 ~ '1-7',
    #   NMI > 7 ~ '>7',
    #   T ~ NA
    # ),
    # NMI_cat = factor(NMI_cat, levels = c('<1', '1-7', '>7')),
    # # CCI scores
    CCI_cat = case_when(
      CCI < 3 ~ '2',
      CCI > 2 & CCI < 5 ~ '3-4',
      CCI > 4 ~ '>4',
      T ~ NA
    ),
    CCI_cat = factor(CCI_cat, levels = c('2', '3-4', '>4'))
  ) %>%
  # CR according to groups
  mutate(
    response_1line = if_else(response_1st_line %in% c("CMR and CR", "CR", "CMR with residual mass"), "CR", NA),
    response_1line = if_else(!is.na(response_1line), response_1line, response_1st_line),
    response_1line = if_else(treatment_1line == 1, response_1line, NA),  #fjerner responsevaluering fra pt.'er som ikke har modtaget behandling.
    response_1line = if_else(RT == 1 | diagnosis == "DLBCL", response_1line, NA), #for at få CLL patienter uden RT ud
    OR = case_when(
      response_1line == "CR" | response_1line == 'PR' ~ 1,
      !is.na(response_1line) ~ 0,
      is.na(response_1line) ~ NA
    ),
    CR = case_when(
      response_1line == "CR" ~ 1,
      !is.na(response_1line) ~ 0,
      is.na(response_1line) ~ NA
    )
  ) %>%
  # Variables for RT incidence
  # Overall
  mutate(
    RT_comp = case_when(
      RT == 0 & status == 0 ~ 0,
      RT == 1 ~ 1,
      RT == 0 & status == 1 ~ 2,
      T ~ NA),
    RT_comp = as.factor(RT_comp)
  ) %>%
  # Variables for cuminc censored upon CLL-treatment
  mutate(
    event_cuminc_censor_treatment = case_when(
      CLL_treatment == 1 ~ 0, # censored if treated for CLL
      CLL_treatment == 0 & RT == 0 & status == 0 ~ 0, # censored i alive, untreated and untransformed
      CLL_treatment == 0 & RT == 1 ~ 1, # event if RT and no CLL treatment
      CLL_treatment == 0 & RT == 0 & status == 1 ~ 2, # competing event if dead without RT and without CLL treatment
      T ~ NA
    ),
    event_cuminc_censor_treatment = if_else(diagnosis == 'DLBCL', NA, event_cuminc_censor_treatment),
    time_CLL_treatment_RT_fu_death = case_when(
      event_cuminc_censor_treatment == 0 & CLL_treatment == 1 ~ diff_years(date_CLL, date_CLL_1line),
      event_cuminc_censor_treatment == 0 & CLL_treatment == 0 ~ diff_years(date_CLL, date_death_fu_RT),
      event_cuminc_censor_treatment == 1 ~ diff_years(date_CLL, date_death_fu_RT),
      event_cuminc_censor_treatment == 2 ~ diff_years(date_CLL, date_death_fu_RT),
      T ~ NA
    ),
    event_cuminc_censor_treatment = factor(event_cuminc_censor_treatment, levels = c(0, 1, 2)),
    # IGHV
    CLL_IGHV = if_else(is.na(CLL_IGHV), CLL_IGHV_lab, CLL_IGHV),
    # TP53
    CLL_tp53_mut = if_else(is.na(CLL_tp53_mut), CLL_tp53_mut_lab, CLL_tp53_mut),
    # FISH
     ) %>% 
  
  # FISH
  mutate(
    CLL_FISH = if_else(CLL_del17p == 'Yes', 'Del(17p)', NA),
    CLL_FISH = if_else(is.na(CLL_FISH) & CLL_del11q == 'Yes', 'Del(11q)', CLL_FISH),
    CLL_FISH = if_else(is.na(CLL_FISH) & CLL_tri12 == 'Yes', 'Tri(12)', CLL_FISH),
    CLL_FISH = if_else(is.na(CLL_FISH) & CLL_del13q == 'Yes', 'Del(13q)', CLL_FISH),
    CLL_FISH = if_else(is.na(CLL_FISH) & (!is.na(CLL_del17p) | !is.na(CLL_del11q) | !is.na(CLL_tri12) | !is.na(CLL_del13q)), 'Normal', CLL_FISH),
    CLL_FISH = factor(CLL_FISH, levels = c('Del(17p)', 'Del(11q)', 'Tri(12)', 'Del(13q)', 'Normal'))
  ) %>%
  # TP53 aberration
  mutate(
    CLL_tp53_ab = case_when(
      CLL_del17p == 'Yes' | CLL_tp53_mut == 'Yes' ~ 'Yes',
      CLL_del17p == 'No' & CLL_tp53_mut == 'No' ~ 'No',
      is.na(CLL_del17p)  | is.na(CLL_tp53_mut) ~ NA,
    )
  ) %>% 
  # Sex
  mutate(
    sex = case_when(
      sex == 'M' ~ 'Male',
      sex == 'F' ~ 'Female'
    )
  ) %>%
  # Grouping variable for table 1
  mutate(
    treatment_status = case_when(
      treatment_1line == 1 ~ 'Treated DLBCL-RT/dnDLBCL',
      treatment_1line == 0 & RT == 1 ~ 'Untreated DLBCL-RT',
      diagnosis %in% c('CLL', 'SLL') ~ '',
      T ~ NA
    ),
    treatment_status_table1 = factor(treatment_status, levels = c('Treated DLBCL-RT/dnDLBCL', 'Untreated DLBCL-RT', '')),
    group_table1 = if_else(diagnosis %in% c('CLL', 'SLL') & RT == 0, 'CLL-NoRT', group2_rename)
  )




# list_NMI <- RT_clean3 %>% 
#   filter(!is.na(date_lymphoma)) %>% 
#   pull(patientid)
#   

# Excludes non-treated patients
RT_treat <- RT_clean4 %>% 
  filter(treatment_1line == 1) 
  
#### SAVE TABLES ####
# Write final cleaned files
saveRDS(RT_clean4, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_clean4.rds')
saveRDS(RT_treat, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_treat.rds')

# Used to create extended cohort for future projects
# saveRDS(RT_clean4, '/ngc/projects2/dalyca_r/andkat_r/RT_clonal/data/RT_clean4_untruncated.rds')
# saveRDS(RT_treat, '/ngc/projects2/dalyca_r/andkat_r/RT_clonal/data/RT_treat_untruncated.rds')

#### CONSORT DIAGRAM: Treated and untreated ####
RT_clean4 %>% filter(diagnosis %in% c('CLL', 'SLL')) %>% nrow # total CLL patientis (incl. RT)
RT_clean4 %>% filter(RT == 1) %>% nrow # total RT patients
RT_clean4 %>% count(group2) # Total group2
RT_clean4 %>% filter(treatment_1line == 0) %>%  count(group2) # total untreated
RT_treat %>% count(group2_rename) # total treated
RT_clean4 %>% filter(group2 == 'CLL -RT') %>% count(CLL_treatment)
RT_clean4 %>% count(group6_all)


#### Test of truncation ####
truncation_test <- RT_clean4 %>% 
  pivot_longer(
    cols = c(date_CLL, date_CLL_1line, date_RT, date_denovo, date_1line, date_2line, date_death),
    names_to = 'event',
    values_to = 'date'
  ) %>% 
  select(patientid, date, event, group6_all) %>% 
  mutate(
    event = factor(event, levels = c('date_CLL', 'date_CLL_1line', 'date_RT', 'date_denovo', 'date_1line', 'date_2line', 'date_death')),
    date = as.Date(date)
  ) %>% 
  filter(!is.na(date)) 


ggplot(truncation_test, aes(x = date, fill = event)) +
  geom_histogram(binwidth = 30) +
  # geom_histogram(binwidth = 365) +
  facet_grid(
    # cols = vars(group6_all), 
    rows = vars(event), 
    scales = 'free_y') +
  labs(
    title = 'Event per month', 
    y = "Event count", x = 'Time (month)') +
  scale_x_date(
    # limits = as.Date(c('2015-01-01', '2026-01-01')), 
    date_labels = '%Y', 
    date_breaks = '1 year'
    ) + 
  theme(
    text = element_text(size = 18),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
    )


# When not truncating incuding 2022 looks safe
  
  






