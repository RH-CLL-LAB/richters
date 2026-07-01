# Scripts that defines CLL treatment for the RT project based on the treatment table
# Author: Andreas Katsimigas
# Sys.Date "2025-10-31"

source("/ngc/projects2/dalyca_r/clean_r/load_dalycare_package.R")
source('/ngc/projects2/dalyca_r/andkat_r/Functions/AK_functions.R')
library(arrow)

# Definition of acceptable CLL drugs
# source('/ngc/projects2/dalyca_r/andkat_r/RT/Scripts/source_sks_atc_codes_2025_09_20.R')
date_version <- '2025_12_05' # MANUALLY change to the correct date
ATC.CLL <- readRDS(paste0('/ngc/projects2/dalyca_r/andkat_r/RT/Data/ATC.CLL_', date_version,'.rds'))
SKS.CLL <- readRDS(paste0('/ngc/projects2/dalyca_r/andkat_r/RT/Data/SKS.CLL_', date_version,'.rds'))

# Load cohort
RT_combined <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_combined.parquet') %>% collect()

# Relevant columns from CLL/SLL patients
CLL_all <- RT_combined %>% 
  filter(diagnosis %in% c('CLL', 'SLL')) %>% 
  select(patientid, diagnosis, date_CLL, RT, date_RT, date_death_fu)

list_CLL <- CLL_all %>% 
  pull(patientid)

# Load treatment data table
AT_table_cohort <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/medicine data/data/output tables/table_treatment_clean_2025_12_02.parquet') %>% 
  filter(patientid %in% list_CLL) %>% 
  collect()


#### INITIAL CLEANING: Filtering and tagging (chemo, fludara, immuno, targeted) ####
# List/pattern of immunotherapy and targeted therapy
immunotherapy <- c('rituximab', 'obinutuzumab', 'ofatumumab', 'alemtuzumab', 'other_immunotherapy', 'cd20 antibody', 'glofitamab')
immunotherapy_pattern <- str_c(immunotherapy, collapse = '|')
targeted <- c('venetoclax', 'ibrutinib', 'acalabrutinib', 'zanubrutinib', 'pirtobrutinib', 'idelalisib')
targeted_pattern <- str_c(targeted, collapse = '|')

# Cleaning
tt_CLL1 <- AT_table_cohort %>% 
  filter(tx_code %in% c(SKS.CLL, ATC.CLL) | source == 'DCLLR'| (source == 'LYFO' & dx_code %in% c('DC911', 'DC830'))) %>% # selects CLL treatments
  filter(!(tx_code %in% c('BWHA119', 'BWHA1') & !(dx_code %in% c('DC911', 'DC830')))) %>% # Removes "basic cytostatic treatment" and "chop" when ICD10-code does not match either CLL or SLL
  filter( # Selects appropriate SP behandlingsplaner
    !(source == 'SP beh' & grepl('immun hæmolytisk anæmi|\\bitp\\b', tx_text_long)),
    !(source == 'SP beh' & !grepl('DC911|DC830', dx_code))
    ) %>% 
  left_join(
    CLL_all,
    by = 'patientid'
  ) %>% 
  filter(diagnosis != 'DLBCL') %>% 
  mutate(days_RT_tx = diff_days(date_RT, date_start)) %>% 
  filter(
    date_start > date_CLL, (days_RT_tx < -7 | is.na(date_RT)), 
    date_start <= date_death_fu # also trunactes
    ) %>% 
  separate_rows(tx_text, sep = '\\|') %>%
  arrange(patientid, date_start) %>%
  group_by(patientid, tx_text) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(
    type = case_when(
      grepl(immunotherapy_pattern, tx_text) ~ 'immuno_CLL',
      grepl(targeted_pattern, tx_text) ~ 'targeted_CLL',
      grepl('fludarabine', tx_text) ~ 'fludara_CLL',
      T ~ 'chemo_CLL'
    )
  )  %>% 
  arrange(patientid, date_start) 


#### REMOVING R-MONO #### 
# CD20 antibodies
cd20_antibody <- c('rituximab', 'cd20 antibody', 'obinutuzumab', 'ofatumumab')
cd20_antibody_str <- paste0(cd20_antibody, collapse = '|')


tt_CLL2 <- tt_CLL1 %>% 
  group_by(patientid) %>% 
  mutate(
    days_non_cd20_after = map_dbl(row_number(), function(i){
      if(tx_text[i] %in% cd20_antibody){
        next_row <- which(!tx_text[(i+1):n()] %in% cd20_antibody)
        if(length(next_row) > 0){
          j <- i + next_row[1]
          as.numeric(date_start[j] - date_start[i])
        } else {NA}
      } else {NA}
    } 
    )
  ) %>% 
  arrange(patientid, desc(date_start)) %>%
  mutate(
    days_non_cd20_before = map_dbl(row_number(), function(i){
      if(tx_text[i] %in% cd20_antibody){
        next_row <- which(!tx_text[(i+1):n()] %in% cd20_antibody)
        if(length(next_row) > 0){
          j <- i + next_row[1]
          as.numeric(date_start[i] - date_start[j])
        } else {NA}
      } else {NA}
    }
    )
  ) %>%
  ungroup() %>% 
  arrange(patientid, date_start) %>% 
  select(patientid, tx_text, date_start, days_non_cd20_after, days_non_cd20_before, type) %>% 
  filter(
    days_non_cd20_after < 30 | days_non_cd20_before < 30 | !tx_text %in% cd20_antibody
  ) %>% 
  group_by(patientid) %>% 
  mutate(
    date_CLL_1line = min(date_start)
  )

# Need this data set for validation later (CLL TREAT and CLL IBRUTINIB)
write_parquet(tt_CLL2, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/CLL_treatment_long.parquet')

#### FINAL CLEANING:  ####
# Collpase and convert to wide format
tt_CLL3 <- tt_CLL2  %>% 
  group_by(patientid, type) %>% 
  mutate(
    date_start = min(date_start, na.rm = T)
  ) %>% 
  filter(
    # date_start < date_CLL_1line + days(56) # Restricts the information to 1st line (assumed to be all treatment given wihtin 8 weeks)
  ) %>% 
  group_by(patientid, date_CLL_1line, type, date_start) %>% 
  summarise(
    tx_text = paste0(tx_text, collapse = '-'), .groups = 'drop'
  ) %>% 
  pivot_wider(
    id_cols = c('patientid', 'date_CLL_1line'),
    names_from = 'type',
    values_from = c('date_start', 'tx_text')
  ) %>% 
  rename_with(
    ~ str_remove(., '^tx_text_')
  ) %>% 
  rename_with(
    ~ str_remove(., '_start')
  ) %>% 
  mutate(
    # days_target_chemo = diff_days(date_start_targeted_CLL, date_start_chemo_CLL),
    # days_target_fludara = diff_days(date_start_targeted_CLL, date_start_fludara_CLL),
    # days_chemo_fludara =  diff_days(date_start_chemo_CLL, date_start_fludara_CLL)
  ) %>% 
  mutate(
    group_CLL_treatment = case_when(
      !is.na(fludara_CLL) ~ 'Fludarabine-based CIT',
      (!grepl('fludara', chemo_CLL) & !is.na(chemo_CLL)) | grepl('alemtuzumab', immuno_CLL) ~ 'Non-fludarabine CIT',
      !is.na(targeted_CLL) & is.na(chemo_CLL) & !grepl('alemtuzumab', immuno_CLL) ~ 'Targeted agents (no CIT)',
      T ~ 'Non-fludarabine CIT',
    ),
    group_CLL_treatment = factor(group_CLL_treatment, levels = c('Non-fludarabine CIT', 'Targeted agents (no CIT)', 'Fludarabine-based CIT')),
    chemo_CLL = if_else(!is.na(fludara_CLL), paste0(chemo_CLL, '-fludarabine'), chemo_CLL)
  ) %>% 
  mutate(
    tx_chemo = chemo_CLL,
    chemo_CLL = gsub('-complex cytostatic treatment|complex cytostatic treatment-|-basic cytostatic treatment|basic cytostatic treatment-|-other cytostatic treatment|other cytostatic treatment-|-antineoplastic agents|antineoplastic agents-|-other_chemo|other_chemo-|-NA|NA-', '', chemo_CLL),
    chemo_CLL = if_else(chemo_CLL == '', paste0(tx_chemo), chemo_CLL)
  ) %>%
  select(-fludara_CLL, -tx_chemo) %>% 
  mutate(immuno_CLL = if_else(grepl(cd20_antibody_str, immuno_CLL), gsub('-cd20 antibody|cd20 antibody-', '', immuno_CLL), immuno_CLL))


#### Add to original dataset ####

RT_combined2 <- RT_combined %>%
  left_join(
    tt_CLL3,
    by = 'patientid'
  )%>% 
  mutate(
    CLL_treatment = case_when(
      diagnosis %in% c('CLL', 'SLL') & !is.na(date_CLL_1line) ~ 1,
      diagnosis %in% c('CLL', 'SLL') & is.na(date_CLL_1line) ~ 0,
      T ~ NA
    ),
    CLL_treatment_and_type = case_when(
      CLL_treatment == 0 & diagnosis %in% c('CLL', 'SLL') ~ 'Untreated',
      T ~ group_CLL_treatment
    ),
    CLL_treatment_and_type = factor(CLL_treatment_and_type, levels = c('Non-fludarabine CIT', 'Targeted agents (no CIT)', 'Fludarabine-based CIT', 'Untreated'))
  ) 

RT_combined2 %>% count(CLL_treatment_and_type)

# Write file
write_parquet(RT_combined2, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_combined2.parquet')

