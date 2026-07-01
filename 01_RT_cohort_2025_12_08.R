# The aim of this script is to define and clean the de novo DLBCL and Richter's transformation cohorts 
# before analysis. 
# Author: Andreas Katsimigas
# Sys.Date() "2025-03-24"

setwd("/ngc/projects2/dalyca_r/andkat_r/RT/")
source("/ngc/projects2/dalyca_r/clean_r/load_dalycare_package.R")
library(arrow)

# Load data
load_dataset(c('CODES_B'))
# load_dataset(c('patient', 'diagnoses_all', 't_dalycare_diagnoses'))
# load_dataset(c('RKKP_CLL', 'RKKP_LYFO'))
load_dalycare_icd10()

# saveRDS(RKKP_LYFO, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/RKKP_LYFO_oct25.rds')
# saveRDS(RKKP_CLL, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/RKKP_CLL_oct25.rds')
RKKP_CLL <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/RKKP_CLL_oct25.rds')
RKKP_LYFO <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/RKKP_LYFO_oct25.rds')

# saveRDS(diagnoses_all, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/diagnoses_all_oct25.rds')
# saveRDS(patient, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/patient_oct25.rds')
# saveRDS(t_dalycare_diagnoses, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/t_dalycare_diagnoses_oct25.rds')
diagnoses_all <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/diagnoses_all_oct25.rds')
patient <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/patient_oct25.rds')
t_dalycare_diagnoses <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/t_dalycare_diagnoses_oct25.rds')

#### Diagnosis tables ####
# TRUNCATION of data on diagnosis
date_truncation <- as.Date('2022-12-31')
# date_truncation <- as.Date('2025-12-31') # used to create extended cohort for future projects
t_dalycare_diagnoses_truncated <- t_dalycare_diagnoses %>%
  filter(date_diagnosis <= date_truncation) %>% 
  # Removes SLL diagnoses recorded in the danish cancer registry (lacks suffix letter making DC830 and e.g. DC830B indistinguishable)
  filter(
    # !(tablename == 't_tumor' & diagnosis == 'DC830') 
  )

# Pathologically confirmed indolent lymphoma
t_dalycare_pato <- t_dalycare_diagnoses_truncated %>%
  filter(tablename == "t_pato") %>%
  mutate(ICD10 = diagnosis) %>%
  mutate(diagnosis2 = case_when(
    ICD10 %in% c('DC819', 'DC811', 'DC810', 'DC817', 'DC812', 'DC813', 'DC814') ~ 'HL', #HL
    ICD10 %in% c('DC829', 'DC820', 'DC821', 'DC822', 'DC827') ~ 'FL', #Follikulært lymfom
    ICD10 == 'DC830' ~ 'SLL',   #SLL
    ICD10 == 'DC830B' ~ 'LL', #Lymfoplasmacytært lymfom
    ICD10 == 'DC833' ~ 'DLBCL', #DLBCL
    ICD10 %in% c('DC840A', 'DC840', 'DC841', 'DC826') ~ 'Cutan TCL', #mycosis fungoides/Sézarys sygdom
    ICD10 %in% c('DC884', 'DC830D', 'DC830C') ~ 'MZL', #MZL
    ICD10 == 'DC880' ~ 'WM', #Waldenströms makroglobulinæmi
    ICD10 == 'DC911' ~ 'CLL') #CLL
  ) %>%
  filter(!is.na(diagnosis2))


# write.csv(t_dalycare_pato, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/t_dalycare_pato.csv', row.names = F)
# t_dalycare_pato <- read.csv('/ngc/projects2/dalyca_r/andkat_r/RT/Data/t_dalycare_pato.csv')


# !!! PATIENTS WHO ARE DEAD AT DIAGNOSIS ARE EXCLUDED UP FRONT IN THE CONSORT DIAGRAM, THE NUMBERS WILL NOT MATCH UNLESS YOU TAKE THIS INTO ACCOUNT!


# Identifies first indolent lymphoma/DLBCL (except CLL/SLL), goal is to use this to exclude indolent lymphomas from the de novo cohort
first_hem_diagnosis <- t_dalycare_pato %>%
  filter(!(diagnosis2 %in% c('CLL', 'SLL'))) %>%
  group_by(patientid) %>%
  arrange(date_diagnosis) %>%
  slice(1) %>%
  ungroup() %>%
  select(patientid, dx_first_hem = diagnosis2, date_first_hem = date_diagnosis)

write_parquet(first_hem_diagnosis, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/first_hem_diagnosis.parquet')

# Uses t_tumor to find other cancers (except hematological cancers and non-melanoma skin cancers), the goal is to use this data as a list to exclude prior cancers from the cohort.
SDS_cancer <- diagnoses_all %>%
  filter(grepl('t_tumor', tablename)) %>%
  filter(grepl("DC[0-9][0-6].?.?", diagnosis)) %>%  #Regex, that finds all cancers (DC00-96xx)
  filter(!(grepl('DC[8][1-9].?.?|DC[9][0-6].?.?', diagnosis))) %>% #hæmatologiske cancere sorteres fra (se ovenfor, de data har vi direkte fra patobank)
  filter(!(grepl('DC44', diagnosis))) %>% #Removes non-melanoma skin cancer
  select(patientid, date_other_cancer = date_diagnosis, dx_other_cancer = diagnosis) %>%
  group_by(patientid) %>%
  arrange(date_other_cancer) %>%
  slice(1) %>%
  ungroup()


#### CLL/SLL and RT cohort ####
# Creates variable that signifies if SLL diagnosis is confirmed pathologically or if a CLL diagnosis exist for a patient
# This is used to exclude SLL patients when neither of these conditions are met (and if SLL is not listed as the diagnosis in LYFO)
SLL_pato_or_CLL_later <- t_dalycare_diagnoses_truncated %>% 
  filter(diagnosis == 'DC911' | (diagnosis == 'DC830' & tablename == 't_pato')) %>% 
  transmute(
    patientid, SLL_pato_or_CLL = 1) %>% 
  group_by(patientid) %>% 
  slice(1) %>% 
  ungroup()

CLL_cohorte <- t_dalycare_diagnoses_truncated %>%
  filter_first_diagnosis(c(ICD10.CLL, ICD10.SLL), str_contains = FALSE) %>%
  select(patientid, status, diagnosis, date_birth, sex, date_death_fu, time_dx_death, date_CLL = date_diagnosis, tablename) %>% 
  left_join(
    SLL_pato_or_CLL_later,
    by = 'patientid'
  )  

# CONSORT DIAGRAM: Number of CLL/SLL-patients (CLL/SLL-cohort)
CLL_cohorte %>% nrow_npatients()

#All with DLBCL diagnosis from pathology 
DLBCL_cohorte <- t_dalycare_diagnoses_truncated %>%
  filter(tablename == "t_pato") %>%
  filter_first_diagnosis(c(ICD10.DLBCL), str_contains = FALSE) %>%
  select(patientid, date_RT = date_diagnosis)

# (and HL for exclusion)
HL_cohorte <- t_dalycare_diagnoses_truncated %>%
  filter(tablename == "t_pato") %>%
  filter_first_diagnosis(c(ICD10.HL), str_contains = FALSE) %>%
  select(patientid, date_RT_HL = date_diagnosis)



# Joins RT (DLBCL + HL) and creates variables
RT_cohorte <- CLL_cohorte %>% 
  left_join(
    DLBCL_cohorte, 
    by = "patientid") %>%
  left_join(
    HL_cohorte,
    by = 'patientid'
  ) %>% 
  mutate(
    RT = ifelse(!is.na(date_RT) | !is.na(date_RT_HL), 1, 0),
    RT_type = case_when(
      !is.na(date_RT) & (date_RT <= date_RT_HL | is.na(date_RT_HL)) ~ 'DLBCL',
      !is.na(date_RT_HL) & (date_RT_HL < date_RT | is.na(date_RT)) ~ 'HL',
      T ~ NA
    ),
    date_death_fu_RT = if_else(!is.na(date_RT), date_RT, date_death_fu),
    time_death_RT_fu = diff_years(date_CLL, date_death_fu_RT),
    time_CLL_death_fu = diff_years(date_CLL, date_death_fu),
    days_CLL_RT = diff_days(date_CLL, date_RT),
    RT_DLBCL_and_HL = if_else(!is.na(date_RT) & !is.na(date_RT_HL), 1, NA)
  ) 

# saveRDS(RT_cohorte, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_cohorte.rds') # Used to validate across from danricht

# CONSORT DIAGRAM: Number of RT patients and CLL without RT before any exclusions
RT_cohorte %>% count(RT)

# CONSORT DIAGRAM: Number of patients with CLL + DLBCL
RT_cohorte %>% 
  filter(!is.na(date_RT)) %>% 
  nrow()

# CONSORT DIAGRAM: Number with HL BEFORE DLBCL
RT_cohorte %>% 
  filter(!is.na(date_RT)) %>% 
  count(RT_type)

# EXCLUSION: Patients with RT of HL-type
RT_cohorte <- RT_cohorte %>% 
  filter(RT_type == 'DLBCL' | is.na(RT_type))

RT_cohorte %>% count(RT)


# EXCLUSION: Patients with DLBCL more than 30 days before CLL/SLL (RT-cohort), considered dnDLBCL with CLL/SLL
RT_cohorte %>% 
  filter(days_CLL_RT < -30, RT == 1) %>% 
  nrow()

RT_cohorte <- RT_cohorte %>% 
  filter(days_CLL_RT >= -30 | RT == 0) # allows pt's to be diagnosed with CLL/SLL up to 30 days after DLBCL diagnosis (undiagnosed CLL/SLL that is discovered at RT)

RT_cohorte %>% count(RT)


# # Excludes those with indolente lymphomas
# RT_cohorte <- RT_cohorte %>%
#   left_join(first_hem_diagnosis, by = 'patientid') %>%
#   filter(
#     dx_first_hem == 'DLBCL' | is.na(dx_first_hem))





# EXCLUSION: Patients with other cancer other cancers before RT (RT-cohort)
# RT_cohorte <- RT_cohorte %>%
#   filter(other_cancer_before_lymphoma == 'no')

# RT_cohorte %>% count(RT)


#### dnDLBCL cohort ####
#CONSORT DIAGRAM: Number of patients with a biopsy showing DLBCL (dnDLBCL-cohort)
t_dalycare_pato %>% filter(diagnosis2 == 'DLBCL') %>% nrow_npatients()


# EXCLUSION: Patients with other indolent lymphoma before DLBCL (dnDLBCL-cohort)
denovo_cohorte <- t_dalycare_pato %>%
  group_by(patientid) %>%
  arrange(date_diagnosis) %>%
  slice(1) %>%
  ungroup() %>%
  filter(diagnosis2 == 'DLBCL') %>%
  left_join(patient, by = 'patientid') %>%
  mutate(time_dx_death = diff_years(date_diagnosis, date_death_fu)) %>%
  transmute(patientid, status, diagnosis = diagnosis2, date_birth, sex, date_death_fu, time_dx_death, date_denovo = as.Date(date_diagnosis))

denovo_cohorte %>% nrow_npatients()


# EXCLUSION: Patients with non-hematological, non-melanoma skin cancers from before DLBCL (dnDLBCL-cohort)
# denovo_cohorte <- denovo_cohorte %>%
#   filter(is.na(date_other_cancer) | date_other_cancer > date_denovo)

denovo_cohorte %>% nrow()


bind_rows(RT_cohorte, denovo_cohorte) %>% nrow_npatients() #here to know how many patients overlap between the RT and denovo cohorts

#### Combining and add RKKP data ####
# Combines DLBCL and CLL/RT cohort to one df
RT_denovo <- bind_rows(RT_cohorte, denovo_cohorte) %>% 
  mutate(
    cohort = case_when(
      RT == 1 ~ 'RT',
      diagnosis == 'DLBCL' ~ 'DLBCL',
      RT == 0 ~ 'CLL/SLL'
    )
  )

RT_denovo %>% count(cohort)

# EXCLUSION: Patients from the dnDLBCL-cohort who are also in the RT-cohort
RT_denovo <- RT_denovo %>% 
  mutate(sort = ifelse(diagnosis == "DLBCL", 1, 0)) %>% 
  group_by(patientid) %>%
  arrange(sort) %>%
  slice(1) %>%
  ungroup() %>%
  select(-sort) %>%
  mutate(diagnosis = case_when(
    diagnosis == "DC911" ~ "CLL",
    diagnosis == "DC830" ~ "SLL",
    diagnosis == "DC833" ~ "DLBCL",
    T ~ diagnosis
  ))

RT_denovo %>% count(cohort)

# Checks that no patients overlap
RT_denovo %>% nrow_npatients()


# Cleans data from RKKP: LYFO and DCLLR
RKKP_CLL_data <- RKKP_CLL %>%
  clean_RKKP_CLL() %>%
  select(patientid, CLL_hospital_id = hospital_id,
         CLL_binet = binet, CLL_IGHV = IGHV,
         CLL_del13q = del13q, CLL_tri12 = tri12,  CLL_del11q = del11q, CLL_del17p = del17p,
         CLL_tp53_mut = TP53_mut, CLL_B2M = B2M,
         # CLL_1line = treatment_type, CLL_immuno = immunotherapy, date_CLL_1line = date_treatment_1st_line
  ) %>%
  mutate(
    CLL_binet = factor(CLL_binet, levels = c('A', 'B', 'C')),
    DCLLR = 1
  )


RKKP_LYFO_data <- RKKP_LYFO %>%
  clean_RKKP_LYFO() %>%
  mutate(hospital_id_LYFO = hospital_id,
         LYFO = 1) %>%
  select(-sex, -date_death_fu)


# Adds RKKP-data to the cohorts
RT_denovo2 <- RT_denovo %>%
  left_join(RKKP_CLL_data, by = "patientid") %>%
  left_join(RKKP_LYFO_data, by = "patientid") %>%
  dplyr::rename(date_diagnosis_LYFO = date_diagnosis) %>%
  mutate(
    date_death = if_else(status == 1, date_death_fu, NA),
    date_RT = as.Date(date_RT),
    date_denovo = as.Date(date_denovo),
    date_CLL = as.Date(date_CLL),
    date_lymphoma = if_else(!is.na(date_RT), date_RT, date_denovo)
  ) %>%
  mutate(
    LYFO = if_else(!is.na(LYFO), 1, 0),
    DCLLR = if_else(!is.na(DCLLR), 1, 0)
  ) %>% 
  left_join(SDS_cancer, by = 'patientid') %>% 
  mutate(
    other_cancer_before_lymphoma = if_else(is.na(date_other_cancer) | date_other_cancer > date_lymphoma | is.na(date_lymphoma), 'no', 'yes')
  )


# EXCLUSION: other cancer before dnDLBCL/RT
# RT_denovo2 <- RT_denovo2 %>% 
#   filter(other_cancer_before_lymphoma == 'no')


#### Comorbidity scores (NMI and CCI) ####
# NMI
# NMI_scores <- RT_denovo2 %>% 
#   select(patientid, date_diagnosis = date_lymphoma) %>% 
#   NMI() %>% 
#   select(patientid, NMI = NMI_score)

# CCI
list_RT_denovo2 <- RT_denovo2 %>% 
  filter(diagnosis == 'DLBCL' | RT == 1) %>%
  pull(patientid)

date_lymphoma_CCI <- RT_denovo2 %>% 
  filter(patientid %in% list_RT_denovo2) %>% 
  select(patientid, date_lymphoma)

CCI_scores <- diagnoses_all %>% 
  filter(patientid %in% list_RT_denovo2) %>% 
  left_join(
    date_lymphoma_CCI, 
    by = 'patientid'
  ) %>% 
  filter(date_diagnosis <= date_lymphoma) %>% 
  CCI_v1() %>% 
  select(patientid, CCI = CCI.2011.update)


# Adding to main data frame
RT_combined <- RT_denovo2 %>% 
  left_join(
    CCI_scores,
    by = 'patientid'
  )
# ) %>%
# left_join(
#   NMI_scores,
#   by = 'patientid'
# )


#### TRUNCATION ####
# Adjustment of variables based on date of truncation
# For rational for date of truncation look at script: data_coverage
RT_combined <- RT_combined %>%
  mutate(
    date_truncation = date_truncation, # DATE TRUNCATION
    date_RT = if_else(date_RT > date_truncation, NA, date_RT),
    date_death = if_else(date_death > date_truncation, NA, date_death),
    status = if_else(is.na(date_death), 0, 1),
    date_death_fu = if_else(date_death_fu > date_truncation, date_truncation, date_death_fu),
    RT = ifelse(!is.na(date_RT), 1, 0),
    date_death_fu_RT = if_else(!is.na(date_RT), date_RT, date_death_fu),
    time_death_RT_fu = diff_years(date_CLL, date_death_fu_RT),     
    time_CLL_death_fu = diff_years(date_CLL, date_death_fu),
    days_CLL_RT = diff_days(date_CLL, date_RT)
  ) 

RT_combined %>% count(cohort)


# EXCLUSION: Patients who are diagnosed with CLL/SLL/RT/dnDLBCL after death
RT_combined <- RT_combined %>% 
  filter(date_lymphoma <= date_death_fu | is.na(date_lymphoma)) %>% 
  filter(time_CLL_death_fu >= 0 | is.na(time_CLL_death_fu))

RT_combined %>% count(cohort)

# EXCLUSION: SLL patientis who are not in DCLLR or have a later diagnosis of CLL because the risk of the SLL diagnosis being an error is too big.
RT_combined <- RT_combined %>% 
  filter(!(diagnosis == 'SLL' & DCLLR == 0 & is.na(SLL_pato_or_CLL) & subtype != 'SLL'))

RT_combined %>% count(cohort)

RT_combined %>% 
  filter(diagnosis %in% c('CLL', 'SLL')) %>% 
  count(tablename) %>% 
  mutate(pct = n / 12102 * 100)


#### Save data ####
saveRDS(RT_combined, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_combined.rds')
write_parquet(RT_combined, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_combined.parquet')

# For extended cohort (date truncation set to current date)
# saveRDS(RT_combined, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_cohort_untruncated.rds')

