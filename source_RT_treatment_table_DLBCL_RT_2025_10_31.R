# Defines RT/dnDLBCL treatment based on the treatment table for the RT project
# Author: Andreas Katsimigas
# Sys.Date() "2025-10-31"

source("/ngc/projects2/dalyca_r/clean_r/load_dalycare_package.R")
library(arrow)

# Load data
RT_clean <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_clean.parquet') %>% collect()

# # Data on treatment to be used in supplementing RKKP databases
AT_table_cohort <- open_dataset('/ngc/projects2/dalyca_r/andkat_r/medicine data/data/output tables/table_treatment_clean_2025_12_02.parquet') %>%
  filter(patientid %in% RT_clean$patientid) %>%
  collect()

# SKS and ATC codes for CLL, RT and dnDLBCL
# source('/ngc/projects2/dalyca_r/andkat_r/RT/Scripts/source_sks_atc_codes_2025_09_20.R')
date_version <- '2025_12_05'
ATC.RT <- readRDS(paste0('/ngc/projects2/dalyca_r/andkat_r/RT/Data/ATC.RT_', date_version,'.rds'))
SKS.RT <- readRDS(paste0('/ngc/projects2/dalyca_r/andkat_r/RT/Data/SKS.RT_', date_version,'.rds'))


#### Initial cleaning: Filtering ####
# Start by extracting relevant treatments and join on relevant variables from RT_clean
DLBCL_AT <- AT_table_cohort %>%
  filter(tx_code %in% c(SKS.RT, ATC.RT) | source %in% c('SP beh', 'LYFO')) %>%
  left_join(
    RT_clean %>%  select(patientid, diagnosis, date_lymphoma, date_death_fu, LYFO, RT),
    by = 'patientid'
    ) %>%
  mutate(
    days_lymphoma_treat = diff_days(date_lymphoma, date_start),
    date_last_include = date_start + days(60),
    line = NA
  ) %>% 
  filter(days_lymphoma_treat >= -7) %>% 
  filter(date_start <= date_death_fu) %>% # Also truncates
  arrange(patientid, date_start)


##### Remove R-mono ####
# Define cd20 antiboduies
cd20_antibody <- c('rituximab', 'cd20 antibody', 'obinutuzumab', 'ofatumumab')

DLBCL_AT2 <- DLBCL_AT %>% 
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
  # select(patientid, tx_text, date_start, days_non_cd20_after, days_non_cd20_before) %>%  # used to test
  filter(
    days_non_cd20_after < 30 | days_non_cd20_before < 30 | !tx_text %in% cd20_antibody
  )
  


#### LOOP #### 
DLBCL_AT_loop <- DLBCL_AT2

# Outer loop determines how many times the loop should run e.g. 1st, 2nd, 3rd etc. line
n <- 2
patientid_i <- '0'


for(n_line in 1:n){
  
  # Inner loop
  for(i in 1:nrow(DLBCL_AT_loop)){
    
    # Create conditions
    new_pt <- patientid_i != DLBCL_AT_loop$patientid[i] # new pt == T
    line_missing <- is.na(DLBCL_AT_loop$line[i]) # no line assigned == T
   
    tx_always_accepted <- c('basic cytostatic treatment', 'complex cytostatic treatment') # initializes vector with treatments that should be accepted and not cause a new line
    
    # Check if it is a new patient. If yes:
    if(new_pt == T){ 
      
      patientid_i <- DLBCL_AT_loop$patientid[i] # Update patientid to new patient
      assign <- 0 # Resets assign-tag: Signals if a new line has been assigned in the current iteration
      
     # Then check if line is NA for this new patient. If yes:
      if(line_missing == T){ 
        
        # Create condition:
        under_60_days <- DLBCL_AT_loop$days_lymphoma_treat[i] <= 60 # less/equal to 60 days between lymphoma and date_start == T
     
     # Then checks if this is the first iteration and if treatment was initiated within 60 days of lymphoma diagnosis. If yes: 
        if(n_line == 1 & under_60_days == T){
          
          DLBCL_AT_loop$line[i] = n_line # Add the iteration number (line of therapy) to column line
          assign <- 1 # Change tag to signal that a line has  been added in this iteration
          date_last_include_i <- DLBCL_AT_loop$date_last_include[i] # Update inclusion period of new treatments
          tx_in_line <- c(tx_always_accepted, DLBCL_AT_loop$tx_text[i]) # Resets vector of approved treatments in the current line
          date_start_line <- DLBCL_AT_loop$date_start[i] # Creates a variable that remembers the start date of the line
      
      # If this is not the first iteration:    
        } else if(n_line > 1){
          
          # Creates condition
          line_max <- DLBCL_AT_loop %>% filter(patientid %in% DLBCL_AT_loop$patientid[i]) %>% pull(line) %>% max(na.rm = T) %>% ifelse(is.finite(.), ., 0) # Pulls the number of treatment lines the patient has been assigned this far
          prev_line_assigned <- n_line - line_max == 1 # The patient had been assigned a treatment in the line before n == T (e.g. if we are in the second iteration the patient needs to have 1 somewhere in line to get TRUE)
          
        # Checks if a treatment was assigned in the last line. If yes:  
          if(prev_line_assigned == T){
          
            DLBCL_AT_loop$line[i] = n_line # Add the iteration number (line of therapy) to column line
            assign <- 1 # Change tag to signal that a line has  been added in this iteration
            date_last_include_i <- DLBCL_AT_loop$date_last_include[i] # Update inclusion period of new treatments
            tx_in_line <- c(tx_always_accepted, DLBCL_AT_loop$tx_text[i]) # Resets vector of approved treatments in the current line
            date_start_line <- DLBCL_AT_loop$date_start[i] # Creates a variable that remembers the start date of the line
            
          }
        }
      }
    }
    
    # If not new pt:
    else{ 
      
      # Create condition:
      lag_line_assigned <- !is.na(DLBCL_AT_loop$line[i - 1]) # previous row had line assigned == T
      
      # Check if line is NA and previous row had a line assigned for this old patient. If yes:
      if(line_missing == T & lag_line_assigned == T){ 
        
        # Check if a line has been assigned in this iteration, in this old patient. If no:
        if(assign == 0){ 
          
          DLBCL_AT_loop$line[i] = n_line # Add the iteration number (line of therapy) to column line
          assign <- 1 # Change tag to signal that a line has  been added in this iteration
          date_last_include_i <- DLBCL_AT_loop$date_last_include[i] # Update inclusion period of new treatments
          tx_in_line <- c(tx_always_accepted, DLBCL_AT_loop$tx_text[i]) # Resets vector of approved treatments in the current line
          date_start_line <- DLBCL_AT_loop$date_start[i] # Creates a variable that remembers the start date of the line
          
          # If yes (a line has beeen assigned in this iteration):
        } else if(assign == 1){ 
          
          # Create conditions
          within_start_up_period <- DLBCL_AT_loop$date_start[i] <= date_last_include_i # treatment starts within the start up period == T
          part_of_regimen <- DLBCL_AT_loop$tx_text[i] %in% tx_in_line # treatment is part of regimen == T
          within_line_period <- DLBCL_AT_loop$date_start[i] <= date_start_line + days(182) # treatment starts within half a year (182 days) after the start of the line == T
          
          # Check if the treatment was given within the start up period. If yes:
          if(within_start_up_period == T){ 
            
            DLBCL_AT_loop$line[i] = n_line # Add the iteration number (line of therapy) to column line
            tx_in_line <- unique(c(tx_in_line, DLBCL_AT_loop$tx_text[i])) # Adds treatment to vector of approved treatments in the current line
            
            # Check if treatment is part of the regimen. If yes:
          } else if(part_of_regimen == T & within_line_period == T){ 
            
            DLBCL_AT_loop$line[i] = n_line # Add the iteration number (line of therapy) to column line
            
          }
        }
      }
    }
  }
} 


# Used to test one patient at a time
# check_def <- DLBCL_AT_loop %>% 
#   select(patientid, line, tx_text, source, date_start, date_end, days_lymphoma_treat, date_last_include, dx_code) %>% 
#   group_by(patientid) %>% 
#   nest()
# 
# check_def$data[[7]] %>% 
#   print(n = 300)


# Used for validation (DANRICHT)
write_parquet(DLBCL_AT_loop, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/treatment_DLBCL_long.parquet')


#### Cleaning names ####
DLBCL_AT_loop_post <- DLBCL_AT_loop %>% 
  filter(!is.na(line)) %>% 
  separate_rows(tx_text, sep = '\\|') %>% 
  filter(!grepl('prednisolon|peroral', tx_text)) %>% 
    mutate(
    tx_text = if_else(tx_text %in% cd20_antibody, 'cd20 antibody', tx_text),
    tx_text = if_else(tx_text == 'bcnu', 'carmustine', tx_text),
    tx_text = if_else(tx_text == 'cytarabine intrathecal', 'cytarabine', tx_text),
    tx_text = if_else(tx_text == 'polatuzumab', 'polatuzumab vedotin', tx_text),
    tx_text = gsub('-', ' ', tx_text),
    tx_text = gsub('high dose ', '', tx_text)
    ) %>%
  arrange(patientid, line, tx_text, date_start) %>% 
  group_by(patientid, line, tx_text) %>%
  slice(1) %>% 
  mutate(
    type = case_when(
      grepl('alemtuzumab|cd20 antibody|brentuximab|daratumumab|glofitamab|tislelizumab|polatuzumab vedotin|pdl1|pembrolizumab', tx_text) ~ 'immuno',
      grepl('ibrutinib|venetoclax|zanubrutinib', tx_text) ~ 'targeted',
      grepl('trial', tx_text) ~ 'trial',
      T ~ 'chemo'
    )
  ) %>% 
  filter(type != 'trial') %>% 
  group_by(patientid, line) %>% 
  mutate(
    date_start_line = min(date_start)
  ) %>% 
  group_by(patientid, line, date_start_line, type) %>% 
  summarise(
    tx_text = paste0(tx_text, collapse = '-'), .groups = 'drop'
  ) %>% 
  mutate(
    tx_chemo = if_else(type == 'chemo', tx_text, NA),
    tx_text = gsub('-complex cytostatic treatment|complex cytostatic treatment-|-basic cytostatic treatment|basic cytostatic treatment-|-other cytostatic treatment|other cytostatic treatment-|-antineoplastic agents|antineoplastic agents-', '', tx_text),
    tx_text = if_else(tx_text == '', paste0(tx_chemo), tx_text)
  ) %>% 
  group_by(patientid, line, date_start_line) %>% 
  summarise(
    tx_text = paste0(tx_text, collapse = '-'), .groups = 'drop'
  ) %>% 
  mutate(
    tx_text = case_when(
      # Collects treatments to regimens
      grepl('cyclophosphamide', tx_text) & grepl('vincristine', tx_text) & grepl('doxorubicin', tx_text) & !grepl('etoposide', tx_text) & !grepl('chop', tx_text) ~ paste0(tx_text,'-chop'), # CHOP
      grepl('cyclophosphamide', tx_text) & grepl('vincristine', tx_text) & grepl('doxorubicin', tx_text) & grepl('etoposide', tx_text) & !grepl('choep|epoch', tx_text) ~ paste0(tx_text,'-choep'), # CHOEP
      grepl('cyclophosphamide', tx_text) & grepl('vincristine', tx_text) & !grepl('doxorubicin', tx_text) & !grepl('etoposide', tx_text) & !grepl('cop', tx_text) ~ paste0(tx_text,'-cop'), # COP
      grepl('cyclophosphamide', tx_text) & grepl('vincristine', tx_text) & grepl('doxorubicin', tx_text) & !grepl('etoposide', tx_text) & !grepl('cope', tx_text) ~ paste0(tx_text,'-cope'), # COPE
      grepl('cyclophosphamide', tx_text) & !grepl('vincristine', tx_text) & grepl('doxorubicin', tx_text) & !grepl('etoposide', tx_text) & !grepl('chop|choep|epoch', tx_text) ~ paste0(tx_text,'-chp'), # CHP
      grepl('carboplatin', tx_text) & grepl('ifosfamide', tx_text) & grepl('etoposide', tx_text) & !grepl('\\bice\\b', tx_text) ~ paste0(tx_text, '-ice'),
      grepl('gemcitabine', tx_text) & grepl('oxaliplatin', tx_text) & !grepl('gemox', tx_text) ~ paste0(tx_text, '-gemox'),
      grepl('gemcitabine', tx_text) & grepl('cisplatin', tx_text) & !grepl('\\bgdp\\b', tx_text) ~ paste0(tx_text, '-gdp'),
      T ~ tx_text
    ),
    tx_text = case_when(
      # Cleans up rows (e.g. removes cyclo, vin, doxo if CHOP is already listed)
      grepl('chop', tx_text) ~ gsub('-cyclophosphamide|cyclophosphamide-|-vincristine|vincristine-|-doxorubicin|doxorubicin-', '', tx_text), # CHOP
      grepl('choep|epoch', tx_text) ~ gsub('-cyclophosphamide|cyclophosphamide-|-vincristine|vincristine-|-doxorubicin|doxorubicin-|-etoposide|etoposide-', '', tx_text), # CHOEP
      grepl('cop', tx_text) ~ gsub('-cyclophosphamide|cyclophosphamide-|-vincristine|vincristine-', '', tx_text), # COP
      grepl('cope', tx_text) ~ gsub('-cyclophosphamide|cyclophosphamide-|-vincristine|vincristine-|-etoposide|etoposide-', '', tx_text), # COPE
      grepl('chp', tx_text) ~ gsub('-cyclophosphamide|cyclophosphamide-|-doxorubicin|doxorubicin-', '', tx_text), # CHP
      grepl('\\bcap\\b', tx_text) ~ gsub('-cyclophosphamide|cyclophosphamide-|-doxorubicin|doxorubicin-', '', tx_text), # CAP
      grepl('peben', tx_text) ~ gsub('-pixantrone|pixantrone-|-bendamustine|bendamustine-|-etoposide|etoposide-', '', tx_text), # PEBEN
      grepl('tislelizumab', tx_text) ~ gsub('-pdl1|pdl1-', '', tx_text), # tislelizumab
      grepl('beam', tx_text) ~ gsub('-carmustine|carmustine-|-etoposide|etoposide-|-cytarabine|cytarabine-||-melphalan|melphalan-', '', tx_text), # BEAM
      grepl('\\bice\\b', tx_text) ~ gsub('-carboplatin|carboplatin-|-ifosfamide|ifosfamide-|-etoposide|etoposide-', '', tx_text),
      grepl('bonn_cns', tx_text) ~ gsub('-cytarabine|cytarabine-|-methotrexate|methotrexate-|-ifosfamide|ifosfamide-|-cyclophosphamide|cyclophosphamide-|-vincristine|vincristine-|-vinblastine|vinblastine-', '', tx_text),
      grepl('maximime', tx_text) ~ gsub('\\bmime\\b', '', tx_text), 
      grepl('matrix', tx_text) ~ gsub('-methotrexate|methotrexate-|-cytarabine|cytarabine-|-thiotepa|thiotepa-', '', tx_text),
      grepl('gemox', tx_text) ~ gsub('-gemcitabine|gemcitabine-|-oxaliplatin|oxaliplatin-', '', tx_text),
      grepl('\\bgdp\\b', tx_text) ~ gsub('-gemcitabine|gemcitabine-|-cisplatin|cisplatin-', '', tx_text),
      T ~ tx_text
    ),
    tx_text = gsub('-NA|NA-', '', tx_text)
  )




# DLBCL_AT_loop_post %>% count(tx_text) %>% print(n = 1000)

#### Convert to wide format ####
DLBCL_AT_w <-  DLBCL_AT_loop_post %>% 
  pivot_wider(
    id_cols = patientid,
    names_from = line,
    values_from = c(date_start_line, tx_text),
    names_glue = "{.value}_{line}"
  ) %>% 
  dplyr::rename(
    date_1line = date_start_line_1,
    date_2line = date_start_line_2,
    regimen_1line = tx_text_1,
    regimen_2line = tx_text_2,
  ) %>% 
  mutate(
    date_1line = as.Date(date_1line),
    date_2line = as.Date(date_2line)
  )

#### Join on original df ####
RT_clean3 <- RT_clean %>% 
  select(-date_1line, -date_2line) %>% 
  left_join(
    DLBCL_AT_w,
    by = 'patientid'
  ) %>% 
  mutate(
    treatment_1line = case_when(
      (RT == 1 | diagnosis == 'DLBCL') & !is.na(date_1line) ~ 1,
      (RT == 1 | diagnosis == 'DLBCL') & is.na(date_1line) ~ 0,
      T ~ NA
    ),
    treatment_2line = case_when(
      (RT == 1 | diagnosis == 'DLBCL') & !is.na(date_2line) ~ 1,
      (RT == 1 | diagnosis == 'DLBCL') & is.na(date_2line) ~ 0,
      T ~ NA
    )
  )

# Write file
write_parquet(RT_clean3, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_clean3.parquet')
