# Thise script calculates various incidences (cum inc) in relation to the development of RT
# Auhtor: Andreas Katsimigas
# Sys.Date() "2025-03-25"

setwd("/ngc/projects2/dalyca_r/andkat_r")
source("/ngc/projects2/dalyca_r/clean_r/load_dalycare_package.R")

palette(BLOOD)
library(ggsurvfit)
library(survminer)
library(survival)
library(ggplot2)
library(scales)
library(gridExtra)
library(grid)
library(patchwork)
library(tidycmprsk)
library(cmprsk)
library(Publish)



# Load relevant data
RT_clean4 <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_clean4.rds')
# RT_treat <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/RT_treat.rds')

# Wrapper function 
AK_cuminc <- function(df, color = 'red', title = NULL, xlab = 'x_axis', ylab = 'Cumulative incidence (%)', legendlab = NULL){
  
  # Sizes
  risk_size <- 18
  small <- 5
  sub_medium <- 15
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
      axis.title.x = element_text(size = sub_medium),
      axis.title.y = element_text(size = sub_medium),
      axis.text.x = element_text(size = sub_medium),
      axis.text.y = element_text(size = sub_medium),
      plot.title = element_text(size = title_size)
    )
  
  
  return(plot)
  
  
  
}


# CLL patients only
CLL_all <- RT_clean4 %>% 
  filter(diagnosis %in% c('CLL', 'SLL'))  

# CLL patients excluding concurrent RT and CLL
CLL_all_concurrent_removed <- CLL_all %>% 
  filter(days_CLL_RT > 30 | is.na(days_CLL_RT))

# Only treated patients
CLL_treatment_type <- CLL_all %>% 
  filter(!is.na(group_CLL_treatment)) %>% 
  mutate(
    time_CLL_1line_death_fu_RT = diff_years(date_CLL_1line, date_death_fu_RT)
  )


#### Number of CLL/SLL and RT ####
# Total number of patients with CLL/SLL
CLL_all %>% 
  nrow_npatients()

# Total number of patients with RT
n_RT <- RT_clean4 %>% 
  filter(RT == 1) %>% 
  nrow()

n_RT

# Total numbber of patients with concurrent disease
n_concurrent <- CLL_all %>% 
  filter(days_CLL_RT <= 30) %>%
  filter(RT == 1) %>%
  # filter(days_CLL_RT > 30) %>%
  nrow()

n_concurrent

# Percentage of concurrent disease
n_concurrent / n_RT * 100

#### CUM INC A: From CLL-/SLL-diagnosis ####

# Preparation of table
cuminc_sens1 <- tidycmprsk::cuminc(Surv(time_death_RT_fu, RT_comp) ~ 1, CLL_all)
cuminc_sens1 # the cum incs at 5 and 10 years (look under failure type '1' and estimate)

# Plot
plot_cuminc_sens1 <- cuminc_sens1 %>% 
  AK_cuminc(
    color = BLOOD[1], 
    title = 'Sensitivity analysis xx: All patients with CLL incl. concurrent CLL and RT (from CLL diagnosis)', 
    xlab = 'Time from CLL diagnosis (years)', ylab = 'Cumulative incidence of DLBCL-RT (%)', legendlab = 'All patients with CLL') +
  scale_x_continuous(
    limits = c(-0.085,20),
    breaks = seq(0, 20, by = 2)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.02),
    limits = c(0,0.12),
    labels = percent_format(accuracy = 1))



# Preparation of table
cuminc_all <- tidycmprsk::cuminc(Surv(time_death_RT_fu, RT_comp) ~ 1, CLL_all_concurrent_removed)
cuminc_all


plot_cuminc_all <- cuminc_all %>% 
  AK_cuminc(
    color = BLOOD[1],
    title = 'A) All patients with CLL',
    xlab = 'Time from CLL diagnosis (years)',
    ylab = 'Cumulative incidence of DLBCL-RT (%)'
  ) +
  scale_x_continuous(
    limits = c(0,20),
    breaks = seq(0, 20, by = 2)) +
  scale_y_continuous(
    limits = c(0,0.12),
    breaks = seq(0, 1, by = 0.02),
    labels = percent_format(accuracy = 1))



#### CUM INC B: Untreated, censored upon treatment ####
cuminc_untreated <- tidycmprsk::cuminc(Surv(time_CLL_treatment_RT_fu_death, event_cuminc_censor_treatment) ~ 1, CLL_all_concurrent_removed)
cuminc_untreated 

# Plot
plot_cuminc_untreated <- cuminc_untreated %>% 
  AK_cuminc(
    color = BLOOD[2],
    title = 'B) TN-CLL',
    xlab = 'Time from CLL diagnosis (years)',
    ylab = 'Cumulative incidence of DLBCL-RT (%)'
  ) +
  scale_x_continuous(
    limits = c(0,20),
    breaks = seq(0, 20, by = 2)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.02),
    limits = c(0,0.12),
    labels = percent_format(accuracy = 1)) 
  


#### CUM INC C: From time of treatment ungrouped ####
# This cum inc plot is only for patients treated for CLL, grouped according to which type of treatment they received (chemo (fludra-based), chemo (non-fludara) and targeted only)


# Cuminc
cuminc_treated <- tidycmprsk::cuminc(Surv(time_CLL_1line_death_fu_RT, RT_comp) ~ 1, CLL_treatment_type)
cuminc_treated
cuminc_treated %>% 
  tidy(times = 6) %>% 
  filter(outcome == 1)



# Plot
plot_cuminc_treated <- cuminc_treated %>% 
  AK_cuminc(
    color = BLOOD[3],
    title = 'C) TE-CLL',
    xlab = 'Time from first CLL-directed therapy (years)',
    ylab = 'Cumulative incidence of DLBCL-RT (%)'
  ) +
  scale_x_continuous(
    limits = c(0,20),
    breaks = seq(0, 20, by = 2)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.02),
    limits = c(0,0.12),
    labels = percent_format(accuracy = 1))



#### CUM INC D: From treatment, grouped by treatment type ####
cuminc_treated_type <- tidycmprsk::cuminc(Surv(time_CLL_1line_death_fu_RT, RT_comp) ~ group_CLL_treatment, CLL_treatment_type)
cuminc_treated_type 

# Checking the groups are labelled correctly
# CLL_treatment_type %>% filter(group_CLL_treatment != 'RT-U') %>% count(group_CLL_treatment)
# CLL_RT_cuminc_3 %>% group_by(treatment) %>% slice(1) %>% select(treatment, n.risk)

# Sizes
risk_size <- 18
small <- 5
sub_medium <- 15
medium <- 20
big <- 22
title_size <- 20


# Plot
plot_cuminc_treated_type <- cuminc_treated_type %>% 
  ggcuminc() +
  add_risktable(
    risktable_stats = 'n.risk',
    size = small,
    theme = theme_risktable_default(axis.text.y.size = risk_size)
  ) +
  add_risktable_strata_symbol(symbol = c('Targeted agents (no CIT)', 'Non-fludarabine CIT', 'Fludarabine-based CIT')) +
  scale_color_manual(values = c(BLOOD[5], BLOOD[6], BLOOD[7])) +
  labs(
    title = 'D) TE-CLL, stratified on treatment type',
    title.font = 30,
    x = 'Time from first CLL-directed therapy (years)',
    y = 'Cumulative incidence of DLBCL-RT (%)',
    color = ''
  ) +
  scale_x_continuous(
    limits = c(0,20),
    breaks = seq(0, 20, by = 2)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.02),
    limits = c(0,0.12),
    labels = percent_format(accuracy = 1)) +
  theme_minimal() +
  theme(
    # legend.position = 'bottom',
    legend.position = 'right',
    axis.line = element_line(color = 'black'),
    axis.ticks = element_line(color = 'black'),
    axis.title.x = element_text(size = sub_medium),
    axis.title.y = element_text(size = sub_medium),
    axis.text.x = element_text(size = sub_medium),
    axis.text.y = element_text(size = sub_medium),
    plot.title = element_text(size = title_size)
  )


# ggsave(filename = "plot_cuminc_3.png", plot = plot_cuminc_3, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/", height =32, width =60, units = "cm", dpi = 300, device = "png")


# Calculate p-values
# non-fludarabine CIT vs. targeted agents
tidycmprsk::cuminc(Surv(time_CLL_1line_death_fu_RT, RT_comp) ~ group_CLL_treatment, CLL_treatment_type %>% filter(group_CLL_treatment != 'Fludarabine-based CIT'))

# fludrabine-based CIT vs. targeted agents
tidycmprsk::cuminc(Surv(time_CLL_1line_death_fu_RT, RT_comp) ~ group_CLL_treatment, CLL_treatment_type %>% filter(group_CLL_treatment != 'Non-fludarabine CIT'))

# fludrabine-based CIT vs. non-fludarabine CIT
tidycmprsk::cuminc(Surv(time_CLL_1line_death_fu_RT, RT_comp) ~ group_CLL_treatment, CLL_treatment_type %>% filter(group_CLL_treatment != 'Targeted agents'))



## Median age at treatment
CLL_treatment_type <- CLL_treatment_type %>% 
  mutate(
    age_CLL_treatment = diff_years(date_birth, date_CLL_1line),
    year_CLL_treatment = format(date_CLL_1line, "%Y"),
    group_year_CLL_treatment = case_when(
      year_CLL_treatment <= '2002' & year_CLL_treatment <= '2005' ~ '2002-2005',
      year_CLL_treatment <= '2006' & year_CLL_treatment <= '2009' ~ '2006-2009',
      year_CLL_treatment <= '2010' & year_CLL_treatment <= '2013' ~ '2010-2013',
      year_CLL_treatment <= '2014' & year_CLL_treatment <= '2017' ~ '2014-2017',
      year_CLL_treatment <= '2018' & year_CLL_treatment <= '2022' ~ '2018-2022',
    ),
    group_year_CLL_treatment = factor(group_year_CLL_treatment, levels = c('2002-2005', '2006-2009', '2010-2013', '2014-2017', '2018-2022'))
  )

CLL_treatment_type %>% count(year_CLL_treatment)
  
utable(group_CLL_treatment ~  Q(age_CLL_treatment) + sex + group_year_CLL_treatment, CLL_treatment_type, show.totals = F, compare.groups = F)


##### Combining plots #### 
plot_all <- ggsurvfit_build(plot_cuminc_all) + plot_layout(heights = c(0.7, 0.1))
plot_untreated <- ggsurvfit_build(plot_cuminc_untreated) + plot_layout(heights = c(0.7, 0.1))
plot_treated <- ggsurvfit_build(plot_cuminc_treated) + plot_layout(heights = c(0.7, 0.1))
plot_treated_type <- ggsurvfit_build(plot_cuminc_treated_type) + plot_layout(heights = c(0.7, 0.1))


figure_2_cuminc_4curves <- list(
  plot_all,
  plot_untreated,
  plot_treated,
  plot_treated_type
) %>%
  wrap_plots() +
  plot_annotation(
    title = 'Figure 2: Cumulative incidence of DLBCL-RT',
    theme = theme(
      plot.title = element_text(size = 20, face = 'bold')
    )
  )

figure_2_cuminc_4curves

# Print plot
ggsave(filename = "figure_2_cuminc.tiff", plot = figure_2_cuminc_4curves, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/", height =32, width =60, units = "cm", dpi = 300, device = "tiff", compression = 'lzw')
ggsave(filename = "figure_2_cuminc.svg", plot = figure_2_cuminc_4curves, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/", height =32, width =60, units = "cm", dpi = 300, device = "svg")

#### B vs. C ####
# treated
df_cuminc_treated <- CLL_treatment_type %>% 
  transmute(
    patientid, 
    time = time_CLL_1line_death_fu_RT, 
    comp_event = RT_comp, 
    treatment_status = 1
    )


# untreated
df_cuminc_untreated <- CLL_all_concurrent_removed %>% 
  transmute(
    patientid, 
    time = time_CLL_treatment_RT_fu_death, 
    comp_event = event_cuminc_censor_treatment, 
    treatment_status = 0
    ) 

df_cuminc <- bind_rows(df_cuminc_treated, df_cuminc_untreated) %>% 
  mutate(
    treatment_status = case_when(
      treatment_status == 0 ~ 'TN-CLL',
      treatment_status == 1 ~ 'TE-CLL'
    )
  )


df_cuminc %>% count(treatment_status)

###

cuminc_4vs5 <- tidycmprsk::cuminc(Surv(time, comp_event) ~ treatment_status, df_cuminc)
cuminc_4vs5 


# Plot
plot_cuminc_4vs5 <- cuminc_4vs5 %>% 
  ggcuminc() +
  add_risktable(
    risktable_stats = 'n.risk',
    size = small,
    theme = theme_risktable_default(axis.text.y.size = risk_size)
  ) +
  add_risktable_strata_symbol(symbol = c('TE-CLL', 'TN-CLL')) +
  scale_color_manual(values = c(BLOOD[2], BLOOD[3])) +
  labs(
    title = 'B) TN-CLL vs. TE-CLL',
    title.font = 30,
    x = 'Time from CLL treatment / diagnosis (years)',
    y = 'Cumulative incidence of DLBCL-RT (%)',
    color = ''
  ) +
  scale_x_continuous(
    limits = c(0,20),
    breaks = seq(0, 20, by = 2)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.02),
    limits = c(0,0.12),
    labels = percent_format(accuracy = 1)) +
  theme_minimal() +
  theme(
    # legend.position = 'none',
    axis.line = element_line(color = 'black'),
    axis.ticks = element_line(color = 'black'),
    axis.title.x = element_text(size = sub_medium),
    axis.title.y = element_text(size = sub_medium),
    axis.text.x = element_text(size = sub_medium),
    axis.text.y = element_text(size = sub_medium),
    plot.title = element_text(size = title_size)
  )

plot_B_C_combined <- ggsurvfit_build(plot_cuminc_4vs5) + plot_layout(heights = c(0.7, 0.1))




# Combine plots
pA <- wrap_elements(plot_all)
pB <- wrap_elements(plot_B_C_combined)
pC <- wrap_elements(plot_treated_type)


figure_2_cuminc_3curves <- pA + pB + pC + plot_layout(ncol = 2, nrow = 2) +
  plot_annotation(
    title = 'Figure 2: Cumulative incidence of Richter\'s transformation',
    theme = theme(
      plot.title = element_text(size = 20, face = 'bold')
    )
  )

figure_2_cuminc_3curves

ggsave(filename = "figure_2_cuminc_exp.png", plot = figure_2_cuminc_3curves, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/", height =32, width =60, units = "cm", dpi = 300, device = "png")

#### COX regression: Risk of RT ####
# Influence of treatment 
cox_RT <- coxph(Surv(time_death_RT_fu, RT) ~ CLL_treatment + age_CLL + sex, CLL_all_concurrent_removed)

cox.zph(cox_RT)
ggcoxzph(cox.zph(cox_RT), point.size = 0.1)

summary(cox_RT)

ggforest(cox_RT, data = CLL_all_concurrent_removed)

# Influence of treatment type (incl. no treatment)
df_treatment_and_type <- CLL_all_concurrent_removed

cox_RT_treatment_and_type <- coxph(Surv(time_death_RT_fu, RT) ~ CLL_treatment_and_type + age_CLL + sex, df_treatment_and_type)

cox.zph(cox_RT_treatment_and_type)
ggcoxzph(cox.zph(cox_RT_treatment_and_type), point.size = 0.1)

summary(cox_RT_treatment_and_type)

ggforest(cox_RT_treatment_and_type, data = df_treatment_and_type)


cox_RT_treatment_type <- coxph(Surv(time_death_RT_fu, RT) ~ group_CLL_treatment + age_CLL + sex, CLL_all_concurrent_removed %>% filter(CLL_treatment == 1))

summary(cox_RT_treatment_type)

ggforest(cox_RT_treatment_type, data = CLL_all_concurrent_removed %>% filter(CLL_treatment == 1))



#### CUM INC 2: From birth #### 
# RT incidence from birth instead of from CLL-diagnosis

# Preparation of table
CLL_RT_cuminc_2 <- tidycmprsk::cuminc(Surv(time_birth_death_fu_RT, RT_comp) ~ 1, CLL_all_concurrent_removed)
# saveRDS(CLL_RT_cuminc_2, '/ngc/projects2/dalyca_r/andkat_r/RT/Data/CLL_RT_cuminc_2.rds')
# CLL_RT_cuminc_2 <- readRDS('/ngc/projects2/dalyca_r/andkat_r/RT/Data/CLL_RT_cuminc_2.rds')
CLL_RT_cuminc_2

# Plot
plot_cuminc_2 <- CLL_RT_cuminc_2 %>% 
  ggcuminc() +
  aes(color = BLOOD[1]) +
  add_risktable(
    risktable_stats = 'n.risk'
  ) +
  add_risktable_strata_symbol() +
  # scale_color_manual(
  #   values = c(BLOOD[2], BLOOD[3]),
  #   labels = c('Treatment-naïve (RT-U)', 'Treatment-exposed (RT-T)')
  # ) +
  labs(
    title = 'Cumulative incidence of Richter\'s transformation from birth',
    title.font = 30,
    x = 'Age (years)',
    y = 'Cumulative incidence of DLBCL-RT (%)',
    color = 'CLL treatment'
  ) +
  scale_x_continuous(
    limits = c(35,105),
    breaks = seq(0, 105, by = 5)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.02),
    limits = c(0,0.12),
    labels = percent_format(accuracy = 1)) +
  theme_minimal() +
  theme(
    legend.position = 'none',
    axis.line = element_line(color = 'black'),
    axis.ticks = element_line(color = 'black')
  )

plot_cuminc_2

# ggsave(filename = "plot_cuminc_3.png", plot = plot_cuminc_3, path = "/ngc/projects2/dalyca_r/andkat_r/RT/tables and figures/", height =32, width =60, units = "cm", dpi = 300, device = "png")
