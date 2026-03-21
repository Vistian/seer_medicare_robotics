# Packages
library(dplyr)
library(gtsummary)
library(gt)
library(survival)
library(survminer)
library(RColorBrewer)
library(lubridate)
library(patchwork)
library(nnet)
library(knitr)
library(kableExtra)

# Data
seer_output_dir <- Sys.getenv(
  "SEER_OUTPUT_DIR",
  "/Users/mcarlisle/Desktop/UCSF/Urology/Breyer Lab/SEER-Medicare Data/output/"
)

prostate <- read.csv(file.path(seer_output_dir, "031426_main_cohort_with_rarp_v2.csv"))
adverse <- read.csv(file.path(seer_output_dir, "101224_patient_adverse_events.csv"))
patient_zip <- read.csv(file.path(seer_output_dir, "052524_patient_zips.csv"))
seer_zip <- read.csv(file.path(seer_output_dir, "052524_zip_census.csv"))

# Remove patients from registries with no staging info
prostate <- prostate %>% filter(!(seer_registry %in% c(61, 62, 63)))

# Create date of first HMO enrollment from month and year
prostate$first_hmo_enrollment_date <- as.Date(paste(prostate$first_hmo_enrollment_yr, 
                                                    prostate$first_hmo_enrollment_month, 
                                                    "01", sep="-"), "%Y-%m-%d") # Use first day of the month

# Create date of first Medicare nonenrollment from month and year
prostate$first_medicare_nonenrollment_date <- as.Date(paste(prostate$first_medicare_non_enrollment_yr, 
                                                            prostate$first_medicare_non_enrollment_month, 
                                                            "01", sep="-"), "%Y-%m-%d") # Again we will use first day of the month

# Prostate Cancer Diagnosis Date
# Month of diagnosis recoded by SEER using imputation
prostate$prostate_cancer_diagnosis_date <- as.Date(paste(prostate$year_of_diagnosis, prostate$month_of_diagnosis_recode, "01", sep="-"), "%Y-%m-%d") # Assumes first day of the month

# Calculate stage
recode_script_path <- Sys.getenv(
  "SEER_RECODE_PATH",
  file.path(seer_output_dir, "recode_stage_grade.R")
)

patient_cohort <- prostate
source(recode_script_path)
prostate <- patient_cohort
rm(patient_cohort)

# Re-classifies pathological stages as "Unknown" since this would not be known prior to surgery
prostate$tstage[prostate$tstage == "Pathological stage"] <- "Unknown"
prostate$met[prostate$met == "Pathological stage"] <- "Unknown"
prostate$metastatic[prostate$metastatic == "Pathological stage"] <- "Unknown"

# Prostate Cancer Treatment Date
prostate$treatment_ind_rp_date <- as.Date(prostate$treatment_ind_rp_date)
prostate$treatment_ind_ebrt_date <- as.Date(prostate$treatment_ind_ebrt_date)
prostate$treatment_ind_bt_date <- as.Date(prostate$treatment_ind_bt_date)
prostate$treatment_ind_focal_date <- as.Date(prostate$treatment_ind_focal_date)

# Calculate the difference in days from diagnosis date to treatment dates
prostate$days_to_rp <- as.numeric(prostate$treatment_ind_rp_date - prostate$prostate_cancer_diagnosis_date)
prostate$days_to_ebrt <- as.numeric(prostate$treatment_ind_ebrt_date - prostate$prostate_cancer_diagnosis_date)
prostate$days_to_bt <- as.numeric(prostate$treatment_ind_bt_date - prostate$prostate_cancer_diagnosis_date)
prostate$days_to_focal <- as.numeric(prostate$treatment_ind_focal_date - prostate$prostate_cancer_diagnosis_date)

# Set treatment indicators to 0 if the days to treatment exceed 365 
prostate$treatment_ind_rp[prostate$days_to_rp > 365] <- 0
prostate$treatment_ind_ebrt[prostate$days_to_ebrt > 365] <- 0
prostate$treatment_ind_bt[prostate$days_to_bt > 365] <- 0
prostate$treatment_ind_focal[prostate$days_to_focal > 365] <- 0

# Now set dates to NA if the days to treatment exceed 365
prostate$treatment_ind_rp_date[prostate$days_to_rp > 365] <- NA
prostate$treatment_ind_ebrt_date[prostate$days_to_ebrt > 365] <- NA
prostate$treatment_ind_bt_date[prostate$days_to_bt > 365] <- NA
prostate$treatment_ind_focal_date[prostate$days_to_focal > 365] <- NA

# Define the treatment groups
prostate$treatment_group <- NA

prostate$treatment_group[(prostate$treatment_ind_ebrt == 1) & 
                           (prostate$treatment_ind_bt == 0) & 
                           (prostate$treatment_ind_rp == 0) & 
                           (prostate$treatment_ind_focal == 0)] <- "EBRT"

prostate$treatment_group[(prostate$treatment_ind_ebrt == 0) & 
                           (prostate$treatment_ind_bt == 1) & 
                           (prostate$treatment_ind_rp == 0) & 
                           (prostate$treatment_ind_focal == 0)] <- "BT"

prostate$treatment_group[(prostate$treatment_ind_ebrt == 1) & 
                           (prostate$treatment_ind_bt == 1) & 
                           (prostate$treatment_ind_rp == 0) & 
                           (prostate$treatment_ind_focal == 0)] <- "BT+EBRT"

prostate$treatment_group[(prostate$treatment_ind_ebrt == 0) & 
                           (prostate$treatment_ind_bt == 0) & 
                           (prostate$treatment_ind_rp == 1) & 
                           (prostate$treatment_ind_focal == 0)] <- "RP"

prostate$treatment_group[(prostate$treatment_ind_ebrt == 1) & 
                           (prostate$treatment_ind_bt == 0) & 
                           (prostate$treatment_ind_rp == 1) & 
                           (prostate$treatment_ind_focal == 0)] <- "RP+EBRT"

prostate$treatment_group[(prostate$treatment_ind_ebrt == 0) & 
                           (prostate$treatment_ind_bt == 0) & 
                           (prostate$treatment_ind_rp == 0) & 
                           (prostate$treatment_ind_focal == 1)] <- "Ablation"

# First treatment is the index date for treated patients
prostate$treatment_date <- NA
prostate$treatment_date <- do.call(pmin, c(prostate[c("treatment_ind_rp_date", 
                                                      "treatment_ind_ebrt_date", 
                                                      "treatment_ind_bt_date", 
                                                      "treatment_ind_focal_date")],
                                           na.rm = TRUE))

## For RP+EBRT, use RP as treatment date 
prostate <- prostate %>%
  mutate(treatment_date = if_else(treatment_group == "RP+EBRT",
                                  treatment_ind_rp_date,
                                  treatment_date))

# Create date of death from month and year
prostate$seer_date_of_death <- as.Date(paste(prostate$seer_date_of_death_year, 
                                             prostate$seer_date_of_death_month, 
                                             "01", sep="-"), "%Y-%m-%d") # Again we will use first day of the month

# Convert subsequent pelvic cancer diagnosis variable to Date
prostate$pelvic_cancer_diag_date <- as.Date(prostate$pelvic_cancer_diag_date, "%Y-%m-%d")
prostate$pelvic_cancer_diag_date <- ifelse(prostate$pelvic_cancer_diag_date == "", NA, prostate$pelvic_cancer_diag_date) # Blanks are NA

# Convert retreatment variable to Date
prostate$retreatment_date <- as.Date(prostate$retreatment_date, "%Y-%m-%d")
prostate$retreatment_type <- ifelse(prostate$retreatment_type == "", NA, prostate$retreatment_type) # Blanks are NA

# Identify patients whose retreatment occurred before treatment, save them in a separate data frame, and remove them from the main cohort
prostate_retreatment_before_treatment <- prostate[!is.na(prostate$retreatment_date) & (prostate$retreatment_date - prostate$treatment_date <= 0), ]
prostate <- prostate[is.na(prostate$retreatment_date) | (prostate$retreatment_date - prostate$treatment_date > 0), ]

# Convert chemotherapy variable to date
prostate$chemo_treatment_date <- as.Date(prostate$chemo_treatment_date)
prostate$chemo_treatment_date <- ifelse(prostate$chemo_treatment_date == "", NA, prostate$chemo_treatment_date)

# ADT treatment outside of 36 months is considered censoring
prostate$adt_treatment_date <- as.Date(prostate$adt_treatment_date)
prostate$adt_treatment_date <- ifelse(is.na(prostate$adt_treatment_date) | 
                                        prostate$adt_treatment_date <= (prostate$treatment_date + months(36)), 
                                      NA, 
                                      prostate$adt_treatment_date)

# Calculate the earliest censor date
prostate$earliest_censored_date <- pmin(prostate$first_hmo_enrollment_date, 
                                        prostate$seer_date_of_death, 
                                        prostate$retreatment_date, 
                                        prostate$first_medicare_nonenrollment_date,
                                        prostate$pelvic_cancer_diag_date, 
                                        prostate$chemo_treatment_date,
                                        prostate$adt_treatment_date,
                                        na.rm = TRUE)

prostate <- prostate %>%
  mutate(
    race_recode = case_when(
      origin_recode_nhia_hispanic_nonhisp == 1 ~ "Hispanic",  # Directly use Hispanic origin indicator
      race_ethnicity == "1" ~ "White",
      race_ethnicity == "2" ~ "Black",
      race_ethnicity %in% c("4", "5", "6", "7", "8", "10", "11", "12", "13", "14", "15", "16", "17", "96") ~ "Asian",
      race_ethnicity %in% c("3", "20", "21", "22", "25", "26", "27", "28", "30", "31", "32") ~ "Other",
      race_ethnicity == "98" ~ "Other",
      race_ethnicity == "99" ~ "Unknown",
      TRUE ~ "Unknown"  # Default case if none of the above conditions are met
    )
  )

# Age at diagnosis
prostate <- prostate %>%
  mutate(
    year_of_diagnosis = year(prostate_cancer_diagnosis_date),  
    age_at_diagnosis = year_of_diagnosis - year_of_birth  
  )

# Age at treatment (and create categorical variable)
prostate <- prostate %>%
  mutate(
    year_of_treatment = year(treatment_date),  # Extract year from treatment_date
    age_at_treatment = year_of_treatment - year_of_birth,  # Calculate age at treatment
    age_category = case_when(
      age_at_treatment >= 65 & age_at_treatment <= 69 ~ "65-69",
      age_at_treatment >= 70 & age_at_treatment <= 74 ~ "70-74",
      age_at_treatment >= 75 & age_at_treatment <= 79 ~ "75-79",
      age_at_treatment >= 80 ~ "80+",
      TRUE ~ "Under 65"  # Accounts for ages under 65
    )
  )

# Stage categorical
prostate <- prostate %>%
  mutate(
    tstage_recode = case_when(
      tstage %in% c("Unknown") ~ "Unknown",  # Group all undefined or missing stages as "Unknown"
      tstage == "1" ~ "1",  # Stage 1 remains "1"
      tstage == "2x" ~ "2x",  # Stage 2x remains "2x"
      tstage == "2y" ~ "2y",  # Stage 2y remains "2y"
      tstage == "2z" ~ "2z",  # Stage 2z remains "2z"
      tstage %in% c("3", "4") ~ "3 or 4",  # Group stages 3 and 4 as "3 or 4"
      TRUE ~ NA  # Catch-all for any cases not explicitly handled above
    )
  )

# Grade categorical
prostate <- prostate %>%
  mutate(
    grade_recode = case_when(
      grade == 1 ~ "1",        # Grade 1 remains "1"
      grade == 2 ~ "2",        # Grade 2 remains "2"
      grade == 3 | grade == 4 ~ "3 or 4",        # Grade 3 remains "3"
      grade %in% c(6, 9) ~ "Unknown",  # Group other grades as "Unknown"
      TRUE ~ NA
    )
  )

## IDENTIFICATION

# SEER-Medicare these patients would have never been enrolled in our target trial since they were not enrolled in Medicare/enrolled in HMO before diagnosed 
hmo_before_diagnosis <- prostate$first_hmo_enrollment_date < prostate$prostate_cancer_diagnosis_date & !is.na(prostate$first_hmo_enrollment_date)
prostate_hmo_before_diagnosis <- prostate[hmo_before_diagnosis, ]
prostate <- prostate[!hmo_before_diagnosis, ]

nonenrollment_before_diagnosis <- prostate$first_medicare_nonenrollment_date < prostate$prostate_cancer_diagnosis_date & !is.na(prostate$first_medicare_nonenrollment_date)
prostate_nonenrollment_before_diagnosis <- prostate[nonenrollment_before_diagnosis, ]
prostate <- prostate[!nonenrollment_before_diagnosis, ]

## DIAGNOSIS

# Filter patients under 66 at diagnosis
prostate_younger_66 <- prostate %>% filter(!age_at_diagnosis >= 66)
prostate <- prostate %>%
  filter(age_at_diagnosis >= 66)

# Excludes non-cancerous and in-situ tumors
prostate_noncancers <- prostate %>% filter(!(prostate$tstage != 0 & prostate$tstage != 'In situ'))
prostate <- prostate %>% filter(prostate$tstage != 0 & prostate$tstage != 'In situ') 

# Excludes metastatic (including `met` lymph node involvement) tumors
prostate_metastatic <- prostate %>% filter(met == '1' | metastatic == '1')
prostate <- prostate %>% filter(!(met == '1' | metastatic == '1'))

## TREATMENT

# Identify records with all treatment indicators set to 0 (control group)
all_treatments_zero <- with(prostate, 
                            (treatment_ind_rp == 0) & 
                              (treatment_ind_ebrt == 0) & 
                              (treatment_ind_bt == 0) & 
                              (treatment_ind_focal == 0))

# Save and exclude untreated patients
prostate_untreated <- prostate[all_treatments_zero, ]
prostate <- prostate[!all_treatments_zero, ]

# Identify atypical treatment combos, save them in a separate data frame, and remove them from the main cohort
non_categorized <- is.na(prostate$treatment_group)  
prostate_atypical_treatment <- prostate[non_categorized, ]
prostate <- prostate[!non_categorized, ]

# Identify patients whose first_hmo_enrollment_date is earlier than treatment_date, save them in a separate data frame, and remove them from the main cohort
hmo_before_treatment <- prostate$first_hmo_enrollment_date <= prostate$treatment_date & !is.na(prostate$first_hmo_enrollment_date)
prostate_hmo_before_treatment <- prostate[hmo_before_treatment, ]
prostate <- prostate[!hmo_before_treatment, ]

# Same logic for nonenrollment/gap in Medicare coverage
nonenrollment_before_treatment <- prostate$first_medicare_nonenrollment_date <= prostate$treatment_date & !is.na(prostate$first_medicare_nonenrollment_date)
prostate_nonenrollment_before_treatment <- prostate[nonenrollment_before_treatment, ]
prostate <- prostate[!nonenrollment_before_treatment, ]

# Identify patients whose seer_date_of_death is before or on treatment_date, save them in a separate data frame, and remove them from the main cohort
patients_to_remove <- prostate$seer_date_of_death <= prostate$treatment_date & !is.na(prostate$seer_date_of_death)
prostate_died_before_treatment <- prostate[patients_to_remove, ]
prostate <- prostate[!patients_to_remove, ]

## RANDOMIZATION
table(prostate$treatment_group)

#Filter our non RP or RP+EBRT
prostate <- prostate %>% filter(treatment_group == "RP" | treatment_group == "RP+EBRT")

# 2010 and later represent the mature phase of robotic-assisted RP
prostate <- prostate %>% filter(year(treatment_date) >= 2010)

# Marvin Q: can we add comorbidities

# Set to NA since these are not accurate
prostate$zip_cd <- NA

# Filter patient_zip based on seer_zip
filtered_patient_zip <- patient_zip[patient_zip$zip_code %in% seer_zip$zip5, ]
filtered_patient_zip <- filtered_patient_zip[filtered_patient_zip$patient_id %in% prostate$patient_id, ]

# Add prostate cancer year of diagnosis
filtered_patient_zip <- left_join(filtered_patient_zip, prostate %>% select(patient_id, year_of_diagnosis), by = "patient_id")

# Calculate the difference and filter for the closest zip code where bene_enrollmt_ref_yr <= year_of_diagnosis simulating target trial baseline zip code
filtered_patient_zip <- filtered_patient_zip %>%
  mutate(year_diff = year_of_diagnosis - bene_enrollmt_ref_yr) %>%
  filter(year_diff >= 0) %>%
  group_by(patient_id) %>%
  filter(year_diff == min(year_diff)) %>%
  ungroup()

# Update prostate dataframe with the closest zip codes
prostate <- left_join(prostate, filtered_patient_zip %>% select(patient_id, zip_code), by = "patient_id")

# Split prostate into two parts based on year_of_diagnosis
prostate_before_2008 <- prostate %>% filter(year_of_diagnosis < 2008)
prostate_2008_and_after <- prostate %>% filter(year_of_diagnosis >= 2008)

# Perform left join for prostate_before_2008 with seer_zip where filetype == 2
# Ensure that `state` matches for zip codes that duplicate across states
prostate_before_2008 <- left_join(prostate_before_2008, seer_zip %>% filter(filetype == 2), by = c("zip_code" = "zip5", "state" = "state"))

# Perform left join for prostate_2008_and_after with seer_zip where filetype == 3
# Ensure that `state` matches for zip codes that duplicate across states
prostate_2008_and_after <- left_join(prostate_2008_and_after, seer_zip %>% filter(filetype == 3), by = c("zip_code" = "zip5", "state" = "state"))

# Combine the two parts back together
prostate <- bind_rows(prostate_before_2008, prostate_2008_and_after)

# Save the rows with NA in the zip_code column to a separate dataframe
prostate_no_zip_matched <- prostate %>% filter(is.na(zip_code))

# Exclude these rows from the prostate dataframe
prostate <- prostate %>% filter(!is.na(zip_code))

rm(prostate_before_2008, prostate_2008_and_after)

# Create quartiles for household income and highschool completion rate

# Separate rows with NA in zpmed or zpnon
prostate_no_zip_info <- prostate[is.na(prostate$zpmed) | is.na(prostate$zpnon), ]

# Separate rows without NA in zpmed and zpnon
prostate <- prostate[!is.na(prostate$zpmed) & !is.na(prostate$zpnon), ]

prostate$household_income_quartile <- cut(prostate$zpmed, 
                                          breaks=quantile(prostate$zpmed, probs=0:4/4, na.rm=TRUE), 
                                          include.lowest=TRUE, 
                                          labels=c("Q1", "Q2", "Q3", "Q4"))

prostate$hs_education_quartile <- cut(prostate$zpnon, 
                                      breaks=quantile(prostate$zpnon, probs=0:4/4, na.rm=TRUE), 
                                      include.lowest=TRUE, 
                                      labels=c("Q1", "Q2", "Q3", "Q4"))

charlson <- read.csv(file.path(seer_output_dir, "052824_comorbidities.csv"), 
                     colClasses = c("claim_start_date" = "Date", "claim_end_date" = "Date"))

# Define the comorbidity identification function
identify_comorbidities <- function(df) {
  df %>%
    mutate(
      acute_mi = ifelse((icd == 9 & diagnosis_code %in% c('410')) |
                          (icd == 10 & diagnosis_code %in% c('I21', 'I22')), 1, 0),
      history_mi = ifelse((icd == 9 & diagnosis_code %in% c('412')) |
                            (icd == 10 & diagnosis_code %in% c('I252')), 1, 0),
      chf = ifelse((icd == 9 & diagnosis_code %in% c('39891','40201','40211','40291','40401','40403','40411','40413','40491','40493','428')) |
                     (icd == 9 & grepl('^425[4-9]$', diagnosis_code)) |
                     (icd == 10 & diagnosis_code %in% c('I099','I110','I130','I132','I255','I420','I43','I50','P290')) |
                     (icd == 10 & grepl('^I42[5-9]$', diagnosis_code)), 1, 0),
      pvd = ifelse((icd == 9 & diagnosis_code %in% c('0930','440','441','4471','5571','5579','V434')) |
                     (icd == 9 & grepl('443[1-9]', diagnosis_code)) |
                     (icd == 10 & diagnosis_code %in% c('I70','I71','I731','I738','I739','I771','I790','I792','K551','K558','K559','Z958','Z959')), 1, 0),
      cvd = ifelse((icd == 9 & diagnosis_code %in% c('36234')) |
                     (icd == 9 & grepl('^43[0-8]$', diagnosis_code)) |
                     (icd == 10 & diagnosis_code %in% c('G45','G46','H340','I6')), 1, 0),
      copd = ifelse((icd == 9 & diagnosis_code %in% c('4168','4169','5064','5081','5088', '490', '491', '492', '493', '494', '495', '496', '497', '498', '499', '500', '501', '502', '503', '504', '505')) |
                      (icd == 10 & diagnosis_code %in% c('I278','I279','J684','J701','J703')) |
                      (icd == 10 & grepl('^J[4-7]0$', diagnosis_code)) |
                      (icd == 10 & grepl('^J[6-7]0$', diagnosis_code)), 1, 0),
      dementia = ifelse((icd == 9 & diagnosis_code %in% c('290','2941','3312')) |
                          (icd == 10 & diagnosis_code %in% c('F051','G30','G311')) |
                          (icd == 10 & grepl('^F0[0-3]$', diagnosis_code)), 1, 0),
      paralysis = ifelse((icd == 9 & diagnosis_code %in% c('3341','342','343','3449')) |
                           (icd == 9 & grepl('^344[0-6]$', diagnosis_code)) |
                           (icd == 10 & diagnosis_code %in% c('G041','G114','G801','G802','G81','G82','G839')) |
                           (icd == 10 & grepl('^G83[0-4]$', diagnosis_code)), 1, 0),
      diabetes = ifelse((icd == 9 & diagnosis_code %in% c('2500','2501','2502','2503','2508','2509')) |
                          (icd == 10 & diagnosis_code %in% c('E100','E101','E106','E108','E109','E110','E111','E116','E118','E119','E130','E131','E136','E138','E139')), 1, 0),
      diabetes_comp = ifelse((icd == 9 & diagnosis_code %in% c('2504','2505','2506','2507')) |
                               (icd == 10 & diagnosis_code %in% c('E102','E103','E104','E105','E107','E112','E113','E114','E115','E117','E132','E133','E134','E135','E137')), 1, 0),
      renal_disease = ifelse((icd == 9 & diagnosis_code %in% c('40301','40311','40391','40402','40403','40412','40413','40492','40493','582','585','586','5880','V420','V451','V56')) |
                               (icd == 9 & grepl('^583[0-7]$', diagnosis_code)) |
                               (icd == 10 & diagnosis_code %in% c('I120','I131','N18','N19','N250','Z940','Z992')) |
                               (icd == 10 & grepl('^N03[2-7]$', diagnosis_code)) |
                               (icd == 10 & grepl('^N05[2-7]$', diagnosis_code)) |
                               (icd == 10 & grepl('^Z49[0-2]$', diagnosis_code)), 1, 0),
      mild_liver_disease = ifelse((icd == 9 & diagnosis_code %in% c('07022','07023','07032','07033','07044','07054','0706','0709','570','571','5733','5734','5738','5739','V427')) |
                                    (icd == 10 & diagnosis_code %in% c('B18','K709','K717','K73','K74','K760','K768','K769','Z944')) |
                                    (icd == 10 & grepl('^K70[0-3]$', diagnosis_code)) |
                                    (icd == 10 & grepl('^K71[3-5]$', diagnosis_code)) |
                                    (icd == 10 & grepl('^K76[2-4]$', diagnosis_code)), 1, 0),
      liver_disease = ifelse((icd == 9 & grepl('^456[0-2]$', diagnosis_code)) |
                               (icd == 9 & grepl('^572[2-8]$', diagnosis_code)) |
                               (icd == 10 & diagnosis_code %in% c('I850','I859','I864','I982','K704','K711','K721','K729','K765','K766','K767')), 1, 0),
      ulcers = ifelse((icd == 9 & grepl('^531[0-4]$', diagnosis_code)) |
                        (icd == 10 & grepl('^K2[5-8]$', diagnosis_code)), 1, 0),
      rheum_disease = ifelse((icd == 9 & diagnosis_code %in% c('4465','7148','725')) |
                               (icd == 9 & grepl('^710[0-4]$', diagnosis_code)) |
                               (icd == 9 & grepl('^714[0-2]$', diagnosis_code)) |
                               (icd == 10 & diagnosis_code %in% c('M05','M06','M315','M32','M33','M34','M351','M353','M360')), 1, 0),
      aids = ifelse((icd == 9 & diagnosis_code %in% c('042','043','044')) |
                      (icd == 10 & diagnosis_code %in% c('B20','B21','B22','B24')), 1, 0)
    )
}

# Remove rows in charlson where patient_id does not match any patient_id in prostate
filtered_charlson <- charlson %>%
  filter(patient_id %in% prostate$patient_id)

# Join by patient_id
filtered_charlson <- filtered_charlson %>%
  left_join(prostate %>% select(patient_id, prostate_cancer_diagnosis_date), by = "patient_id")

# Filter out when claim_start_date is not within 1 year before prostate_cancer_diagnosis_date
filtered_charlson <- filtered_charlson %>%
  filter(claim_start_date >= (prostate_cancer_diagnosis_date - 365) & claim_start_date <= prostate_cancer_diagnosis_date)

# Apply the function to identify comorbidities for each claim
filtered_charlson <- identify_comorbidities(filtered_charlson)

# All inpatient claims (medpar) count
medpar_comorbidities <- filtered_charlson %>%
  filter(claim_source == "medpar") %>%
  group_by(patient_id) %>%
  summarise(across(acute_mi:aids, max, .names = "medpar_{col}"))

# For outpatient claims (outpatient, nch) we require 2+ diagnoses >30 days apart
outpatient_nch <- filtered_charlson %>%
  filter(claim_source %in% c("outpatient", "nch")) %>%
  arrange(patient_id, claim_start_date) %>%
  group_by(patient_id) %>%
  mutate(first_claim_date = first(claim_start_date)) %>%
  # filter(claim_start_date > first_claim_date + days(30)) %>%
  summarise(across(acute_mi:aids, max, .names = "outpatient_nch_{col}"))

# Combine inpatient and outpatient claims for full comorbidities per patient_id
combined_comorbidities <- full_join(medpar_comorbidities, outpatient_nch, by = "patient_id") %>%
  mutate(across(starts_with("medpar_"), ~ coalesce(., 0))) %>%
  mutate(across(starts_with("outpatient_nch_"), ~ coalesce(., 0))) %>%
  mutate(across(starts_with("medpar_"), ~ pmax(.x, get(stringr::str_replace(cur_column(), "medpar_", "outpatient_nch_"))))) %>%
  select(patient_id, starts_with("medpar_")) %>%
  rename_with(~ stringr::str_replace(., "medpar_", ""), starts_with("medpar_"))

# Replace NA values with 0 for comorbidities (NA means no claims were found)
comorbidity_columns <- c("acute_mi", "history_mi", "chf", "pvd", "cvd", "copd", "dementia", 
                         "paralysis", "diabetes", "diabetes_comp", "renal_disease", 
                         "mild_liver_disease", "liver_disease", "ulcers", "rheum_disease", "aids")

# Remove comorbidity columns from prostate if they are present
prostate <- prostate %>%
  select(-any_of(comorbidity_columns))

# Add comorbidities
prostate <- prostate %>%
  left_join(combined_comorbidities, by = "patient_id")

# NAs to 0
prostate[comorbidity_columns] <- lapply(prostate[comorbidity_columns], function(x) replace(x, is.na(x), 0))

# Calculate Charlson Comorbidity Score
prostate$Charlson <- with(prostate, 
                          1*(acute_mi | history_mi) +
                            1*(chf) +
                            1*(pvd) +
                            1*(cvd) +
                            1*(copd) +
                            1*(dementia) +
                            2*(paralysis) +
                            1*(diabetes & !diabetes_comp) +
                            2*(diabetes_comp) +
                            2*(renal_disease) +
                            1*(mild_liver_disease & !liver_disease) +
                            3*(liver_disease) +
                            1*(ulcers) +
                            1*(rheum_disease) +
                            6*(aids)
)

# Calculate NCI Comorbidity Index
prostate$NCI_index <- with(prostate, 
                           0.12624*(acute_mi) +
                             0.07999*(history_mi) +
                             0.64441*(chf) +
                             0.26232*(pvd) +
                             0.27868*(cvd) +
                             0.52487*(copd) +
                             0.72219*(dementia) +
                             0.39882*(paralysis) +
                             0.29408*(diabetes | diabetes_comp) +
                             0.47010*(renal_disease) +
                             0.73803*(mild_liver_disease | liver_disease) +
                             0.07506*(ulcers) +
                             0.21905*(rheum_disease) +
                             0.58362*(aids)
)

# Categorical for Charlsom Comorbidity Index score
prostate$Charlson_category <- cut(prostate$Charlson, 
                                  breaks = c(-Inf, 0, 1, 2, Inf), 
                                  labels = c("0", "1", "2", "3+"), 
                                  right = TRUE)

# Define a fixed reference date for non-censored subjects without adverse events
no_event_reference_date <- as.Date("2019-12-31")

# Convert adverse event dates to Date type
adverse <- adverse %>%
  mutate(adverse_event_date = as.Date(adverse_event_date))

# Remove rows in adverse where patient_id does not match any patient_id in prostate
filtered_adverse <- adverse %>% filter(patient_id %in% prostate$patient_id)

# Create filtered_adverse by performing a left join
filtered_adverse <- left_join(filtered_adverse, prostate %>% select(patient_id, treatment_date, earliest_censored_date), by = "patient_id")

filtered_adverse <- filtered_adverse %>%
  mutate(earliest_censored_date = if_else(is.na(earliest_censored_date), no_event_reference_date, earliest_censored_date)) %>%
  filter(adverse_event_date > treatment_date & adverse_event_date <= earliest_censored_date) # Specify Date Range here 

# Multiple claims can be submitted for the same adverse event, so we need to exclude duplicates
filtered_adverse <- filtered_adverse %>% 
  # Patient ID, date of event, and event diagnosis/procedure identifies a unique event; we cannot capture more than one event per day
  distinct(patient_id, adverse_event_date, adverse_event_diagnosis, adverse_event_procedure, .keep_all = TRUE) 

process_adverse_events <- function(prostate, filtered_adverse, event, varname) {
  # Define a fixed reference date for non-censored subjects without adverse events
  no_event_reference_date <- as.Date("2019-12-31")
  
  # Convert dates to Date type if not already
  prostate <- prostate %>%
    mutate(treatment_date = as.Date(treatment_date),
           earliest_censored_date = as.Date(earliest_censored_date))
  
  filtered_adverse <- filtered_adverse %>%
    mutate(adverse_event_date = as.Date(adverse_event_date))
  
  # Remove existing columns if they exist
  prostate <- prostate %>%
    select(-any_of(c(paste0(varname, "_adverse_event_date"), paste0(varname, "_adverse_event"), paste0(varname, "_adverse_event_count"))))
  
  if (all(event == "any")) {
    # Process "any" event
    any_adverse_events <- filtered_adverse %>%
      group_by(patient_id) %>%
      summarise(
        any_adverse_event_date = min(adverse_event_date, na.rm = TRUE),
        ## Add count of adverse events
        any_adverse_event_count = n(),
        .groups = 'drop'
      )
    
    prostate <- left_join(prostate, any_adverse_events, by = "patient_id")
    prostate <- prostate %>%
      mutate(
        !!paste0(varname, "_adverse_event_date") := any_adverse_event_date,
        !!paste0(varname, "_adverse_event") := ifelse(is.na(any_adverse_event_date), 0, 1),
        ## Add the count to the prostate dataframe
        !!paste0(varname, "_adverse_event_count") := any_adverse_event_count
      )
  } else {
    # Check if event is a character vector with multiple events
    if (length(event) > 1) {
      # Filter by multiple adverse_event_diagnosis or adverse_event_procedure
      specific_adverse_events <- filtered_adverse %>%
        filter(adverse_event_diagnosis %in% event | adverse_event_procedure %in% event) %>%
        group_by(patient_id) %>%
        summarise(
          !!paste0(varname, "_adverse_event_date") := min(adverse_event_date, na.rm = TRUE),
          ## Add count of adverse events
          !!paste0(varname, "_adverse_event_count") := n(),
          .groups = 'drop'
        )
    } else {
      # Filter by a single adverse_event_diagnosis or adverse_event_procedure
      specific_adverse_events <- filtered_adverse %>%
        filter(adverse_event_diagnosis == event | adverse_event_procedure == event) %>%
        group_by(patient_id) %>%
        summarise(
          !!paste0(varname, "_adverse_event_date") := min(adverse_event_date, na.rm = TRUE),
          ## Add count of adverse events
          !!paste0(varname, "_adverse_event_count") := n(),
          .groups = 'drop'
        )
    }
    
    prostate <- left_join(prostate, specific_adverse_events, by = "patient_id")
    prostate <- prostate %>%
      mutate(
        !!paste0(varname, "_adverse_event_date") := get(paste0(varname, "_adverse_event_date")),
        !!paste0(varname, "_adverse_event") := ifelse(is.na(get(paste0(varname, "_adverse_event_date"))), 0, 1),
        ## Add the count to the prostate dataframe
        !!paste0(varname, "_adverse_event_count") := get(paste0(varname, "_adverse_event_count"))
      )
  }
  
  return(prostate)
}

# Add baseline UAEs
# Remove rows in adverse where patient_id does not match any patient_id in prostate
filtered_adverse_baseline <- adverse %>% filter(patient_id %in% prostate$patient_id)

# Create filtered_adverse by performing a left join
filtered_adverse_baseline <- left_join(filtered_adverse_baseline, prostate %>% select(patient_id, treatment_date, earliest_censored_date), by = "patient_id")

filtered_adverse_baseline <- filtered_adverse_baseline %>%
  mutate(earliest_censored_date = if_else(is.na(earliest_censored_date), no_event_reference_date, earliest_censored_date)) %>%
  filter(adverse_event_date > treatment_date-365 & adverse_event_date <= treatment_date) # Specify Date Range here 

# Multiple claims can be submitted for the same adverse event, so we need to exclude duplicates
filtered_adverse_baseline <- filtered_adverse_baseline %>% 
  # Patient ID, date of event, and event diagnosis/procedure identifies a unique event; we cannot capture more than one event per day
  distinct(patient_id, adverse_event_date, adverse_event_diagnosis, adverse_event_procedure, .keep_all = TRUE) 

# Baseline adverse events as a covariate
prostate <- process_adverse_events(prostate, filtered_adverse_baseline, event = "any", varname = "baseline")

##

# prostate_copy <- prostate

# Define UAE subcategories based on diagnosis
uae_categories <- list(
  # Create named lists for each category and its diagnoses
  bladder_perforation = c("bladder perforation"),
  
  spasm_cystitis_hematuria = c("bladder spasm", "urinary frequency", "gross hematuria", 
                               "cystitis nos", "nocturia", "urgency", "dysuria"),
  
  urinary_fistula = c("urethral fistula", "ureteral fistula", "intestinovesical fistula", 
                      "vesical fistula not elsewhere classified", 
                      "digestive-genital tract fistula female"),
  
  urinary_incontinence = c("stress incontinence", "urinary incontinence", "other incontinence"),
  
  bladder_outlet_obstruction = c("bladder neck obstruction", "urethral stricture", 
                                 "benign prostate hyperplasia"),
  
  ureteral_obstruction = c("hydronephrosis", "ureteric obstruction hydroureter")
)

# Map friendly names for reporting
category_labels <- c(
  "bladder_perforation" = "Bladder Perforation",
  "spasm_cystitis_hematuria" = "Spasm/Cystitis/Hematuria",
  "urinary_fistula" = "Urinary Fistula",
  "urinary_incontinence" = "Urinary Incontinence",
  "bladder_outlet_obstruction" = "Bladder Outlet Obstruction",
  "ureteral_obstruction" = "Ureteral Obstruction"
)
  
# Process the composite UAE
prostate <- process_adverse_events(prostate, filtered_adverse, event = "any", varname = "any")

# Calculate composite survival time
prostate$survival_time <- ifelse(prostate$any_adverse_event == 1, # All these events now account for censoring
                                 
                                 # If the event occurred, survival time is calculated directly from treatment date and event date
                                 as.integer(prostate$any_adverse_event_date - prostate$treatment_date), 
                                 
                                 ifelse(!is.na(prostate$earliest_censored_date), # Otherwise, if the patient was censored
                                        
                                        # Calculate the survival time from treatment date and earliest censor
                                        as.integer(prostate$earliest_censored_date - prostate$treatment_date), 
                                        
                                        # If not censored (and also did not experience event since we checked above), use the reference date (end of observation period)
                                        as.integer(no_event_reference_date - prostate$treatment_date))) 

# Convert survival time to years
prostate$survival_time_years <- prostate$survival_time/365.25

# Process each UAE subcategory
for (category_name in names(uae_categories)) {
  prostate <- process_adverse_events(prostate, 
                                     filtered_adverse, 
                                     event = uae_categories[[category_name]], 
                                     varname = category_name)
  
  # Calculate survival time for this category 
  # (reusing existing code pattern but for each category)
  prostate[[paste0(category_name, "_survival_time")]] <- ifelse(
    prostate[[paste0(category_name, "_adverse_event")]] == 1,
    as.integer(prostate[[paste0(category_name, "_adverse_event_date")]] - prostate$treatment_date),
    ifelse(!is.na(prostate$earliest_censored_date),
           as.integer(prostate$earliest_censored_date - prostate$treatment_date),
           as.integer(no_event_reference_date - prostate$treatment_date))
  )
  
  # Convert to years
  prostate[[paste0(category_name, "_survival_time_years")]] <- 
    prostate[[paste0(category_name, "_survival_time")]]/365.25
}

# Calculate follow-up time distribution
follow_up_summary <- summary(prostate$survival_time_years)
follow_up_median <- median(prostate$survival_time_years)
follow_up_iqr <- IQR(prostate$survival_time_years)
follow_up_range <- range(prostate$survival_time_years)
follow_up_max <- max(prostate$survival_time_years)

# Generate summary table for follow-up time
follow_up_table <- data.frame(
  Metric = c("Minimum", "1st Quartile", "Median", "Mean", "3rd Quartile", "Maximum", "IQR"),
  Value = c(
    round(follow_up_range[1], 1),
    round(follow_up_summary[2], 1),
    round(follow_up_median, 1),
    round(follow_up_summary[4], 1),
    round(follow_up_summary[5], 1),
    round(follow_up_max, 1),
    round(follow_up_iqr, 1)
  ),
  stringsAsFactors = FALSE
)

# Print the table in a format that's easy to copy
kable(follow_up_table, format = "simple", align = "lr")

# Number of patients experiencing a UAE
uae_count <- sum(prostate$any_adverse_event, na.rm = TRUE)

# Preserve the upstream non-robotic approach coding and derive a 4-level RP approach variable.
prostate <- prostate %>%
  mutate(
    rp_approach = na_if(trimws(as.character(rp_approach)), ""),
    rp_approach = case_when(
      robot_assisted_rp == 1 ~ NA_character_,
      rp_approach %in% c("O", "L", "U") ~ rp_approach,
      TRUE ~ NA_character_
    ),
    surgical_approach = case_when(
      robot_assisted_rp == 1 ~ "RARP",
      robot_assisted_rp == 0 & rp_approach == "O" ~ "ORP",
      robot_assisted_rp == 0 & rp_approach == "L" ~ "LRP",
      robot_assisted_rp == 0 & rp_approach == "U" ~ "U",
      TRUE ~ NA_character_
    ),
    post_rp_ebrt = case_when(
      treatment_group == "RP+EBRT" ~ "RP + EBRT",
      !is.na(treatment_ind_ebrt) & treatment_ind_ebrt == 1 ~ "RP + EBRT",
      TRUE ~ "RP Only"
    )
  )

prostate$rp_approach <- factor(prostate$rp_approach, levels = c("O", "L", "U"))
prostate$surgical_approach <- factor(prostate$surgical_approach, levels = c("RARP", "ORP", "LRP", "U"))

# Make treatment_group an ordered factor
prostate$robot_assisted_rp <- factor(prostate$robot_assisted_rp, levels = c(0, 1), labels = c("Non-Robotic RP", "Robotic RP"))
prostate$post_rp_ebrt <- factor(prostate$post_rp_ebrt, levels = c("RP Only", "RP + EBRT"))

approach_restricted_prostate <- prostate %>%
  filter(surgical_approach %in% c("RARP", "ORP", "LRP"))

ebrt_excluded_prostate <- prostate %>%
  filter(post_rp_ebrt == "RP Only")

combined_restricted_prostate <- prostate %>%
  filter(surgical_approach %in% c("RARP", "ORP", "LRP"), post_rp_ebrt == "RP Only")

analytic_dataset_counts <- data.frame(
  dataset = c(
    "Full analytic dataset",
    "Approach-restricted dataset",
    "EBRT-excluded dataset",
    "Combined-restricted dataset"
  ),
  patients = c(
    nrow(prostate),
    nrow(approach_restricted_prostate),
    nrow(ebrt_excluded_prostate),
    nrow(combined_restricted_prostate)
  ),
  stringsAsFactors = FALSE
)

full_analytic_approach_counts <- prostate %>%
  count(surgical_approach, name = "patients", .drop = FALSE) %>%
  mutate(
    patients = ifelse(is.na(patients), 0L, patients),
    percent = round(100 * patients / nrow(prostate), 1)
  )

# Summarize denominators and events for the interaction analysis
bladder_outlet_interaction_counts <- prostate %>%
  group_by(robot_assisted_rp, post_rp_ebrt) %>%
  summarise(
    patients = n(),
    bladder_outlet_events = sum(bladder_outlet_obstruction_adverse_event, na.rm = TRUE),
    median_follow_years = round(median(bladder_outlet_obstruction_survival_time_years, na.rm = TRUE), 2),
    .groups = "drop"
  )

kable(
  bladder_outlet_interaction_counts,
  col.names = c("Surgical Approach", "Post-RP EBRT", "Patients", "BNC Events", "Median Follow-up (yrs)")
) %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed")) %>%
  row_spec(0, bold = TRUE)

# Summarize denominators and events for the any-UAE interaction analysis
uae_interaction_counts <- prostate %>%
  group_by(robot_assisted_rp, post_rp_ebrt) %>%
  summarise(
    patients = n(),
    uae_events = sum(any_adverse_event, na.rm = TRUE),
    median_follow_years = round(median(survival_time_years, na.rm = TRUE), 2),
    .groups = "drop"
  )

kable(
  uae_interaction_counts,
  col.names = c("Surgical Approach", "Post-RP EBRT", "Patients", "Any UAE Events", "Median Follow-up (yrs)")
) %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed")) %>%
  row_spec(0, bold = TRUE)

# Binary indicators used for time-varying effects
prostate <- prostate %>%
  mutate(
    robot_binary = as.numeric(robot_assisted_rp == "Robotic RP"),
    ebrt_binary = as.numeric(post_rp_ebrt == "RP + EBRT"),
    robot_ebrt_interaction = robot_binary * ebrt_binary
  )

# Define survival object
surv_obj <- Surv(time = prostate$survival_time_years, event = prostate$any_adverse_event)
km_fit <- survfit(surv_obj ~ robot_assisted_rp, data = prostate)

# Define line types and color palette
line_types <- c("solid", "solid", "solid", "solid", "solid", "dotdash")
colors <- c("#E41A1C", "navy", "#377EB8", "gold", "lightblue", "darkgrey")  

# Function to prepare kaplan-meier plot with specific formatting 
create_km_plot <- function(km_fit, data, line_types, colors, break_y_by = 0.1, ...) {
  km_plot <- ggsurvplot(
    km_fit,
    data = data,
    #title = "UAE - Cumulative Incidence",
    surv.scale = "percent",
    pval = FALSE,  # Omit the p-value
    conf.int = FALSE,
    censor = FALSE,  # Hides the censor ticks
    palette = colors,
    linetype = line_types,  # Assign line types to strata
    ggtheme = theme_bw() + 
      theme(panel.grid.major.x = element_blank(),  
            panel.grid.minor.x = element_blank(),
            panel.grid.major.y = element_blank(),
            panel.grid.minor.y = element_blank(),
            panel.border = element_blank(),  # Remove all borders
            axis.line = element_line(colour = "black", size = 0.3),  # Add x and y axis lines
            axis.line.x.top = element_blank(),  # Remove top axis line
            axis.line.y.right = element_blank(),  # Remove right axis line
            plot.title = element_text(size = 10, face = "bold", margin = margin(b = 8)),
            axis.title = element_text(size = 11, face = "bold"),
            axis.text = element_text(size = 11),
            legend.title = element_blank(),
            legend.text = element_text(size = 9)),  # Adjust legend text size
    size = 0.6,
    xlab = "Years",
    ylab = "Probability of Urinary Adverse Event",
    axes.offset = TRUE,
    legend.title = "Treatment Group",
    legend = "bottom",
    legend.labs = c("Non-Robotic RP", "Robotic RP"),
    break.time.by = 2,
    break.y.by = break_y_by,
    risk.table.height = 0.25,
    fontsize = 3.0,
    tables.theme = theme_minimal() + theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_blank(),
      plot.title = element_text(face = "bold"),
      axis.line = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_blank(),
      text = element_text(color = "black", size = 9)  
    ),
    fun = function(x) 1 - x,  # Transform survival probabilities to incidence
    xticks.by = 2,
    ...
  )
  
  # Adjust the "Number at Risk" table
  km_plot$table$theme$axis.text.y$colour <- "black"
  km_plot$table$theme$plot.title$size <- 11
  km_plot$table$theme$axis.text.x$size <- 8
  km_plot$table$theme$axis.text.y$size <- 8
  
  return(km_plot)
}

compute_km_ylim <- function(km_fit, upper_cap = 0.5) {
  max_incidence <- max(1 - km_fit$surv, na.rm = TRUE)
  upper_bound <- max(0.05, ceiling((max_incidence + 0.02) * 20) / 20)
  c(0, min(upper_bound, upper_cap))
}

compute_km_break_y <- function(y_limits) {
  ymax <- y_limits[2]
  if (ymax <= 0.05) {
    return(0.01)
  }
  if (ymax <= 0.10) {
    return(0.02)
  }
  if (ymax <= 0.20) {
    return(0.05)
  }
  0.10
}

extract_km_timepoint_estimates <- function(km_fit, time_years = 5) {
  km_summary <- summary(km_fit, times = time_years, extend = TRUE)
  if (length(km_summary$time) == 0) {
    return(data.frame(
      robot_assisted_rp = character(),
      km_time_years = numeric(),
      km_incidence_pct = numeric(),
      km_ci_low_pct = numeric(),
      km_ci_high_pct = numeric(),
      stringsAsFactors = FALSE
    ))
  }
  
  data.frame(
    robot_assisted_rp = gsub("^robot_assisted_rp=", "", as.character(km_summary$strata)),
    km_time_years = km_summary$time,
    km_incidence_pct = round(100 * (1 - km_summary$surv), 1),
    km_ci_low_pct = round(100 * (1 - km_summary$upper), 1),
    km_ci_high_pct = round(100 * (1 - km_summary$lower), 1),
    stringsAsFactors = FALSE
  )
}

format_ci_text <- function(estimate, lower, upper, digits = 1) {
  if (any(is.na(c(estimate, lower, upper)))) {
    return("NA")
  }
  paste0(
    formatC(estimate, format = "f", digits = digits), " (",
    formatC(lower, format = "f", digits = digits), "-",
    formatC(upper, format = "f", digits = digits), ")"
  )
}

create_km_plot(km_fit, prostate, line_types, colors, risk.table = TRUE, xlim = c(0, 9), ylim = c(0, 0.5), title = "UAE - Cumulative Incidence")

# Ensure `grade` and `year_of_treatment` are factors
prostate <- prostate %>%
  mutate(
    year_of_treatment = as.factor(year_of_treatment),
    race_recode = relevel(as.factor(race_recode), ref = "White")  # Set "White" as reference
  )

prostate <- prostate %>%
  mutate(
    grade = factor(
      grade,
      levels = c(1, 2, 3, 4, 9),
      labels = c("Grade I", "Grade II", "Grade III", "Grade IV", "Unknown")
    )
  )

# --- NEW ANALYSIS: Procedure-Level Outcomes ---
# Source the new analysis file
procedure_analysis_path <- Sys.getenv(
  "PROCEDURE_ANALYSIS_PATH",
  file.path(getwd(), "procedure_analysis.R")
)

source(procedure_analysis_path)

# Run the procedure-level analysis function
procedure_level_table <- run_procedure_level_analysis(prostate, filtered_adverse, no_event_reference_date)

# Print the resulting table using kable for nice formatting
library(kableExtra)
kable(procedure_level_table) %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed")) %>%
  row_spec(0, bold = TRUE)
# --- NEW ANALYSIS: Procedure-Level Outcomes ---

# Fit the Cox proportional hazards model
cox_model <- coxph(Surv(survival_time_years, any_adverse_event) ~ 
                     robot_assisted_rp + 
                     treatment_group + 
                     age_at_treatment + 
                     race_recode + 
                     #hs_education_quartile + 
                     household_income_quartile + 
                     year_of_treatment + 
                     tstage + 
                     grade + 
                     baseline_adverse_event +
                     Charlson_category, 
                   data = prostate)

# Use gtsummary to create a formatted regression table
theme_gtsummary_journal("jama")

cox_table <- tbl_regression(
  cox_model,
  exponentiate = TRUE,  # Exponentiate coefficients to display hazard ratios
  label = list(
    robot_assisted_rp ~ "Surgical Approach",
    treatment_group ~ "Treatment Group",
    age_at_treatment ~ "Age at Treatment",
    race_recode ~ "Race",
    #hs_education_quartile ~ "High School Education (Quartile)",
    household_income_quartile ~ "Household Income (Quartile)",
    year_of_treatment ~ "Year of Treatment",  # Custom label
    tstage ~ "Tumor Stage",
    grade ~ "WHO Grade",
    baseline_adverse_event ~ "Baseline Urinary Adverse Event",
    Charlson_category ~ "Charlson Category"
  )
)

# Add a header and adjust appearance
cox_table <- cox_table %>%
  bold_labels() %>%
  bold_p()

# Print the table
cox_table

log_time_transform <- function(x, t, ...) {
  x * log(pmax(t, 0.25))
}

compute_timevary_effects <- function(model, times_years) {
  beta <- stats::coef(model)
  vcov_mat <- stats::vcov(model)
  effect_rows <- list()
  row_index <- 1
  for (t_years in times_years) {
    log_t <- log(pmax(t_years, 0.25))
    contrasts <- list(
      list(
        label = "Robotic vs Non-Robotic | EBRT-",
        weights = c(
          robot_binary = 1,
          "tt(robot_binary)" = log_t
        )
      ),
      list(
        label = "Robotic vs Non-Robotic | EBRT+",
        weights = c(
          robot_binary = 1,
          robot_ebrt_interaction = 1,
          "tt(robot_binary)" = log_t,
          "tt(robot_ebrt_interaction)" = log_t
        )
      ),
      list(
        label = "EBRT+ vs EBRT- | Non-Robotic",
        weights = c(
          ebrt_binary = 1,
          "tt(ebrt_binary)" = log_t
        )
      ),
      list(
        label = "EBRT+ vs EBRT- | Robotic",
        weights = c(
          ebrt_binary = 1,
          robot_ebrt_interaction = 1,
          "tt(ebrt_binary)" = log_t,
          "tt(robot_ebrt_interaction)" = log_t
        )
      )
    )
    for (contrast in contrasts) {
      L <- rep(0, length(beta))
      names(L) <- names(beta)
      for (nm in names(contrast$weights)) {
        if (nm %in% names(L)) {
          L[nm] <- contrast$weights[[nm]]
        }
      }
      est <- sum(L * beta)
      se <- sqrt(as.numeric(t(L) %*% vcov_mat %*% L))
      hr <- exp(est)
      ci_low <- exp(est - 1.96 * se)
      ci_high <- exp(est + 1.96 * se)
      p_val <- 2 * stats::pnorm(-abs(est / se))
      effect_rows[[row_index]] <- data.frame(
        time_years = t_years,
        comparison = contrast$label,
        HR = hr,
        CI_low = ci_low,
        CI_high = ci_high,
        p_value = p_val,
        stringsAsFactors = FALSE
      )
      row_index <- row_index + 1
    }
  }
  dplyr::bind_rows(effect_rows)
}

# --- Interaction Analysis (Any UAE): Surgical Approach × Post-RP EBRT ---
uae_interaction_model <- coxph(
  Surv(
    survival_time_years,
    any_adverse_event
  ) ~ robot_assisted_rp * post_rp_ebrt +
    age_at_treatment +
    race_recode +
    household_income_quartile +
    year_of_treatment +
    tstage +
    grade +
    baseline_adverse_event +
    Charlson_category,
  data = prostate
)

uae_interaction_table <- tbl_regression(
  uae_interaction_model,
  exponentiate = TRUE,
  label = list(
    robot_assisted_rp ~ "Surgical Approach",
    post_rp_ebrt ~ "Post-RP EBRT",
    age_at_treatment ~ "Age at Treatment",
    race_recode ~ "Race",
    household_income_quartile ~ "Household Income (Quartile)",
    year_of_treatment ~ "Year of Treatment",
    tstage ~ "Tumor Stage",
    grade ~ "WHO Grade",
    baseline_adverse_event ~ "Baseline UAE",
    Charlson_category ~ "Charlson Category"
  )
) %>%
  bold_labels() %>%
  bold_p()

uae_interaction_table

uae_interaction_effects <- broom::tidy(
  uae_interaction_model,
  exponentiate = TRUE,
  conf.int = TRUE
) %>%
  filter(term %in% c(
    "robot_assisted_rpRobotic RP",
    "post_rp_ebrtRP + EBRT",
    "robot_assisted_rpRobotic RP:post_rp_ebrtRP + EBRT"
  )) %>%
  mutate(
    Parameter = dplyr::recode(
      term,
      "robot_assisted_rpRobotic RP" = "Robotic vs Non-Robotic RP",
      "post_rp_ebrtRP + EBRT" = "Post-RP EBRT vs None",
      "robot_assisted_rpRobotic RP:post_rp_ebrtRP + EBRT" = "Interaction (Robotic × EBRT)"
    ),
    HR = round(estimate, 2),
    `95% CI` = paste0(round(conf.low, 2), "-", round(conf.high, 2)),
    `p-value` = ifelse(p.value < 0.001, "<0.001", format(round(p.value, 3), nsmall = 3))
  ) %>%
  select(Parameter, HR, `95% CI`, `p-value`)

kable(
  uae_interaction_effects,
  align = c("l", "r", "c", "c")
) %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed")) %>%
  row_spec(0, bold = TRUE)

uae_interaction_ph <- cox.zph(uae_interaction_model)
uae_interaction_ph

uae_interaction_power_dataset <- prostate %>%
  transmute(
    time = survival_time_years,
    status = any_adverse_event,
    robot = as.integer(robot_assisted_rp == "Robotic RP"),
    ebrt = as.integer(post_rp_ebrt == "RP + EBRT"),
    interaction = robot * ebrt
  ) %>%
  tidyr::drop_na()

if (!requireNamespace("powerSurvEpi", quietly = TRUE)) {
  message("Install the `powerSurvEpi` package to quantify power for the interaction term using `powerEpiInt`.")
}

uae_timevary_model <- coxph(
  Surv(
    survival_time_years,
    any_adverse_event
  ) ~ robot_binary + ebrt_binary + robot_ebrt_interaction +
    age_at_treatment +
    race_recode +
    household_income_quartile +
    year_of_treatment +
    tstage +
    grade +
    baseline_adverse_event +
    Charlson_category +
    tt(robot_binary) + tt(ebrt_binary) + tt(robot_ebrt_interaction) + tt(baseline_adverse_event),
  data = prostate,
  tt = log_time_transform
)

uae_timevary_ph <- tryCatch(
  {
    cox.zph(uae_timevary_model)
  },
  error = function(e) {
    message("Schoenfeld residual tests are unavailable for models with tt() terms; interpret proportional hazards via the specified time-varying coefficients.")
    NULL
  }
)

uae_timevary_effects <- compute_timevary_effects(
  uae_timevary_model,
  times_years = c(1, 3, 5)
)

uae_timevary_effects <- uae_timevary_effects %>%
  mutate(
    HR = round(HR, 2),
    CI = paste0(round(CI_low, 2), "-", round(CI_high, 2)),
    `p-value` = ifelse(p_value < 0.001, "<0.001", format(round(p_value, 3), nsmall = 3))
  ) %>%
  select(time_years, comparison, HR, CI, `p-value`)

kable(
  uae_timevary_effects,
  col.names = c("Years", "Comparison", "HR", "95% CI", "p-value"),
  align = c("c", "l", "r", "c", "c")
) %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed")) %>%
  row_spec(0, bold = TRUE)

# --- Interaction Analysis (BNC): Surgical Approach × Post-RP EBRT ---
bladder_outlet_interaction_model <- coxph(
  Surv(
    bladder_outlet_obstruction_survival_time_years,
    bladder_outlet_obstruction_adverse_event
  ) ~ robot_assisted_rp * post_rp_ebrt +
    age_at_treatment +
    race_recode +
    household_income_quartile +
    year_of_treatment +
    tstage +
    grade +
    baseline_adverse_event +
    Charlson_category,
  data = prostate
)

bladder_outlet_interaction_table <- tbl_regression(
  bladder_outlet_interaction_model,
  exponentiate = TRUE,
  label = list(
    robot_assisted_rp ~ "Surgical Approach",
    post_rp_ebrt ~ "Post-RP EBRT",
    age_at_treatment ~ "Age at Treatment",
    race_recode ~ "Race",
    household_income_quartile ~ "Household Income (Quartile)",
    year_of_treatment ~ "Year of Treatment",
    tstage ~ "Tumor Stage",
    grade ~ "WHO Grade",
    baseline_adverse_event ~ "Baseline UAE",
    Charlson_category ~ "Charlson Category"
  )
) %>%
  bold_labels() %>%
  bold_p()

bladder_outlet_interaction_table

bladder_outlet_interaction_effects <- broom::tidy(
  bladder_outlet_interaction_model,
  exponentiate = TRUE,
  conf.int = TRUE
) %>%
  filter(term %in% c(
    "robot_assisted_rpRobotic RP",
    "post_rp_ebrtRP + EBRT",
    "robot_assisted_rpRobotic RP:post_rp_ebrtRP + EBRT"
  )) %>%
  mutate(
    Parameter = dplyr::recode(
      term,
      "robot_assisted_rpRobotic RP" = "Robotic vs Non-Robotic RP",
      "post_rp_ebrtRP + EBRT" = "Post-RP EBRT vs None",
      "robot_assisted_rpRobotic RP:post_rp_ebrtRP + EBRT" = "Interaction (Robotic × EBRT)"
    ),
    HR = round(estimate, 2),
    `95% CI` = paste0(round(conf.low, 2), "-", round(conf.high, 2)),
    `p-value` = ifelse(p.value < 0.001, "<0.001", format(round(p.value, 3), nsmall = 3))
  ) %>%
  select(Parameter, HR, `95% CI`, `p-value`)

kable(
  bladder_outlet_interaction_effects,
  align = c("l", "r", "c", "c")
) %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed")) %>%
  row_spec(0, bold = TRUE)

bladder_outlet_interaction_ph <- cox.zph(bladder_outlet_interaction_model)
bladder_outlet_interaction_ph

interaction_power_dataset <- prostate %>%
  transmute(
    time = bladder_outlet_obstruction_survival_time_years,
    status = bladder_outlet_obstruction_adverse_event,
    robot = as.integer(robot_assisted_rp == "Robotic RP"),
    ebrt = as.integer(post_rp_ebrt == "RP + EBRT"),
    interaction = robot * ebrt
  ) %>%
  tidyr::drop_na()

if (!requireNamespace("powerSurvEpi", quietly = TRUE)) {
  message("Install the `powerSurvEpi` package to quantify power for the interaction term using `powerEpiInt`.")
}

bladder_outlet_timevary_model <- coxph(
  Surv(
    bladder_outlet_obstruction_survival_time_years,
    bladder_outlet_obstruction_adverse_event
  ) ~ robot_binary + ebrt_binary + robot_ebrt_interaction +
    age_at_treatment +
    race_recode +
    household_income_quartile +
    year_of_treatment +
    tstage +
    grade +
    baseline_adverse_event +
    Charlson_category +
    tt(robot_binary) + tt(ebrt_binary) + tt(robot_ebrt_interaction) + tt(baseline_adverse_event),
  data = prostate,
  tt = log_time_transform
)

bladder_outlet_timevary_ph <- tryCatch(
  {
    cox.zph(bladder_outlet_timevary_model)
  },
  error = function(e) {
    message("Schoenfeld residual tests are unavailable for models with tt() terms; interpret proportional hazards via the specified time-varying coefficients.")
    NULL
  }
)

bladder_outlet_timevary_effects <- compute_timevary_effects(
  bladder_outlet_timevary_model,
  times_years = c(1, 3, 5)
)

bladder_outlet_timevary_effects <- bladder_outlet_timevary_effects %>%
  mutate(
    HR = round(HR, 2),
    CI = paste0(round(CI_low, 2), "-", round(CI_high, 2)),
    `p-value` = ifelse(p_value < 0.001, "<0.001", format(round(p_value, 3), nsmall = 3))
  ) %>%
  select(time_years, comparison, HR, CI, `p-value`)

kable(
  bladder_outlet_timevary_effects,
  col.names = c("Years", "Comparison", "HR", "95% CI", "p-value"),
  align = c("c", "l", "r", "c", "c")
) %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed")) %>%
  row_spec(0, bold = TRUE)
# Create a function to run Cox models for each category
run_uae_category_model <- function(category) {
  # Count events to check if modeling is feasible
  event_count <- sum(prostate[[paste0(category, "_adverse_event")]], na.rm = TRUE)
  
  # If very few events, use a simpler model
  if (event_count < 50) {
    # Simplified model with fewer covariates
    formula_str <- paste0("Surv(", category, "_survival_time_years, ", 
                          category, "_adverse_event) ~ robot_assisted_rp + ",
                          "age_at_treatment + Charlson_category")
    model_type <- "simplified"
    
    # Log the simplified model usage
    message(paste0("Using simplified model for ", category, " with only ", 
                   event_count, " events"))
  } else {
    # Full model for categories with sufficient events
    formula_str <- paste0("Surv(", category, "_survival_time_years, ", 
                          category, "_adverse_event) ~ robot_assisted_rp + ",
                          "treatment_group + age_at_treatment + race_recode + ",
                          "hs_education_quartile + household_income_quartile + ",
                          "year_of_treatment + tstage + ",
                          "grade + baseline_adverse_event + Charlson_category")
    model_type <- "full"
    
    # Note: removed seer_registry which has many levels and likely causes convergence issues
  }
  
  # Run the Cox model
  model <- tryCatch({
    coxph(as.formula(formula_str), data = prostate)
  }, error = function(e) {
    message(paste0("Error in model for ", category, ": ", e$message))
    return(NULL)
  })
  
  # If model failed, return NULL
  if (is.null(model)) return(NULL)
  
  # Use existing tbl_regression function but show ALL variables
  tbl <- tbl_regression(
    model,
    exponentiate = TRUE
    # Removed the include parameter to show all variables
  ) %>%
    modify_header(label = "**Parameter**")
  
  # Extract HR and CI for the forest plot
  coef_data <- tryCatch({
    broom::tidy(model, conf.int = TRUE, exponentiate = TRUE) %>%
      filter(term == "robot_assisted_rpRobotic RP")
  }, error = function(e) {
    message(paste0("Error extracting coefficients for ", category, ": ", e$message))
    return(NULL)
  })
  
  # Return both the table and the coefficient data
  return(list(
    table = tbl,
    coef = coef_data,
    model = model,
    model_type = model_type,
    event_count = event_count
  ))
}

# Run models for all categories
category_results <- list()
for (category in names(uae_categories)) {
  category_results[[category]] <- run_uae_category_model(category)
}

build_category_time_to_event_summary <- function(category) {
  event_var <- paste0(category, "_adverse_event")
  time_var <- paste0(category, "_survival_time_years")
  category_formula <- as.formula(
    paste0("Surv(", time_var, ", ", event_var, ") ~ robot_assisted_rp")
  )
  
  km_fit <- survfit(category_formula, data = prostate)
  km_fit$call$formula <- category_formula
  km_5_year <- extract_km_timepoint_estimates(km_fit, time_years = 5)
  km_9_year <- extract_km_timepoint_estimates(km_fit, time_years = 9)
  
  arm_summary <- prostate %>%
    group_by(robot_assisted_rp) %>%
    summarise(
      patients = n(),
      events = sum(.data[[event_var]], na.rm = TRUE),
      crude_incidence_pct = round(100 * events / patients, 1),
      median_follow_years = round(median(.data[[time_var]], na.rm = TRUE), 2),
      .groups = "drop"
    ) %>%
    left_join(
      km_5_year %>%
        rename(
          km_5_years = km_time_years,
          km_5_incidence_pct = km_incidence_pct,
          km_5_ci_low_pct = km_ci_low_pct,
          km_5_ci_high_pct = km_ci_high_pct
        ),
      by = "robot_assisted_rp"
    ) %>%
    left_join(
      km_9_year %>%
        rename(
          km_9_years = km_time_years,
          km_9_incidence_pct = km_incidence_pct,
          km_9_ci_low_pct = km_ci_low_pct,
          km_9_ci_high_pct = km_ci_high_pct
        ),
      by = "robot_assisted_rp"
    )
  
  non_robotic_row <- arm_summary %>% filter(robot_assisted_rp == "Non-Robotic RP")
  robotic_row <- arm_summary %>% filter(robot_assisted_rp == "Robotic RP")
  category_model_result <- category_results[[category]]
  coef_row <- if (!is.null(category_model_result)) category_model_result$coef else NULL
  model_type <- if (!is.null(category_model_result)) category_model_result$model_type else "failed"
  
  summary_row <- data.frame(
    Category = category_labels[[category]],
    `Non-Robotic Events / N` = if (nrow(non_robotic_row) == 1) {
      paste0(non_robotic_row$events, " / ", non_robotic_row$patients)
    } else {
      "NA"
    },
    `Robotic Events / N` = if (nrow(robotic_row) == 1) {
      paste0(robotic_row$events, " / ", robotic_row$patients)
    } else {
      "NA"
    },
    `Non-Robotic Crude (%)` = if (nrow(non_robotic_row) == 1) non_robotic_row$crude_incidence_pct else NA_real_,
    `Robotic Crude (%)` = if (nrow(robotic_row) == 1) robotic_row$crude_incidence_pct else NA_real_,
    `Non-Robotic 5-Year KM (%)` = if (nrow(non_robotic_row) == 1) {
      format_ci_text(non_robotic_row$km_5_incidence_pct, non_robotic_row$km_5_ci_low_pct, non_robotic_row$km_5_ci_high_pct)
    } else {
      "NA"
    },
    `Robotic 5-Year KM (%)` = if (nrow(robotic_row) == 1) {
      format_ci_text(robotic_row$km_5_incidence_pct, robotic_row$km_5_ci_low_pct, robotic_row$km_5_ci_high_pct)
    } else {
      "NA"
    },
    `Non-Robotic 9-Year KM (%)` = if (nrow(non_robotic_row) == 1) {
      format_ci_text(non_robotic_row$km_9_incidence_pct, non_robotic_row$km_9_ci_low_pct, non_robotic_row$km_9_ci_high_pct)
    } else {
      "NA"
    },
    `Robotic 9-Year KM (%)` = if (nrow(robotic_row) == 1) {
      format_ci_text(robotic_row$km_9_incidence_pct, robotic_row$km_9_ci_low_pct, robotic_row$km_9_ci_high_pct)
    } else {
      "NA"
    },
    `Median Follow-up (Years)` = round(median(prostate[[time_var]], na.rm = TRUE), 2),
    `Adjusted HR (95% CI)` = if (!is.null(coef_row) && nrow(coef_row) > 0) {
      paste0(
        round(coef_row$estimate, 2), " (",
        round(coef_row$conf.low, 2), "-",
        round(coef_row$conf.high, 2), ")"
      )
    } else {
      "Model did not converge"
    },
    `p-value` = if (!is.null(coef_row) && nrow(coef_row) > 0) {
      ifelse(
        coef_row$p.value < 0.001,
        "<0.001",
        format(round(coef_row$p.value, 3), nsmall = 3)
      )
    } else {
      "NA"
    },
    `Model Type` = model_type,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  list(summary = summary_row, km_fit = km_fit)
}

has_variation <- function(x) {
  length(unique(x[!is.na(x)])) > 1
}

prepare_sensitivity_dataset <- function(dataset) {
  dataset %>%
    mutate(
      robot_assisted_rp = droplevels(robot_assisted_rp),
      treatment_group = droplevels(as.factor(treatment_group)),
      race_recode = droplevels(as.factor(race_recode)),
      household_income_quartile = droplevels(as.factor(household_income_quartile)),
      hs_education_quartile = droplevels(as.factor(hs_education_quartile)),
      year_of_treatment = droplevels(as.factor(year_of_treatment)),
      tstage = droplevels(as.factor(tstage)),
      grade = droplevels(as.factor(grade)),
      Charlson_category = droplevels(as.factor(Charlson_category))
    )
}

build_estimable_formula <- function(time_var, event_var, terms, data) {
  estimable_terms <- terms[vapply(terms, function(term) {
    term %in% names(data) && has_variation(data[[term]])
  }, logical(1))]

  list(
    formula = as.formula(
      paste0("Surv(", time_var, ", ", event_var, ") ~ ", paste(estimable_terms, collapse = " + "))
    ),
    dropped_terms = setdiff(terms, estimable_terms)
  )
}

extract_robot_effect <- function(model) {
  broom::tidy(model, conf.int = TRUE, exponentiate = TRUE) %>%
    filter(term == "robot_assisted_rpRobotic RP") %>%
    slice(1)
}

run_primary_sensitivity_analysis <- function(dataset_name, dataset) {
  model_terms <- c(
    "robot_assisted_rp",
    "treatment_group",
    "age_at_treatment",
    "race_recode",
    "household_income_quartile",
    "year_of_treatment",
    "tstage",
    "grade",
    "baseline_adverse_event",
    "Charlson_category"
  )

  dataset <- prepare_sensitivity_dataset(dataset)
  formula_info <- build_estimable_formula("survival_time_years", "any_adverse_event", model_terms, dataset)

  model <- coxph(formula_info$formula, data = dataset)
  robot_effect <- extract_robot_effect(model)

  data.frame(
    cohort = dataset_name,
    patients = nrow(dataset),
    events = sum(dataset$any_adverse_event, na.rm = TRUE),
    dropped_terms = if (length(formula_info$dropped_terms) == 0) "" else paste(formula_info$dropped_terms, collapse = ";"),
    HR = robot_effect$estimate,
    CI_low = robot_effect$conf.low,
    CI_high = robot_effect$conf.high,
    p_value = robot_effect$p.value,
    stringsAsFactors = FALSE
  )
}

run_category_sensitivity_analysis <- function(dataset_name, dataset, category) {
  event_var <- paste0(category, "_adverse_event")
  time_var <- paste0(category, "_survival_time_years")
  event_count <- sum(dataset[[event_var]], na.rm = TRUE)

  if (event_count < 50) {
    model_terms <- c("robot_assisted_rp", "age_at_treatment", "Charlson_category")
    model_type <- "simplified"
  } else {
    model_terms <- c(
      "robot_assisted_rp",
      "treatment_group",
      "age_at_treatment",
      "race_recode",
      "hs_education_quartile",
      "household_income_quartile",
      "year_of_treatment",
      "tstage",
      "grade",
      "baseline_adverse_event",
      "Charlson_category"
    )
    model_type <- "full"
  }

  dataset <- prepare_sensitivity_dataset(dataset)
  formula_info <- build_estimable_formula(time_var, event_var, model_terms, dataset)

  model <- tryCatch(
    coxph(formula_info$formula, data = dataset),
    error = function(e) NULL
  )

  if (is.null(model)) {
    return(data.frame(
      cohort = dataset_name,
      category = category_labels[category],
      patients = nrow(dataset),
      events = event_count,
      model_type = model_type,
      dropped_terms = if (length(formula_info$dropped_terms) == 0) "" else paste(formula_info$dropped_terms, collapse = ";"),
      HR = NA_real_,
      CI_low = NA_real_,
      CI_high = NA_real_,
      p_value = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  robot_effect <- extract_robot_effect(model)

  data.frame(
    cohort = dataset_name,
    category = category_labels[category],
    patients = nrow(dataset),
    events = event_count,
    model_type = model_type,
    dropped_terms = if (length(formula_info$dropped_terms) == 0) "" else paste(formula_info$dropped_terms, collapse = ";"),
    HR = robot_effect$estimate,
    CI_low = robot_effect$conf.low,
    CI_high = robot_effect$conf.high,
    p_value = robot_effect$p.value,
    stringsAsFactors = FALSE
  )
}

sensitivity_datasets <- list(
  full_analytic = prostate,
  approach_restricted = approach_restricted_prostate,
  ebrt_excluded = ebrt_excluded_prostate,
  combined_restricted = combined_restricted_prostate
)

sensitivity_primary_results <- dplyr::bind_rows(
  lapply(names(sensitivity_datasets), function(dataset_name) {
    run_primary_sensitivity_analysis(dataset_name, sensitivity_datasets[[dataset_name]])
  })
)

sensitivity_category_results <- dplyr::bind_rows(
  lapply(names(sensitivity_datasets), function(dataset_name) {
    dplyr::bind_rows(
      lapply(names(uae_categories), function(category) {
        run_category_sensitivity_analysis(dataset_name, sensitivity_datasets[[dataset_name]], category)
      })
    )
  })
)

sensitivity_output_dir <- file.path(getwd(), "sensitivity_outputs")
dir.create(sensitivity_output_dir, showWarnings = FALSE, recursive = TRUE)

write.csv(
  analytic_dataset_counts,
  file.path(sensitivity_output_dir, "sensitivity_dataset_counts.csv"),
  row.names = FALSE
)

write.csv(
  full_analytic_approach_counts,
  file.path(sensitivity_output_dir, "full_analytic_approach_counts.csv"),
  row.names = FALSE
)

write.csv(
  sensitivity_primary_results,
  file.path(sensitivity_output_dir, "sensitivity_primary_results.csv"),
  row.names = FALSE
)

write.csv(
  sensitivity_category_results,
  file.path(sensitivity_output_dir, "sensitivity_category_results.csv"),
  row.names = FALSE
)

manuscript_sensitivity_table <- sensitivity_primary_results %>%
  mutate(
    Cohort = dplyr::recode(
      cohort,
      full_analytic = "Full cohort",
      approach_restricted = "Excluding U",
      ebrt_excluded = "Excluding EBRT",
      combined_restricted = "Excluding both U and EBRT"
    )
  ) %>%
  select(Cohort, N = patients, Events = events, `Adjusted HR` = HR, `95% CI lower` = CI_low, `95% CI upper` = CI_high)

supplementary_approach_table <- full_analytic_approach_counts %>%
  mutate(
    Cohort = "Full cohort",
    `Surgical approach` = as.character(surgical_approach)
  ) %>%
  select(Cohort, `Surgical approach`, Count = patients, Percent = percent)

write.csv(
  manuscript_sensitivity_table,
  file.path(sensitivity_output_dir, "manuscript_sensitivity_table.csv"),
  row.names = FALSE
)

write.csv(
  supplementary_approach_table,
  file.path(sensitivity_output_dir, "supplementary_full_cohort_approach_table.csv"),
  row.names = FALSE
)

gt::gt(manuscript_sensitivity_table) %>%
  gt::fmt_number(columns = c(`Adjusted HR`, `95% CI lower`, `95% CI upper`), decimals = 3) %>%
  gt::tab_header(title = "Sensitivity Analysis of Robotic vs Non-Robotic RP") %>%
  gt::gtsave(file.path(sensitivity_output_dir, "manuscript_sensitivity_table.html"))

gt::gt(supplementary_approach_table) %>%
  gt::fmt_number(columns = c(Percent), decimals = 1) %>%
  gt::tab_header(title = "Full-Cohort Surgical Approach Composition") %>%
  gt::gtsave(file.path(sensitivity_output_dir, "supplementary_full_cohort_approach_table.html"))

approach_restricted_surv_obj <- Surv(
  time = approach_restricted_prostate$survival_time_years,
  event = approach_restricted_prostate$any_adverse_event
)
approach_restricted_km_fit <- survfit(
  approach_restricted_surv_obj ~ robot_assisted_rp,
  data = approach_restricted_prostate
)
approach_restricted_km_plot <- create_km_plot(
  approach_restricted_km_fit,
  approach_restricted_prostate,
  line_types,
  colors,
  risk.table = TRUE,
  xlim = c(0, 9),
  ylim = c(0, 0.5),
  title = "UAE - Cumulative Incidence"
)
approach_restricted_km_figure <- survminer::arrange_ggsurvplots(
  list(approach_restricted_km_plot),
  print = FALSE
)
ggplot2::ggsave(
  filename = file.path(sensitivity_output_dir, "approach_restricted_km_plot.png"),
  plot = approach_restricted_km_figure,
  width = 11,
  height = 7,
  dpi = 300
)

## STEP 5: Create a clearer forest plot of hazard ratios (ggplot2)
## Rationale: forestplot::forestplot can misalign labels/values. A ggplot lollipop
## forest ensures the outcome labels, points, and CIs are directly associated and readable.

library(ggplot2)
library(scales)

# Manuscript-specific forest plot using the exact adjusted hazard ratios provided by the user.
forest_data <- data.frame(
  category = c(
    "Any Urinary Adverse Event",
    "Bladder Perforation",
    "Spasm/Cystitis/Hematuria",
    "Urinary Fistula",
    "Urinary Incontinence",
    "Bladder Outlet Obstruction",
    "Ureteral Obstruction"
  ),
  hr = c(0.50, 0.27, 1.03, 0.23, 0.97, 0.28, 0.60),
  lower = c(0.45, 0.05, 0.77, 0.08, 0.75, 0.24, 0.43),
  upper = c(0.57, 1.62, 1.36, 0.64, 1.26, 0.33, 0.85),
  is_overall = c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
  y_position = c(8, 6, 5, 4, 3, 2, 1),
  stringsAsFactors = FALSE
)

forest_data$plot_lower <- pmax(forest_data$lower, 0.1)
forest_data$hr_label <- sprintf("%.2f (%.2f-%.2f)", forest_data$hr, forest_data$lower, forest_data$upper)

forest_plot <- ggplot() +
  geom_vline(xintercept = 1, linetype = "dashed", color = "black", linewidth = 0.4) +
  geom_segment(
    aes(x = 0.1, xend = 6.3, y = 6.9, yend = 6.9),
    color = "black",
    linewidth = 0.3
  ) +
  geom_errorbarh(
    data = forest_data,
    aes(xmin = plot_lower, xmax = upper, y = y_position),
    height = 0,
    linewidth = 0.6,
    color = "black"
  ) +
  geom_point(
    data = subset(forest_data, is_overall),
    aes(x = hr, y = y_position),
    shape = 23,
    size = 3.4,
    stroke = 0.5,
    fill = "black",
    color = "black"
  ) +
  geom_point(
    data = subset(forest_data, !is_overall),
    aes(x = hr, y = y_position),
    shape = 22,
    size = 3.1,
    stroke = 0.5,
    fill = "white",
    color = "black"
  ) +
  geom_text(
    data = forest_data,
    aes(x = 6.05, y = y_position, label = hr_label),
    hjust = 0,
    size = 3.1,
    color = "black"
  ) +
  annotate("text", x = 0.18, y = 0.15, label = "Favors RARP", size = 3.2, hjust = 0, color = "black") +
  annotate("text", x = 2.2, y = 0.15, label = "Favors Non-RARP", size = 3.2, hjust = 0, color = "black") +
  scale_x_log10(
    limits = c(0.1, 6.5),
    breaks = c(0.1, 0.25, 0.5, 1, 2, 5),
    labels = c("0.1", "0.25", "0.5", "1", "2", "5")
  ) +
  scale_y_continuous(
    breaks = forest_data$y_position,
    labels = forest_data$category,
    limits = c(0, 8.8)
  ) +
  coord_cartesian(clip = "off") +
  labs(
    title = "Adjusted Hazard Ratios for Urinary Adverse Events: Robotic vs. Non-Robotic Approach",
    x = "Adjusted Hazard Ratio (95% CI)",
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(color = "black", hjust = 0),
    axis.text.x = element_text(color = "black"),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 10.5),
    plot.margin = margin(10, 120, 30, 10)
  )

dir.create("Visuals/New Visuals", showWarnings = FALSE, recursive = TRUE)
ggsave(
  filename = "Visuals/New Visuals/manuscript_uae_forest_gg.png",
  plot = forest_plot,
  width = 7,
  height = 5,
  units = "in",
  dpi = 300
)



# Create a properly formatted summary table without the variable names column
incidence_table <- data.frame(
  Category = c("Any Urinary Adverse Event", category_labels[names(uae_categories)]),
  `Non-Robotic (%)` = c(
    round(100 * sum(prostate$any_adverse_event[prostate$robot_assisted_rp == "Non-Robotic RP"], na.rm = TRUE) / 
            sum(prostate$robot_assisted_rp == "Non-Robotic RP"), 1),
    sapply(names(uae_categories), function(cat) {
      var_name <- paste0(cat, "_adverse_event")
      round(100 * sum(prostate[[var_name]][prostate$robot_assisted_rp == "Non-Robotic RP"], na.rm = TRUE) / 
              sum(prostate$robot_assisted_rp == "Non-Robotic RP"), 1)
    })
  ),
  `Robotic (%)` = c(
    round(100 * sum(prostate$any_adverse_event[prostate$robot_assisted_rp == "Robotic RP"], na.rm = TRUE) / 
            sum(prostate$robot_assisted_rp == "Robotic RP"), 1),
    sapply(names(uae_categories), function(cat) {
      var_name <- paste0(cat, "_adverse_event")
      round(100 * sum(prostate[[var_name]][prostate$robot_assisted_rp == "Robotic RP"], na.rm = TRUE) / 
              sum(prostate$robot_assisted_rp == "Robotic RP"), 1)
    })
  ),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Add hazard ratios and p-values
composite_res <- broom::tidy(cox_model, conf.int = TRUE, exponentiate = TRUE) %>%
  filter(term == "robot_assisted_rpRobotic RP")

incidence_table$`Adjusted HR (95% CI)` <- c(
  paste0(round(composite_res$estimate, 2), " (", 
         round(composite_res$conf.low, 2), "-", 
         round(composite_res$conf.high, 2), ")"),
  sapply(names(uae_categories), function(cat) {
    if (!is.null(category_results[[cat]]) && !is.null(category_results[[cat]]$coef)) {
      res <- category_results[[cat]]$coef
      paste0(round(res$estimate, 2), " (", 
             round(res$conf.low, 2), "-", 
             round(res$conf.high, 2), ")")
    } else {
      "Model did not converge"
    }
  })
)

incidence_table$`p-value` <- c(
  ifelse(composite_res$p.value < 0.001, "<0.001", round(composite_res$p.value, 3)),
  sapply(names(uae_categories), function(cat) {
    if (!is.null(category_results[[cat]]) && !is.null(category_results[[cat]]$coef)) {
      res <- category_results[[cat]]$coef
      ifelse(res$p.value < 0.001, "<0.001", round(res$p.value, 3))
    } else {
      "NA"
    }
  })
)

# Remove row names to eliminate the extra index column
rownames(incidence_table) <- NULL

# Display the table with better styling
kable(incidence_table, 
      col.names = c("Category", "Non-Robotic (%)", "Robotic (%)", "Adjusted HR (95% CI)", "p-value"),
      align = c('l', 'r', 'r', 'c', 'c')) %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed")) %>%
  row_spec(0, bold = TRUE)  # Make headers bold

# STEP 7: Generate category-specific time-to-event summaries and KM curves
category_time_to_event_results <- lapply(names(uae_categories), build_category_time_to_event_summary)
names(category_time_to_event_results) <- names(uae_categories)
category_time_to_event_summary <- dplyr::bind_rows(
  lapply(category_time_to_event_results, `[[`, "summary")
)

category_time_to_event_output_dir <- file.path(getwd(), "category_time_to_event_outputs")
category_km_plot_dir <- file.path(category_time_to_event_output_dir, "km_plots")
dir.create(category_time_to_event_output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(category_km_plot_dir, showWarnings = FALSE, recursive = TRUE)

write.csv(
  category_time_to_event_summary,
  file.path(category_time_to_event_output_dir, "uae_category_time_to_event_summary.csv"),
  row.names = FALSE
)

gt::gt(category_time_to_event_summary) %>%
  gt::tab_header(title = "Category-Specific Time-to-Event Summary for Urinary Adverse Events") %>%
  gt::gtsave(file.path(category_time_to_event_output_dir, "uae_category_time_to_event_summary.html"))

category_km_plots <- list()
for (category in names(uae_categories)) {
  km_fit <- category_time_to_event_results[[category]]$km_fit
  plot_ylim <- compute_km_ylim(km_fit)
  km_plot <- create_km_plot(
    km_fit,
    prostate,
    line_types,
    colors,
    break_y_by = compute_km_break_y(plot_ylim),
    risk.table = TRUE,
    xlim = c(0, 9),
    ylim = plot_ylim,
    title = paste0(category_labels[category], " - Cumulative Incidence")
  )
  category_km_plots[[category]] <- km_plot
  
  km_figure <- survminer::arrange_ggsurvplots(
    list(km_plot),
    print = FALSE
  )
  
  ggplot2::ggsave(
    filename = file.path(category_km_plot_dir, paste0(category, "_km_plot.png")),
    plot = km_figure,
    width = 11,
    height = 7,
    dpi = 300
  )
}

table1 <- tbl_summary(
  data = prostate,
  by = robot_assisted_rp,  # Group by surgical approach
  include = c(
    age_at_treatment, 
    race_recode, 
    treatment_group,
    household_income_quartile, 
    hs_education_quartile, 
    Charlson_category, 
    tstage_recode, 
    grade_recode, 
    baseline_adverse_event, 
    year_of_treatment  # Include variables from the model
  ),
  label = list(
    age_at_treatment ~ "Age at Treatment",
    race_recode ~ "Race",
    treatment_group ~ "Treatment Group", 
    household_income_quartile ~ "Household Income (Quartile)",
    hs_education_quartile ~ "High School Education (Quartile)",
    Charlson_category ~ "Charlson Comorbidity Index",
    tstage_recode ~ "Tumor Stage",
    grade_recode ~ "WHO Grade",
    baseline_adverse_event ~ "Baseline Urinary Adverse Event",
    year_of_treatment ~ "Year of Treatment"
  )
) %>%
  add_p() %>%          # Add p-values for comparisons
  add_overall() %>%    # Add overall column
  bold_labels() %>%    # Bold variable labels
  bold_p()             # Bold significant p-values

# Print the table
table1
