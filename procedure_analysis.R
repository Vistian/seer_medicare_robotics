# procedure_analysis.R

# Load necessary libraries if not loaded in the main script, or assume they are.
library(dplyr)
library(survival)
library(broom)

run_procedure_level_analysis <- function(prostate_df, filtered_adverse_df, reference_date) {
  
  # Get a list of all unique procedures from the filtered_adverse dataframe
  unique_procedures <- unique(filtered_adverse_df$adverse_event_procedure)
  
  # A fixed reference date for non-censored subjects without adverse events
  # This should be the same as in your main script.
  no_event_reference_date <- as.Date("2019-12-31")
  
  # Initialize an empty list to store results for each procedure
  results_list <- list()
  
  # Loop through each unique procedure
  for (procedure in unique_procedures) {
    
    # Create a unique variable name for the procedure to avoid spaces/special characters
    varname <- gsub("[^A-Za-z0-9]", "_", procedure)
    
    # --- Step 1: Create the event outcome for this specific procedure ---
    # This re-uses the logic from your `process_adverse_events` function
    
    procedure_events <- filtered_adverse_df %>%
      filter(adverse_event_procedure == procedure) %>%
      group_by(patient_id) %>%
      summarise(
        event_date = min(adverse_event_date, na.rm = TRUE),
        .groups = 'drop'
      )
    
    # Add event data to a temporary copy of the prostate dataframe
    temp_prostate <- left_join(prostate_df, procedure_events, by = "patient_id")
    
    temp_prostate <- temp_prostate %>%
      mutate(
        event_indicator = ifelse(!is.na(event_date), 1, 0),
        survival_time = ifelse(
          event_indicator == 1,
          as.integer(event_date - treatment_date),
          ifelse(!is.na(earliest_censored_date),
                 as.integer(earliest_censored_date - treatment_date),
                 as.integer(reference_date - treatment_date))
        ),
        survival_time_years = survival_time / 365.25
      )
    
    # --- Step 2: Check for sufficient events and run the Cox model ---
    
    # Check if there are enough events in both groups to run a model
    # A common rule of thumb is at least 5-10 events per group. Let's use 5.
    event_counts <- temp_prostate %>%
      filter(event_indicator == 1) %>%
      group_by(robot_assisted_rp) %>%
      summarise(n = n(), .groups = 'drop')
    
    total_events <- sum(temp_prostate$event_indicator)
    
    hr_text <- "NA"
    p_value_text <- "NA"
    
    # We need at least 10 total events and events in both groups to attempt a model
    if (total_events >= 10 && nrow(event_counts) == 2) {
      
      # Full model for procedures with sufficient events
      # This model should be identical to the one in your main script for consistency
      cox_model_procedure <- tryCatch({
        coxph(Surv(survival_time_years, event_indicator) ~ 
                robot_assisted_rp + 
                treatment_group + 
                age_at_treatment + 
                race_recode + 
                household_income_quartile + 
                year_of_treatment + 
                tstage + 
                grade + 
                baseline_adverse_event +
                Charlson_category, 
              data = temp_prostate)
      }, error = function(e) { NULL })
      
      if (!is.null(cox_model_procedure)) {
        model_summary <- broom::tidy(cox_model_procedure, conf.int = TRUE, exponentiate = TRUE) %>%
          filter(term == "robot_assisted_rpRobotic RP")
        
        if (nrow(model_summary) > 0) {
          hr_text <- paste0(round(model_summary$estimate, 2), " (", 
                            round(model_summary$conf.low, 2), "-", 
                            round(model_summary$conf.high, 2), ")")
          p_value_text <- ifelse(model_summary$p.value < 0.001, "<0.001", as.character(round(model_summary$p.value, 3)))
        }
      }
    } else {
      # Not enough events to model
      hr_text <- "Too Few Events"
      p_value_text <- "NA"
    }
    
    # --- Step 3: Calculate incidence rates ---
    
    incidence_rates <- temp_prostate %>%
      group_by(robot_assisted_rp) %>%
      summarise(
        event_count = sum(event_indicator),
        total_patients = n(),
        incidence = round(100 * (event_count / total_patients), 1)
      ) %>%
      select(robot_assisted_rp, incidence)
    
    non_robotic_rate <- incidence_rates$incidence[incidence_rates$robot_assisted_rp == "Non-Robotic RP"]
    robotic_rate <- incidence_rates$incidence[incidence_rates$robot_assisted_rp == "Robotic RP"]
    
    # --- Step 4: Store the results ---
    
    results_list[[procedure]] <- data.frame(
      Procedure = procedure,
      `Non-Robotic (%)` = if(length(non_robotic_rate) > 0) non_robotic_rate else 0,
      `Robotic (%)` = if(length(robotic_rate) > 0) robotic_rate else 0,
      `Adjusted HR (95% CI)` = hr_text,
      `p-value` = p_value_text,
      check.names = FALSE
    )
  }
  
  # Combine all results into a single dataframe
  final_table <- do.call(rbind, results_list)
  rownames(final_table) <- NULL
  
  return(final_table)
}