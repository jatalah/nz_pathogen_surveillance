# Load required libraries
library(tidyverse)

# Define a function to extract and save results and thresholds
process_sdm <- function(sdm_data) {
  res_sdm <- 
    sdm_data %>% 
    dplyr::select(species, res) %>%
    unnest(cols = res)
  
  # Save full results
  write_csv(res_sdm, "outputs/sdm_results_current.csv")
  
  # Extract and save thresholds
  res_sdm %>% 
    filter(variable == "Maximum.training.sensitivity.plus.specificity.Cloglog.threshold") %>% 
    dplyr::select(species, V1) %>% 
    write_csv("outputs/thresholds_current.csv")
}

# Read in the SDM output for the current scenario
sdms_current <- read_rds("outputs/sdms_current.rds")

# Run the processing function for the current scenario
process_sdm(sdms_current)

# Define the current scenario in a list for HTML output
sdm_list <- list(current = sdms_current)

# Create base output directory for HTML files
dir.create("outputs/html", recursive = TRUE, showWarnings = FALSE)

# Loop over the current dataset
walk2(sdm_list, names(sdm_list), function(sdm_df, scenario) {
  walk2(sdm_df$maxent_models, sdm_df$species, ~ {
    html_path <- .x@html
    species_clean <- str_replace_all(.y, "\\s+", "_") |> str_remove_all("[^A-Za-z0-9_]")
    
    src_dir <- dirname(html_path)
    dest_dir <- file.path("outputs/html", scenario, species_clean)
    
    dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
    file.copy(from = list.files(src_dir, full.names = TRUE),
              to = dest_dir,
              overwrite = TRUE,
              recursive = TRUE)
  })
})

# Get results table for the current scenario
sdms_current %>% 
  dplyr::select(species, res) %>%
  unnest(cols = res) %>% 
  write_csv('outputs/sdm_results_current.csv')



