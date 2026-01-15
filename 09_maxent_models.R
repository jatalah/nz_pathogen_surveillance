rm(list = ls())
library(tidyverse)
library(raster)
library(dismo)  
library(stars)
library(sf)
library(ggpubr)
library(furrr)
library(conflicted)
plan(multisession)
conflict_prefer("select", "dplyr")
conflicts_prefer(dplyr::filter)

source('nz_plot_func.R')
source('theme_javier.R')
# load("maxent_models.RData")
occ_data <- 
  read_csv('clean_data/all_vibrio_occ.csv') %>% 
  group_by(species) %>%
  # filter(n() > 30) %>%
  nest()


# read climate layers and remove highly corrrelated ones (r>0.8)-----
climate_layers <- read_rds('clean_data/climate_layers_current.rds')|>
  dropLayer(c("baseline_po4_baseline_2000_2018_depthsurf",
              "baseline_o2_baseline_2000_2018_depthsurf",
              "baseline_no3_baseline_2000_2018_depthsurf"))


climate_layers_ssp5_2050 <- read_rds('clean_data/2050_ssp585_layers.rds') |>
  dropLayer(c("X2050_po4_ssp585_2020_2100_depthsurf",
              "X2050_o2_ssp585_2020_2100_depthsurf",
              "X2050_no3_ssp585_2020_2100_depthsurf"))

climate_layers_ssp5_2090 <- read_rds('clean_data/2090_ssp585_layers.rds') |>
  dropLayer(c("X2090_po4_ssp585_2020_2100_depthsurf",
              "X2090_o2_ssp585_2020_2100_depthsurf",
              "X2090_no3_ssp585_2020_2100_depthsurf"))


climate_layers_ssp3_2050 <- read_rds('clean_data/2050_ssp370_layers.rds') |>
  dropLayer(c("X2050_po4_ssp370_2020_2100_depthsurf",
              "X2050_o2_ssp370_2020_2100_depthsurf",
              "X2050_no3_ssp370_2020_2100_depthsurf"))

climate_layers_ssp3_2090 <- read_rds('clean_data/2090_ssp370_layers.rds') |>
  dropLayer(c("X2090_po4_ssp370_2020_2100_depthsurf",
              "X2090_o2_ssp370_2020_2100_depthsurf",
              "X2090_no3_ssp370_2020_2100_depthsurf"))


names(climate_layers_ssp5_2050) <- names(climate_layers)
names(climate_layers_ssp5_2090) <- names(climate_layers)
names(climate_layers_ssp3_2050) <- names(climate_layers)
names(climate_layers_ssp3_2090) <- names(climate_layers)


fit_maxent_models <- function(occ_data, climate_layers) {
  
  # Function to calculate model extent
  get_model_extent <- function(data) {
    extent(
      min(data$decimalLongitude, na.rm = TRUE) - 10,
      max(data$decimalLongitude, na.rm = TRUE) + 10,
      min(data$decimalLatitude, na.rm = TRUE) - 10,
      max(data$decimalLatitude, na.rm = TRUE) + 10
    )
  }
  
  # Fit MaxEnt models
  sdms <- 
    occ_data %>%
    mutate(
      model_extent = map(data, get_model_extent),
      
      croped_layers = map(model_extent, ~ crop(climate_layers, .x)),
      
      occu_df = map(
        data,
        ~ cbind.data.frame(.x$decimalLongitude, .x$decimalLatitude)
      ),
      
      maxent_models = map2(
        .x = occu_df,
        .y = croped_layers,
        ~ maxent(
          x = .y,
          p = .x,
          args = c(
            "responsecurves",
            "outputformat=cloglog",     # or "cloglog"
            "threads=3",                # or higher, depending on your system
            "writeplotdata",            # for plotting responses
            "removeduplicates=true",    # avoid duplicate presences
            "randomseed",               # for reproducibility
            "betamultiplier=2", 
            "linear=true",
            "quadratic=true",
            "product=false",
            "threshold=false",
            "hinge=false"
            )
        )
      )
    )
  
  return(sdms)
}

# Fit maxent models ------
sdms_current <- fit_maxent_models(occ_data, climate_layers)

# write_rds(sdms_current, 'outputs/sdms_current.rds')

sdms_current <- read_rds('outputs/sdms_current_results.rds')

# get models results and predictions-------------
nz_extent <-
  extent(
    165,
    179,
    -48,
    -34.00
  )

# Define the function to process SDMs results
bathy <- as(read_stars("env_layers/bathy_max.tif"), "Raster")

sdms_prediction_function <- function(sdms, climate_layers) {
  # Convert bathymetry to raster
  
  # Crop both climate and bathymetry to same extent
  nz_env <- crop(climate_layers, nz_extent)
  
  bathy_cropped <- crop(bathy, nz_extent)
  
  # Ensure same resolution and alignment
  bathy_aligned <- resample(bathy_cropped, nz_env[[1]], method = "bilinear")
  
  # DEBUG: Check bathymetry values
  cat("Bathymetry range:", range(values(bathy_aligned), na.rm = TRUE), "\n")
  
  # Create mask for shallow waters 
  bathy_mask <- bathy_aligned > -200  # 
  
  # Convert logical mask to 0/1 and set deep water to NA
  bathy_mask_numeric <- bathy_mask * 1
  bathy_mask_numeric[bathy_mask_numeric == 0] <- NA
  
  cat("Mask summary - shallow water cells:", sum(!is.na(values(bathy_mask_numeric))), "\n")
  
  # Apply mask to environmental layers - use inverse=TRUE to mask out deep areas
  nz_env_masked <- mask(nz_env, bathy_mask_numeric)
  
  sdms %>%
    select(species, maxent_models) %>%
    mutate(
      # Predict on masked environmental layers
      nz_pred_raw = map(maxent_models, ~ {
        cat("Predicting for species...\n")
        predict(.x, nz_env_masked)
      }),
      
      # Apply mask to predictions to ensure deep areas are NA
      nz_pred = map(nz_pred_raw, ~ mask(.x, bathy_mask_numeric)),
      
      # Convert to stars format
      nz_pred_stars = map(nz_pred, st_as_stars),
      
      # Extract model results
      res = map(maxent_models, ~ {
        if(class(.x) == "MaxEnt") {
          .x@results %>% as_tibble(rownames = "variable")
        } else {
          tibble(variable = "unknown", value = NA)
        }
      }),
    
    )
}


# get results -----
# Read in the SDM outputs
# sdms_current <- read_rds("outputs/sdms_current.rds")
# sdms_2050 <- read_rds("outputs/sdms_ssp5_2050")
# sdms_2090 <- read_rds("outputs/sdms_ssp5_2090")

sdms_current <-
  sdms_prediction_function(sdms = sdms_current, climate_layers = climate_layers) 

sdms_2050 <- sdms_prediction_function(sdms = sdms_current, 
                                                climate_layers = climate_layers_ssp3_2050)

sdms_2090 <- sdms_prediction_function(sdms = sdms_current, 
                                                climate_layers = climate_layers_ssp3_2090)

# save models-----
write_rds(sdms_current, 'outputs/sdms_current_results.rds')
write_rds(sdms_2050, 'outputs/sdms_2050_results_ssp3.rds')
write_rds(sdms_2090, 'outputs/sdms_2090_results_ssp3.rds')

### END of script -----