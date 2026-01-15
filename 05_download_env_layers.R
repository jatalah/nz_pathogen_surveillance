# Bioracle Climate Data Processing Script
# This script downloads, processes and saves oceanographic variables 
# for baseline and future climate scenarios

# Clear environment and load required libraries ----
rm(list = ls())

library(biooracler)
library(stars)
library(sf)
library(tidyverse)
library(raster)
library(furrr)
library(conflicted)
# Set up parallel processing
plan(multisession)
conflict_prefer("filter", "dplyr")
conflict_prefer("select", "dplyr")

# Define utility functions ----

#' Get layer names for a specific climate scenario
#' @param ssp Climate scenario string pattern to filter (e.g., 'baseline', 'ssp585')
#' @return A tibble with dataset IDs and variable names
get_layers_name_func <- function(ssp) {
  list_layers() %>%
    filter(
      str_detect(dataset_id, ssp) &
        str_detect(dataset_id, "depthsurf") &
        str_detect(dataset_id, "chl|o2|thetao|so|sws|po4|no3|mlots|ph_")
    ) %>%
    mutate(
      var = map(dataset_id, ~ info_layer(dataset_id = .x)),
      var_name = map(var, ~ .x$variables)
    ) %>%
    select(dataset_id, title, var_name) %>%
    unnest(cols = var_name) %>%
    filter(variable_name %in% c(
      "kdpar_mean_mean",
      "chl_mean",
      "o2_ltmin",
      "thetao_mean",
      "so_range",
      "sws_mean",
      "po4_mean",
      "no3_mean",
      "mlotst_mean",
      "ph_ltmin"
    )) %>%
    select(dataset_id, title, variable_name)
}

# Get layers names --
baseline_layers_names <- get_layers_name_func(ssp = 'baseline')
ssp5_layers_names <- get_layers_name_func(ssp = 'ssp585')
ssp3_layers_names <- get_layers_name_func(ssp = 'ssp370')


#' Define geographic and temporal constraints for data download
#' @param time Vector of start and end time strings
#' @param lat Vector of min and max latitude values
#' @param lon Vector of min and max longitude values
#' @return A named list of constraints
define_constraints <- function(time, lat = c(-60, 81), lon = c(-179.975, 179.975)) {
  list(time = time, latitude = lat, longitude = lon)
}

baseline_constraints <- define_constraints(c('2000-01-01T00:00:00Z', '2000-01-01T00:00:00Z'))
constraints_2050 <- define_constraints(c('2050-01-01T00:00:00Z', '2050-01-01T00:00:00Z'))
constraints_2090 <- define_constraints(c('2090-01-01T00:00:00Z', '2090-01-01T00:00:00Z'))


#' Download and process raster data
#' @param layers_names Tibble with dataset_id and variable_name columns
#' @param constraints List of constraints for data download
#' @return A tibble with the original columns plus raster_layer and stars_layers
download_and_process_rasters <- function(layers_names, constraints) {
  layers_names %>%
    mutate(
      raster_layer = map2(
        .x = dataset_id,
        .y = variable_name,
        ~ download_layers(dataset_id = .x, variables = .y, constraints = constraints)
      ),
      stars_layers = map(raster_layer, st_as_stars),
      stars_layers = map2(
        .x = stars_layers,
        .y = variable_name,
        ~ .x %>% rename(.y = 1)
      )
    )
}

# Use the function for each scenario
# Baseline rasters
baseline_rasters <- download_and_process_rasters(
  layers_names = baseline_layers_names,
  constraints = baseline_constraints
)

# 2050 SSP5 rasters
ssp5_2050_rasters <- download_and_process_rasters(
  layers_names = ssp5_layers_names,
  constraints = constraints_2050
)

ssp3_2050_rasters <- download_and_process_rasters(
  layers_names = ssp3_layers_names,
  constraints = constraints_2050
)

# 2090 SSP5 rasters (using future_map2 for parallel processing)
ssp5_2090_rasters <- download_and_process_rasters(
  layers_names = ssp5_layers_names,
  constraints = constraints_2090
) 

ssp3_2090_rasters <- download_and_process_rasters(
  layers_names = ssp3_layers_names,
  constraints = constraints_2090
) 


# download bathymetry layer ---------
info_layer(dataset_id = "terrain_characteristics")
bathy_time <- c('1970-01-01T00:00:00Z', '1970-01-01T00:00:00Z')
latitude = c(-60, 81)
longitude = c(-179.975, 179.975)
bathy_constraints <-  list(bathy_time, latitude, longitude)
names(bathy_constraints) <-  c("time", "latitude", "longitude")

# bathy <- read_ncdf('env_layers/terrain_characteristics_6d78_4f59_9e1f_U1719980504552.nc')
bathy <- download_layers(dataset_id = "terrain_characteristics",
                         variables = 'bathymetry_max',
                         constraints = bathy_constraints)

write_stars(st_as_stars(bathy) %>%
              rename('depth' = 1),
            "env_layers/bathy_max.tif")

# bathy <- read_stars("env_layers/bathy_max.tif")

# Define a function to write stars object to a TIFF file-------------------
write_stars_to_tiff <-
  function(stars_layer, filename) {
  write_stars(stars_layer, filename)
}

# Use purrr::map2 to iterate over stars_layers and file_paths
map2(
  baseline_rasters$stars_layers,
  paste0("env_layers/", "baseline_", baseline_rasters$dataset_id, ".tif"),
  write_stars_to_tiff
)

map2(
  ssp5_2050_rasters$stars_layers,
  paste0("env_layers/","2050_", ssp5_2050_rasters$dataset_id, ".tif"),
  write_stars_to_tiff
)

map2(
  ssp5_2090_rasters$stars_layers,
  paste0("env_layers/", "2090_", ssp5_2090_rasters$dataset_id, ".tif"),
  write_stars_to_tiff
)

map2(
  ssp3_2050_rasters$stars_layers,
  paste0("env_layers/","2050_", ssp3_2050_rasters$dataset_id, ".tif"),
  write_stars_to_tiff
)

map2(
  ssp3_2090_rasters$stars_layers,
  paste0("env_layers/", "2090_", ssp3_2090_rasters$dataset_id, ".tif"),
  write_stars_to_tiff
)


# Read TIFF files and stack all RasterLayers into ---
baseline_stacked_layers <- 
  map(list.files("env_layers", pattern = "baseline.*\\.tif$", full.names = TRUE), raster) %>% 
  stack() %>%
  # Read the bathymetry layer
  {stack(., raster("env_layers/bathy_max.tif"))} %>%
  write_rds('clean_data/climate_layers_current.rds')


ssp5_stacked_layers_2050 <- 
  map(list.files("env_layers", pattern = "2050_.*ssp585.*\\.tif$", full.names = TRUE), raster) %>% 
  stack() %>%
  # Read the bathymetry layer and add it to the stack
  {stack(., raster("env_layers/bathy_max.tif"))} %>% 
  write_rds('clean_data/2050_ssp585_layers.rds')

# For 2090 SSP5 scenario
ssp5_stacked_layers_2090 <- 
  map(list.files("env_layers", pattern = "2090_.*ssp585.*\\.tif$", full.names = TRUE), raster) %>% 
  stack() %>%
  # Read the bathymetry layer and add it to the stack
  {stack(., raster("env_layers/bathy_max.tif"))} %>% 
  write_rds('clean_data/2090_ssp585_layers.rds')

# For 2050 SSP3 scenario
ssp3_stacked_layers_2050 <- 
  map(list.files("env_layers", pattern = "2050_.*ssp370.*\\.tif$", full.names = TRUE), raster) %>% 
  stack() %>%
  {stack(., raster("env_layers/bathy_max.tif"))} %>%
  write_rds('clean_data/2050_ssp370_layers.rds')

# For 2090 SSP3 scenario
ssp3_stacked_layers_2090 <- 
  map(list.files("env_layers", pattern = "2090_.*ssp370.*\\.tif$", full.names = TRUE), raster) %>% 
  stack() %>%
  {stack(., raster("env_layers/bathy_max.tif"))} %>%
  write_rds('clean_data/2090_ssp370_layers.rds')


# ===================================================================
# End of script
# ===================================================================