library(tidyverse)
library(readxl)
library(janitor)
library(stringdist)
library(fuzzyjoin)
library(ggpubr)
library(rnaturalearth)

rm(list = ls())

# read the data and prepare ---
d_raw <- 
  read_excel('data/OIA24-0222 Appendix One.xlsx', n_max = 869) %>% 
  clean_names() %>% 
  separate(gps, into = c("lat", "lon"), sep = "\\s+", extra = "merge", fill = "right") %>%
  mutate(
    lat = readr::parse_number(lat),
    lon = readr::parse_number(lon)
  )


# get data with missing coords-------- 
missing_coords <- 
d_raw %>% 
  filter(is.na(lat)) %>% 
  distinct(environment_type, region, location, host_species) |>  
  arrange(environment_type, region, location, host_species) |> 
  write_csv('clean_data/missing_coords.csv')

# join missing coordinates manually added to the spreadsheet based on the location name and Google maps----
missing_coords_added <- read_csv("clean_data/missing_coords_added.csv") %>%
  select(environment_type, region, location, host_species, lat, lon) %>%
  distinct(environment_type, region, location, host_species, .keep_all = TRUE)

d <-
  d_raw %>%
  left_join(
    missing_coords_added,
    by = c("environment_type", "region", "location", "host_species"),
    relationship = "many-to-many"
  ) %>%
  mutate(
    lat = coalesce(lat.x, lat.y),
    lon = coalesce(lon.x, lon.y),
    .keep  = "unused",
    .after = location
  ) %>%
  separate_rows(
    organism_present_confirmed_id,
    sep = "\\s*;\\s*"
  ) |> 
  mutate(organism_present_confirmed_id = stringr::str_trim(organism_present_confirmed_id),
         year = lubridate::year(date)) %>%
  drop_na(organism_present_confirmed_id) %>%
  distinct(
    date,
    event_type,
    host_phylum,
    host_species,
    environment_type,
    region,
    location,
    lat,
    lon,
    organism_present_confirmed_id,
    year,
    .keep_all = TRUE
  )

write_csv(d,'clean_data/mpi_data_clean.csv')

# load NZ ,map------
nz <- 
  ne_countries(country = 'new zealand', scale = "large", returnclass = "sf") |> 
  select(geometry) |> 
  st_make_valid()

# read NZ regional council data -----
council <- 
  st_read('C:/Users/javiera/OneDrive - Cawthron/Stats/mapping/statsnz-regional-council-2022-generalised-SHP/regional-council-2022-generalised.shp') %>% 
  st_shift_longitude() |> 
  st_make_valid()

# Split council polygons into land (terrestrial) and marine components ----
terra_council <- council %>% st_intersection(nz) %>% st_shift_longitude()
marine_council <- council %>% st_difference(nz) %>% st_shift_longitude()

# match council names---
region_matching <-
  stringdist_join(
    tibble(region = unique(d$region)),
    tibble(region_match = unique(council$REGC2022_2)),
    by = c("region" = "region_match"),
    mode = "left",
    method = "jw",
    max_dist = 0.22
  ) %>%
  transmute(region, region_match = coalesce(region_match, region))

# Join matched region names back to main data ----
dd <- d %>%
  left_join(region_matching, by = "region") %>%
  mutate(region = coalesce(region_match, region)) %>%
  select(-region_match)

# Marine data by council -----
dd_marine <- 
dd %>% 
  filter(environment_type %in% c("Marine", "Estuarine")) %>% 
  group_by(region) %>% 
  summarise(events = n_distinct(host_species, date)) %>% 
  left_join(marine_council, ., by = c("REGC2022_2" = "region")) 

# freshwater data by council ----
dd_fw <- 
  dd %>% 
  filter(environment_type =="Freshwater") %>% 
  group_by(region) %>% 
  summarise(events = n_distinct(date, host_species, location)) %>% 
  left_join(terra_council, ., by = c("REGC2022_2" = "region")) 

merged_data <- bind_rows(
  Freshwater = dd_fw,
  Marine = dd_marine,
  .id = 'env') |> 
  mutate(events = replace_na(events, 0)) |> 
  st_write(
    "clean_data/merged_data.geojson",
    delete_dsn = TRUE
  )

# suspected organisms data -----------
susp_sp <-
  d %>%
  # mutate(organism_present_confirmed_id = gsub(";", "; ", organism_present_confirmed_id)) %>%
  # separate_rows(organism_present_confirmed_id, sep = "; ") %>%
  mutate(
    # organism_present_confirmed_id = str_trim(organism_present_confirmed_id),
    organism_present_confirmed_id = case_when(
      organism_present_confirmed_id == "Perkinsus olseni"           ~ "Perkinsus olseni",
      organism_present_confirmed_id == "Acrobacter sp."            ~ "Acrobacter sp.",
      organism_present_confirmed_id == "Strenotrophomonas rhizophila" ~ "Stenotrophomonas rhizophila",
      organism_present_confirmed_id == "Entervibrio sp."           ~ "Enterovibrio sp.",
      organism_present_confirmed_id == "Eunice sp"           ~ "Eunice sp.",
      organism_present_confirmed_id == "Vibrio harveyii"           ~ "Vibrio harveyi",
      str_detect(organism_present_confirmed_id, "^Vibrio")         ~ organism_present_confirmed_id,
      # keep all Vibrio as-is
      TRUE                                                         ~ organism_present_confirmed_id
    )
  )


write_csv(susp_sp, 'clean_data/suspected_pathogens.csv')


# ===================================================================
# End of script
# ===================================================================