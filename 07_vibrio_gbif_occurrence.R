rm(list = ls())
library(tidyverse)
library(rgbif)
library(ggpubr)
library(robis)
library(obistools)
library(conflicted)

conflict_prefer("filter", "dplyr")
conflict_prefer("select", "dplyr")

# read vibrio spp list-----
vibrio_spp <- 
  read_csv('clean_data/vibrio_spp.csv') |> 
  add_row(canonicalname = "Vibrio penaeicida")

# get occurrence records with a maximum of 5000
vibrio_occ <-
  vibrio_spp %>%
  mutate(
    occ_gbif = map(canonicalname, ~ occ_search(
      scientificName = .x, 
      limit = 5e3,
      hasCoordinate = T
    ))) %>% 
  mutate(occ_data = map(occ_gbif, ~.x$data)) 

write_rds(vibrio_occ, 'clean_data/gbif_occurrence_vibrio.RDS')
# vibrio_occ <- read_rds('clean_data/gbif_occurrence_vibrio.RDS')

# clean records----
coord_cleaner <- 
  function(data) {
    data %>% 
      filter(!is.na(decimalLongitude)) %>%
      filter(!is.na(decimalLatitude)) %>%
      filter(decimalLatitude> -80 & decimalLatitude<80) %>% 
      filter(year >= 1900) %>% 
      filter(!decimalLatitude == 0 |!decimalLongitude == 0)
      # distinct(decimalLongitude,
      #          decimalLatitude,
      #          speciesKey,
      #          datasetKey,
      #          .keep_all = TRUE) %>% 
  
  }

# Get number of occurrence records for each species---
occ_n <-
  vibrio_occ %>% 
  mutate(n = map(occ_data, ~sum(!is.na(.x$decimalLongitude)))) %>% 
  select(canonicalname, n) %>% 
  unnest(n) %>% 
  filter(n>0)

# remove records on land -----
vibrio_occ_clean <- 
  vibrio_occ %>%
  filter(canonicalname %in% occ_n$canonicalname) %>% 
  mutate(clean_occ = map(occ_data, ~coord_cleaner(data = .x))) %>%  
  mutate(on_land = map(clean_occ, ~check_onland(.x, buffer = 25)),
         clean_occ_sea = map2(.x = on_land, .y = clean_occ, ~anti_join(.y, .x, by = 'key')))

# check data ---
# raw occ data ---
vibrio_occ_clean %>% 
select(clean_occ_sea) %>% 
  unnest(cols = clean_occ_sea)

# on land records----
vibrio_occ_clean %>% 
  select(on_land) %>% 
  unnest(cols = on_land) 

# clean sea occ----
occ_clean_df <- 
vibrio_occ_clean %>% 
  select(clean_occ_sea) %>% 
  unnest(cols = clean_occ_sea) |> 
  add_row(species = "Vibrio penaeicida", decimalLatitude = -41.383254, decimalLongitude = 174.239344) # Add Leo's records

# merge MPI records---
all_occ <- 
bind_rows(read_csv('clean_data/vibrio_mpi_occ.csv'), 
          occ_clean_df) %>% 
  drop_na(decimalLatitude, decimalLongitude) %>% 
  group_by(species) %>%
  filter(n() > 30) %>%
  ungroup() %>% 
  write_csv('clean_data/all_vibrio_occ.csv')

# check coords max and min ----
all_occ %>% 
  summarise(across(c(decimalLatitude, decimalLongitude), list(min = min, max = max)))

# plot occurrence maps------
ggplot(all_occ) +
  geom_polygon(data = map_data("world"),
               aes(x = long, y = lat, group = group),
               fill = "#dddddd") +
  geom_point(
    aes(x = decimalLongitude, y = decimalLatitude),
    color = "#cc3300",
    size = .7
  ) +
  facet_wrap(~species) +
  coord_fixed() +
  theme_void() 


ggsave(
  last_plot(),
  filename = 'figures/occ_plots_vibrio.png',
  device = 'png',
  width = 12,
  height = 6
)
# ===================================================================
# End of script
# ===================================================================