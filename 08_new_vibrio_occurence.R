library(tidyverse)
library(rgbif)

# species added on top of the ones in the MPI dataset  ----------------
species_list <- c(
  "Vibrio cortegadensis",
  "Vibrio gallaecicus",
  "Vibrio hannami",
  "Vibrio kanaloae",
  "Vibrio penaeicida",
  "Vibrio scophthalmi"
)

# Get occurrence records from GBIF-----------------
occ_gbif <- 
  tibble(canonicalname = species_list) %>%
  mutate(occ_data = map(canonicalname, ~ occ_search(
    scientificName = .x,
    limit = 5000,
    hasCoordinate = TRUE
  )))


# If you want to extract just the data frame part (rather than the full gbif response):
occ_gbif <- 
  occ_gbif %>%
  mutate(data = map(occ_data, "data"))

# Optional: unnest all results into a single data frame



occ_gbif_all <- 
  occ_gbif %>%
  select(canonicalname, data) %>%
  unnest(data) |> 
  write_csv('clean_data/gbif_occurrence_new_vibrio.csv')


# just get Vibrio penaeicida---
vibrio_penaeicida <- read_csv('clean_data/gbif_occurrence_new_vibrio.csv') |> 
  filter(canonicalname == "Vibrio penaeicida") |> 
  add_row(canonicalname = "Vibrio penaeicida", decimalLatitude = -41.383254, decimalLongitude = 174.239344) |>  # Add Leo's records
  filter(!is.na(decimalLongitude)) %>%
  filter(!is.na(decimalLatitude)) %>%
  filter(decimalLatitude> -80 & decimalLatitude<80) %>% 
  filter(year >= 1900) %>% 
  filter(!decimalLatitude == 0 |!decimalLongitude == 0)



ggplot(vibrio_penaeicida) +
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
