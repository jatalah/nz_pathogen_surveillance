library(tidyverse)
library(taxize)
rm(list = ls())

load('02_pathogen_taxonomy.RData')

susp_sp <-  read_csv('clean_data/suspected_pathogens.csv') 

# # MPI occurrence records----
# vibrio_mpi_occ <-
#   susp_sp %>%
#   filter(str_detect(organism_present_confirmed_id, "Vibrio")) %>%
#   rename(
#     decimalLatitude = lat,
#     decimalLongitude = lon,
#     species = organism_present_confirmed_id
#   ) %>% 
#   mutate(species = if_else(species == "Vibrio harveyii", "Vibrio harveyi", species)) %>% 
#   filter(species != "Vibrio sp.") %>% 
#   write_csv('clean_data/vibrio_mpi_occ.csv')

distinct_pathogens <- 
  susp_sp %>% 
  distinct(organism_present_confirmed_id) %>% 
  drop_na()

# 2. Taxonomical check -----------------
# sp_check <- 
#   map_df(
#     distinct_pathogens$organism_present_confirmed_id,
#     ~ gna_verifier(
#       .x,
#       data_source_ids = c(1, 9, 11, 12, 168),
#       best_match_only = T,
#       fields = "minimal",
#       canonical = T
#     )
#   )

# sp_check

gbif_id <- 
  get_gbifid_(distinct_pathogens$organism_present_confirmed_id,rows = 1) %>%
  bind_rows(.id = "species") %>% 
  as_tibble() 
  

# gbif_id_edited <- 
# gbif_id |> 
# filter(!(canonicalname == "Vibrio harveyi" & matchtype == "FUZZY")) |> 
#   mutate(
#     species = if_else(matchtype == "FUZZY", canonicalname, species)
#   )

# check unmatched taxa-----------
gna_verifier("Pilchard herpesvirus")
gna_verifier("Penicillium")
anti_join(distinct_pathogens, gbif_id, by = c("organism_present_confirmed_id" = "species"))


# save unique suspected pathogens timeseries with taxonomic info ---- 
susp_sp_taxo <- 
  left_join(susp_sp, gbif_id, by = c("organism_present_confirmed_id" = "species")) |> 
  drop_na(organism_present_confirmed_id) |> 
  distinct(date, organism_present_confirmed_id, host_species, lat, lon, environment_type, .keep_all = T) |> 
  select(-contains("key"), -note) |> 
  mutate(environment_type = fct_collapse(environment_type, Marine = c("Marine", "Estuarine"))) |> 
  mutate(kingdom = if_else(is.na(kingdom), "Viruses", kingdom)) |>
  mutate(
    kingdom = if_else(canonicalname == "Vibrio" & is.na(kingdom), "Bacteria", kingdom),
    phylum  = if_else(canonicalname == "Vibrio" & is.na(phylum), "Proteobacteria", phylum),
    class   = if_else(canonicalname == "Vibrio" & is.na(class), "Gammaproteobacteria", class),
    order   = if_else(canonicalname == "Vibrio" & is.na(order), "Enterobacterales", order),
    family  = if_else(canonicalname == "Vibrio" & is.na(family), "Vibrionaceae", family),
    order   = if_else(organism_present_confirmed_id == "Pilchard herpesvirus" & is.na(order), "Herpesvirales", order),
    phylum  = if_else(organism_present_confirmed_id == "Pilchard herpesvirus" & is.na(phylum), "Peploviricota", phylum), 
    family  = if_else(organism_present_confirmed_id == "Pilchard herpesvirus" & is.na(family), "Alloherpesviridae", family), 
    class  = if_else(organism_present_confirmed_id == "Pilchard herpesvirus" & is.na(class), "Herviviricetes", class), 
    scientificname  = if_else(organism_present_confirmed_id == "Penicillium", "Penicillium sp.", scientificname),
    canonicalname  = if_else(organism_present_confirmed_id == "Penicillium", "Penicillium", canonicalname),
    class  = if_else(organism_present_confirmed_id == "Penicillium sp." & is.na(class), "Eurotiomycetes", class),
    order  = if_else(organism_present_confirmed_id == "Penicillium sp." & is.na(order), "Eurotiales", order),
    family = if_else(organism_present_confirmed_id == "Penicillium sp.", "Trichocomaceae", family),
    genus  = if_else(organism_present_confirmed_id == "Penicillium sp.", "Penicillium", genus)
  ) |> 
  mutate(
    # Identify which rows need updating (HIGHERRANK and not exceptions)
    needs_update = matchtype == "HIGHERRANK" & 
      !organism_present_confirmed_id %in% c("Enterobacteriaceae bacterium", "Lysianassidae"),
    
    # Update genus, canonicalname, and scientificname together
    genus = if_else(
      needs_update,
      str_extract(organism_present_confirmed_id, "^[A-Z][a-z]+"),
      genus
    ),
    canonicalname = if_else(
      needs_update,
      genus,  # use the updated genus
      canonicalname
    ),
    scientificname = if_else(
      needs_update,
      genus,  # use the updated genus
      scientificname
    )
  ) %>%
  select(-needs_update) |> 
  write_csv('clean_data/suspected_pathogens_taxo.csv')

# Unique pathogens table---------
table_patho <- 
susp_sp_taxo |>
  distinct(
    organism_present_confirmed_id,
    # scientificname,
    # canonicalname,
    kingdom,
    phylum,
    class,
    order,
    family
  ) |>
  arrange(kingdom, phylum, class, order, family, organism_present_confirmed_id) %>%
  mutate(
    kingdom = if_else(kingdom == lag(kingdom), "", kingdom, missing = kingdom),
    
    phylum  = if_else(
      phylum == lag(phylum) & kingdom == "",
      "",
      phylum,
      missing = phylum
    ),
    
    class   = if_else(
      class == lag(class) & phylum == "",
      "",
      class,
      missing = class
    ),
    
    order   = if_else(
      order == lag(order) & class == "",
      "",
      order,
      missing = order
    ),
    
    family  = if_else(
      family == lag(family) & order == "",
      "",
      family,
      missing = family
    )) |> 
  rename(Taxa = organism_present_confirmed_id)

table_patho

write_excel_csv(table_patho, 'outputs/unique_suspected_pathogen_table.csv', na = '')


# Filter vibrio species ----
vibrio_spp <- 
  gbif_id %>% 
  filter(genus == "Vibrio") %>% 
  distinct(canonicalname) %>% 
  filter(canonicalname != "Vibrio") %>% 
  add_row(canonicalname = "Vibrio parahaemolyticus") %>% 
  add_row(canonicalname = "Vibrio vulnificus") %>% 
  add_row(canonicalname = "Vibrio cholerae") %>% 
  add_row(canonicalname = "Vibrio penaeicida") %>% 
  write_csv('clean_data/vibrio_spp.csv')

# ===================================================================
# End of script
# ===================================================================