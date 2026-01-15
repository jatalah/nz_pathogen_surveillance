library(tidyverse)
library(sf)
library(ggpubr)

# read data-----------
merged_data <- st_read('clean_data/merged_data.geojson') |> 
  mutate(
    events_bin = cut(
      events,
      breaks = c(-Inf, 0, 2, 4, 9, 19, Inf),
      labels = c("0", "1–2", "3–4", "5–9", "10–19", "≥20")
    )
  )

# read clean data-----------
d <-  read_csv('clean_data/mpi_data_clean.csv')

# map of events per environment type------------
maps_events_env <-
  ggplot(merged_data) +
  geom_sf(aes(fill = events_bin)) +
  theme_void(base_size = 10) +
  theme(
    legend.position = "bottom",
    legend.key.size = unit(0.3, "cm"),
  ) +
  scale_fill_brewer(
    palette = "Reds",
    guide = guide_legend(
      nrow = 1,
      byrow = TRUE
    )
  ) +
  facet_wrap(~ fct_rev(env))+
  labs(fill = 'No. of cases')

maps_events_env

# time series investigations---------
events_timeseries <- 
  d %>%
  distinct(date, year, host_species, lat, lon) %>% 
  group_by(year) %>%
  count() %>% 
  ggplot(aes(year, n)) +
  geom_point(alpha = .5, size = 2.5) +
  geom_path() +
  # geom_smooth(alpha = .2, se = F) +
  scale_x_continuous(breaks = seq(2012,2024,2)) +
  labs(x = NULL, y = "Cases") +
  theme_minimal(base_size = 10)

events_timeseries


# Figure 1---------------
ggarrange(
  maps_events_env,
  events_timeseries,
  ncol = 1, nrow = 2,
  labels = c("A", "B"),
  legend = "bottom",
  heights =  c(0.7, 0.3)
)

ggsave(last_plot(),
       filename = 'figures/figure_maps_and_events_timeserie.png',
       width = 4,
       height = 4.5,
       bg = 'white')

# Explore event data-----


events_d <- d |> 
  distinct(date, year, host_species, host_phylum, lat, lon, environment_type)

d |>
  distinct(date, year, event_type, host_species, host_phylum, lat, lon, environment_type) |> 
  count(event_type)

events_d |> 
  group_by(host_species) |> 
  count() |> 
  summary()


events_d |> 
  distinct(host_species, host_phylum) |>
    count(host_phylum)

events_d |> 
  count(environment_type)

# events per env. type ------------
d %>%
  distinct(host_species, date, year, environment_type) %>% 
  group_by(environment_type) %>%
  count()

# events per host ------------
d %>% 
  distinct(host_phylum, host_species, date, year) %>% 
  count(host_phylum)

d %>% 
  distinct(host_species, host_phylum) %>%  
  count(host_species)


# ===================================================================
# End of script
# ===================================================================
