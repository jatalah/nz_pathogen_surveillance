library(tidyverse)
library(skimr)
library(ggpubr)
theme_set(theme_minimal(base_size = 10))
# 1 read data -------------------
susp_sp_taxo <- read_csv('clean_data/suspected_pathogens_taxo.csv')

# Plot of cumulative pathogens----------------
cumm_plot <- 
susp_sp_taxo |> 
  arrange(date) |> 
  group_by(environment_type) |> 
  mutate(
    cumulative_pathogens = cumsum(!duplicated(organism_present_confirmed_id))
  ) |> 
  ggplot(aes(x = date, y = cumulative_pathogens, colour = environment_type)) +
  geom_line() +
  labs(
    x = "Date",
    y = "Cumulative number of pathogens",
    colour = "Environment type"
  ) +
  labs(color = NULL) +
  theme(legend.position = c(.2,.8))

cumm_plot

# pathogen distribution bar plot----
path_dist <-
  susp_sp_taxo %>%
  distinct(environment_type, family, organism_present_confirmed_id, .keep_all = FALSE) %>%
  count(environment_type, family, name = "n") %>%
  group_by(environment_type) %>%
  mutate(percent = n / sum(n)) %>%
  ungroup() %>%
  ggplot(aes(
    x = fct_reorder(family, percent, .fun = max),
    y = percent * 100,
    fill = environment_type
  )) +
  geom_col(position = position_dodge(width = 0.8), colour = "gray40", width = 0.75) +
  coord_flip() +
  labs(x = NULL, y = "Relative prevalence (%)", fill = NULL) +
  theme(
    axis.text.y = element_text(face = "italic"),
    legend.key.size = unit(0.4, "cm"),
    legend.position = c(.6,.2),
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  ) +
  guides(fill = guide_legend(nrow = 1))


path_dist

ggarrange(cumm_plot, path_dist, 
          ncol = 2, nrow = 1,
          labels = c("A", "B"))

ggsave(filename = 'figures/pathogen_trends_plot.png',
       width = 7,
       height = 3.5)

# Explore pathogen distribution------------

# 100 distinct organism----
susp_sp_taxo %>% 
  distinct(kingdom, organism_present_confirmed_id) |> 
  count(kingdom) %>% 
  mutate(prop= n/100)

susp_sp_taxo |> 
  filter(kingdom =="Bacteria") %>% 
  distinct(organism_present_confirmed_id, .keep_all = T) |> 
  janitor::tabyl(family) %>% 
  arrange(-n)


susp_sp_taxo |> 
  filter(kingdom =="Bacteria") %>% 
  janitor::tabyl(family) %>% 
  arrange(-n)


susp_sp_taxo |> 
  filter(family =="Vibrionaceae") %>% 
  distinct(organism_present_confirmed_id, .keep_all = T) |> 
  janitor::tabyl(genus) %>% 
  arrange(-n)


susp_sp_taxo |> 
  filter(genus =="Vibrio") |> 
  # distinct(organism_present_confirmed_id, .keep_all = T) |> 
  janitor::tabyl(organism_present_confirmed_id) |> 
  arrange(-n) |> 
  as_tibble()

# ===================================================================
# End of script
# ===================================================================
