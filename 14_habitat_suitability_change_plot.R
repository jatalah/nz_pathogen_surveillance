rm(list = ls())
library(tidyverse)
library(conflicted)
theme_set(theme_minimal(base_size = 10))
conflict_prefer("select", "dplyr")
conflict_prefer("filter", "dplyr")

# Read in the SDM outputs
sdms_current <- read_rds("outputs/sdms_current_results.rds")
sdms_2050 <- read_rds('outputs/sdms_2050_results_ssp3.rds')
sdms_2090 <- read_rds('outputs/sdms_2090_results_ssp3.rds')


process_sdm <- function(sdm) {
  sdm |> 
    mutate(threshold = map_dbl(res, ~ .x |> 
                                 filter(variable == "Maximum.training.sensitivity.plus.specificity.Cloglog.threshold") |> # more balanced but less conservative
                                 # filter(variable == "X10.percentile.training.presence.Cloglog.threshold") |>
                                 # filter(variable == "Maximum.training.sensitivity.plus.specificity.Logistic.threshold") |>
                                 # filter(variable == "X10.percentile.training.presence.Logistic.threshold") |>
                                 pull(V1))) |> 
    select(species, nz_pred_stars, threshold) |> 
    mutate(nz_pred_df = map(nz_pred_stars, ~ as_tibble(.x, rownames = "species"))) |> 
    unnest(nz_pred_df) |> 
    drop_na() |> 
    group_by(species) |> 
    mutate(Suitability = if_else(layer > threshold, "Yes", "No")) |> 
    count(species, Suitability) |> 
    pivot_wider(names_from = Suitability, values_from = n, values_fill = 0) |> 
    mutate(prop = Yes / (Yes + No) * 100) |> 
    ungroup()
}

# Apply to each SDM and add a scenario label
sdms <- list(
  current = sdms_current,
  `2050` = sdms_2050,
  `2090` = sdms_2090
)


# df of suitability_summary
suitability_summary <- imap_dfr(sdms, ~ 
                                  process_sdm(.x) |> 
                                  mutate(scenario = .y)
) |> 
  mutate(scenario = fct_relevel(scenario, c("current", "2050", "2090")))

write_csv(suitability_summary, 'outputs/suitability_summary.csv')

# Figure 5 changes in habitat suitability relative to current distribution------------------
baseline <- "current"

delta_df <- suitability_summary %>%
  filter(prop < 100) %>%  # optional
  group_by(species) %>%
  mutate(prop_current = prop[scenario == baseline][1]) %>%
  ungroup() %>%
  filter(scenario != baseline) %>%
  mutate(delta_prop = prop - prop_current)

# Order species by mean change (one value per species)
species_order <- delta_df %>%
  group_by(species) %>%
  summarise(mean_delta = mean(delta_prop, na.rm = TRUE), .groups = "drop") %>%
  arrange(mean_delta) %>%
  pull(species)

# Manually dodge y positions so segments and points match exactly
dodge_width <- 0.28  # tweak (0.20–0.35 usually looks good)

plot_df <- delta_df %>%
  mutate(
    species = factor(species, levels = species_order),
    scenario = fct_inorder(scenario),               # keep your existing scenario order
    y_base = as.numeric(species),
    n_sc = n_distinct(scenario),
    sc_id = as.numeric(scenario),
    y = y_base + (sc_id - (n_sc + 1) / 2) * dodge_width
  )

ggplot(plot_df, aes(x = delta_prop, y = y, colour = scenario)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_segment(aes(x = 0, xend = delta_prop, yend = y),
               linewidth = 1.1, alpha = 0.85) +
  geom_point(size = 3.2) +
  scale_y_continuous(
    breaks = seq_along(levels(plot_df$species)),
    labels = levels(plot_df$species),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  scale_colour_manual(values =  c("#20a7ad", "#85bb5b")) +
  labs(
    x = "Change in habitat suitability (%)",
    y = NULL,
    color = "Scenario"
  ) +
  theme(
    axis.text.y = element_text(face = "italic"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )


# Save the plot
ggsave("figures/habitat_suitability_change_plot.png", 
       width = 5, height = 3, dpi = 300, bg = "white")  

# “To take a precautionary approach to pathogen risk, we applied the 10th percentile training presence threshold to convert continuous MaxEnt outputs into binary risk maps. This method retains 90% of training presences and accounts for potential uncertainty in the occurrence data, reducing the risk of false negatives in pathogen distribution.”

