library(tidyverse)
library(stars)
library(ggpubr)
rm(list = ls())

source('nz_plot_func.R')
source('theme_javier.R')

suitability_summary <- read_csv('outputs/suitability_summary.csv') |> 
  select(species, scenario, prop)

sdms_current <- read_rds("outputs/sdms_current_results.rds")
sdms_2050    <- read_rds("outputs/sdms_2050_results_ssp3.rds")
sdms_2090    <- read_rds("outputs/sdms_2090_results_ssp3.rds")


# plots ----------------
sdms_plot_function <- function(sdms, model_scenario) {
  sdms %>%
    left_join(
      suitability_summary %>% filter(scenario == model_scenario),
      by = "species"
    ) %>%
    mutate(
      nz_pred_map = pmap(
        list(species, nz_pred_stars, prop),
        ~ nz_plot_func(data = ..2) +
          labs(subtitle = ..1) +
          annotate(
            "text",
            x = -Inf, y = Inf,
            label = paste0(round(..3, 1), "%"),
            hjust = -0.05, vjust = 1.1,
            size = 3
          ) 
      )
    )
}

sdms_current_plots <-
  sdms_plot_function(sdms = sdms_current, model_scenario = "current")

sdms_2050_plots <-
  sdms_plot_function(sdms = sdms_2050, model_scenario = "2050") 

sdms_2090_plots <-
  sdms_plot_function(sdms = sdms_2090, model_scenario = "2090") 


# Save prediction plots-------
current_nz_pred_map <- ggarrange(
  plotlist = sdms_current_plots$nz_pred_map,
  common.legend = T,
  legend = "bottom"
)

current_nz_pred_map

ggsave(current_nz_pred_map,
       filename = 'figures/vibrio_suitability_maps_current.png',
       bg = 'white',
       width = 7,
       height = 8)

ssp3_2050_nz_pred_map <- 
  ggarrange(plotlist = sdms_2050_plots$nz_pred_map, common.legend = T, legend = "bottom")  |>
  annotate_figure(top = text_grob(
    "SSP5 2050 habitat suitability predictions",
    face = "bold",
    size = 12
  ))

ggsave(ssp3_2050_nz_pred_map,
       filename = 'figures/vibrio_suitability_ssp3_2050.png',
       bg = 'white',
       width = 7,
       height = 8)

ssp3_2090_nz_pred_map <- ggarrange(
  plotlist = sdms_2090$nz_pred_map,
  common.legend = T,
  legend = "bottom"
) |>
  annotate_figure(top = text_grob(
    "SSP3 2090 habitat suitability predictions",
    face = "bold",
    size = 12
  ))

ggsave(ssp3_2090_nz_pred_map,
       filename = 'figures/vibrio_suitability_ssp3_2090.png',
       bg = 'white',
       width = 7,
       height = 8)


### END of script -----