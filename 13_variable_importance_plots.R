library(tidyverse)
rm(list = ls())
source('variable_name_converter.R')
theme_set(theme_minimal(base_size = 10))

current_res_dat <- read_csv('outputs/sdm_results_current.csv') 

contribution_data <- current_res_dat %>%
  filter(str_detect(variable, "contribution")) |> 
  mutate(clean_variable = clean_var_names(variable))

# Create a bar plot of the percent contribution of each variable
ggplot(contribution_data, aes(x = species, y = V1, fill = clean_variable)) +
  geom_bar(stat = "identity", position = "stack", alpha = .8) +
  coord_flip() +
  theme_minimal() +
  labs(
    x = NULL,
    y = "Percent Contribution",
    fill = "Variable"
  ) +
  theme(
    axis.text.y = element_text(size = 10, face = "italic"),
    legend.position = "right"
  ) +
  scale_fill_viridis_d(option = 'D', end = 0.95) 



imp_data <- current_res_dat %>%
  filter(str_detect(variable, "importance")) |> 
  mutate(clean_variable = clean_var_names(variable))

# Figure 4 Bar plot of the percent contribution of each variable----------------
ggplot(imp_data, aes(x = species, y = V1, fill = clean_variable)) +
  geom_bar(stat = "identity", position = "stack", alpha = .9) +
  coord_flip() +
  labs(
    x = NULL,
    y = "Importance (%)",
    fill = NULL
  ) +
  theme(
    axis.text.y = element_text(face = "italic"),
    legend.position = "right",
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()

  ) +
  scale_fill_viridis_d(option = 'G', begin = .2) 

# Save the plot
ggsave(
  "figures/variable_importance.png",
  width = 5,
  height = 3,
  dpi = 300,
  bg = "white"
)  

# ===================================================================
# End of script
# ===================================================================