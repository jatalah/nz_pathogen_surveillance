library(tidyverse)

# Load results
results_df <- read_csv("outputs/sdm_results_current.csv")

# Clean and pivot if necessary
results_clean <- results_df %>%
  pivot_wider(names_from = variable, values_from = V1) 

# Plot Test AUC (renamed for clarity)
ggplot(results_clean, aes(x = reorder(species, Training.AUC), y = Training.AUC)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  theme_minimal() +
  labs(x = "Species", y = "Training AUC", title = "MaxEnt Model Performance (Training AUC)") +
  geom_text(aes(label = round(Training.AUC, 3)), hjust = -0.1, size = 3.5) +
  ylim(0, 1)

# Plot Omission Rate at 10th percentile
ggplot(
  results_clean,
  aes(
    x = reorder(species, X10.percentile.training.presence.training.omission),
    y = X10.percentile.training.presence.training.omission
  )
) +
  geom_col() +
  coord_flip() +
  theme_minimal() +
  labs(x = "Species", y = "Omission Rate (10%)") +
  geom_text(aes(
    label = round(X10.percentile.training.presence.training.omission, 3)
  ), hjust = -0.1, size = 3.5) 


# This metric reflects the proportion of training presence points that fall below the suitability threshold defined by the 10th percentile of training presence values. Lower values indicate better model performance. A value close to 0 means the model is successfully predicting almost all training presences as suitable. A value around 0.1 is expected, as the threshold is set to omit 10% of training presences by design. Higher values may signal poor model fit or overfitting.

 # | Value      | Interpretation                                                        |
  # |------------|------------------------------------------------------------------------|
  # | ~0.10      | Acceptable — expected given the threshold rule                        |
  # | < 0.10     | Very good — model fits the training data better than expected         |
  # | > 0.10     | Overfitting or poor generalisation — too many training presences omitted |


library(tidyverse)

# Load results
results_df <- read_csv("outputs/sdm_results_current.csv")

# Clean and pivot if necessary
results_clean <- results_df %>%
  pivot_wider(names_from = variable, values_from = V1) 

# Reshape the data for plotting (long format for faceting)
results_long <- 
  results_clean %>%
  pivot_longer(cols = c("Training.AUC", "X10.percentile.training.presence.training.omission"), 
               names_to = "Metric", values_to = "Value") |>
  mutate(Metric = recode(Metric,
                         "Training.AUC" = "Training AUC",
                         "X10.percentile.training.presence.training.omission" = "Omission Rate (10%)"))


library(viridis)
# Plot Training AUC and Omission Rate (faceted)
ggplot(results_long, aes(x = reorder(species, Value), y = Value, fill = fct_rev(Metric))) +
  geom_col() +
  coord_flip() +
  theme_minimal(base_size = 8) +
  labs(x = NULL, y = NULL, fill = NULL) +
  geom_text(aes(label = round(Value, 3)), hjust = -0.1, size = 2.5) +
  theme(axis.text.y = element_text( face = "italic"), legend.position = "bottom") 


# Save the plot
ggsave("figures/performance_metrics.png", 
       width = 3, height = 4, dpi = 300, bg = "white")  
