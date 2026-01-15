# Define the path to your folders
base_dir <- "outputs/html/current"

# Get species folders
species_dirs <- list.dirs(base_dir, full.names = TRUE, recursive = FALSE)

# Function to read and plot all .dat files for a given species
plot_response_curves <- function(species_dir) {
  dat_files <- list.files(file.path(species_dir, "plots"), pattern = "\\.dat$", full.names = TRUE)
  
  if (length(dat_files) == 0) return(NULL)
  
  species_name <- basename(species_dir)
  
  # Read and combine all .dat files
  data <- 
    map_dfr(dat_files, ~ read_csv(.x, show_col_types = FALSE), .id = "file_id") |>
    mutate(predictor = tools::file_path_sans_ext(basename(dat_files[file_id %>% as.integer()])))
  
  p <- ggplot(data, aes(x = x, y = y)) +
    geom_line(color = "black") +
    facet_wrap(~ predictor, scales = "free_x") +
    theme_bw(base_size = 8) +
    labs(
      x = "Predictor value",
      y = "Suitability",
      title = glue::glue("Response curves for {species_name}")
    )
  
  # Save the plot with white background
  ggsave(
    filename = file.path("outputs/response_curves", paste0(species_name, "_response_curves.png")),
    plot = p,
    width = 10,
    height = 6,
    dpi = 300,
    bg = "white"
  )
}

# Create output folder
dir.create("outputs/response_curves", showWarnings = FALSE)

# Apply function to all species
walk(species_dirs, plot_response_curves)
