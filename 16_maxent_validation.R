# Repeated random holdout validation for MPI Vibrio MaxEnt models.
# Run this script separately; it does not source or overwrite existing scripts.
# Requires dismo (including maxent.jar and Java), raster, readr and dplyr.
# Outputs are written to a new, uniquely named folder under MPI/outputs.
# This script has not yet been executed against the local modelling data.

project_dir <- paste0(
  "C:/Users/javiera/Cawthron/",
  "Emerging Aquatic Diseases (MBIE) - 1.1.2 Predict aquatic disease emergence/",
  "data_analyses_EAD/MPI"
)

required_packages <- c("dismo", "raster", "readr", "dplyr")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install required packages: ", paste(missing_packages, collapse = ", "))
}

# Use the same predictor exclusions as 09_maxent_models.R.
climate_layers <- readRDS(file.path(
  project_dir, "clean_data/climate_layers_current.rds"
))
excluded_layers <- c(
  "baseline_po4_baseline_2000_2018_depthsurf",
  "baseline_o2_baseline_2000_2018_depthsurf",
  "baseline_no3_baseline_2000_2018_depthsurf"
)
if (!all(excluded_layers %in% names(climate_layers))) {
  stop("Predictor names differ from the expected baseline; review exclusions.")
}
climate_layers <- raster::dropLayer(climate_layers, excluded_layers)

validate_maxent <- function(climate_layers, project_dir,
                            repetitions = 10L, seed = 2026L) {
  stopifnot(repetitions >= 2L)
  if (!isTRUE(dismo::maxent())) stop("MaxEnt is unavailable; check maxent.jar/Java.")

  occurrences <- readr::read_csv(
    file.path(project_dir, "clean_data/all_vibrio_occ.csv"),
    show_col_types = FALSE
  )
  stopifnot(all(c("species", "decimalLongitude", "decimalLatitude") %in%
                  names(occurrences)))

  model_args <- c(
    "betamultiplier=2", "linear=true", "quadratic=true",
    "product=false", "threshold=false", "hinge=false", "threads=3"
  )

  fit_model <- function(presence_values, background_values) {
    dismo::maxent(
      x = rbind(presence_values, background_values),
      p = c(rep(1, nrow(presence_values)), rep(0, nrow(background_values))),
      args = model_args
    )
  }
  predict_scores <- function(model, predictors) {
    as.numeric(stats::predict(model, predictors, args = "outputformat=cloglog"))
  }
  safe_cor <- function(x, y) {
    if (any(!is.finite(x)) || any(!is.finite(y))) {
      stop("Non-finite prediction scores encountered.")
    }
    if (stats::sd(x) == 0 || stats::sd(y) == 0) return(NA_real_)
    stats::cor(x, y, method = "pearson")
  }

  auc_results <- correlation_results <- sample_counts <- list()
  species_names <- sort(unique(occurrences$species))
  species_names <- species_names[!is.na(species_names) & nzchar(species_names)]

  for (s in seq_along(species_names)) {
    species_name <- species_names[s]
    message("Validating: ", species_name)
    set.seed(seed + s)
    records <- occurrences[
      !is.na(occurrences$species) & occurrences$species == species_name, ]
    xy <- as.matrix(records[, c("decimalLongitude", "decimalLatitude")])
    xy <- xy[rowSums(!is.finite(xy)) == 0, , drop = FALSE]
    if (!nrow(xy)) stop("No valid coordinates for ", species_name)

    # Match the existing workflow's species extent with a 10-degree buffer.
    model_extent <- raster::extent(
      min(xy[, 1]) - 10, max(xy[, 1]) + 10,
      min(xy[, 2]) - 10, max(xy[, 2]) + 10
    )
    env <- raster::crop(climate_layers, model_extent)
    cells <- raster::cellFromXY(env, xy)
    values <- raster::extract(env, xy)
    valid <- !is.na(cells) & rowSums(!is.finite(values)) == 0
    cells <- cells[valid]
    values <- values[valid, , drop = FALSE]
    keep <- !duplicated(cells)
    presence_cells <- cells[keep]
    presence_values <- as.data.frame(values[keep, , drop = FALSE])
    n_presence <- nrow(presence_values)

    # This is a practical guard for this routine, not a MaxEnt requirement.
    if (n_presence < 10L) {
      stop(species_name, " has only ", n_presence,
           " usable occurrence cells; review its validation separately.")
    }

    candidate_xy <- dismo::randomPoints(
      env[[1]], n = min(20000L, raster::ncell(env[[1]]))
    )
    candidate_cells <- raster::cellFromXY(env, candidate_xy)
    candidate_values <- raster::extract(env, candidate_xy)
    usable <- !is.na(candidate_cells) &
      !(candidate_cells %in% presence_cells) &
      rowSums(!is.finite(candidate_values)) == 0
    background_values <- as.data.frame(candidate_values[usable, , drop = FALSE])
    if (nrow(background_values) < 200L) {
      stop("Insufficient valid background cells for ", species_name)
    }

    # Fit/evaluation backgrounds are disjoint and fixed across repetitions.
    n_fit_background <- min(10000L, floor(0.8 * nrow(background_values)))
    fit_ids <- sample(seq_len(nrow(background_values)), n_fit_background)
    fit_background <- background_values[fit_ids, , drop = FALSE]
    evaluation_background <- background_values[-fit_ids, , drop = FALSE]
    full_model <- fit_model(presence_values, fit_background)
    full_predictions <- predict_scores(full_model, evaluation_background)
    n_test <- max(1L, round(0.2 * n_presence))
    replicate_predictions <- vector("list", repetitions)

    sample_counts[[s]] <- data.frame(
      species = species_name, input_records = nrow(records),
      valid_coordinate_records = nrow(xy),
      complete_predictor_records = sum(valid),
      usable_unique_presence_cells = n_presence,
      training_cells = n_presence - n_test, test_cells = n_test,
      fitting_background_cells = nrow(fit_background),
      evaluation_background_cells = nrow(evaluation_background)
    )

    for (r in seq_len(repetitions)) {
      set.seed(seed + s * 1000L + r)
      test_ids <- sample(seq_len(n_presence), n_test)
      training_values <- presence_values[-test_ids, , drop = FALSE]
      test_values <- presence_values[test_ids, , drop = FALSE]
      model <- fit_model(training_values, fit_background)
      training_scores <- predict_scores(model, training_values)
      test_scores <- predict_scores(model, test_values)
      background_scores <- predict_scores(model, evaluation_background)
      if (any(!is.finite(c(training_scores, test_scores, background_scores)))) {
        stop("Invalid prediction scores for ", species_name)
      }
      training_eval <- dismo::evaluate(p = training_scores, a = background_scores)
      test_eval <- dismo::evaluate(p = test_scores, a = background_scores)
      auc_results[[length(auc_results) + 1L]] <- data.frame(
        species = species_name, repetition = r,
        training_auc = training_eval@auc, test_auc = test_eval@auc
      )
      replicate_predictions[[r]] <- background_scores
      correlation_results[[length(correlation_results) + 1L]] <- data.frame(
        species = species_name, comparison = "holdout_model_vs_full_model",
        repetition_1 = r, repetition_2 = NA_integer_,
        pearson_r = safe_cor(background_scores, full_predictions)
      )
    }

    pairs <- utils::combn(seq_len(repetitions), 2)
    for (j in seq_len(ncol(pairs))) {
      r1 <- pairs[1, j]
      r2 <- pairs[2, j]
      correlation_results[[length(correlation_results) + 1L]] <- data.frame(
        species = species_name, comparison = "between_holdout_models",
        repetition_1 = r1, repetition_2 = r2,
        pearson_r = safe_cor(replicate_predictions[[r1]], replicate_predictions[[r2]])
      )
    }
  }

  auc <- dplyr::bind_rows(auc_results)
  correlations <- dplyr::bind_rows(correlation_results)
  counts <- dplyr::bind_rows(sample_counts)
  auc_summary <- auc |>
    dplyr::group_by(species) |>
    dplyr::summarise(
      training_auc_mean = mean(training_auc),
      training_auc_min = min(training_auc), training_auc_max = max(training_auc),
      test_auc_mean = mean(test_auc),
      test_auc_min = min(test_auc), test_auc_max = max(test_auc),
      .groups = "drop"
    )

  output_root <- file.path(project_dir, "outputs")
  dir.create(output_root, showWarnings = FALSE)
  output_dir <- tempfile("validation_", tmpdir = output_root)
  if (!dir.create(output_dir)) stop("Could not create validation output directory.")
  readr::write_csv(counts, file.path(output_dir, "sample_counts.csv"))
  readr::write_csv(auc, file.path(output_dir, "auc_by_repetition.csv"))
  readr::write_csv(auc_summary, file.path(output_dir, "auc_summary.csv"))
  readr::write_csv(correlations, file.path(output_dir, "prediction_correlations.csv"))
  saveRDS(list(
    seed = seed, repetitions = repetitions, test_fraction = 0.2,
    model_args = model_args, predictor_names = names(climate_layers),
    session_info = utils::sessionInfo()
  ), file.path(output_dir, "validation_settings.rds"))
  message("Validation results saved to: ", output_dir)
  list(sample_counts = counts, auc = auc, auc_summary = auc_summary,
       correlations = correlations, output_dir = output_dir)
}

# Random holdout assesses discrimination, not spatial transferability.
# Background points are not verified absences; AUC is presence-background AUC.
# Correlations assess prediction consistency at shared evaluation locations.
# The full-data reference models are refitted here, not loaded final models.
validation_results <- validate_maxent(climate_layers, project_dir)
print(validation_results$auc_summary)
