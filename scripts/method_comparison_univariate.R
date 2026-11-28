results_dir <- "output/rfcde_univariates_intense"
data_path <- file.path(results_dir, "data_with_valid_input.rds")
data <- readRDS(data_path)

feature_names <- c("launch_speed", "launch_angle")
required_columns <- c("pitcher_id")

score_feature <- function(feature_name) {
  grid_path <- file.path(results_dir,
                         sprintf("cde_grid_matrix_%s.rds", feature_name))
  pred_path <- file.path(results_dir,
                         sprintf("cde_preds_%s.rds", feature_name))

  grid <- as.matrix(readRDS(grid_path))
  pred <- as.matrix(readRDS(pred_path))

  if (!all(c(required_columns, feature_name) %in% names(data))) {
    stop(sprintf("The %s data is missing a required column.", feature_name))
  }
  if (nrow(pred) != nrow(data) || ncol(pred) != nrow(grid)) {
    stop(sprintf(
      "The RFCDE %s prediction matrix does not align with the data and grid.",
      feature_name
    ))
  }
  if (ncol(grid) != 1L || nrow(grid) < 2L ||
      any(!is.finite(grid)) || anyDuplicated(grid[, 1L])) {
    stop(sprintf(
      "The %s grid must be finite and contain unique values.",
      feature_name
    ))
  }
  if (any(!is.finite(pred)) || any(pred < 0)) {
    stop(sprintf("RFCDE %s predictions must be finite and non-negative.",
                 feature_name))
  }

  valid <- is.finite(data[[feature_name]]) &
    !is.na(data$pitcher_id)

  valid_data <- data[valid, , drop = FALSE]
  valid_pred <- pred[valid, , drop = FALSE]
  if (!nrow(valid_data)) {
    stop(sprintf("No valid observed %s events are available.", feature_name))
  }

  grid_values <- sort(grid[, 1L])
  if (ncol(pred) != length(grid_values)) {
    stop(sprintf("The predicted %s density and grid have incompatible sizes.",
                 feature_name))
  }

  dx <- diff(grid_values)
  if (length(dx) < 1L ||
      any(!is.finite(dx)) || any(dx <= 0) ||
      max(dx) - min(dx) > sqrt(.Machine$double.eps)) {
    stop(sprintf("The %s grid must contain equally spaced points.",
                 feature_name))
  }
  bin_width <- dx[1L]
  grid_edges <- c(
    grid_values - bin_width / 2,
    grid_values[length(grid_values)] + bin_width / 2
  )

  model_density <- valid_pred[, order(grid[, 1L]), drop = FALSE]
  model_mass <- rowSums(model_density)
  if (any(!is.finite(model_mass)) || any(model_mass <= 0)) {
    stop(sprintf(
      "Every valid RFCDE %s density row must have positive finite mass.",
      feature_name
    ))
  }
  model_probability <- sweep(model_density, 1L, model_mass, `/`)

  rfcde_bin <- findInterval(
    valid_data[[feature_name]],
    grid_edges,
    rightmost.closed = TRUE
  )
  rfcde_loglik <- rep(NA_real_, nrow(valid_data))
  in_grid <- rfcde_bin >= 1L & rfcde_bin <= length(grid_values)
  rfcde_loglik[in_grid] <- vapply(which(in_grid), function(i) {
    bin_probability <- model_probability[i, rfcde_bin[i]]
    density_at_observation <- bin_probability / bin_width
    if (!is.finite(density_at_observation) ||
        density_at_observation <= 0) {
      NA_real_
    } else {
      log(density_at_observation)
    }
  }, numeric(1))

  baseline_bin <- findInterval(
    valid_data[[feature_name]],
    grid_edges,
    rightmost.closed = TRUE
  )
  baseline_loglik <- rep(NA_real_, nrow(valid_data))
  baseline_group_sizes <- integer(nrow(valid_data))

  group_index <- interaction(valid_data$pitcher_id, drop = TRUE)

  for (group in seq_along(levels(group_index))) {
    in_group <- which(as.integer(group_index) == group)
    baseline_group_sizes[in_group] <- length(in_group)
    bin_counts <- tabulate(baseline_bin[in_group],
                           nbins = length(grid_values))
    bin_width <- diff(grid_edges)

    for (bin in seq_along(bin_counts)) {
      in_bin <- in_group[baseline_bin[in_group] == bin]
      if (length(in_bin)) {
        baseline_density <- bin_counts[bin] /
          (length(in_group) * bin_width[bin])
        if (is.finite(baseline_density) && baseline_density > 0) {
          baseline_loglik[in_bin] <- log(baseline_density)
        }
      }
    }
  }

  comparison <- data.frame(
    feature = feature_name,
    rfcde_loglik = rfcde_loglik,
    baseline_loglik = baseline_loglik,
    baseline_group_size = baseline_group_sizes
  )
  comparison$loglik_difference <- comparison$rfcde_loglik -
    comparison$baseline_loglik
  comparison[
    is.finite(comparison$rfcde_loglik) &
      is.finite(comparison$baseline_loglik),
    , drop = FALSE
  ]
}

all_comparisons <- lapply(feature_names, score_feature)
comparison_path <- file.path(results_dir, "batted_ball_loglikelihood_by_event.rds")
saveRDS(do.call(rbind, all_comparisons), file = comparison_path)

summary_table <- do.call(rbind, lapply(feature_names, function(feature_name) {
  comparison <- all_comparisons[[match(feature_name, feature_names)]]
  data.frame(
    feature = feature_name,
    rfcde_average_log_likelihood = mean(comparison$rfcde_loglik),
    baseline_average_log_likelihood = mean(comparison$baseline_loglik),
    rfcde_minus_baseline = mean(comparison$rfcde_loglik -
                                  comparison$baseline_loglik),
    n_valid_batted_balls = nrow(comparison)
  )
}))

summary_path <- file.path(results_dir, "batted_ball_loglikelihood_summary.csv")
write.csv(summary_table, file = summary_path, row.names = FALSE)

print(summary_table, row.names = FALSE)