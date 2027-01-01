#' Average event log scores while retaining infinite values.
#' @param values Numeric vector of event-level log scores, possibly containing `NA` or infinities.
#' @return A numeric scalar mean, ignoring `NA` values and preserving infinite scores.
mean_loglik <- function(values) {
  # values is a numeric vector of event log scores; returns their arithmetic mean,
  # preserving infinite log scores and ignoring only missing values.
  if (all(is.na(values))) NA_real_ else mean(values, na.rm = TRUE)
}

#' Average only finite event log scores.
#' @param values Numeric vector of event-level log scores, possibly containing `NA` or infinities.
#' @return A numeric scalar mean of finite values, or `NA_real_` if none are finite.
mean_finite_loglik <- function(values) {
  finite_values <- values[is.finite(values)]
  if (!length(finite_values)) NA_real_ else mean(finite_values)
}

#' Assemble one summary row of model, baseline, and paired event log scores.
#' @param label Character scalar naming the comparison.
#' @param partition Character scalar identifying the data partition.
#' @param feature Character scalar feature name, or `NA_character_` for joint scores.
#' @param model_scores Numeric vector of event-level model log scores.
#' @param baseline_scores Numeric vector of aligned event-level baseline log scores.
#' @param differences Numeric vector of aligned paired score differences.
#' @param split_manifest List containing held-out split number and index.
#' @param n_training_rows_used Integer scalar count of effective training rows.
#' @param n_prediction_rows Integer scalar count of prediction rows.
#' @return A one-row data frame containing score means, counts, and split metadata.
summarize_scores <- function(
    label, partition, feature, model_scores, baseline_scores, differences,
    split_manifest, n_training_rows_used, n_prediction_rows
) {
  # Score vectors are aligned event-by-event. Returns one summary row with their
  # means, mean finite paired difference, sample count, and paired-score count.
  data.frame(
    comparison = label,
    partition = partition,
    feature = feature,
    rfcde_average_log_likelihood = mean_loglik(model_scores),
    baseline_average_log_likelihood = mean_loglik(baseline_scores),
    baseline_average_log_likelihood_finite =
      mean_finite_loglik(baseline_scores),
    rfcde_minus_baseline = mean_loglik(differences),
    n_samples = length(model_scores),
    n_finite_paired_differences = sum(is.finite(differences)),
    heldout_split_num = split_manifest$heldout_split_num,
    heldout_split_idx = split_manifest$heldout_split_idx,
    n_training_rows_used = n_training_rows_used,
    n_prediction_rows = n_prediction_rows
  )
}

#' Bootstrap held-out score metrics by resampling complete clusters.
#' @param results Data frame with held-out rows, a cluster column, and three score columns.
#' @param comparison Character scalar identifying the joint or marginal comparison.
#' @param feature Character scalar feature name, or `NA_character_` for joint scores.
#' @param bootstrap_reps Positive integer number of bootstrap replicates.
#' @param bootstrap_cluster Character scalar naming the cluster-id column in `results`.
#' @param bootstrap_seed Integer seed recorded in the output metadata.
#' @param split_manifest List containing held-out split number and index.
#' @return A three-row data frame of point estimates and percentile confidence intervals, or `NULL` if no held-out rows exist.
bootstrap_cluster_metrics <- function(
    results, comparison, feature, bootstrap_reps, bootstrap_cluster,
    bootstrap_seed, split_manifest
) {
  results <- results[results$partition == "heldout", , drop = FALSE]
  if (!nrow(results)) return(NULL)
  if (!bootstrap_cluster %in% names(results)) {
    stop(sprintf(
      "Bootstrap cluster column '%s' is missing from held-out results.",
      bootstrap_cluster
    ))
  }

  cluster_ids <- as.character(results[[bootstrap_cluster]])
  if (anyNA(cluster_ids) || any(!nzchar(cluster_ids))) {
    stop(sprintf(
      "Held-out bootstrap cluster column '%s' contains missing or empty values.",
      bootstrap_cluster
    ))
  }
  cluster_levels <- unique(cluster_ids)
  if (length(cluster_levels) < 2L) {
    stop("At least two held-out clusters are required for bootstrap confidence intervals.")
  }
  cluster_rows <- split(
    seq_len(nrow(results)),
    factor(cluster_ids, levels = cluster_levels),
    drop = TRUE
  )

  metric_functions <- list(
    rfcde_average_log_likelihood = mean_loglik,
    baseline_average_log_likelihood_finite = mean_finite_loglik,
    rfcde_minus_baseline = mean_finite_loglik
  )
  metric_values <- list(
    rfcde_average_log_likelihood = results$rfcde_loglik,
    baseline_average_log_likelihood_finite = results$baseline_loglik,
    rfcde_minus_baseline = results$loglik_difference
  )
  point_estimates <- vapply(names(metric_functions), function(metric) {
    metric_functions[[metric]](metric_values[[metric]])
  }, numeric(1))
  finite_counts <- vapply(metric_values, function(values) {
    sum(is.finite(values))
  }, integer(1))

  bootstrap_draws <- matrix(
    NA_real_,
    nrow = bootstrap_reps,
    ncol = length(metric_functions),
    dimnames = list(NULL, names(metric_functions))
  )
  for (replicate in seq_len(bootstrap_reps)) {
    sampled_clusters <- sample.int(
      length(cluster_rows),
      size = length(cluster_rows),
      replace = TRUE
    )
    sampled_rows <- unlist(
      cluster_rows[sampled_clusters],
      use.names = FALSE
    )
    for (metric in names(metric_functions)) {
      bootstrap_draws[replicate, metric] <- metric_functions[[metric]](
        metric_values[[metric]][sampled_rows]
      )
    }
  }

  do.call(rbind, lapply(names(metric_functions), function(metric) {
    draws <- bootstrap_draws[, metric]
    draws <- draws[!is.na(draws)]
    interval <- if (length(draws)) {
      stats::quantile(
        draws,
        probs = c(0.025, 0.975),
        na.rm = TRUE,
        names = FALSE
      )
    } else {
      c(NA_real_, NA_real_)
    }
    data.frame(
      comparison = comparison,
      feature = feature,
      metric = metric,
      point_estimate = point_estimates[[metric]],
      ci_lower = interval[1L],
      ci_upper = interval[2L],
      confidence_level = 0.95,
      bootstrap_reps = bootstrap_reps,
      bootstrap_reps_with_estimate = length(draws),
      bootstrap_cluster = bootstrap_cluster,
      n_clusters = length(cluster_rows),
      n_events = nrow(results),
      n_finite_events = finite_counts[[metric]],
      finite_event_rate = finite_counts[[metric]] / nrow(results),
      bootstrap_seed = bootstrap_seed,
      heldout_split_num = split_manifest$heldout_split_num,
      heldout_split_idx = split_manifest$heldout_split_idx
    )
  }))
}

#' Calculate held-out score confidence intervals with a reproducible cluster bootstrap.
#' @param multivariate_results Event-level joint score data frame.
#' @param marginal_results Event-feature score data frame.
#' @param feature_names Character vector of response feature names.
#' @param bootstrap_reps Positive integer number of bootstrap replicates.
#' @param bootstrap_seed Integer seed for reproducible bootstrap sampling.
#' @param bootstrap_cluster Character scalar naming the cluster-id column.
#' @param split_manifest List containing held-out split number and index.
#' @return A data frame with one row per comparison and score metric.
bootstrap_likelihood_cis <- function(
    multivariate_results, marginal_results, feature_names, bootstrap_reps,
    bootstrap_seed, bootstrap_cluster, split_manifest
) {
  if (length(bootstrap_reps) != 1L || !is.finite(bootstrap_reps) ||
      bootstrap_reps < 1L ||
      bootstrap_reps != as.integer(bootstrap_reps)) {
    stop("bootstrap_reps must be a positive integer.")
  }
  if (length(bootstrap_seed) != 1L || !is.finite(bootstrap_seed) ||
      bootstrap_seed != as.integer(bootstrap_seed)) {
    stop("bootstrap_seed must be a finite integer.")
  }
  if (length(bootstrap_cluster) != 1L || is.na(bootstrap_cluster) ||
      !nzchar(bootstrap_cluster)) {
    stop("bootstrap_cluster must be one non-empty column name.")
  }

  had_random_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_random_seed) {
    previous_random_seed <- get(".Random.seed", envir = .GlobalEnv)
  }
  on.exit({
    if (had_random_seed) {
      assign(".Random.seed", previous_random_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(bootstrap_seed)

  heldout_joint <- multivariate_results[
    multivariate_results$partition == "heldout", , drop = FALSE
  ]
  heldout_marginal <- marginal_results[
    marginal_results$partition == "heldout", , drop = FALSE
  ]
  bootstrap_results <- list(
    bootstrap_cluster_metrics(
      heldout_joint, "multivariate", NA_character_, bootstrap_reps,
      bootstrap_cluster, bootstrap_seed, split_manifest
    )
  )
  bootstrap_results <- c(
    bootstrap_results,
    lapply(feature_names, function(feature_name) {
      feature_results <- heldout_marginal[
        heldout_marginal$feature == feature_name, , drop = FALSE
      ]
      bootstrap_cluster_metrics(
        feature_results, "marginal", feature_name, bootstrap_reps,
        bootstrap_cluster, bootstrap_seed, split_manifest
      )
    })
  )
  bootstrap_results <- Filter(Negate(is.null), bootstrap_results)
  if (length(bootstrap_results)) {
    do.call(rbind, bootstrap_results)
  } else {
    data.frame(
      comparison = character(),
      feature = character(),
      metric = character(),
      point_estimate = numeric(),
      ci_lower = numeric(),
      ci_upper = numeric(),
      confidence_level = numeric(),
      bootstrap_reps = integer(),
      bootstrap_reps_with_estimate = integer(),
      bootstrap_cluster = character(),
      n_clusters = integer(),
      n_events = integer(),
      n_finite_events = integer(),
      finite_event_rate = numeric(),
      bootstrap_seed = integer(),
      heldout_split_num = integer(),
      heldout_split_idx = integer()
    )
  }
}

#' Summarize out-of-grid response rates by partition and response feature.
#' @param response_matrix Numeric matrix of response values with one row per input row.
#' @param finite_response Logical vector indicating rows with all finite responses.
#' @param out_of_grid_by_feature Logical matrix indicating out-of-grid values per row and feature.
#' @param feature_names Character vector naming the response matrix columns.
#' @param partition_rows Named list of integer row indices for `train` and `heldout`.
#' @param partition_sizes Named integer vector of nominal train and held-out row counts.
#' @param split_manifest List containing held-out split number and index.
#' @return A data frame with one row per partition/feature plus a joint any-feature row.
summarize_out_of_grid_rates <- function(
    response_matrix, finite_response, out_of_grid_by_feature, feature_names,
    partition_rows, partition_sizes, split_manifest
) {
  do.call(rbind, lapply(c("train", "heldout"), function(partition) {
    rows <- partition_rows[[partition]]
    per_feature <- lapply(seq_along(feature_names), function(j) {
      feature_values <- response_matrix[rows, j]
      valid_response <- is.finite(feature_values)
      n_scored <- sum(valid_response)
      n_out_of_grid <- sum(out_of_grid_by_feature[rows, j])
      data.frame(
        partition = partition,
        feature = feature_names[j],
        n_partition_rows = partition_sizes[[partition]],
        n_prediction_rows = length(rows),
        n_scored = n_scored,
        n_out_of_grid = n_out_of_grid,
        out_of_grid_rate = if (n_scored > 0L) {
          n_out_of_grid / n_scored
        } else {
          NA_real_
        },
        heldout_split_num = split_manifest$heldout_split_num,
        heldout_split_idx = split_manifest$heldout_split_idx
      )
    })
    joint_valid <- finite_response[rows]
    joint_out_of_grid <- rowSums(
      out_of_grid_by_feature[rows, , drop = FALSE]
    ) > 0L
    joint_n_scored <- sum(joint_valid)
    joint_n_out_of_grid <- sum(joint_out_of_grid)
    rbind(
      do.call(rbind, per_feature),
      data.frame(
        partition = partition,
        feature = "any_response_feature",
        n_partition_rows = partition_sizes[[partition]],
        n_prediction_rows = length(rows),
        n_scored = joint_n_scored,
        n_out_of_grid = joint_n_out_of_grid,
        out_of_grid_rate = if (joint_n_scored > 0L) {
          joint_n_out_of_grid / joint_n_scored
        } else {
          NA_real_
        },
        heldout_split_num = split_manifest$heldout_split_num,
        heldout_split_idx = split_manifest$heldout_split_idx
      )
    )
  }))
}

#' Calculate predictive R-squared, Pearson correlation, and RMSE.
#' @param truth Numeric vector of target values.
#' @param prediction Numeric vector of model predictions.
#' @return A list with `n_events`, `r_squared`, `pearson_r`, and `rmse`.
regression_metrics <- function(truth, prediction) {
  if (!is.numeric(truth) || !is.numeric(prediction) ||
      length(truth) != length(prediction)) {
    stop("truth and prediction must be aligned numeric vectors.")
  }
  valid <- is.finite(truth) & is.finite(prediction)
  truth <- truth[valid]
  prediction <- prediction[valid]
  n_events <- length(truth)
  if (!n_events) {
    return(list(
      n_events = 0L,
      r_squared = NA_real_,
      pearson_r = NA_real_,
      rmse = NA_real_
    ))
  }
  squared_error <- sum((truth - prediction)^2)
  total_sum_squares <- if (n_events >= 2L) {
    sum((truth - mean(truth))^2)
  } else {
    0
  }
  pearson_r <- if (
    n_events >= 2L && stats::sd(truth) > 0 && stats::sd(prediction) > 0
  ) {
    stats::cor(truth, prediction)
  } else {
    NA_real_
  }
  list(
    n_events = n_events,
    r_squared = if (total_sum_squares > 0) {
      1 - squared_error / total_sum_squares
    } else {
      NA_real_
    },
    pearson_r = pearson_r,
    rmse = sqrt(squared_error / n_events)
  )
}

#' Bootstrap held-out regression metrics by resampling complete clusters.
#' @param results Event-level table containing partition, truth, predictions, and cluster columns.
#' @param prediction_columns Character vector of prediction column names.
#' @param truth_column Character scalar naming the target column.
#' @param bootstrap_reps Positive integer number of bootstrap replicates.
#' @param bootstrap_cluster Character scalar naming the cluster-id column.
#' @param bootstrap_seed Integer seed recorded in the output.
#' @param split_manifest List containing held-out split number and index.
#' @return A data frame with point estimates and percentile confidence intervals.
bootstrap_cluster_regression_metrics <- function(
    results, prediction_columns, truth_column, bootstrap_reps,
    bootstrap_cluster, bootstrap_seed, split_manifest
) {
  required_columns <- c(
    "partition", truth_column, prediction_columns, bootstrap_cluster
  )
  if (!all(required_columns %in% names(results))) {
    stop("Regression bootstrap input is missing required columns.")
  }
  if (!length(prediction_columns) || anyDuplicated(prediction_columns)) {
    stop("prediction_columns must contain unique prediction column names.")
  }
  if (length(bootstrap_reps) != 1L || !is.finite(bootstrap_reps) ||
      bootstrap_reps < 1L || bootstrap_reps != as.integer(bootstrap_reps)) {
    stop("bootstrap_reps must be a positive integer.")
  }
  if (length(bootstrap_seed) != 1L || !is.finite(bootstrap_seed) ||
      bootstrap_seed != as.integer(bootstrap_seed)) {
    stop("bootstrap_seed must be a finite integer.")
  }
  if (length(bootstrap_cluster) != 1L || is.na(bootstrap_cluster) ||
      !nzchar(bootstrap_cluster)) {
    stop("bootstrap_cluster must be one non-empty column name.")
  }

  heldout <- results[results$partition == "heldout", , drop = FALSE]
  if (!nrow(heldout)) {
    stop("No held-out events are available for regression metric bootstrap.")
  }
  cluster_ids <- as.character(heldout[[bootstrap_cluster]])
  if (anyNA(cluster_ids) || any(!nzchar(cluster_ids))) {
    stop(sprintf(
      "Held-out bootstrap cluster column '%s' contains missing or empty values.",
      bootstrap_cluster
    ))
  }
  cluster_levels <- unique(cluster_ids)
  if (length(cluster_levels) < 2L) {
    stop("At least two held-out clusters are required for bootstrap confidence intervals.")
  }
  cluster_rows <- split(
    seq_len(nrow(heldout)),
    factor(cluster_ids, levels = cluster_levels),
    drop = TRUE
  )

  had_random_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_random_seed) {
    previous_random_seed <- get(".Random.seed", envir = .GlobalEnv)
  }
  on.exit({
    if (had_random_seed) {
      assign(".Random.seed", previous_random_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(as.integer(bootstrap_seed))

  bootstrap_values <- array(
    NA_real_,
    dim = c(as.integer(bootstrap_reps), length(prediction_columns), 3L),
    dimnames = list(
      NULL, prediction_columns, c("r_squared", "pearson_r", "rmse")
    )
  )
  for (replicate in seq_len(as.integer(bootstrap_reps))) {
    sampled_clusters <- sample.int(
      length(cluster_rows),
      size = length(cluster_rows),
      replace = TRUE
    )
    sampled_rows <- unlist(
      cluster_rows[sampled_clusters],
      use.names = FALSE
    )
    for (prediction_column in prediction_columns) {
      metrics <- regression_metrics(
        heldout[[truth_column]][sampled_rows],
        heldout[[prediction_column]][sampled_rows]
      )
      bootstrap_values[replicate, prediction_column, "r_squared"] <-
        metrics$r_squared
      bootstrap_values[replicate, prediction_column, "pearson_r"] <-
        metrics$pearson_r
      bootstrap_values[replicate, prediction_column, "rmse"] <-
        metrics$rmse
    }
  }

  do.call(rbind, lapply(prediction_columns, function(prediction_column) {
    point_metrics <- regression_metrics(
      heldout[[truth_column]],
      heldout[[prediction_column]]
    )
    do.call(rbind, lapply(
      c("r_squared", "pearson_r", "rmse"),
      function(metric) {
        draws <- bootstrap_values[, prediction_column, metric]
        draws <- draws[is.finite(draws)]
        interval <- if (length(draws)) {
          stats::quantile(
            draws,
            probs = c(0.025, 0.975),
            names = FALSE
          )
        } else {
          c(NA_real_, NA_real_)
        }
        data.frame(
          method = prediction_column,
          metric = metric,
          point_estimate = point_metrics[[metric]],
          ci_lower = interval[1L],
          ci_upper = interval[2L],
          confidence_level = 0.95,
          bootstrap_reps = as.integer(bootstrap_reps),
          bootstrap_reps_with_estimate = length(draws),
          bootstrap_cluster = bootstrap_cluster,
          n_clusters = length(cluster_rows),
          n_events = nrow(heldout),
          n_finite_events = point_metrics$n_events,
          finite_event_rate = point_metrics$n_events / nrow(heldout),
          bootstrap_seed = as.integer(bootstrap_seed),
          heldout_split_num = split_manifest$heldout_split_num,
          heldout_split_idx = split_manifest$heldout_split_idx
        )
      }
    ))
  }))
}
