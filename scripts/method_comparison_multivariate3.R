source("R/cde_proc.R")

results_dir <- "output/rfcde_mvpy20261222_fullbigger"
# required_columns <- c("pitcher_id")
required_columns <- c("pitcher_id", "pitch_type") # defines how baselines are grouped
plot_metadata_columns <- c(
  "batter_id", "pitch_type", "game_id", "event_index",
  "plate_x", "plate_z", "release_speed"
)

CDE_UNIT <- "mass" # "density" or "mass"
BASELINE_PRIOR_STRENGTH <- 1
if (length(BASELINE_PRIOR_STRENGTH) != 1L ||
    !is.finite(BASELINE_PRIOR_STRENGTH) ||
    BASELINE_PRIOR_STRENGTH < 0) {
  stop("BASELINE_PRIOR_STRENGTH must be a finite non-negative number.")
}

# response_features.txt is comma-separated; each name identifies a response
# column in the data and the corresponding dimension in the CDE grid.
feature_names <- trimws(
  unlist(strsplit(
    paste(
      readLines(file.path(results_dir, "response_features.txt")),
      collapse = ","
    ),
    ",",
    fixed = TRUE
  ))
)
if (!length(feature_names) || any(!nzchar(feature_names)) ||
    anyDuplicated(feature_names)) {
  stop("response_features.txt must contain unique response feature names.")
}

data_all <- readRDS(file.path(results_dir, "data_with_valid_input.rds"))
split_manifest <- readRDS(file.path(results_dir, "split_manifest.rds"))
data_columns <- unique(c(required_columns, feature_names, plot_metadata_columns))
if (!all(data_columns %in% names(data_all))) {
  stop("The input data is missing required grouping, response, or plot metadata columns.")
}
# Keep only grouping and response columns. Rows with missing responses are
# removed because the saved prediction matrix contains complete responses.
# data <- data_all |>
#   dplyr::select(dplyr::all_of(data_columns)) |>
#   dplyr::filter(
#     dplyr::if_all(dplyr::all_of(feature_names), ~ !is.na(.x))
#   )
# rm(data_all)

# grid_path <- file.path(results_dir, "cde_grid_matrix.rds")
# cde_grid_compact <- as.matrix(readRDS(grid_path))
# pred_path <- file.path(results_dir, "cde_preds.rds")
# pred <- as.matrix(readRDS(pred_path))

###### Lazy hacks for data from python
data <- data_all |>
  dplyr::select(dplyr::all_of(data_columns))


cde_grid_compact <- RcppCNPy::npyLoad(
  file.path(results_dir, "cde_grid_matrix.npy")
)
pred <- RcppCNPy::npyLoad(
  file.path(results_dir, "cde_pred.npy")
)
prediction_indices <- RcppCNPy::npyLoad(
  file.path(results_dir, "prediction_row_indices.npy"), type="integer"
)
train_indices_used <- RcppCNPy::npyLoad(
  file.path(results_dir, "train_row_indices_used.npy"), type="integer"
)
train_indices <- as.integer(split_manifest$train_indices)
heldout_indices <- as.integer(split_manifest$heldout_indices)
eligible_indices <- as.integer(split_manifest$eligible_indices)
if (anyDuplicated(c(train_indices, heldout_indices)) ||
    !setequal(c(train_indices, heldout_indices), eligible_indices) ||
    any(eligible_indices < 1L | eligible_indices > nrow(data_all))) {
  stop("The saved train/held-out indices do not partition eligible input rows.")
}
if (!is.numeric(pred) || nrow(pred) != length(prediction_indices) ||
    anyDuplicated(prediction_indices) ||
    any(prediction_indices < 1L | prediction_indices > nrow(data_all))) {
  stop("Prediction row indices do not align with data_with_valid_input.")
}
if (anyDuplicated(train_indices_used) ||
    !all(train_indices_used %in% train_indices) ||
    any(train_indices_used %in% heldout_indices)) {
  stop("Effective training indices do not match the saved split manifest.")
}
if (anyDuplicated(c(train_indices, heldout_indices)) ||
    any(c(train_indices, heldout_indices) < 1L) ||
    any(c(train_indices, heldout_indices) > nrow(data_all))) {
  stop("The saved split indices are invalid for data_with_valid_input.")
}
# cde_grid_compact: n_axis_points x n_features; pred: n_data_rows x n_grid_points.
if (!is.numeric(cde_grid_compact) || ncol(cde_grid_compact) !=
    length(feature_names) || any(!is.finite(cde_grid_compact))) {
  stop("The compact CDE grid must have one finite numeric column per feature.")
}
if (any(!is.finite(pred)) || any(pred < 0)) {
  stop("The CDE prediction matrix must be finite and non-negative.")
}

# shouldn't be necessry since each col is already unique and sorted
grid_axes <- lapply(seq_len(ncol(cde_grid_compact)), function(j) {
  sort(unique(cde_grid_compact[, j]))
})

# Each grid_axes[[j]] is the sorted coordinate vector for response feature j.
grid_dimensions <- lengths(grid_axes)
if (any(grid_dimensions < 2L)) {
  stop("Each response feature must have at least two unique grid points.")
}
grid <- expand.grid(grid_axes, KEEP.OUT.ATTRS = FALSE)
names(grid) <- feature_names
# grid: n_grid_points x n_features, ordered with the first feature varying fastest.
if (nrow(grid) != ncol(pred)) {
  stop("The CDE prediction columns do not align with the Cartesian grid.")
}
# don't do transpose somehow
prediction_grid <- RcppCNPy::npyLoad(
  file.path(results_dir, "cde_prediction_grid.npy"), dotranspose=FALSE
)
if (!is.matrix(prediction_grid) ||
    !identical(dim(prediction_grid), dim(as.matrix(grid))) ||
    !isTRUE(all.equal(
      unname(prediction_grid), unname(as.matrix(grid)), tolerance = 0
    ))) {
  stop("Python prediction grid ordering does not match R expand.grid ordering.")
}

grid_edges <- lapply(grid_axes, function(axis) {
  spacing <- diff(axis)
  if (any(!is.finite(spacing)) || any(spacing <= 0)) {
    stop("Each response feature grid must be finite and strictly increasing.")
  }
  c(
    axis[1L] - spacing[1L] / 2,
    (axis[-1L] + axis[-length(axis)]) / 2,
    axis[length(axis)] + spacing[length(spacing)] / 2
  )
})
axis_widths <- lapply(grid_edges, diff)

# One cell volume per prediction column, in the same order as expand.grid().
cell_volumes <- rep(1, nrow(grid))
for (j in seq_along(grid_dimensions)) {
  cell_volumes <- cell_volumes *
    axis_widths[[j]][match(grid[[j]], grid_axes[[j]])]
}

# Score only prediction-covered rows that belong to the effective train or
# selected held-out partition.
response_matrix <- as.matrix(data[, feature_names, drop = FALSE])
finite_response <- rowSums(!is.finite(response_matrix)) == 0L
out_of_grid_by_feature <- matrix(
  FALSE,
  nrow = nrow(data),
  ncol = length(feature_names),
  dimnames = list(NULL, feature_names)
)
for (j in seq_along(feature_names)) {
  values <- response_matrix[, j]
  out_of_grid_by_feature[, j] <- is.finite(values) & (
    values < grid_edges[[j]][1L] |
      values > grid_edges[[j]][length(grid_edges[[j]])]
  )
}
complete_groups <- stats::complete.cases(data[, required_columns, drop = FALSE])
score_candidates <- sort(unique(c(
  intersect(prediction_indices, train_indices_used),
  intersect(prediction_indices, heldout_indices)
)))
valid_rows <- score_candidates[
  finite_response[score_candidates] & complete_groups[score_candidates]
]
if (!length(valid_rows)) {
  stop("No eligible train or held-out rows have prediction coverage.")
}
# valid_data and valid_pred are aligned by the saved full-table row indices.
valid_data <- data[valid_rows, , drop = FALSE]
valid_pred <- pred[match(valid_rows, prediction_indices), , drop = FALSE]
score_partition <- ifelse(valid_rows %in% train_indices_used, "train", "heldout")
n_valid <- nrow(valid_data)
n_grid <- ncol(valid_pred)

# bin_matrix: n_valid x n_features; each entry is the observed value's cell.
bin_matrix <- vapply(seq_along(feature_names), function(j) {
  bin_cde_observations(valid_data[[feature_names[j]]], grid_edges[[j]])
}, integer(n_valid))
if (is.null(dim(bin_matrix))) {
  bin_matrix <- matrix(
    bin_matrix,
    nrow = n_valid,
    ncol = length(feature_names)
  )
}
colnames(bin_matrix) <- feature_names
# inside_grid and linear_bin each have one entry per valid sample.
inside_grid <- stats::complete.cases(bin_matrix)

grid_strides <- c(1, cumprod(grid_dimensions)[-length(grid_dimensions)])
linear_bin <- rep(NA_real_, n_valid)
linear_bin[inside_grid] <- 1
for (j in seq_along(feature_names)) {
  linear_bin[inside_grid] <- linear_bin[inside_grid] +
    (bin_matrix[inside_grid, j] - 1) * grid_strides[j]
}
linear_bin <- as.integer(linear_bin)

baseline_rows <- train_indices_used[
  finite_response[train_indices_used] & complete_groups[train_indices_used]
]
if (!length(baseline_rows)) {
  stop("No effective training rows have complete responses and grouping values for the empirical baseline.")
}
baseline_data <- data[baseline_rows, , drop = FALSE]
baseline_bin_matrix <- vapply(seq_along(feature_names), function(j) {
  bin_cde_observations(
    baseline_data[[feature_names[j]]], grid_edges[[j]]
  )
}, integer(nrow(baseline_data)))
if (is.null(dim(baseline_bin_matrix))) {
  baseline_bin_matrix <- matrix(
    baseline_bin_matrix,
    nrow = nrow(baseline_data),
    ncol = length(feature_names)
  )
}
colnames(baseline_bin_matrix) <- feature_names
baseline_inside_grid <- stats::complete.cases(baseline_bin_matrix)
baseline_linear_bin <- rep(NA_integer_, nrow(baseline_data))
baseline_linear_bin[baseline_inside_grid] <- 1L
for (j in seq_along(feature_names)) {
  baseline_linear_bin[baseline_inside_grid] <-
    baseline_linear_bin[baseline_inside_grid] +
    (baseline_bin_matrix[baseline_inside_grid, j] - 1L) * grid_strides[j]
}

# Reuse one integral per prediction row for joint scores, marginal scores, and plots.
model_mass <- cde_probability_normalizer(valid_pred, cell_volumes)
model_loglik <- rep(-Inf, n_valid)
joint_probability <- eval_cde_prob(
  valid_pred,
  grid,
  cell_volumes,
  eval_point = as.matrix(valid_data[, feature_names, drop = FALSE]),
  cde_unit = CDE_UNIT,
  normalizing_mass = model_mass
)
model_loglik[inside_grid] <- log(joint_probability[inside_grid])

# model_marginal_loglik: n_valid x n_features, holding one score per feature.
model_marginal_loglik <- matrix(
  -Inf, nrow = n_valid, ncol = length(feature_names),
  dimnames = list(NULL, feature_names)
)
for (j in seq_along(feature_names)) {
  marginal_probability <- eval_cde_marginal(
    valid_pred,
    grid,
    cell_volumes,
    feature = j,
    eval_point = valid_data[[feature_names[j]]],
    cde_unit = CDE_UNIT,
    normalizing_mass = model_mass
  )
  model_marginal_loglik[, j] <- log(marginal_probability)
}

# ----------------------------------------------------------------------------
# -------Calculate baseline log likelihoods (by grouping)---------------------
# ----------------------------------------------------------------------------
# Baseline score vectors are evaluated on valid samples, using counts from
# effective training rows only.
baseline_loglik <- rep(-Inf, n_valid)
baseline_marginal_loglik <- matrix(
  -Inf, nrow = n_valid, ncol = length(feature_names),
  dimnames = list(NULL, feature_names)
)
combined_group_data <- rbind(
  baseline_data[, required_columns, drop = FALSE], # RFCDE training data
  valid_data[, required_columns, drop = FALSE] # valid RFCDE training + held-out data
)
group_index <- do.call(
  interaction,
  c(unname(combined_group_data), list(drop = TRUE, lex.order = TRUE))
)
group_members <- split(seq_len(nrow(combined_group_data)), group_index, drop = TRUE)
baseline_group_size <- integer(n_valid)
n_baseline <- nrow(baseline_data)

for (members in group_members) {
  baseline_members <- members[members <= n_baseline]
  score_members <- members[members > n_baseline] - n_baseline
  if (!length(score_members)) next
  group_size <- length(baseline_members)
  baseline_group_size[score_members] <- group_size
  if (!group_size) next

  in_group_grid <- baseline_members[
    baseline_inside_grid[baseline_members]
  ]
  score_in_grid <- score_members[inside_grid[score_members]]
  if (length(score_in_grid)) {
    # joint_counts has one count per Cartesian grid cell within this group.
    joint_counts <- tabulate(
      baseline_linear_bin[in_group_grid],
      nbins = prod(grid_dimensions)
    )
    score_cells <- linear_bin[score_in_grid]
    observed_counts <- joint_counts[score_cells]
    smoothed_mass <- (
      observed_counts +
        BASELINE_PRIOR_STRENGTH *
          cell_volumes[score_cells] / sum(cell_volumes)
    ) / (group_size + BASELINE_PRIOR_STRENGTH)
    if (CDE_UNIT == "density") {
      baseline_loglik[score_in_grid] <- log(
        smoothed_mass / cell_volumes[score_cells]
      )
    } else if (CDE_UNIT == "mass") {
      baseline_loglik[score_in_grid] <- log(smoothed_mass)
    } else {
      stop("invalid `CDE_UNIT`: expects 'density' or 'mass'")
    }
  }

  for (j in seq_along(feature_names)) {
    train_in_range <- baseline_members[
      !is.na(baseline_bin_matrix[baseline_members, j])
    ]
    score_in_range <- score_members[!is.na(bin_matrix[score_members, j])]
    if (length(score_in_range)) {
      # marginal_counts has one empirical count per bin on feature j's axis.
      marginal_counts <- tabulate(
        baseline_bin_matrix[train_in_range, j],
        nbins = grid_dimensions[j]
      )
      score_bins <- bin_matrix[score_in_range, j]
      smoothed_mass <- (
        marginal_counts[score_bins] +
          BASELINE_PRIOR_STRENGTH *
            axis_widths[[j]][score_bins] / sum(axis_widths[[j]])
      ) / (group_size + BASELINE_PRIOR_STRENGTH)
      if (CDE_UNIT == "density") {
        baseline_marginal_loglik[score_in_range, j] <- log(
          smoothed_mass / axis_widths[[j]][score_bins]
        )
      } else if (CDE_UNIT == "mass") {
        baseline_marginal_loglik[score_in_range, j] <- log(
          smoothed_mass
        )
      } else {
        stop("invalid `CDE_UNIT`: expects 'density' or 'mass'")
      }
    }
  }
}

# The event-level outputs have one row per valid sample (joint) or per
# sample-feature pair (marginal); score columns are log densities.
event_data <- valid_data[, data_columns, drop = FALSE]
multivariate_results <- data.frame(
  data_index = valid_rows,
  event_data,
  partition = score_partition,
  rfcde_loglik = model_loglik,
  baseline_loglik = baseline_loglik,
  baseline_group_size = baseline_group_size,
  check.names = FALSE
)
multivariate_results$loglik_difference <- ifelse(
  is.finite(model_loglik) & is.finite(baseline_loglik),
  model_loglik - baseline_loglik,
  NA_real_
)

marginal_results <- do.call(rbind, lapply(seq_along(feature_names), function(j) {
  data.frame(
    data_index = valid_rows,
    event_data,
    partition = score_partition,
    feature = feature_names[j],
    rfcde_loglik = model_marginal_loglik[, j],
    baseline_loglik = baseline_marginal_loglik[, j],
    baseline_group_size = baseline_group_size,
    check.names = FALSE
  )
}))
marginal_results$loglik_difference <- ifelse(
  is.finite(marginal_results$rfcde_loglik) &
    is.finite(marginal_results$baseline_loglik),
  marginal_results$rfcde_loglik - marginal_results$baseline_loglik,
  NA_real_
)

# values is a numeric vector of event log scores; returns their arithmetic mean,
# preserving infinite log scores and ignoring only missing values.
mean_loglik <- function(values) {
  if (all(is.na(values))) NA_real_ else mean(values, na.rm = TRUE)
}
mean_finite_loglik <- function(values) {
  finite_values <- values[is.finite(values)]
  if (!length(finite_values)) NA_real_ else mean(finite_values)
}
# Score vectors are aligned event-by-event. Returns one summary row with their
# means, mean finite paired difference, sample count, and paired-score count.
summarize_scores <- function(label, partition, feature, model_scores,
                             baseline_scores, differences) {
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
    n_training_rows_used = length(train_indices_used),
    n_prediction_rows = length(prediction_indices)
  )
}

summary_table <- do.call(rbind, lapply(c("train", "heldout"), function(partition) {
  joint_rows <- multivariate_results$partition == partition
  rbind(
    summarize_scores(
      "multivariate", partition, NA_character_,
      multivariate_results$rfcde_loglik[joint_rows],
      multivariate_results$baseline_loglik[joint_rows],
      multivariate_results$loglik_difference[joint_rows]
    ),
    do.call(rbind, lapply(feature_names, function(feature_name) {
      feature_rows <- marginal_results$partition == partition &
        marginal_results$feature == feature_name
      summarize_scores(
        "marginal", partition, feature_name,
        marginal_results$rfcde_loglik[feature_rows],
        marginal_results$baseline_loglik[feature_rows],
        marginal_results$loglik_difference[feature_rows]
      )
    }))
  )
}))

split_suffix <- if (split_manifest$heldout_split_num == 0L) {
  "all"
} else {
  sprintf(
    "k%d_fold%d",
    split_manifest$heldout_split_num,
    split_manifest$heldout_split_idx
  )
}

summarize_out_of_grid <- function(partition, feature, partition_rows,
                                  valid_response, out_of_grid) {
  n_scored <- sum(valid_response)
  n_out_of_grid <- sum(out_of_grid)
  data.frame(
    partition = partition,
    feature = feature,
    n_partition_rows = if (partition == "train") {
      length(train_indices_used)
    } else {
      length(heldout_indices)
    },
    n_prediction_rows = length(partition_rows),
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
}

out_of_grid_summary <- do.call(rbind, lapply(c("train", "heldout"), function(partition) {
  partition_rows <- if (partition == "train") {
    intersect(prediction_indices, train_indices_used)
  } else {
    intersect(prediction_indices, heldout_indices)
  }
  per_feature <- lapply(seq_along(feature_names), function(j) {
    feature_values <- response_matrix[partition_rows, j]
    valid_response <- is.finite(feature_values)
    summarize_out_of_grid(
      partition,
      feature_names[j],
      partition_rows,
      valid_response,
      out_of_grid_by_feature[partition_rows, j]
    )
  })
  joint_valid <- finite_response[partition_rows]
  joint_out_of_grid <- rowSums(
    out_of_grid_by_feature[partition_rows, , drop = FALSE]
  ) > 0L
  rbind(
    do.call(rbind, per_feature),
    summarize_out_of_grid(
      partition,
      "any_response_feature",
      partition_rows,
      joint_valid,
      joint_out_of_grid
    )
  )
}))

saveRDS(
  multivariate_results,
  file = file.path(
    results_dir,
    paste0("batted_ball_multivariate_loglikelihood_by_event_", split_suffix, ".rds")
  )
)
saveRDS(
  marginal_results,
  file = file.path(
    results_dir,
    paste0("batted_ball_marginal_loglikelihood_by_event_", split_suffix, ".rds")
  )
)
write.csv(
  summary_table,
  file = file.path(
    results_dir,
    paste0("batted_ball_multivariate_loglikelihood_summary_", split_suffix, ".csv")
  ),
  row.names = FALSE
)
write.csv(
  out_of_grid_summary,
  file = file.path(
    results_dir,
    paste0("batted_ball_out_of_grid_rates_", split_suffix, ".csv")
  ),
  row.names = FALSE
)
print(summary_table, row.names = FALSE)

# The function samples 10 events for the named pitcher and saves one PNG per
# feature pair plus a pitch-location PNG. `cde_unit` selects density or cell
# probability mass for the joint and marginal comparisons.
plot_pitcher_examples <- function(
    pitcher_name,
    player_name,
    pitch_type = NULL,
    viz_subdir = "examples_viz",
    cde_unit = CDE_UNIT,
    n_examples = 10L
) {
  if (length(feature_names) < 2L) {
    stop("Pairwise example visualizations require at least two response features.")
  }
  if (length(pitcher_name) != 1L || is.na(pitcher_name) ||
      !nzchar(trimws(as.character(pitcher_name)))) {
    stop("pitcher_name must be one non-empty full name.")
  }
  pitcher_name <- as.character(pitcher_name)
  if (length(cde_unit) != 1L || is.na(cde_unit) ||
      !cde_unit %in% c("density", "mass")) {
    stop("cde_unit must be either 'density' or 'mass'.")
  }
  if (!is.data.frame(player_name) ||
      !all(c("player_id", "name_full") %in% names(player_name))) {
    stop("player_name must contain player_id and name_full columns.")
  }
  if (anyDuplicated(as.character(player_name$player_id))) {
    stop("player_name must contain at most one row per player_id.")
  }
  if (!"pitcher_id" %in% names(valid_data)) {
    stop("valid_data must include pitcher_id.")
  }
  pitcher_matches <- which(
    as.character(player_name$name_full) == pitcher_name
  )
  if (length(pitcher_matches) != 1L) {
    stop(sprintf(
      "Expected one player named %s in player_name; found %d.",
      pitcher_name, length(pitcher_matches)
    ))
  }
  pitcher_id <- player_name$player_id[pitcher_matches]
  if (is.null(pitch_type)) {
    pitcher_rows <- which(
      as.character(valid_data$pitcher_id) == as.character(pitcher_id)
    )
  } else {
    pitcher_rows <- which(
      (as.character(valid_data$pitcher_id) == as.character(pitcher_id)) &
      (as.character(valid_data$pitch_type) == as.character(pitch_type))
    )
  }

  if (!length(pitcher_rows)) {
    stop(sprintf("No valid batted-ball events found for pitcher %s.",
                 pitcher_name))
  }
  if (!length(pitcher_rows)) {
    warning(sprintf(
      "No prediction-covered events found for pitcher %s; skipping plots.",
      pitcher_name
    ))
    return(character())
  }
  n_sample <- min(n_examples, length(pitcher_rows))
  if (n_sample < n_examples) {
    warning(sprintf(
      "Pitcher %s has only %d prediction-covered events; plotting those.",
      pitcher_name, n_sample
    ))
  }

  output_dir <- file.path(results_dir, viz_subdir)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(output_dir)) {
    stop("Could not create the examples_viz output directory.")
  }

  sampled_rows <- sample(pitcher_rows, size = n_sample) # sampled indices into valid_data.
  lapply(sampled_rows, function(sample_row) {
    # Get normalized probability mass for every joint grid cell.
    model_values <- eval_cde_prob(
      valid_pred[sample_row, ],
      grid,
      cell_volumes,
      cde_unit = "mass",
      normalizing_mass = model_mass[sample_row]
    )
    baseline_match <- rep(TRUE, nrow(baseline_data))
    for (column in required_columns) {
      baseline_match <- baseline_match &
        as.character(baseline_data[[column]]) ==
        as.character(valid_data[[column]][sample_row])
    }
    baseline_plot_rows <- which(baseline_match)
    if (!length(baseline_plot_rows)) {
      warning("No effective training baseline rows match this event; skipping it.")
      return(character())
    }
    group_counts <- tabulate(
      baseline_linear_bin[baseline_plot_rows],
      nbins = nrow(grid)
    )

    # Each marginal vector has one value per axis grid point.
    model_marginal_values <- vector("list", length(feature_names))
    for (j in seq_along(feature_names)) {
      model_marginal_values[[j]] <- eval_cde_marginal(
        valid_pred[sample_row, ],
        grid,
        cell_volumes,
        feature = j,
        cde_unit = cde_unit,
        normalizing_mass = model_mass[sample_row]
      )
    }

    # marginal_plot_data has two rows per axis grid point (one per estimate).
    marginal_plot_data <- do.call(rbind, lapply(seq_along(feature_names), function(j) {
      baseline_counts <- tabulate(
        baseline_bin_matrix[baseline_plot_rows, j],
        nbins = grid_dimensions[j]
      )
      baseline_marginal_values <- if (cde_unit == "density") {
        baseline_counts / (length(baseline_plot_rows) * axis_widths[[j]])
      } else {
        baseline_counts / length(baseline_plot_rows)
      }
      n_axis_points <- grid_dimensions[j]
      data.frame(
        feature = feature_names[j],
        value = rep(grid_axes[[j]], times = 2L),
        estimate = c(
          model_marginal_values[[j]],
          baseline_marginal_values
        ),
        distribution = rep(c("RFCDE", "Empirical"), each = n_axis_points)
      )
    }))

    # observed_marginals has one row per feature.
    observed <- valid_data[sample_row, feature_names, drop = FALSE]
    observed_marginals <- data.frame(
      feature = feature_names,
      value = as.numeric(observed[1L, feature_names, drop = TRUE])
    )

    unit_label <- if (cde_unit == "density") "Density" else "Probability mass"
    metadata <- valid_data[sample_row, plot_metadata_columns, drop = FALSE]
    batter_match <- match(
      as.character(metadata$batter_id),
      as.character(player_name$player_id)
    )
    batter_name <- as.character(player_name$name_full[batter_match])
    if (is.na(batter_match) || is.na(batter_name) || !nzchar(batter_name)) {
      stop(sprintf(
        "Batter ID %s has no name in player_name.",
        as.character(metadata$batter_id)
      ))
    }
    title <- sprintf(
      "Pitcher: %s | Pitch type: %s | Batter: %s\nGame ID: %s | Event ID: %s",
      pitcher_name,
      as.character(metadata$pitch_type),
      batter_name,
      metadata$game_id,
      metadata$event_index
    )
    safe_token <- function(value) {
      gsub("[^A-Za-z0-9_-]+", "_", as.character(value))
    }
    output_stem <- file.path(
      output_dir,
      sprintf(
        "%s_%s_%s_%s_%s",
        safe_token(pitcher_name),
        safe_token(metadata$pitch_type),
        safe_token(batter_name),
        safe_token(metadata$game_id),
        safe_token(metadata$event_index)
      )
    )
    pair_indices <- utils::combn(seq_along(feature_names), 2L, simplify = FALSE)
    pair_output_paths <- vapply(pair_indices, function(pair) {
      pair_features <- feature_names[pair]
      pair_grid <- expand.grid(
        grid_axes[pair],
        KEEP.OUT.ATTRS = FALSE
      )
      names(pair_grid) <- pair_features
      pair_cell_area <- axis_widths[[pair[1L]]][
        match(pair_grid[[1L]], grid_axes[[pair[1L]]])
      ] * axis_widths[[pair[2L]]][
        match(pair_grid[[2L]], grid_axes[[pair[2L]]])
      ]

      pair_model_mass <- apply(model_values, pair, sum)
      pair_baseline_counts <- apply(
        array(group_counts, dim = grid_dimensions),
        pair,
        sum
      )
      pair_plot_data <- pair_grid
      pair_plot_data$rfcde_value <- if (cde_unit == "density") {
        as.vector(pair_model_mass) / pair_cell_area
      } else {
        as.vector(pair_model_mass)
      }
      pair_plot_data$baseline_value <- if (cde_unit == "density") {
        as.vector(pair_baseline_counts) /
          (length(baseline_plot_rows) * pair_cell_area)
      } else {
        as.vector(pair_baseline_counts) / length(baseline_plot_rows)
      }
      pair_plot_data$cell_width <- axis_widths[[pair[1L]]][
        match(pair_plot_data[[1L]], grid_axes[[pair[1L]]])
      ]
      pair_plot_data$cell_height <- axis_widths[[pair[2L]]][
        match(pair_plot_data[[2L]], grid_axes[[pair[2L]]])
      ]
      observed_point <- data.frame(
        x = observed[[pair_features[1L]]],
        y = observed[[pair_features[2L]]]
      )

      joint_plot <- function(value_column, plot_title) {
        ggplot2::ggplot(
          pair_plot_data,
          ggplot2::aes(
            x = .data[[pair_features[1L]]],
            y = .data[[pair_features[2L]]],
            fill = .data[[value_column]]
          )
        ) +
          ggplot2::geom_tile(
            ggplot2::aes(width = cell_width, height = cell_height)
          ) +
          ggplot2::geom_point(
            data = observed_point,
            ggplot2::aes(x = x, y = y),
            inherit.aes = FALSE,
            shape = 4,
            size = 3,
            color = "black"
          ) +
          ggplot2::scale_fill_gradient(
            low = "white",
            high = if (value_column == "rfcde_value") "#2166AC" else "#B2182B",
            name = unit_label
          ) +
          ggplot2::labs(
            title = plot_title,
            x = pair_features[1L],
            y = pair_features[2L]
          ) +
          ggplot2::theme_minimal()
      }

      model_joint_plot <- joint_plot(
        "rfcde_value", sprintf("RFCDE joint %s", tolower(unit_label))
      )
      baseline_joint_plot <- joint_plot(
        "baseline_value", sprintf("Empirical joint %s", tolower(unit_label))
      )
      pair_marginal_data <- marginal_plot_data[
        marginal_plot_data$feature %in% pair_features, ,
        drop = FALSE
      ]
      pair_observed_marginals <- observed_marginals[
        observed_marginals$feature %in% pair_features, ,
        drop = FALSE
      ]
      marginal_plot <- ggplot2::ggplot(
        pair_marginal_data,
        ggplot2::aes(x = value, y = estimate, color = distribution)
      ) +
        ggplot2::geom_line(linewidth = 0.7) +
        ggplot2::geom_vline(
          data = pair_observed_marginals,
          ggplot2::aes(xintercept = value),
          inherit.aes = FALSE,
          color = "black",
          linetype = "dashed"
        ) +
        ggplot2::facet_wrap(~feature, scales = "free", nrow = 1L) +
        ggplot2::scale_color_manual(
          values = c(RFCDE = "#2166AC", Empirical = "#B2182B")
        ) +
        ggplot2::labs(
          title = sprintf("Marginal %s", tolower(unit_label)),
          x = NULL,
          y = unit_label,
          color = NULL
        ) +
        ggplot2::theme_minimal()

      event_plot <- gridExtra::arrangeGrob(
        model_joint_plot,
        baseline_joint_plot,
        marginal_plot,
        layout_matrix = matrix(c(1L, 2L, 3L, 3L), nrow = 2L, byrow = TRUE),
        top = grid::textGrob(
          title,
          gp = grid::gpar(fontsize = 13, col = "black")
        )
      )
      pair_output_path <- paste0(
        output_stem,
        "_",
        safe_token(pair_features[1L]),
        "_vs_",
        safe_token(pair_features[2L]),
        ".png"
      )
      ggplot2::ggsave(
        filename = pair_output_path,
        plot = event_plot,
        device = ragg::agg_png,
        width = 13,
        height = 9,
        dpi = 160,
        bg = "white"
      )
      pair_output_path
    }, character(1L))

    location_plot <- ggplot2::ggplot(
      data.frame(
        plate_x = metadata$plate_x[[1L]],
        plate_z = metadata$plate_z[[1L]]
      ),
      ggplot2::aes(x = plate_x, y = plate_z)
    ) +
      ggplot2::annotate(
        "rect",
        xmin = -8.5 / 12,
        xmax = 8.5 / 12,
        ymin = 1.5,
        ymax = 3.5,
        fill = NA,
        color = "black",
        linewidth = 0.8
      ) +
      ggplot2::geom_point(size = 3, color = "#2166AC") +
      ggplot2::coord_fixed(ylim = c(0, 5)) +
      ggplot2::labs(
        title = sprintf(
          "Release speed: %.1f mph",
          metadata$release_speed[[1L]]
        ),
        x = NULL,
        y = NULL
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        # axis.title = ggplot2::element_blank(),
        axis.text = ggplot2::element_blank(),
        axis.ticks = ggplot2::element_blank(),
        panel.grid = ggplot2::element_blank()
      )
    location_output_path <- paste0(output_stem, "_loc.png")
    ggplot2::ggsave(
      filename = location_output_path,
      plot = location_plot,
      device = ragg::agg_png,
      width = 6,
      height = 7,
      dpi = 160,
      bg = "white"
    )
    c(pair_output_paths, location_output_path)
  })
}

# years = c(2026)
# source("R/data_loader.R")
# player <- get_players(years, "./data")
# player_name <- player |>
#   dplyr::select(player_id, name_full)
# plot_pitcher_examples(
#   "Bailey Ober", player_name, pitch_type = "CH", viz_subdir = "example2_viz_Ober_CH", cde_unit = CDE_UNIT
#   )
# plot_pitcher_examples(
#   "Bailey Ober", player_name, pitch_type = "FF", viz_subdir = "example2_viz_Ober_FF", cde_unit = CDE_UNIT
#   )
# plot_pitcher_examples(
#   "Bailey Ober", player_name, pitch_type = "ST", viz_subdir = "example2_viz_Ober_ST", cde_unit = CDE_UNIT
#   )
# ###Cristopher Sánchez
# #plot_pitcher_examples(
# #  "Cristopher Sánchez", player_name, pitch_type = "FF", viz_subdir = "example2_viz_Sanchez_FF", cde_unit = CDE_UNIT
# #  )
# plot_pitcher_examples(
#   "Cristopher Sánchez", player_name, pitch_type = "SI", viz_subdir = "example2_viz_Sanchez_SI", cde_unit = CDE_UNIT
#   )
# plot_pitcher_examples(
#   "Cristopher Sánchez", player_name, pitch_type = "CH", viz_subdir = "example2_viz_Sanchez_CH", cde_unit = CDE_UNIT
#   )