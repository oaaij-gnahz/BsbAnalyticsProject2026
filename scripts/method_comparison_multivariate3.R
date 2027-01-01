source("R/cde_proc.R")
source("R/evaluation_utils.R")
source("R/evaluation_plot_utils.R")
source("R/xlw3.R")
source("R/xxlw3_utils.R")

results_dir <- "output/rfcde_mvpy20261222_fullbigger"
xlw3_model_path <- "output/xlw3/xlw3_model_xgb_xgb20261222.rds"
xxlw3_output_dir <- file.path(results_dir, "analysis", "xxlw3_comparison")
# required_columns <- c("pitcher_id")
required_columns <- c("pitcher_id", "pitch_type") # defines how baselines are grouped
plot_metadata_columns <- c(
  "batter_id", "pitch_type", "bat_side", "game_id", "event_index",
  "plate_x", "plate_z", "release_speed"
)

CDE_UNIT <- "mass" # "density" or "mass"
BASELINE_PRIOR_STRENGTH <- 1
BOOTSTRAP_REPS <- 1000L
BOOTSTRAP_SEED <- 20261227L
BOOTSTRAP_CLUSTER <- "game_id" # game as atomic unit for bootstrap sampling
if (length(BASELINE_PRIOR_STRENGTH) != 1L ||
    !is.finite(BASELINE_PRIOR_STRENGTH) ||
    BASELINE_PRIOR_STRENGTH < 0) {
  stop("BASELINE_PRIOR_STRENGTH must be a finite non-negative number.")
}
if (length(BOOTSTRAP_REPS) != 1L || !is.finite(BOOTSTRAP_REPS) ||
    BOOTSTRAP_REPS < 1L || BOOTSTRAP_REPS != as.integer(BOOTSTRAP_REPS)) {
  stop("BOOTSTRAP_REPS must be a positive integer.")
}
if (length(BOOTSTRAP_SEED) != 1L || !is.finite(BOOTSTRAP_SEED) ||
    BOOTSTRAP_SEED != as.integer(BOOTSTRAP_SEED)) {
  stop("BOOTSTRAP_SEED must be a finite integer.")
}
if (length(BOOTSTRAP_CLUSTER) != 1L || is.na(BOOTSTRAP_CLUSTER) ||
    !nzchar(BOOTSTRAP_CLUSTER)) {
  stop("BOOTSTRAP_CLUSTER must be one non-empty column name.")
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

# ----------------------------------------------------------------------------
# -------Estimate xxLW3 from RFCDE and empirical-histogram CDEs--------------
# ----------------------------------------------------------------------------
if (!file.exists(xlw3_model_path)) {
  stop(sprintf("Required xLW3 model file does not exist: %s", xlw3_model_path))
}
xlw3_model <- readRDS(xlw3_model_path)
expected_xlw3_features <- c("launch_speed", "launch_angle", "spray_angle")
if (!identical(feature_names, expected_xlw3_features)) {
  stop("The tri-variate CDE response features must match the xLW3 model inputs.")
}
xlw3_grid <- predict_xlw3_grid(
  as.matrix(grid[, expected_xlw3_features, drop = FALSE]),
  xlw3_model
)
truth_xlw3 <- as.numeric(predict_xlw3(valid_data, xlw3_model))
if (length(truth_xlw3) != n_valid || any(!is.finite(truth_xlw3))) {
  stop("The xLW3 model must return one finite ground-truth prediction per scored event.")
}
rfcde_xxlw3_estimates <- estimate_xxlw3(
  cde_bat = valid_pred,
  grid_bat = as.matrix(grid[, expected_xlw3_features, drop = FALSE]),
  xlw3_model = xlw3_model,
  cell_volumes = cell_volumes,
  xlw3_grid = xlw3_grid,
  include_mode = TRUE
)
rfcde_xxlw3 <- rfcde_xxlw3_estimates$xxlw3
rfcde_xxlw3_mode <- rfcde_xxlw3_estimates$xxlw3_mode

combined_group_data <- rbind(
  baseline_data[, required_columns, drop = FALSE],
  valid_data[, required_columns, drop = FALSE]
)
xxlw3_group_index <- do.call(
  interaction,
  c(unname(combined_group_data), list(drop = TRUE, lex.order = TRUE))
)
n_baseline <- nrow(baseline_data)
baseline_xxlw3 <- estimate_xxlw3_histogram_baseline(
  training_group = xxlw3_group_index[seq_len(n_baseline)],
  training_bin = baseline_linear_bin,
  prediction_group = xxlw3_group_index[
    n_baseline + seq_len(n_valid)
  ],
  cell_volumes = cell_volumes,
  xlw3_grid = xlw3_grid,
  prior_strength = BASELINE_PRIOR_STRENGTH
)
baseline_xxlw3_mode <- estimate_xxlw3_histogram_baseline(
  training_group = xxlw3_group_index[seq_len(n_baseline)],
  training_bin = baseline_linear_bin,
  prediction_group = xxlw3_group_index[
    n_baseline + seq_len(n_valid)
  ],
  cell_volumes = cell_volumes,
  xlw3_grid = xlw3_grid,
  prior_strength = BASELINE_PRIOR_STRENGTH,
  estimator = "mode"
)

xxlw3_event_results <- data.frame(
  data_index = valid_rows,
  valid_data[, unique(c(
    "game_id", "event_index", required_columns
  )), drop = FALSE],
  partition = score_partition,
  xlw3 = truth_xlw3,
  rfcde_xxlw3 = rfcde_xxlw3,
  rfcde_xxlw3_mode = rfcde_xxlw3_mode,
  baseline_xxlw3 = baseline_xxlw3,
  baseline_xxlw3_mode = baseline_xxlw3_mode,
  check.names = FALSE
)
common_xxlw3_events <- with(
  xxlw3_event_results,
  is.finite(xlw3) & is.finite(rfcde_xxlw3) &
    is.finite(rfcde_xxlw3_mode) & is.finite(baseline_xxlw3) &
    is.finite(baseline_xxlw3_mode)
)
xxlw3_scored_events <- xxlw3_event_results[
  common_xxlw3_events, , drop = FALSE
]
if (!nrow(xxlw3_scored_events)) {
  stop("No events have finite xLW3 targets and predictions from both methods.")
}
xxlw3_pitcher_pitch_results <- xxlw3_scored_events |>
  dplyr::group_by(.data$partition, .data$pitcher_id, .data$pitch_type) |>
  dplyr::summarise(
    n_events = dplyr::n(),
    xlw3 = mean(.data$xlw3),
    rfcde_xxlw3 = mean(.data$rfcde_xxlw3),
    rfcde_xxlw3_mode = mean(.data$rfcde_xxlw3_mode),
    baseline_xxlw3 = mean(.data$baseline_xxlw3),
    baseline_xxlw3_mode = mean(.data$baseline_xxlw3_mode),
    .groups = "drop"
  )
xxlw3_metric_data <- list(
  event = xxlw3_scored_events,
  pitcher_pitch_group = xxlw3_pitcher_pitch_results
)
split_suffix <- if (split_manifest$heldout_split_num == 0L) {
  "all"
} else {
  sprintf(
    "k%d_fold%d",
    split_manifest$heldout_split_num,
    split_manifest$heldout_split_idx
  )
}

xxlw3_comparison_table <- do.call(rbind, lapply(
  names(xxlw3_metric_data),
  function(level) {
    level_data <- xxlw3_metric_data[[level]]
    do.call(rbind, lapply(c("train", "heldout"), function(partition) {
      partition_data <- level_data[
        level_data$partition == partition, , drop = FALSE
      ]
      do.call(rbind, lapply(
        c(
          "rfcde_xxlw3", "rfcde_xxlw3_mode",
          "baseline_xxlw3", "baseline_xxlw3_mode"
        ),
        function(prediction_column) {
          metrics <- regression_metrics(
            partition_data$xlw3,
            partition_data[[prediction_column]]
          )
          data.frame(
            level = level,
            partition = partition,
            method = c(
              rfcde_xxlw3 = "RFCDE",
              rfcde_xxlw3_mode = "RFCDE CDE mode",
              baseline_xxlw3 = "Empirical histogram CDE",
              baseline_xxlw3_mode = "Empirical histogram CDE mode"
            )[prediction_column],
            r_squared = metrics$r_squared,
            pearson_r = metrics$pearson_r,
            rmse = metrics$rmse,
            n_samples = metrics$n_events,
            n_events = if (level == "event") {
              metrics$n_events
            } else if (nrow(partition_data)) {
              sum(partition_data$n_events)
            } else {
              0L
            },
            r_squared_ci_lower = NA_real_,
            r_squared_ci_upper = NA_real_,
            pearson_r_ci_lower = NA_real_,
            pearson_r_ci_upper = NA_real_,
            rmse_ci_lower = NA_real_,
            rmse_ci_upper = NA_real_
          )
        }
      ))
    }))
  }
))

xxlw3_bootstrap_ci <- bootstrap_cluster_regression_metrics(
  results = xxlw3_scored_events,
  prediction_columns = c(
    "rfcde_xxlw3", "rfcde_xxlw3_mode",
    "baseline_xxlw3", "baseline_xxlw3_mode"
  ),
  truth_column = "xlw3",
  bootstrap_reps = BOOTSTRAP_REPS,
  bootstrap_cluster = BOOTSTRAP_CLUSTER,
  bootstrap_seed = BOOTSTRAP_SEED,
  split_manifest = split_manifest
)
method_labels <- c(
  rfcde_xxlw3 = "RFCDE",
  rfcde_xxlw3_mode = "RFCDE CDE mode",
  baseline_xxlw3 = "Empirical histogram CDE",
  baseline_xxlw3_mode = "Empirical histogram CDE mode"
)
xxlw3_bootstrap_ci$method <- unname(method_labels[xxlw3_bootstrap_ci$method])
for (i in seq_len(nrow(xxlw3_bootstrap_ci))) {
  summary_row <- which(
    xxlw3_comparison_table$level == "event" &
      xxlw3_comparison_table$partition == "heldout" &
      xxlw3_comparison_table$method == xxlw3_bootstrap_ci$method[i]
  )
  lower_column <- paste0(xxlw3_bootstrap_ci$metric[i], "_ci_lower")
  upper_column <- paste0(xxlw3_bootstrap_ci$metric[i], "_ci_upper")
  xxlw3_comparison_table[summary_row, lower_column] <-
    xxlw3_bootstrap_ci$ci_lower[i]
  xxlw3_comparison_table[summary_row, upper_column] <-
    xxlw3_bootstrap_ci$ci_upper[i]
}

dir.create(xxlw3_output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(
  xxlw3_comparison_table,
  file = file.path(
    xxlw3_output_dir,
    paste0("xxlw3_comparison_metrics_", split_suffix, ".csv")
  ),
  row.names = FALSE
)
write.csv(
  xxlw3_bootstrap_ci,
  file = file.path(
    xxlw3_output_dir,
    paste0("xxlw3_comparison_bootstrap_ci_", split_suffix, ".csv")
  ),
  row.names = FALSE
)
write.csv(
  xxlw3_event_results,
  file = file.path(
    xxlw3_output_dir,
    paste0("xxlw3_comparison_by_event_", split_suffix, ".csv")
  ),
  row.names = FALSE
)
write.csv(
  xxlw3_pitcher_pitch_results,
  file = file.path(
    xxlw3_output_dir,
    paste0("xxlw3_comparison_by_pitcher_pitch_", split_suffix, ".csv")
  ),
  row.names = FALSE
)
print(xxlw3_comparison_table, row.names = FALSE)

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
rfcde_marginal_mean <- matrix(
  NA_real_, nrow = n_valid, ncol = length(feature_names),
  dimnames = list(NULL, feature_names)
)
rfcde_marginal_mode <- rfcde_marginal_mean
baseline_marginal_mean <- rfcde_marginal_mean
baseline_marginal_mode <- rfcde_marginal_mean
for (j in seq_along(feature_names)) {
  marginal_mass <- eval_cde_marginal(
    valid_pred,
    grid,
    cell_volumes,
    feature = j,
    cde_unit = "mass",
    normalizing_mass = model_mass
  )
  rfcde_marginal_mean[, j] <- drop(marginal_mass %*% grid_axes[[j]])
  rfcde_marginal_mode[, j] <- grid_axes[[j]][
    max.col(marginal_mass, ties.method = "first")
  ]
}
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
    # marginal_counts has one empirical count per bin on feature j's axis.
    marginal_counts <- tabulate(
      baseline_bin_matrix[train_in_range, j],
      nbins = grid_dimensions[j]
    )
    marginal_cell_mass <- (
      marginal_counts +
        BASELINE_PRIOR_STRENGTH *
          axis_widths[[j]] / sum(axis_widths[[j]])
    ) / (group_size + BASELINE_PRIOR_STRENGTH)
    total_marginal_mass <- sum(marginal_cell_mass)
    if (is.finite(total_marginal_mass) && total_marginal_mass > 0) {
      marginal_probability <- marginal_cell_mass / total_marginal_mass
      baseline_marginal_mean[score_members, j] <-
        sum(marginal_probability * grid_axes[[j]])
      baseline_marginal_mode[score_members, j] <-
        grid_axes[[j]][which.max(marginal_probability)]
    }
    if (length(score_in_range)) {
      score_bins <- bin_matrix[score_in_range, j]
      if (CDE_UNIT == "density") {
        baseline_marginal_loglik[score_in_range, j] <- log(
          marginal_cell_mass[score_bins] / axis_widths[[j]][score_bins]
        )
      } else if (CDE_UNIT == "mass") {
        baseline_marginal_loglik[score_in_range, j] <- log(
          marginal_cell_mass[score_bins]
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

summary_table <- do.call(rbind, lapply(c("train", "heldout"), function(partition) {
  joint_rows <- multivariate_results$partition == partition
  rbind(
    summarize_scores(
      "multivariate", partition, NA_character_,
      multivariate_results$rfcde_loglik[joint_rows],
      multivariate_results$baseline_loglik[joint_rows],
      multivariate_results$loglik_difference[joint_rows],
      split_manifest,
      length(train_indices_used),
      length(prediction_indices)
    ),
    do.call(rbind, lapply(feature_names, function(feature_name) {
      feature_rows <- marginal_results$partition == partition &
        marginal_results$feature == feature_name
      summarize_scores(
        "marginal", partition, feature_name,
        marginal_results$rfcde_loglik[feature_rows],
        marginal_results$baseline_loglik[feature_rows],
        marginal_results$loglik_difference[feature_rows],
        split_manifest,
        length(train_indices_used),
        length(prediction_indices)
      )
    }))
  )
}))

rmse_columns <- c(
  "rfcde_mean_rmse", "rfcde_mode_rmse",
  "baseline_mean_rmse", "baseline_mode_rmse"
)
summary_table[rmse_columns] <- NA_real_
for (j in seq_along(feature_names)) {
  feature_name <- feature_names[j]
  for (partition in c("train", "heldout")) {
    score_rows <- score_partition == partition
    summary_rows <- which(
      summary_table$comparison == "marginal" &
        summary_table$partition == partition &
        summary_table$feature == feature_name
    )
    truth <- valid_data[[feature_name]][score_rows]
    rmse_values <- c(
      regression_metrics(truth, rfcde_marginal_mean[score_rows, j])$rmse,
      regression_metrics(truth, rfcde_marginal_mode[score_rows, j])$rmse,
      regression_metrics(truth, baseline_marginal_mean[score_rows, j])$rmse,
      regression_metrics(truth, baseline_marginal_mode[score_rows, j])$rmse
    )
    for (k in seq_along(rmse_columns)) {
      summary_table[[rmse_columns[k]]][summary_rows] <- rmse_values[k]
    }
  }
}

bootstrap_ci_summary <- bootstrap_likelihood_cis(
  multivariate_results,
  marginal_results,
  feature_names,
  BOOTSTRAP_REPS,
  BOOTSTRAP_SEED,
  BOOTSTRAP_CLUSTER,
  split_manifest
)

out_of_grid_summary <- summarize_out_of_grid_rates(
  response_matrix,
  finite_response,
  out_of_grid_by_feature,
  feature_names,
  partition_rows = list(
    train = intersect(prediction_indices, train_indices_used),
    heldout = intersect(prediction_indices, heldout_indices)
  ),
  partition_sizes = c(
    train = length(train_indices_used),
    heldout = length(heldout_indices)
  ),
  split_manifest = split_manifest
)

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
  bootstrap_ci_summary,
  file = file.path(
    results_dir,
    paste0("batted_ball_multivariate_loglikelihood_bootstrap_ci_", split_suffix, ".csv")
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


# ==============================================================================
# ====================Save plotting context====================================
# ==============================================================================
years <- c(2026)
source("R/data_loader.R")
player <- get_players(years, "./data")
player_name <- player |>
  dplyr::select(player_id, name_full)

example_plot_context <- list(
  results_dir = results_dir,
  required_columns = required_columns,
  plot_metadata_columns = plot_metadata_columns,
  feature_names = feature_names,
  valid_data = valid_data,
  valid_pred = valid_pred,
  grid = grid,
  cell_volumes = cell_volumes,
  model_mass = model_mass,
  baseline_data = baseline_data,
  baseline_linear_bin = baseline_linear_bin,
  baseline_bin_matrix = baseline_bin_matrix,
  grid_dimensions = grid_dimensions,
  axis_widths = axis_widths,
  grid_axes = grid_axes,
  cde_unit = CDE_UNIT,
  player_name = player_name
)

context_fields <- c(
  "results_dir", "required_columns", "plot_metadata_columns",
  "feature_names", "valid_data", "valid_pred", "grid", "cell_volumes",
  "model_mass", "baseline_data", "baseline_linear_bin",
  "baseline_bin_matrix", "grid_dimensions", "axis_widths", "grid_axes",
  "cde_unit", "player_name"
)
if (!all(context_fields %in% names(example_plot_context))) {
  stop("The plotting context is missing required fields.")
}
if (nrow(example_plot_context$valid_data) !=
    nrow(example_plot_context$valid_pred) ||
    length(example_plot_context$model_mass) !=
      nrow(example_plot_context$valid_pred) ||
    nrow(example_plot_context$grid) !=
      ncol(example_plot_context$valid_pred) ||
    length(example_plot_context$cell_volumes) !=
      nrow(example_plot_context$grid) ||
    length(example_plot_context$grid_axes) !=
      length(example_plot_context$feature_names) ||
    !identical(
      lengths(example_plot_context$grid_axes),
      example_plot_context$grid_dimensions
    ) ||
    length(example_plot_context$axis_widths) !=
      length(example_plot_context$grid_axes) ||
    length(example_plot_context$baseline_linear_bin) !=
      nrow(example_plot_context$baseline_data) ||
    nrow(example_plot_context$baseline_bin_matrix) !=
      nrow(example_plot_context$baseline_data) ||
    ncol(example_plot_context$baseline_bin_matrix) !=
      length(example_plot_context$feature_names)) {
  stop("The plotting context dimensions are inconsistent.")
}
required_plot_data_columns <- c(
  "pitcher_id", "pitch_type", "bat_side", "batter_id",
  "game_id", "event_index", "plate_x", "plate_z", "release_speed",
  feature_names
)
if (!all(required_plot_data_columns %in%
         names(example_plot_context$valid_data))) {
  stop("valid_data is missing columns required by the plotting helper.")
}
if (!all(c("player_id", "name_full") %in%
         names(example_plot_context$player_name))) {
  stop("player_name is missing player_id or name_full.")
}

plot_context_path <- file.path(
  results_dir,
  "analysis",
  "plot_context.rds"
)
dir.create(dirname(plot_context_path), recursive = TRUE, showWarnings = FALSE)
saveRDS(example_plot_context, file = plot_context_path, compress = TRUE)
cat("Saved plotting context:", plot_context_path, "\n")