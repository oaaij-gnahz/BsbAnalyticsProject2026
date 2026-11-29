# Code for processing RFCDE results (dealing with uni- or multivariate densities)

# Validates a Cartesian grid and describes its axis bins and cell ordering.
# Inputs: `cde_grid` is an n_cells x n_features numeric matrix; `cell_volumes`
# is a positive finite vector of length n_cells in prediction-column order.
# Output: a list of sorted axes, bin widths/edges, per-cell axis indices, and
# linear indices matching `expand.grid()` order.
.cde_grid_layout <- function(cde_grid, cell_volumes) {
  grid <- as.matrix(cde_grid)
  if (!is.numeric(grid) || nrow(grid) < 1L || ncol(grid) < 1L ||
      any(!is.finite(grid))) {
    stop("cde_grid must be a non-empty finite numeric matrix.")
  }
  if (!is.numeric(cell_volumes) || length(cell_volumes) != nrow(grid) ||
      any(!is.finite(cell_volumes)) || any(cell_volumes <= 0)) {
    stop("cell_volumes must contain one positive finite value per grid cell.")
  }

  axes <- lapply(seq_len(ncol(grid)), function(j) sort(unique(grid[, j])))
  dimensions <- lengths(axes)
  if (any(dimensions < 2L) || prod(dimensions) != nrow(grid)) {
    stop("cde_grid must be a complete Cartesian grid with at least two points per axis.")
  }

  grid_indices <- vapply(seq_len(ncol(grid)), function(j) {
    match(grid[, j], axes[[j]])
  }, integer(nrow(grid)))
  if (is.null(dim(grid_indices))) {
    grid_indices <- matrix(grid_indices, ncol = 1L)
  }
  strides <- c(1, cumprod(dimensions)[-length(dimensions)])
  linear_indices <- 1 + rowSums(
    sweep(grid_indices - 1L, 2L, strides, `*`)
  )
  if (anyDuplicated(linear_indices)) {
    stop("cde_grid must not contain duplicate grid cells.")
  }

  edges <- lapply(axes, function(axis) {
    spacing <- diff(axis)
    if (any(!is.finite(spacing)) || any(spacing <= 0)) {
      stop("Each grid axis must be finite and strictly increasing.")
    }
    c(
      axis[1L] - spacing[1L] / 2,
      (axis[-1L] + axis[-length(axis)]) / 2,
      axis[length(axis)] + spacing[length(spacing)] / 2
    )
  })

  list(
    grid = grid,
    axes = axes,
    dimensions = dimensions,
    edges = edges,
    widths = lapply(edges, diff),
    grid_indices = grid_indices,
    linear_indices = linear_indices
  )
}

# Bins finite observations using cell edges, clamping finite out-of-range values.
# Inputs: numeric `values` and a strictly increasing numeric `edges` vector.
# Output: integer bin indices aligned with `values`; non-finite values are NA.
bin_cde_observations <- function(values, edges) {
  if (!is.numeric(values) || !is.numeric(edges) || length(edges) < 2L ||
      any(!is.finite(edges)) || any(diff(edges) <= 0)) {
    stop("values must be numeric and edges must be finite and strictly increasing.")
  }
  bins <- findInterval(values, edges, rightmost.closed = TRUE)
  bins[is.finite(values) & values < edges[1L]] <- 1L
  bins[is.finite(values) & values > edges[length(edges)]] <-
    length(edges) - 1L
  bins[!is.finite(values)] <- NA_integer_
  as.integer(bins)
}

# Converts one prediction vector or a matrix of row-wise predictions to a matrix.
# Inputs: numeric `cde_pred` with one value per grid cell (vector) or one
# prediction per row (matrix), and integer `n_grid` giving the number of cells.
# Output: list containing an n_samples x n_grid matrix and a vector-input flag.
.cde_prediction_matrix <- function(cde_pred, n_grid) {
  was_vector <- is.null(dim(cde_pred))
  if (was_vector) {
    if (!is.numeric(cde_pred) || length(cde_pred) != n_grid) {
      stop("A prediction vector must contain one value per grid cell.")
    }
    predictions <- matrix(cde_pred, nrow = 1L)
  } else {
    predictions <- as.matrix(cde_pred)
    if (!is.numeric(predictions) || ncol(predictions) != n_grid ||
        nrow(predictions) < 1L) {
      stop("Prediction matrices must have one column per grid cell and at least one row.")
    }
  }
  if (any(!is.finite(predictions)) || any(predictions < 0)) {
    stop("CDE predictions must be finite and non-negative.")
  }
  list(predictions = predictions, was_vector = was_vector)
}

# Integrates prediction rows over grid cells to obtain normalization constants.
# Inputs: numeric `cde_pred` as an n_grid vector or n_samples x n_grid matrix,
# and positive finite `cell_volumes` of length n_grid.
# Output: a positive finite normalizing mass for each prediction row.
cde_probability_normalizer <- function(cde_pred, cell_volumes) {
  if (!is.numeric(cell_volumes) || !length(cell_volumes) ||
      any(!is.finite(cell_volumes)) || any(cell_volumes <= 0)) {
    stop("cell_volumes must be positive finite numeric values.")
  }
  prediction_info <- .cde_prediction_matrix(cde_pred, length(cell_volumes))
  normalizing_mass <- drop(
    prediction_info$predictions %*% cell_volumes
  )
  if (any(!is.finite(normalizing_mass)) || any(normalizing_mass <= 0)) {
    stop("Every CDE prediction row must have positive finite integrated mass.")
  }
  as.numeric(normalizing_mass)
}

# Evaluates normalized joint CDE density or cell probability mass.
# Inputs: `cde_pred` is an n_grid vector or n_samples x n_grid matrix;
# `cde_grid` is n_grid x n_features; `cell_volumes` is length n_grid;
# optional `eval_point` is one feature vector or an n_points x n_features matrix.
# `cde_unit` is "density" or "mass"; `normalizing_mass` optionally supplies
# matching precomputed integrals. A matrix of points must have one row per
# prediction row, except one prediction row may be evaluated at many points.
# Without eval_point, output is a feature-axis tensor for a vector input or
# that tensor with samples last for a matrix input. With eval_point, output is
# one value per point (NA for non-finite points); finite out-of-grid points
# use the nearest edge cell.
eval_cde_prob <- function(
    cde_pred,
    cde_grid,
    cell_volumes,
    eval_point = NULL,
    cde_unit = "density",
    normalizing_mass = NULL
) {
  if (length(cde_unit) != 1L || is.na(cde_unit) ||
      !cde_unit %in% c("density", "mass")) {
    stop("cde_unit must be either 'density' or 'mass'.")
  }
  layout <- .cde_grid_layout(cde_grid, cell_volumes)
  prediction_info <- .cde_prediction_matrix(cde_pred, nrow(layout$grid))
  predictions <- prediction_info$predictions
  n_samples <- nrow(predictions)

  if (is.null(normalizing_mass)) {
    normalizing_mass <- cde_probability_normalizer(
      predictions, cell_volumes
    )
  }
  if (!is.numeric(normalizing_mass) ||
      length(normalizing_mass) != n_samples ||
      any(!is.finite(normalizing_mass)) || any(normalizing_mass <= 0)) {
    stop("normalizing_mass must contain one positive finite value per prediction row.")
  }

  normalized_density <- sweep(predictions, 1L, normalizing_mass, `/`)
  grid_values <- if (cde_unit == "mass") {
    sweep(normalized_density, 2L, cell_volumes, `*`)
  } else {
    normalized_density
  }

  if (is.null(eval_point)) {
    output_dimensions <- c(layout$dimensions, n_samples)
    output <- array(NA_real_, dim = output_dimensions)
    n_grid <- nrow(layout$grid)
    for (i in seq_len(n_samples)) {
      output[(i - 1L) * n_grid + layout$linear_indices] <- grid_values[i, ]
    }
    if (prediction_info$was_vector) {
      dim(output) <- layout$dimensions
    }
    return(output)
  }

  if (is.null(dim(eval_point))) {
    if (!is.numeric(eval_point) ||
        length(eval_point) != length(layout$dimensions)) {
      stop("An evaluation point vector must contain one value per grid axis.")
    }
    points <- matrix(eval_point, nrow = 1L)
  } else {
    points <- as.matrix(eval_point)
    if (!is.numeric(points) || ncol(points) != length(layout$dimensions) ||
        nrow(points) < 1L) {
      stop("Evaluation-point matrices must have one column per grid axis and at least one row.")
    }
  }
  if (n_samples > 1L && nrow(points) != n_samples) {
    stop("For multiple prediction rows, provide one evaluation point per row.")
  }
  prediction_rows <- if (n_samples == 1L) {
    rep(1L, nrow(points))
  } else {
    seq_len(n_samples)
  }
  point_bins <- matrix(
    NA_integer_,
    nrow = nrow(points),
    ncol = length(layout$dimensions)
  )
  for (j in seq_along(layout$dimensions)) {
    point_bins[, j] <- bin_cde_observations(
      points[, j], layout$edges[[j]]
    )
  }
  valid_points <- stats::complete.cases(point_bins)
  strides <- c(1, cumprod(layout$dimensions)[-length(layout$dimensions)])
  linear_bins <- rep(NA_integer_, nrow(points))
  linear_bins[valid_points] <- 1L + rowSums(sweep(
    point_bins[valid_points, , drop = FALSE] - 1L,
    2L,
    strides,
    `*`
  ))
  grid_rows <- match(linear_bins[valid_points], layout$linear_indices)
  values <- rep(NA_real_, nrow(points))
  values[valid_points] <- grid_values[
    cbind(prediction_rows[valid_points], grid_rows)
  ]
  values
}

# Integrates out all but one feature and evaluates its marginal distribution.
# Inputs: `cde_pred` is an n_grid vector or n_samples x n_grid matrix;
# `cde_grid` is n_grid x n_features; `cell_volumes` is length n_grid;
# `feature` is an axis index or its column name; optional `eval_point` is one
# value or one value per prediction row (a vector density may take many values).
# `cde_unit` is "density" or "mass"; `normalizing_mass` may reuse matching
# precomputed row integrals. Multiple evaluation values are allowed for one
# prediction row; otherwise provide one value per prediction row. Without
# eval_point, output is a bin vector or n_samples x n_bins matrix. With
# eval_point, output is one value per point, with NA for non-finite points and
# edge-cell clamping for finite out-of-grid points.
eval_cde_marginal <- function(
    cde_pred,
    cde_grid,
    cell_volumes,
    feature,
    eval_point = NULL,
    cde_unit = "density",
    normalizing_mass = NULL
) {
  if (length(cde_unit) != 1L || is.na(cde_unit) ||
      !cde_unit %in% c("density", "mass")) {
    stop("cde_unit must be either 'density' or 'mass'.")
  }
  layout <- .cde_grid_layout(cde_grid, cell_volumes)
  prediction_info <- .cde_prediction_matrix(cde_pred, nrow(layout$grid))
  predictions <- prediction_info$predictions
  n_samples <- nrow(predictions)

  if (is.character(feature) && length(feature) == 1L) {
    grid_names <- colnames(layout$grid)
    if (is.null(grid_names) || !feature %in% grid_names) {
      stop("A character feature must match a cde_grid column name.")
    }
    feature <- match(feature, grid_names)
  }
  if (!is.numeric(feature) || length(feature) != 1L ||
      is.na(feature) || feature != as.integer(feature) ||
      feature < 1L || feature > ncol(layout$grid)) {
    stop("feature must identify one cde_grid axis by index or column name.")
  }
  feature <- as.integer(feature)

  if (is.null(normalizing_mass)) {
    normalizing_mass <- cde_probability_normalizer(
      predictions, cell_volumes
    )
  }
  if (!is.numeric(normalizing_mass) ||
      length(normalizing_mass) != n_samples ||
      any(!is.finite(normalizing_mass)) || any(normalizing_mass <= 0)) {
    stop("normalizing_mass must contain one positive finite value per prediction row.")
  }

  n_bins <- layout$dimensions[feature]
  marginal_mass <- matrix(0, nrow = n_samples, ncol = n_bins)
  weighted_predictions <- sweep(predictions, 2L, cell_volumes, `*`)
  for (bin in seq_len(n_bins)) {
    grid_rows <- which(layout$grid_indices[, feature] == bin)
    marginal_mass[, bin] <- rowSums(
      weighted_predictions[, grid_rows, drop = FALSE]
    ) / normalizing_mass
  }
  marginal <- if (cde_unit == "density") {
    sweep(marginal_mass, 2L, layout$widths[[feature]], `/`)
  } else {
    marginal_mass
  }

  if (is.null(eval_point)) {
    if (prediction_info$was_vector) {
      return(as.numeric(marginal[1L, ]))
    }
    return(marginal)
  }

  if (is.null(dim(eval_point))) {
    if (!is.numeric(eval_point)) {
      stop("eval_point must be numeric.")
    }
    points <- eval_point
  } else {
    points <- as.matrix(eval_point)
    if (!is.numeric(points) || ncol(points) != 1L || nrow(points) < 1L) {
      stop("Marginal evaluation-point matrices must have one numeric column.")
    }
    points <- points[, 1L]
  }
  if (n_samples > 1L && length(points) != n_samples) {
    stop("For multiple prediction rows, provide one marginal evaluation point per row.")
  }
  prediction_rows <- if (n_samples == 1L) {
    rep(1L, length(points))
  } else {
    seq_len(n_samples)
  }
  bins <- bin_cde_observations(points, layout$edges[[feature]])
  valid_points <- !is.na(bins)
  values <- rep(NA_real_, length(points))
  values[valid_points] <- marginal[
    cbind(prediction_rows[valid_points], bins[valid_points])
  ]
  values
}

cbind_cde_data <- function(model_data, cde_matrix) {
  # model_data is the input data frame with `n_samples` rows where each row is a sample
  # cde_matrix is (n_samples, cde_grid_size) matrix that stores the density estimate for each row
  # This function only cares about how many total bins there are; not the bin edge/centers themselves.
  stopifnot(nrow(cde_matrix) == nrow(model_data))
  cde_cols <- paste0("cde_bin_", seq_len(ncol(cde_matrix)))
  cde_df <- as.data.frame(cde_matrix)
  names(cde_df) <- cde_cols
  model_data_cde <- dplyr::bind_cols(model_data, cde_df)
  return(list(cde_cols=cde_cols, model_data_cde=model_data_cde))
}

conditional_density_moments <- function(
    data,
    cde_grid_matrix
) {
  # Calculate the moments (mean, cov) for each row in data.
  # each row in data contains a probability density function stored as a series of columns
  # cde_grid_matrix is (n_gridpoints, n_var) indicating the locations of the grid points
  grid <- as.matrix(cde_grid_matrix)

  if (!is.data.frame(data) || !is.numeric(grid) || nrow(grid) < 1L ||
      ncol(grid) < 1L || any(!is.finite(grid))) {
    stop("data must be a data frame and cde_grid_matrix a finite numeric matrix.")
  }

  density_cols = grep("^cde_bin_[0-9]+$", names(data), value = TRUE)
  if (length(density_cols) == 0L ||
      !all(density_cols %in% names(data))) {
    stop("No valid density_cols were found in data.")
  }

  density <- as.matrix(data[, density_cols, drop = FALSE])
  if (!is.numeric(density) || ncol(density) != nrow(grid)) {
    stop("The number of density columns must equal the number of grid rows.")
  }
  if (any(!is.finite(density)) || any(density < 0)) {
    stop("Density values must be finite and non-negative.")
  }

  axes <- lapply(seq_len(ncol(grid)), function(j) sort(unique(grid[, j])))
  if (any(lengths(axes) < 2L) ||
      nrow(grid) != prod(lengths(axes)) ||
      anyDuplicated(as.data.frame(grid))) {
    stop("cde_grid_matrix must contain a complete Cartesian grid with at least two points per axis.")
  }

  axis_weights <- lapply(axes, function(x) {
    dx <- diff(x)
    c(dx[1L] / 2, (dx[-1L] + dx[-length(dx)]) / 2, dx[length(dx)] / 2)
  })
  weights <- Reduce(
    `*`,
    lapply(seq_len(ncol(grid)), function(j) {
      axis_weights[[j]][match(grid[, j], axes[[j]])]
    })
  )

  n_rows <- nrow(density)
  n_vars <- ncol(grid)
  var_names <- colnames(grid)
  if (is.null(var_names)) var_names <- paste0("var", seq_len(n_vars))

  means <- matrix(NA_real_, nrow = n_rows, ncol = n_vars,
                  dimnames = list(rownames(data), var_names))
  covariances <- array(
    NA_real_, dim = c(n_vars, n_vars, n_rows),
    dimnames = list(var_names, var_names, rownames(data))
  )

  for (i in seq_len(n_rows)) {
    weighted_density <- density[i, ] * weights
    mass <- sum(weighted_density)
    if (!is.finite(mass) || mass <= 0) {
      stop(sprintf("Density row %d has no positive finite mass.", i))
    }

    mu <- colSums(sweep(grid, 1L, weighted_density, `*`)) / mass
    centered <- sweep(grid, 2L, mu, `-`)
    means[i, ] <- mu
    covariances[, , i] <-
      crossprod(centered, sweep(centered, 1L, weighted_density, `*`)) / mass
  }

  list(mean = means, covariance = covariances)
}


covariance_traces <- function(covariance) {
  # Calcualte the trace of covariance matrix
  d <- dim(covariance)
  if (length(d) != 3L || d[1] != d[2]) {
    stop("covariance must be an array of square matrices.")
  }

  vapply(seq_len(d[3]), function(i) {
    m <- matrix(covariance[, , i], nrow = d[1], ncol = d[2])
    sum(diag(m))
  }, numeric(1))
}

conditional_density_iqr <- function(data, cde_grid_matrix) {
  grid <- as.matrix(cde_grid_matrix)

  if (!is.data.frame(data) || !is.numeric(grid) || ncol(grid) != 1L ||
      nrow(grid) < 2L || any(!is.finite(grid))) {
    stop("data must be a data frame and cde_grid_matrix a finite, univariate grid.")
  }

  density_cols <- grep("^cde_bin_[0-9]+$", names(data), value = TRUE)
  if (length(density_cols) == 0L) {
    stop("No valid density columns were found in data.")
  }

  density <- as.matrix(data[, density_cols, drop = FALSE])
  if (!is.numeric(density) || ncol(density) != nrow(grid)) {
    stop("The number of density columns must equal the number of grid rows.")
  }
  if (any(!is.finite(density)) || any(density < 0)) {
    stop("Density values must be finite and non-negative.")
  }

  grid_values <- grid[, 1L]
  if (anyDuplicated(grid_values)) {
    stop("The univariate grid must contain unique values.")
  }

  order_grid <- order(grid_values)
  grid_values <- grid_values[order_grid]
  density <- density[, order_grid, drop = FALSE]

  dx <- diff(grid_values)
  weights <- c(
    dx[1L] / 2,
    (dx[-1L] + dx[-length(dx)]) / 2,
    dx[length(dx)] / 2
  )

  weighted_mass <- sweep(density, 2L, weights, `*`)
  total_mass <- rowSums(weighted_mass)
  if (any(!is.finite(total_mass)) || any(total_mass <= 0)) {
    stop("Every density row must have positive finite mass.")
  }

  quantile_at <- function(row_mass, prob) {
    row_mass <- row_mass / sum(row_mass)
    positive <- which(row_mass > 0)
    cumulative <- cumsum(row_mass)[positive]

    # Interpolate between grid points; zero-mass grid points are skipped.
    stats::approx(
      x = c(0, cumulative),
      y = c(grid_values[positive[1L]], grid_values[positive]),
      xout = prob,
      ties = "ordered"
    )$y
  }

  q25 <- vapply(
    seq_len(nrow(weighted_mass)),
    function(i) quantile_at(weighted_mass[i, ], 0.25),
    numeric(1)
  )
  q75 <- vapply(
    seq_len(nrow(weighted_mass)),
    function(i) quantile_at(weighted_mass[i, ], 0.75),
    numeric(1)
  )

  data.frame(
    q25 = q25,
    q75 = q75,
    iqr = q75 - q25,
    row.names = rownames(data)
  )
}

plot_group_cde_histograms <- function(
    group_avg,
    model_data_cde,
    cde_grid_matrix,
    pitcher_id,
    pitch_type,
    bat_side,
    player_name,
    x_label, title_str,
    n = 10L
) {
  # lineplot histograms of CDE for
  # (1) group avg (black) and 
  # (2) 10 CDEs calcualted from 10 arbitrary batted ball events
  # overlaid on the same plot, given pitcher_id, pitch_type and bat_side;
  # currently only supports univariate
  # cde_grid_matrix should be `(n_grid_points, n_vars)`
  grid <- as.matrix(cde_grid_matrix)
  group_cols <- c("pitcher_id", "pitch_type", "bat_side")

  if (!is.data.frame(group_avg) || !is.data.frame(model_data_cde)) {
    stop("group_avg and model_data_cde must be data frames.")
  }
  if (!is.numeric(grid) || ncol(grid) != 1L || nrow(grid) < 2L ||
      any(!is.finite(grid)) || anyDuplicated(grid[, 1L])) {
    stop("cde_grid_matrix must be a finite univariate grid with unique points.")
  }
  if (!is.numeric(n) || length(n) != 1L || is.na(n) ||
      !is.finite(n) || n < 1L || n != as.integer(n)) {
    stop("n must be a positive integer.")
  }
  n <- as.integer(n)
  if (!all(group_cols %in% names(group_avg)) ||
      !all(c(group_cols, "game_id", "batter_id") %in% names(model_data_cde))) {
    stop("The input data must contain pitcher_id, pitch_type, bat_side, game_id, and batter_id.")
  }
  if (!is.data.frame(player_name) ||
      !all(c("player_id", "name_full") %in% names(player_name))) {
    stop("player_name must contain player_id and name_full columns.")
  }
  if (anyDuplicated(as.character(player_name$player_id))) {
    stop("player_name must contain at most one row per player_id.")
  }

  group_avg_match <- dplyr::filter(
    group_avg,
    .data$pitcher_id == .env$pitcher_id,
    .data$pitch_type == .env$pitch_type,
    .data$bat_side == .env$bat_side
  )
  if (nrow(group_avg_match) != 1L) {
    stop("Expected exactly one matching group_avg row; found ",
         nrow(group_avg_match), ".")
  }

  group_data <- dplyr::filter(
    model_data_cde,
    .data$pitcher_id == .env$pitcher_id,
    .data$pitch_type == .env$pitch_type,
    .data$bat_side == .env$bat_side
  )
  if (nrow(group_data) < n) {
    stop("The requested group has ", nrow(group_data),
         " individual CDE rows; at least ", n, " are required.")
  }

  density_cols <- paste0("cde_bin_", seq_len(nrow(grid)))
  if (!all(density_cols %in% names(group_data)) ||
      !all(density_cols %in% names(group_avg_match))) {
    stop("Both input data frames must contain one cde_bin column per grid point.")
  }
  density <- as.matrix(group_data[, density_cols, drop = FALSE])
  average_density <- as.matrix(group_avg_match[, density_cols, drop = FALSE])
  if (!is.numeric(density) || any(!is.finite(density)) || any(density < 0) ||
      !is.numeric(average_density) || any(!is.finite(average_density)) ||
      any(average_density < 0)) {
    stop("CDE values must be finite and non-negative.")
  }
  average_density <- as.numeric(average_density[1L, ])

  sampled <- sample.int(nrow(group_data), n)
  selected <- group_data[sampled, , drop = FALSE]
  density <- density[sampled, , drop = FALSE]
  grid_order <- order(grid[, 1L])
  x <- grid[grid_order, 1L]
  density <- density[, grid_order, drop = FALSE]

  batter_names <- player_name$name_full[
    match(as.character(selected$batter_id), as.character(player_name$player_id))
  ]
  if (anyNA(batter_names) || any(!nzchar(as.character(batter_names)))) {
    stop("A batter_id in the sampled CDE rows has no name in player_name.")
  }
  batter_names <- as.character(batter_names)

  if ("event_index" %in% names(selected)) {
    labels <- paste0(
      "Game ", as.character(selected$game_id), ", event ",
      as.character(selected$event_index),
      " - ", batter_names
    )
  } else {
    labels <- paste0("Game ", as.character(selected$game_id),
                     " - ", batter_names)
  }
  labels <- make.unique(labels)

  plot_data <- data.frame(
    value = rep(x, times = n),
    density = as.vector(t(density)),
    label = rep(labels, each = length(x))
  )
  average_data <- data.frame(
    value = x,
    density = average_density[grid_order],
    label = "Group average"
  )
  plot_data <- rbind(plot_data, average_data)
  plot_data$label <- factor(
    plot_data$label,
    levels = c(labels, "Group average")
  )
  line_colors <- stats::setNames(
    c(grDevices::hcl.colors(length(labels), palette = "Dynamic"), "black"),
    c(labels, "Group average")
  )

  ggplot2::ggplot(
    plot_data,
    ggplot2::aes(
      x = .data$value,
      y = .data$density,
      color = .data$label,
      group = .data$label
    )
  ) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::scale_color_manual(values = line_colors) +
    ggplot2::labs(
      x = if (is.null(colnames(grid))) x_label else colnames(grid)[1L],
      y = "Estimated density",
      color = "Game - batter",
      title = title_str,
    ) +
    ggplot2::theme_minimal()
}