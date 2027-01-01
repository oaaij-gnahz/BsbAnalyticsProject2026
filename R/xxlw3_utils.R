grid_axis_weights <- function(axis) {
  axis <- sort(unique(as.numeric(axis)))
  if (length(axis) < 2L || any(!is.finite(axis))) {
    stop("Each grid axis must have at least two finite values.")
  }
  spacing <- diff(axis)
  if (any(spacing <= 0)) {
    stop("Grid axes must be strictly increasing.")
  }
  c(
    spacing[1L] / 2,
    (spacing[-1L] + spacing[-length(spacing)]) / 2,
    spacing[length(spacing)] / 2
  )
}

normalize_cde_rows <- function(cde, cell_volumes, label) {
  cde <- as.matrix(cde)
  if (!is.numeric(cell_volumes) || !length(cell_volumes) ||
      any(!is.finite(cell_volumes)) || any(cell_volumes <= 0) ||
      !is.numeric(cde) || ncol(cde) != length(cell_volumes) ||
      any(!is.finite(cde)) || any(cde < 0)) {
    stop(sprintf("%s CDE must be finite, non-negative, and match its grid.", label))
  }
  weighted_cde <- sweep(cde, 2L, cell_volumes, `*`)
  row_mass <- rowSums(weighted_cde)
  if (any(!is.finite(row_mass)) || any(row_mass <= 0)) {
    stop(sprintf("%s CDE rows must have positive finite integrated mass.", label))
  }
  sweep(weighted_cde, 1L, row_mass, `/`)
}

predict_xlw3_grid <- function(grid_bat, xlw3_model) {
  grid_bat <- as.matrix(grid_bat)
  if (!is.numeric(grid_bat) || ncol(grid_bat) != 3L ||
      nrow(grid_bat) < 2L || any(!is.finite(grid_bat))) {
    stop("grid_bat must be a finite 3-column launch-speed/angle/spray grid.")
  }
  grid_features <- grid_bat
  colnames(grid_features) <- c("launch_speed", "launch_angle", "spray_angle")
  xlw3_grid <- as.numeric(stats::predict(xlw3_model, newdata = grid_features))
  if (length(xlw3_grid) != nrow(grid_features) ||
      any(!is.finite(xlw3_grid))) {
    stop("The xLW3 model must return one finite prediction per 3D grid point.")
  }
  xlw3_grid
}

integrate_xxlw3_probability_mass <- function(probability_mass, xlw3_grid) {
  if (is.null(dim(probability_mass))) {
    probability_mass <- matrix(probability_mass, nrow = 1L)
  } else {
    probability_mass <- as.matrix(probability_mass)
  }
  xlw3_grid <- as.numeric(xlw3_grid)
  if (!is.numeric(probability_mass) ||
      ncol(probability_mass) != length(xlw3_grid) ||
      !length(xlw3_grid) || any(!is.finite(probability_mass)) ||
      any(probability_mass < 0) || any(!is.finite(xlw3_grid))) {
    stop("Probability mass and xLW3 grid predictions must be finite and aligned.")
  }
  row_mass <- rowSums(probability_mass)
  if (any(!is.finite(row_mass)) || any(row_mass <= 0)) {
    stop("Every probability-mass row must have positive finite mass.")
  }
  normalized_mass <- sweep(probability_mass, 1L, row_mass, `/`)
  as.numeric(normalized_mass %*% xlw3_grid)
}

estimate_xxlw3 <- function(
    cde_bat, grid_bat, xlw3_model,
    include_iqr = FALSE, include_mode = FALSE,
    cell_volumes = NULL, xlw3_grid = NULL
) {
  if (!is.logical(include_iqr) || length(include_iqr) != 1L ||
      is.na(include_iqr)) {
    stop("include_iqr must be a single TRUE or FALSE value.")
  }
  if (!is.logical(include_mode) || length(include_mode) != 1L ||
      is.na(include_mode)) {
    stop("include_mode must be a single TRUE or FALSE value.")
  }
  cde_bat <- as.matrix(cde_bat)
  grid_bat <- as.matrix(grid_bat)
  if (!is.numeric(grid_bat) || ncol(grid_bat) != 3L ||
      nrow(grid_bat) < 2L || any(!is.finite(grid_bat))) {
    stop("grid_bat must be a finite 3-column launch-speed/angle/spray grid.")
  }
  if (!is.numeric(cde_bat) || ncol(cde_bat) != nrow(grid_bat)) {
    stop("CDE prediction columns must align with the compact 3D grid.")
  }

  bat_axes <- lapply(seq_len(3L), function(j) sort(unique(grid_bat[, j])))
  n_gridpoints <- prod(lengths(bat_axes))
  if (n_gridpoints != nrow(grid_bat)) {
    stop("grid_bat must contain every point in its Cartesian grid.")
  }
  bat_grid <- expand.grid(
    launch_speed = bat_axes[[1L]],
    launch_angle = bat_axes[[2L]],
    spray_angle = bat_axes[[3L]],
    KEEP.OUT.ATTRS = FALSE
  )
  if (!isTRUE(all.equal(
    unname(as.matrix(bat_grid)), unname(grid_bat), tolerance = 0
  ))) {
    stop("grid_bat ordering must match expand.grid ordering.")
  }

  if (is.null(cell_volumes)) {
    cell_volumes <- as.vector(Reduce(
      outer, lapply(bat_axes, grid_axis_weights)
    ))
  }
  if (!is.numeric(cell_volumes) || length(cell_volumes) != n_gridpoints ||
      any(!is.finite(cell_volumes)) || any(cell_volumes <= 0)) {
    stop("cell_volumes must contain one positive finite value per grid point.")
  }
  if (is.null(xlw3_grid)) {
    xlw3_grid <- predict_xlw3_grid(grid_bat, xlw3_model)
  } else if (!is.numeric(xlw3_grid) ||
             length(xlw3_grid) != n_gridpoints ||
             any(!is.finite(xlw3_grid))) {
    stop("xlw3_grid must contain one finite xLW3 prediction per grid point.")
  }

  bat_probs <- normalize_cde_rows(cde_bat, cell_volumes, "Tri-variate")
  result <- data.frame(
    xxlw3 = integrate_xxlw3_probability_mass(bat_probs, xlw3_grid)
  )
  if (include_mode) {
    mode_indices <- max.col(bat_probs, ties.method = "first")
    result$xxlw3_mode <- xlw3_grid[mode_indices]
  }

  if (include_iqr) {
    grid_order <- order(xlw3_grid)
    sorted_xlw3 <- xlw3_grid[grid_order]
    quantile_at <- function(bat_probs_1sample, probability) {
      joint_mass <- as.vector(bat_probs_1sample)[grid_order]
      positive_mass <- which(joint_mass > 0)
      cumulative_mass <- cumsum(joint_mass)[positive_mass]
      stats::approx(
        x = c(0, cumulative_mass),
        y = c(sorted_xlw3[positive_mass[1L]], sorted_xlw3[positive_mass]),
        xout = probability,
        ties = "ordered"
      )$y
    }
    result$q25 <- vapply(seq_len(nrow(bat_probs)), function(i) {
      quantile_at(bat_probs[i, ], 0.25)
    }, numeric(1))
    result$q75 <- vapply(seq_len(nrow(bat_probs)), function(i) {
      quantile_at(bat_probs[i, ], 0.75)
    }, numeric(1))
  }
  result
}

estimate_xxlw3_histogram_baseline <- function(
    training_group, training_bin, prediction_group, cell_volumes,
    xlw3_grid, prior_strength = 1, estimator = "expected"
) {
  if (length(training_group) != length(training_bin) ||
      !length(prediction_group)) {
    stop("Training groups/bins and prediction groups must be non-empty and aligned.")
  }
  if (anyNA(training_group) || anyNA(prediction_group)) {
    stop("Histogram baseline grouping values must not be missing.")
  }
  if (!is.numeric(training_bin) ||
      any(!is.na(training_bin) &
          (training_bin < 1L | training_bin > length(cell_volumes) |
             training_bin != floor(training_bin)))) {
    stop("training_bin must contain valid grid-bin indices or NA.")
  }
  if (!is.numeric(cell_volumes) || !length(cell_volumes) ||
      any(!is.finite(cell_volumes)) || any(cell_volumes <= 0) ||
      !is.numeric(xlw3_grid) || length(xlw3_grid) != length(cell_volumes) ||
      any(!is.finite(xlw3_grid))) {
    stop("Histogram grid volumes and xLW3 predictions must be finite and aligned.")
  }
  if (!is.numeric(prior_strength) || length(prior_strength) != 1L ||
      !is.finite(prior_strength) || prior_strength < 0) {
    stop("prior_strength must be a finite non-negative number.")
  }
  if (!is.character(estimator) || length(estimator) != 1L ||
      is.na(estimator) || !estimator %in% c("expected", "mode")) {
    stop("estimator must be either 'expected' or 'mode'.")
  }

  predictions <- rep(NA_real_, length(prediction_group))
  prediction_groups <- unique(as.character(prediction_group))
  training_group <- as.character(training_group)
  prediction_group <- as.character(prediction_group)
  prior_mass <- prior_strength * cell_volumes / sum(cell_volumes)
  prior_expected_xxlw3 <- sum(prior_mass * xlw3_grid)

  for (group in prediction_groups) {
    prediction_rows <- which(prediction_group == group)
    training_rows <- which(
      training_group == group & !is.na(training_bin)
    )
    if (!length(training_rows)) next

    counts <- tabulate(
      as.integer(training_bin[training_rows]),
      nbins = length(cell_volumes)
    )
    denominator <- sum(counts) + prior_strength
    if (denominator <= 0) next
    if (estimator == "expected") {
      predictions[prediction_rows] <- (
        sum(counts * xlw3_grid) + prior_expected_xxlw3
      ) / denominator
    } else {
      posterior_mass <- counts + prior_mass
      mode_index <- which.max(posterior_mass)
      predictions[prediction_rows] <- xlw3_grid[mode_index]
    }
  }
  predictions
}
