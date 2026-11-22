# Code for processing RFCDE results (dealing with uni- or multivariate densities)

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
  # cde_grid_matrix is (n_bins, n_vars); each column represents the PDF eval points for corresponding variable.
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