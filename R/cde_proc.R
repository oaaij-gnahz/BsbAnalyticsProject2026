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