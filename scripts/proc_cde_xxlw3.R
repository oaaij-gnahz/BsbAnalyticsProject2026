source("R/xlw3.R")

# identifier for xLW3 model result
xlw3_proc_idstr <- "xgb20261119"
rfcde_results_dir <- "output/rfcde_mvpy20261204_9to3"
xlw3_model_path <- sprintf("output/xlw3/xlw3_model_xgb_%s.rds", xlw3_proc_idstr)
xlw3_preds_path <- sprintf("output/xlw3/battedball_with_xlw3_%s.rds", xlw3_proc_idstr)
include_iqr <- FALSE
distribution_y_axis <- "count"
smooth_distributions <- FALSE
distribution_bins <- 40L
rfcde_ana_dir <- file.path(rfcde_results_dir, "analysis")
dir.create(rfcde_ana_dir, recursive = TRUE)
pitch_family_colors <- c(
  "Fastball" = "#D55E00",
  "Offspeed" = "#009E73",
  "Breaking ball" = "#0072B2",
  "Other" = "#7F7F7F"
)

grid_axis_weights <- function(axis) {
  # Given `axis` (1d array of bin center points), calculate the weight of each bin
  # Return as the same shape as the input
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
  # Given conditional density estimates and the cell volumes, calculate
  # Normalized probability (so for each sample, prob estimates at all points sum up to 1)
  # Input:
  # `cde` - (n_rows, n_points) matrix
  # `cell_volumes`` - (n_points) matrix
  # Output: (n_rows, n_points) matrix showing probability mass
  cde <- as.matrix(cde)
  if (!is.numeric(cde) || ncol(cde) != length(cell_volumes) ||
      any(!is.finite(cde)) || any(cde < 0)) {
    stop(sprintf("%s CDE must be finite, non-negative, and match its grid.", label))
  }
  weighted_cde <- sweep(cde, 2L, cell_volumes, `*`)
  row_mass <- rowSums(weighted_cde)
  if (any(!is.finite(row_mass)) || any(row_mass <= 0)) {
    stop(sprintf("Every %s CDE row must have positive finite integrated mass.", label))
  }
  sweep(weighted_cde, 1L, row_mass, `/`)
}

# Integrates the xLW3 model over CDEs of batted ball features.
# cde_bat : (n_samples, n_gridpoints)
# grid_bat : (n_gridpoints, 3)
estimate_xxlw3 <- function(
    cde_bat, grid_bat, xlw3_model,
    include_iqr = FALSE
) {
  if (!is.logical(include_iqr) || length(include_iqr) != 1L ||
      is.na(include_iqr)) {
    stop("include_iqr must be a single TRUE or FALSE value.")
  }
  cde_bat<- as.matrix(cde_bat)
  grid_bat <- as.matrix(grid_bat)
  

  if (!is.numeric(grid_bat) || ncol(grid_bat) != 3L ||
      nrow(grid_bat) < 2L || any(!is.finite(grid_bat))) {
    stop("grid_bat must be a finite 3-column launch-speed/angle/spray grid.")
  }

  bat_axes <- lapply(seq_len(3L), function(j) {
    sort(unique(grid_bat[, j]))
  }) # list of 3 1d arrays of grid points
  n_gridpoints <- prod(lengths(bat_axes))
  if (ncol(cde_bat) != n_gridpoints ||
      n_gridpoints != nrow(grid_bat)) {
    stop("CDE prediction columns must align with their compact grid axes.")
  }
  bat_grid <- expand.grid(
    launch_speed = bat_axes[[1L]],
    launch_angle = bat_axes[[2L]],
    spray_angle = bat_axes[[3L]],
    KEEP.OUT.ATTRS = FALSE
  )

  # cell_volumes <- as.vector(
  #   outer(
  #     grid_axis_weights(launch_axes[[1L]]),
  #     grid_axis_weights(launch_axes[[2L]]),
  #   )
  # )
  cell_volumes <- as.vector(Reduce(
    outer, lapply(bat_axes, grid_axis_weights)
  ))
  bat_probs <- normalize_cde_rows(
    cde_bat,
    cell_volumes,
    "tri-variate"
  ) # (n_samples, n_gridpoints)
  grid_features <- as.matrix(bat_grid)
  colnames(grid_features) <- c("launch_speed", "launch_angle", "spray_angle")
  # xlw3_grid is (n_gridpoints, ) vector indicating the xLW3 at each point of 
  # batted ball grid
  xlw3_grid <- as.numeric(stats::predict(xlw3_model, newdata = grid_features))
  if (length(xlw3_grid) != nrow(grid_features) ||
      any(!is.finite(xlw3_grid))) {
    stop("The xLW3 model must return one finite prediction per 3D grid point.")
  }

  xxlw3 <- (bat_probs %*% xlw3_grid) # (n_samples, ) vector
  result <- data.frame(xxlw3 = xxlw3)

  if (include_iqr) {
    grid_order <- order(xlw3_grid)
    sorted_xlw3 <- xlw3_grid[grid_order]
    quantile_at <- function(bat_probs_1sample, probability) {
      # bat_probs_1sample is (n_gridpoints, ) PMF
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

event_key <- function(data, key_columns) {
  if (!all(key_columns %in% names(data)) ||
      anyNA(data[, key_columns, drop = FALSE])) {
    stop("Event data must contain complete event-key columns.")
  }
  do.call(paste, c(lapply(data[, key_columns, drop = FALSE], as.character), sep = "\r"))
}

load_required_rds <- function(path) {
  if (!file.exists(path)) {
    stop(sprintf("Required input file does not exist: %s", path))
  }
  readRDS(path)
}

cat("Loading XLW3 model and preds...\n")
xlw3_model <- load_required_rds(xlw3_model_path)
xlw3_data <- load_required_rds(xlw3_preds_path)

response_features <- trimws(unlist(strsplit(
  paste(readLines(file.path(rfcde_results_dir, "response_features.txt")),
        collapse = ","),
  ",",
  fixed = TRUE
)))
expected_features <- c("launch_speed", "launch_angle", "spray_angle")
if (!identical(response_features, expected_features)) {
  stop("The tri-variate CDE response features must match the xLW3 model inputs.")
}

cat("Loading dataset and RFCDE preds...\n")
data_path <- file.path(rfcde_results_dir, "data_with_valid_input.rds")
cde_data <- load_required_rds(data_path)
cde_bat <- RcppCNPy::npyLoad(
  file.path(rfcde_results_dir, "cde_pred.npy")
)
prediction_rows <- as.integer(RcppCNPy::npyLoad(
  file.path(rfcde_results_dir, "prediction_row_indices.npy"),
  type = "integer"
))
grid_bat <- RcppCNPy::npyLoad(
  file.path(rfcde_results_dir, "cde_prediction_grid.npy"),
  dotranspose = FALSE
)

if (!is.matrix(cde_bat) || !is.numeric(cde_bat) ||
    nrow(cde_bat) != length(prediction_rows) ||
    anyNA(prediction_rows) || anyDuplicated(prediction_rows) ||
    any(prediction_rows < 1L | prediction_rows > nrow(cde_data))) {
  stop("Tri-variate CDE rows must align with valid prediction-row indices.")
}
if (!is.matrix(grid_bat) || !is.numeric(grid_bat) ||
    ncol(grid_bat) != length(response_features) ||
    ncol(cde_bat) != nrow(grid_bat) ||
    any(!is.finite(grid_bat))) {
  stop("Tri-variate CDE columns must align with the full finite prediction grid.")
}
colnames(grid_bat) <- response_features
grid_axes <- lapply(seq_len(ncol(grid_bat)), function(j) {
  sort(unique(grid_bat[, j]))
})
expected_grid <- expand.grid(grid_axes, KEEP.OUT.ATTRS = FALSE)
if (!identical(dim(grid_bat), dim(as.matrix(expected_grid))) ||
    !isTRUE(all.equal(
      unname(grid_bat), unname(as.matrix(expected_grid)), tolerance = 0
    ))) {
  stop("The tri-variate prediction grid ordering must match expand.grid ordering.")
}

key_columns <- c("game_id", "event_index")
model_data <- cde_data[prediction_rows, , drop = FALSE]
cde_keys <- event_key(model_data, key_columns)
xlw3_keys <- event_key(xlw3_data, key_columns)
if (anyDuplicated(cde_keys) || anyDuplicated(xlw3_keys)) {
  stop("Event keys must be unique in the RFCDE and xLW3 input data.")
}
xlw3_rows <- match(cde_keys, xlw3_keys)
if (anyNA(xlw3_rows)) {
  stop("Every tri-variate CDE event must have matching xLW3 data.")
}

cat("Estimating xxLW3 from pitch trajectories...\n")
estimates <- estimate_xxlw3(
  cde_bat = cde_bat,
  grid_bat = grid_bat,
  xlw3_model = xlw3_model,
  include_iqr = include_iqr
)
model_data$xlw3 <- xlw3_data$xlw3[xlw3_rows]
battedball_xxlw3 <- dplyr::bind_cols(model_data, estimates) |>
  dplyr::mutate(
    residual_xxlw3 = .data$xlw3 - .data$xxlw3,
    pitch_family = dplyr::case_when(
      toupper(as.character(.data$pitch_type)) %in% c("FF", "FC", "SI", "FA") ~ "Fastball",
      toupper(as.character(.data$pitch_type)) %in% c("CH", "FS", "FO") ~ "Offspeed",
      toupper(as.character(.data$pitch_type)) %in% c("CU", "SL", "ST", "SV", "KC") ~ "Breaking ball",
      TRUE ~ "Other"
    ),
    pitch_family = factor(
      .data$pitch_family,
      levels = names(pitch_family_colors)
    )
  )

battedball_valid_rows <- with(
  battedball_xxlw3,
  is.finite(xxlw3) & is.finite(xlw3)
)
n_battedballs_for_r_squared <- sum(battedball_valid_rows)
battedball_r_squared_xxlw3_xlw3 <- if (n_battedballs_for_r_squared >= 2L) {
  stats::cor(
    battedball_xxlw3$xxlw3[battedball_valid_rows],
    battedball_xxlw3$xlw3[battedball_valid_rows]
  )^2
} else {
  NA_real_
}
cat(sprintf(
  "Batted-ball-level R-squared (Pearson r^2) between xxLW3 and xLW3: %.4f (n=%d)\n",
  battedball_r_squared_xxlw3_xlw3,
  n_battedballs_for_r_squared
))

pitcher_pitch_xxlw3 <- battedball_xxlw3 |>
  dplyr::group_by(.data$pitcher_id, .data$pitch_type) |>
  dplyr::summarise(
    n_batted_balls = dplyr::n(),
    n_with_xlw3 = sum(is.finite(.data$xlw3)),
    avg_xxlw3 = mean(.data$xxlw3),
    pitch_family = dplyr::first(.data$pitch_family),
    avg_residual_xxlw3 = if (any(is.finite(.data$residual_xxlw3))) {
      mean(.data$residual_xxlw3[is.finite(.data$residual_xxlw3)])
    } else {
      NA_real_
    },
    .groups = "drop"
  ) |>
  dplyr::mutate(
    avg_xlw3 = .data$avg_xxlw3 + .data$avg_residual_xxlw3
  )

pitcher_pitch_valid_rows <- with(
  pitcher_pitch_xxlw3,
  is.finite(avg_xxlw3) & is.finite(avg_xlw3)
)
n_pitcher_pitch_types_for_r_squared <- sum(pitcher_pitch_valid_rows)
pitcher_pitch_r_squared_xxlw3_xlw3 <- if (
  n_pitcher_pitch_types_for_r_squared >= 2L
) {
  stats::cor(
    pitcher_pitch_xxlw3$avg_xxlw3[pitcher_pitch_valid_rows],
    pitcher_pitch_xxlw3$avg_xlw3[pitcher_pitch_valid_rows]
  )^2
} else {
  NA_real_
}
cat(sprintf(
  paste0(
    "Pitcher-pitch-type-level R-squared (Pearson r^2) between ",
    "avg xxLW3 and avg xLW3: %.4f (n=%d)\n"
  ),
  pitcher_pitch_r_squared_xxlw3_xlw3,
  n_pitcher_pitch_types_for_r_squared
))

cat("Saving play-level results...\n")
saveRDS(
  battedball_xxlw3,
  file = file.path(
    rfcde_ana_dir,
    sprintf("battedball_xxlw3_%s.rds", xlw3_proc_idstr)
  )
)
saveRDS(
  pitcher_pitch_xxlw3,
  file = file.path(
    rfcde_ana_dir,
    sprintf("pitcher_pitch_xxlw3_%s.rds", xlw3_proc_idstr)
  )
)

cat("Summarizing pitcher/pitch type...\n")
source("R/data_loader.R")
years = c(2026)
player <- get_players(years, "./data")
player_name <- player |>
  dplyr::select(player_id, name_full)
pitcher_pitch_xxlw3 <- pitcher_pitch_xxlw3 |>
  dplyr::left_join(player_name, by = dplyr::join_by(pitcher_id == player_id))

cat("Pitches/pitch types with weakest expected contact (xxlw3)\n")
pitcher_pitch_xxlw3 |>
  dplyr::filter(n_batted_balls >= 40) |>
  dplyr::arrange(avg_xxlw3) |>
  dplyr::select(name_full, pitch_type, n_batted_balls, avg_xxlw3, avg_residual_xxlw3) |>
  head(5)


cat("Pitches/pitch types that outperforms their xxlw3 most\n")
pitcher_pitch_xxlw3 |>
  dplyr::filter(n_batted_balls >= 40) |>
  dplyr::arrange(avg_residual_xxlw3) |>
  dplyr::select(name_full, pitch_type, n_batted_balls, avg_xxlw3, avg_residual_xxlw3) |>
  head(5)



plot_scatters <- function(
  plot_data, plot_x_name, plot_y_name, color_name,
  xlabel, ylabel, clabel, plot_save_path, draw_diagonal = FALSE
  ) {
  da_plot <- plot_data |>
    ggplot2::ggplot(
      ggplot2::aes(x = .data[[plot_x_name]], y = .data[[plot_y_name]], color = .data[[color_name]])
    )
  if (draw_diagonal) {
    da_plot = da_plot +
      ggplot2::geom_abline(
        slope = 1,
        intercept = 0,
        linetype = "dashed",
        color = "gray50"
      )
  }
  da_plot = da_plot +
    ggplot2::geom_point(size = 0.5) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      x = xlabel,
      y = ylabel,
      color = clabel
    ) +
    ggplot2::theme_minimal()
  if (color_name == "pitch_family") {
    da_plot <- da_plot +
      ggplot2::scale_color_manual(values = pitch_family_colors, drop = FALSE)
  }

  ggplot2::ggsave(
    filename = plot_save_path,
    plot = da_plot,
    width = 8,
    height = 6,
    units = "in",
    dpi = 300
  )
}

pitcher_qualified_data <- pitcher_pitch_xxlw3 |>
  dplyr::filter(n_batted_balls >= 40)

pitcher_qualified_data |>
  dplyr::filter(
    is.finite(avg_xxlw3),
    is.finite(avg_xlw3),
    !is.na(pitch_type)
  ) |>
  plot_scatters(
    "avg_xlw3", "avg_xxlw3", "pitch_family",
    "Avg. observed contact value", "Avg. pitch-to-contact value", "Pitch family",
    file.path(rfcde_ana_dir, sprintf("avg_xxlw3_vs_xlw3_%s.png", (xlw3_proc_idstr))),
    draw_diagonal = TRUE
  )

pitcher_qualified_data |>
  dplyr::filter(
    is.finite(avg_xxlw3),
    is.finite(avg_residual_xxlw3),
    !is.na(pitch_type)
  ) |>
  plot_scatters(
    "avg_xxlw3", "avg_residual_xxlw3", "pitch_family",
    "Avg. pitch-to-contact value", "Residual value\n(Smaller means pitcher outperforms model)", "Pitch family",
    file.path(rfcde_ana_dir, sprintf("avg_xxlw3_vs_residual_%s.png", (xlw3_proc_idstr)))
  )

pitcher_qualified_data |>
  dplyr::filter(
    is.finite(avg_xlw3),
    is.finite(avg_residual_xxlw3),
    !is.na(pitch_type)
  ) |>
  plot_scatters(
    "avg_xlw3", "avg_residual_xxlw3", "pitch_family",
    "Avg. observed contact value", "Residual value\n(Smaller means pitcher outperforms model)", "Pitch family",
    file.path(rfcde_ana_dir, sprintf("avg_xlw3_vs_residual_%s.png", (xlw3_proc_idstr)))
  )

if (!distribution_y_axis %in% c("count", "probability_mass")) {
  stop("distribution_y_axis must be 'count' or 'probability_mass'.")
}
if (!is.logical(smooth_distributions) || length(smooth_distributions) != 1L ||
    is.na(smooth_distributions)) {
  stop("smooth_distributions must be a single TRUE or FALSE value.")
}
if (!is.numeric(distribution_bins) || length(distribution_bins) != 1L ||
    !is.finite(distribution_bins) || distribution_bins < 1L ||
    distribution_bins != as.integer(distribution_bins)) {
  stop("distribution_bins must be a positive integer.")
}

battedball_distribution_data <- dplyr::bind_rows(
  battedball_xxlw3 |>
    dplyr::transmute(
      value = .data$xlw3,
      metric = "XLW3",
      pitch_family = .data$pitch_family
    ),
  battedball_xxlw3 |>
    dplyr::transmute(
      value = .data$xxlw3,
      metric = "XXLW3",
      pitch_family = .data$pitch_family
    )
) |>
  dplyr::filter(is.finite(.data$value)) |>
  dplyr::mutate(
    metric = factor(.data$metric, levels = c("XLW3", "XXLW3"))
  )

if (nrow(battedball_distribution_data) == 0L) {
  stop("No finite batted-ball xLW3 or xxLW3 values are available to plot.")
}

distribution_value_range <- range(battedball_distribution_data$value)
if (diff(distribution_value_range) == 0) {
  distribution_value_range <- distribution_value_range + c(-0.5, 0.5)
}
distribution_binwidth <- diff(distribution_value_range) / distribution_bins

battedball_distribution_plot <- ggplot2::ggplot(
  battedball_distribution_data,
  ggplot2::aes(x = .data$value)
)
if (smooth_distributions) {
  battedball_distribution_plot <- battedball_distribution_plot +
    ggplot2::geom_density(
      ggplot2::aes(
        y = ggplot2::after_stat(
          if (distribution_y_axis == "count") {
            count * distribution_binwidth
          } else {
            density * distribution_binwidth
          }
        ),
        color = .data$pitch_family
      ),
      fill = NA,
      adjust = 1
    )
} else {
  battedball_distribution_plot <- battedball_distribution_plot +
    ggplot2::geom_histogram(
      ggplot2::aes(
        y = ggplot2::after_stat(
          if (distribution_y_axis == "count") count else count / sum(count)
        ),
        fill = .data$pitch_family
      ),
      binwidth = distribution_binwidth,
      boundary = distribution_value_range[1L],
      position = "identity",
      alpha = 0.45,
      color = NA
    )
}
battedball_distribution_plot <- battedball_distribution_plot +
  ggplot2::facet_grid(metric ~ ., scales = "fixed") +
  ggplot2::scale_x_continuous(
    limits = distribution_value_range,
    expand = ggplot2::expansion(mult = 0.01)
  ) +
  ggplot2::scale_fill_manual(
    values = pitch_family_colors,
    drop = FALSE
  ) +
  ggplot2::scale_color_manual(
    values = pitch_family_colors,
    drop = FALSE
  ) +
  ggplot2::labs(
    x = "Value",
    y = if (distribution_y_axis == "count") "Count" else "Probability mass per bin",
    fill = "Pitch family",
    color = "Pitch family"
  ) +
  ggplot2::theme_minimal()

ggplot2::ggsave(
  filename = file.path(
    rfcde_ana_dir,
    sprintf("battedball_value_distributions_%s.png", xlw3_proc_idstr)
  ),
  plot = battedball_distribution_plot,
  width = 8,
  height = 8,
  units = "in",
  dpi = 300
)
