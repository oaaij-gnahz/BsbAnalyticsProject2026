source("R/xlw3.R")

proc_idstr <- "xgb20261119"
bivariate_results_dir <- "output/rfcde_bivariate"
spray_results_dir <- "output/rfcde_univariates_intense"
xlw3_model_path <- sprintf("output/xlw3_model_xgb_%s.rds", proc_idstr)
include_iqr <- FALSE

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

# Integrates the xLW3 model over independent launch-speed/angle and spray-angle CDEs.
estimate_xxlw3 <- function(
    cde_launch, grid_launch, cde_spray, grid_spray, xlw3_model,
    include_iqr = FALSE
) {
  if (!is.logical(include_iqr) || length(include_iqr) != 1L ||
      is.na(include_iqr)) {
    stop("include_iqr must be a single TRUE or FALSE value.")
  }
  cde_launch <- as.matrix(cde_launch)
  cde_spray <- as.matrix(cde_spray)
  grid_launch <- as.matrix(grid_launch)
  grid_spray <- as.matrix(grid_spray)

  if (!is.numeric(grid_launch) || ncol(grid_launch) != 2L ||
      nrow(grid_launch) < 2L || any(!is.finite(grid_launch))) {
    stop("grid_launch must be a finite two-column launch-speed/angle grid.")
  }
  if (!is.numeric(grid_spray) || ncol(grid_spray) != 1L ||
      nrow(grid_spray) < 2L || any(!is.finite(grid_spray))) {
    stop("grid_spray must be a finite one-column spray-angle grid.")
  }
  if (nrow(cde_launch) != nrow(cde_spray) || nrow(cde_launch) < 1L) {
    stop("The launch and spray CDE matrices must have the same positive row count.")
  }

  launch_axes <- lapply(seq_len(2L), function(j) {
    sort(unique(grid_launch[, j]))
  })
  spray_axis <- sort(unique(grid_spray[, 1L]))
  n_launch_grid <- prod(lengths(launch_axes))
  if (ncol(cde_launch) != n_launch_grid ||
      length(spray_axis) != nrow(grid_spray) ||
      anyDuplicated(spray_axis) ||
      ncol(cde_spray) != length(spray_axis)) {
    stop("CDE prediction columns must align with their compact grid axes.")
  }
  launch_grid <- expand.grid(
    launch_speed = launch_axes[[1L]],
    launch_angle = launch_axes[[2L]],
    KEEP.OUT.ATTRS = FALSE
  )

  launch_cell_volumes <- as.vector(
    outer(
      grid_axis_weights(launch_axes[[1L]]),
      grid_axis_weights(launch_axes[[2L]])
    )
  )
  spray_cell_volumes <- grid_axis_weights(spray_axis)
  launch_probability <- normalize_cde_rows(
    cde_launch,
    launch_cell_volumes,
    "launch"
  )
  spray_probability <- normalize_cde_rows(
    cde_spray[, match(spray_axis, grid_spray[, 1L]), drop = FALSE],
    spray_cell_volumes,
    "spray"
  )

  spray_grid <- expand.grid(
    launch_speed = launch_axes[[1L]],
    launch_angle = launch_axes[[2L]],
    spray_angle = spray_axis,
    KEEP.OUT.ATTRS = FALSE
  )
  grid_features <- as.matrix(spray_grid)
  colnames(grid_features) <- c("launch_speed", "launch_angle", "spray_angle")
  xlw3_grid <- as.numeric(stats::predict(xlw3_model, newdata = grid_features))
  if (length(xlw3_grid) != nrow(grid_features) ||
      any(!is.finite(xlw3_grid))) {
    stop("The xLW3 model must return one finite prediction per 3D grid point.")
  }

  n_spray_grid <- length(spray_axis)
  xlw3_grid_matrix <- matrix(
    xlw3_grid,
    nrow = n_launch_grid,
    ncol = n_spray_grid
  )
  xxlw3 <- rowSums(
    (launch_probability %*% xlw3_grid_matrix) * spray_probability
  )
  result <- data.frame(xxlw3 = xxlw3)

  if (include_iqr) {
    grid_order <- order(xlw3_grid)
    sorted_xlw3 <- xlw3_grid[grid_order]
    quantile_at <- function(launch_row, spray_row, probability) {
      joint_mass <- as.vector(outer(launch_row, spray_row))[grid_order]
      positive_mass <- which(joint_mass > 0)
      cumulative_mass <- cumsum(joint_mass)[positive_mass]
      stats::approx(
        x = c(0, cumulative_mass),
        y = c(sorted_xlw3[positive_mass[1L]], sorted_xlw3[positive_mass]),
        xout = probability,
        ties = "ordered"
      )$y
    }
    result$q25 <- vapply(seq_len(nrow(launch_probability)), function(i) {
      quantile_at(launch_probability[i, ], spray_probability[i, ], 0.25)
    }, numeric(1))
    result$q75 <- vapply(seq_len(nrow(launch_probability)), function(i) {
      quantile_at(launch_probability[i, ], spray_probability[i, ], 0.75)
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

bivariate_data <- load_required_rds(
  file.path(bivariate_results_dir, "data_with_valid_input.rds")
)
cde_launch <- load_required_rds(
  file.path(bivariate_results_dir, "cde_preds.rds")
)
grid_launch <- load_required_rds(
  file.path(bivariate_results_dir, "cde_grid_matrix.rds")
)
spray_data <- load_required_rds(
  file.path(spray_results_dir, "data_with_valid_input.rds")
)
cde_spray <- load_required_rds(
  file.path(spray_results_dir, "cde_preds_spray_angle.rds")
)
grid_spray <- load_required_rds(
  file.path(spray_results_dir, "cde_grid_matrix_spray_angle.rds")
)
xlw3_model <- load_required_rds(xlw3_model_path)
xlw3_data <- load_required_rds(
  sprintf("output/battedball_with_xlw3_%s.rds", proc_idstr)
)

key_columns <- c("game_id", "event_index")
launch_rows <- complete.cases(
  bivariate_data[, c("launch_speed", "launch_angle"), drop = FALSE]
)
model_data <- bivariate_data[launch_rows, , drop = FALSE]
if (any(!is.finite(as.matrix(model_data[, c("launch_speed", "launch_angle")]))) ||
    nrow(model_data) != nrow(cde_launch)) {
  stop("Bivariate CDE rows must align with events having observed launch speed and angle.")
}
if (nrow(spray_data) != nrow(cde_spray)) {
  stop("Spray-angle CDE rows must align with the spray input data.")
}

launch_keys <- event_key(model_data, key_columns)
spray_keys <- event_key(spray_data, key_columns)
xlw3_keys <- event_key(xlw3_data, key_columns)
if (anyDuplicated(launch_keys) || anyDuplicated(spray_keys) ||
    anyDuplicated(xlw3_keys)) {
  stop("Event keys must be unique in the RFCDE and xLW3 input data.")
}
spray_rows <- match(launch_keys, spray_keys)
xlw3_rows <- match(launch_keys, xlw3_keys)
if (anyNA(spray_rows) || anyNA(xlw3_rows)) {
  stop("Every bivariate CDE event must have matching spray CDE and xLW3 data.")
}

estimates <- estimate_xxlw3(
  cde_launch = cde_launch,
  grid_launch = grid_launch,
  cde_spray = cde_spray[spray_rows, , drop = FALSE],
  grid_spray = grid_spray,
  xlw3_model = xlw3_model,
  include_iqr = include_iqr
)
model_data$xlw3 <- xlw3_data$xlw3[xlw3_rows]
battedball_xxlw3 <- dplyr::bind_cols(model_data, estimates) |>
  dplyr::mutate(residual_xxlw3 = .data$xlw3 - .data$xxlw3)

pitcher_pitch_xxlw3 <- battedball_xxlw3 |>
  dplyr::group_by(.data$pitcher_id, .data$pitch_type) |>
  dplyr::summarise(
    n_batted_balls = dplyr::n(),
    n_with_xlw3 = sum(is.finite(.data$xlw3)),
    avg_xxlw3 = mean(.data$xxlw3),
    avg_residual_xxlw3 = if (any(is.finite(.data$residual_xxlw3))) {
      mean(.data$residual_xxlw3[is.finite(.data$residual_xxlw3)])
    } else {
      NA_real_
    },
    .groups = "drop"
  )

saveRDS(
  battedball_xxlw3,
  file = sprintf("output/battedball_xxlw3_%s.rds", proc_idstr)
)
saveRDS(
  pitcher_pitch_xxlw3,
  file = sprintf("output/pitcher_pitch_xxlw3_%s.rds", proc_idstr)
)

source("R/data_loader.R")
years = c(2026)
player <- get_players(years, "./data")
player_name <- player |>
  dplyr::select(player_id, name_full)
pitcher_pitch_xxlw3 <- pitcher_pitch_xxlw3 |>
  dplyr::left_join(player_name, by = dplyr::join_by(pitcher_id == player_id))
pitcher_pitch_xxlw3 |>
  dplyr::filter(n_batted_balls >= 40) |>
  dplyr::arrange(avg_xxlw3) |>
  dplyr::select(name_full, pitch_type, n_batted_balls, avg_xxlw3, avg_residual_xxlw3) |>
  head(5)

pitcher_pitch_xxlw3 |>
  dplyr::filter(n_batted_balls >= 40) |>
  dplyr::arrange(avg_residual_xxlw3) |>
  dplyr::select(name_full, pitch_type, n_batted_balls, avg_xxlw3, avg_residual_xxlw3) |>
  head(5)
