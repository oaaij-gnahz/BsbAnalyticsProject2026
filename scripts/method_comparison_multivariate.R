results_dir <- "output/rfcde_bivariate"
required_columns <- c("pitcher_id")
plot_metadata_columns <- c("batter_name", "game_id", "event_index")
CDE_UNIT <- "density" # "density" or "mass"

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
data_columns <- unique(c(required_columns, feature_names, plot_metadata_columns))
if (!all(data_columns %in% names(data_all))) {
  stop("The input data is missing required grouping, response, or plot metadata columns.")
}
# Keep only grouping and response columns. Rows with missing responses are
# removed because the saved prediction matrix contains complete responses.
data <- data_all |>
  dplyr::select(dplyr::all_of(data_columns)) |>
  dplyr::filter(
    dplyr::if_all(dplyr::all_of(feature_names), ~ !is.na(.x))
  )
rm(data_all)

grid_path <- file.path(results_dir, "cde_grid_matrix.rds")
pred_path <- file.path(results_dir, "cde_preds.rds")
cde_grid_compact <- as.matrix(readRDS(grid_path))
pred <- as.matrix(readRDS(pred_path))
# cde_grid_compact: n_axis_points x n_features; pred: n_data_rows x n_grid_points.
if (!is.numeric(cde_grid_compact) || ncol(cde_grid_compact) !=
    length(feature_names) || any(!is.finite(cde_grid_compact))) {
  stop("The compact CDE grid must have one finite numeric column per feature.")
}
if (!is.numeric(pred) || nrow(pred) != nrow(data) ||
    any(!is.finite(pred)) || any(pred < 0)) {
  stop("The CDE prediction matrix must be finite, non-negative, and aligned with the data.")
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

# values is a numeric vector of observed responses; edges are increasing cell
# boundaries. Returns one cell index per value, clamping finite out-of-grid
# values to the nearest edge cell and leaving non-finite values as NA.
bin_observations <- function(values, edges) {
  bins <- findInterval(values, edges, rightmost.closed = TRUE)
  bins[is.finite(values) & values < edges[1L]] <- 1L
  bins[is.finite(values) & values > edges[length(edges)]] <-
    length(edges) - 1L
  bins[!is.finite(values)] <- NA_integer_
  as.integer(bins)
}

# response_matrix: n_data_rows x n_features; finite_response has one flag per row.
response_matrix <- as.matrix(data[, feature_names, drop = FALSE])
finite_response <- rowSums(!is.finite(response_matrix)) == 0L
valid_rows <- which(
  finite_response &
    stats::complete.cases(data[, required_columns, drop = FALSE])
)
stopifnot(length(valid_rows)==nrow(response_matrix), "Expects response matrix to have all valid feature values; found infinite-valued responses")
if (!length(valid_rows)) {
  stop("No samples have finite responses and complete grouping values.")
}
# valid_data: n_valid x selected data columns; valid_pred: n_valid x n_grid_points.
valid_data <- data[valid_rows, , drop = FALSE]
valid_pred <- pred[valid_rows, , drop = FALSE]
n_valid <- nrow(valid_data)
n_grid <- ncol(valid_pred)

# bin_matrix: n_valid x n_features; each entry is the observed value's cell.
bin_matrix <- vapply(seq_along(feature_names), function(j) {
  bin_observations(valid_data[[feature_names[j]]], grid_edges[[j]])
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

# Matrix-vector product integrates each predicted density over the grid;
# model_mass has one normalizing constant per sample. Should be close to 1.0 sans numerical issue
model_mass <- drop(valid_pred %*% cell_volumes)
if (any(!is.finite(model_mass)) || any(model_mass <= 0)) {
  stop("Every valid RFCDE density row must have positive finite integrated mass.")
}
model_loglik <- rep(-Inf, n_valid)
# Select the joint density value at each sample's cell and return one log score.
if (CDE_UNIT == "density") { 
  model_loglik[inside_grid] <- log(
    valid_pred[cbind(which(inside_grid), linear_bin[inside_grid])] /
      model_mass[inside_grid]
  )
} else if (CDE_UNIT == "mass") {
   model_loglik[inside_grid] <- log(
    valid_pred[cbind(which(inside_grid), linear_bin[inside_grid])] /
      model_mass[inside_grid] * cell_volumes[linear_bin[inside_grid]]
  )
} else {
  stop("invalid `CDE_UNIT`: expects 'density' or 'mass'")
}

# model_marginal_loglik: n_valid x n_features, holding one score per feature.
model_marginal_loglik <- matrix(
  -Inf, nrow = n_valid, ncol = length(feature_names),
  dimnames = list(NULL, feature_names)
)
# grid_indices: n_grid_points x n_features; rows map prediction columns to cells.
grid_indices <- arrayInd(seq_len(n_grid), .dim = grid_dimensions)
for (j in seq_along(feature_names)) {
  # marginal_mass: n_valid x number-of-bins-for-feature-j.
  marginal_mass <- matrix(0, nrow = n_valid, ncol = grid_dimensions[j])
  for (bin in seq_len(grid_dimensions[j])) {
    grid_columns <- which(grid_indices[, j] == bin)
    # The selected prediction slice is n_valid x cells-in-this-marginal-bin;
    # summing its volume-weighted columns integrates out all other features.
    marginal_mass[, bin] <- rowSums(
      valid_pred[, grid_columns, drop = FALSE] *
        rep(cell_volumes[grid_columns], each = n_valid)
    ) / model_mass
  }
  observed_bins <- bin_matrix[, j]
  in_range <- !is.na(observed_bins)
  if (CDE_UNIT == "density"){
    model_marginal_loglik[in_range, j] <- log(
      marginal_mass[cbind(which(in_range), observed_bins[in_range])] /
        axis_widths[[j]][observed_bins[in_range]]
    )
  } else if (CDE_UNIT == "mass") {
    model_marginal_loglik[in_range, j] <- log(
      marginal_mass[cbind(which(in_range), observed_bins[in_range])]
    )
  } else {
    stop("invalid `CDE_UNIT`: expects 'density' or 'mass'")
  }
}

# ----------------------------------------------------------------------------
# -------Calculate baseline log likelihoods (by grouping)---------------------
# ----------------------------------------------------------------------------
# Baseline score vectors and matrix have one row per valid sample.
baseline_loglik <- rep(-Inf, n_valid)
baseline_marginal_loglik <- matrix(
  -Inf, nrow = n_valid, ncol = length(feature_names),
  dimnames = list(NULL, feature_names)
)
group_index <- do.call(
  interaction,
  c(unname(valid_data[required_columns]), list(drop = TRUE, lex.order = TRUE))
)
# group_members is a list of sample-row indices, one element per group.
group_members <- split(seq_len(n_valid), group_index, drop = TRUE)
baseline_group_size <- integer(n_valid)

for (members in group_members) {
  group_size <- length(members)
  baseline_group_size[members] <- group_size

  in_group_grid <- members[inside_grid[members]]
  if (length(in_group_grid)) {
    # joint_counts has one count per Cartesian grid cell within this group.
    joint_counts <- tabulate(
      linear_bin[in_group_grid],
      nbins = prod(grid_dimensions)
    )
    observed_counts <- joint_counts[linear_bin[in_group_grid]]
    if (CDE_UNIT == "density") {
      baseline_loglik[in_group_grid] <- log(
        observed_counts / (group_size * cell_volumes[linear_bin[in_group_grid]])
      )
    } else if (CDE_UNIT == "mass") {
      baseline_loglik[in_group_grid] <- log(observed_counts / group_size)
    } else {
      stop("invalid `CDE_UNIT`: expects 'density' or 'mass'")
    }
  }

  for (j in seq_along(feature_names)) {
    in_range <- members[!is.na(bin_matrix[members, j])]
    if (length(in_range)) {
      # marginal_counts has one empirical count per bin on feature j's axis.
      marginal_counts <- tabulate(
        bin_matrix[in_range, j],
        nbins = grid_dimensions[j]
      )
      if (CDE_UNIT == "density") {
        baseline_marginal_loglik[in_range, j] <- log(
          marginal_counts[bin_matrix[in_range, j]] /
            (group_size * axis_widths[[j]][bin_matrix[in_range, j]])
        )
      } else if (CDE_UNIT == "mass") {
        baseline_marginal_loglik[in_range, j] <- log(
          marginal_counts[bin_matrix[in_range, j]] / group_size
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
# Score vectors are aligned event-by-event. Returns one summary row with their
# means, mean finite paired difference, sample count, and paired-score count.
summarize_scores <- function(label, feature, model_scores, baseline_scores,
                             differences) {
  data.frame(
    comparison = label,
    feature = feature,
    rfcde_average_log_likelihood = mean_loglik(model_scores),
    baseline_average_log_likelihood = mean_loglik(baseline_scores),
    rfcde_minus_baseline = mean_loglik(differences),
    n_samples = length(model_scores),
    n_finite_paired_differences = sum(is.finite(differences))
  )
}

summary_table <- rbind(
  summarize_scores(
    "multivariate", NA_character_,
    multivariate_results$rfcde_loglik,
    multivariate_results$baseline_loglik,
    multivariate_results$loglik_difference
  ),
  do.call(rbind, lapply(feature_names, function(feature_name) {
    feature_results <- marginal_results[
      marginal_results$feature == feature_name, , drop = FALSE
    ]
    summarize_scores(
      "marginal", feature_name,
      feature_results$rfcde_loglik,
      feature_results$baseline_loglik,
      feature_results$loglik_difference
    )
  }))
)

saveRDS(
  multivariate_results,
  file = file.path(results_dir, "batted_ball_multivariate_loglikelihood_by_event.rds")
)
saveRDS(
  marginal_results,
  file = file.path(results_dir, "batted_ball_marginal_loglikelihood_by_event.rds")
)
write.csv(
  summary_table,
  file = file.path(results_dir, "batted_ball_multivariate_loglikelihood_summary.csv"),
  row.names = FALSE
)
print(summary_table, row.names = FALSE)

# pitcher_identity is a value from valid_data$pitcher_id. The function samples
# 10 events for that pitcher and saves one PNG per event, returning the paths.
# Each PNG compares joint RFCDE and empirical densities side-by-side, plus both
# marginal density comparisons; observed outcomes are marked on every panel.
plot_pitcher_examples <- function(pitcher_identity) {
  if (length(feature_names) != 2L) {
    stop("Joint example visualizations require exactly two response features.")
  }
  if (!"pitcher_id" %in% names(valid_data)) {
    stop("valid_data must include pitcher_id.")
  }
  pitcher_rows <- which(
    as.character(valid_data$pitcher_id) == as.character(pitcher_identity)
  )
  if (!length(pitcher_rows)) {
    stop(sprintf("No valid batted-ball events found for pitcher %s.",
                 pitcher_identity))
  }
  if (length(pitcher_rows) < 10L) {
    stop(sprintf(
      "Pitcher %s has only %d valid events; 10 are required.",
      pitcher_identity, length(pitcher_rows)
    ))
  }

  output_dir <- file.path(results_dir, "examples_viz")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(output_dir)) {
    stop("Could not create the examples_viz output directory.")
  }

  sampled_rows <- sample(pitcher_rows, size = 10L) # 10 indices into valid_data.
  lapply(sampled_rows, function(sample_row) {
    # model_density and group_counts each have one value per grid cell.
    model_density <- valid_pred[sample_row, ] / model_mass[sample_row]
    group_counts <- tabulate(
      linear_bin[pitcher_rows],
      nbins = nrow(grid)
    )
    baseline_density <- group_counts /
      (length(pitcher_rows) * cell_volumes)

    # joint_plot_data: n_grid_points x (n_features + 4), including cell sizes
    # for correctly sized tiles when grid spacing is not uniform.
    joint_plot_data <- grid
    joint_plot_data$rfcde_density <- model_density
    joint_plot_data$baseline_density <- baseline_density
    joint_plot_data$cell_width <- axis_widths[[1L]][
      match(grid[[1L]], grid_axes[[1L]])
    ]
    joint_plot_data$cell_height <- axis_widths[[2L]][
      match(grid[[2L]], grid_axes[[2L]])
    ]

    # Each marginal density vector has one value per axis grid point and
    # integrates the joint density over all other axes.
    model_marginal_density <- vector("list", length(feature_names))
    for (j in seq_along(feature_names)) {
      marginal_mass <- vapply(seq_len(grid_dimensions[j]), function(bin) {
        grid_columns <- which(grid_indices[, j] == bin)
        sum(model_density[grid_columns] * cell_volumes[grid_columns])
      }, numeric(1))
      model_marginal_density[[j]] <- marginal_mass / axis_widths[[j]]
    }

    # marginal_plot_data has two rows per axis grid point (one per estimate).
    marginal_plot_data <- do.call(rbind, lapply(seq_along(feature_names), function(j) {
      baseline_counts <- tabulate(
        bin_matrix[pitcher_rows, j],
        nbins = grid_dimensions[j]
      )
      baseline_marginal_density <- baseline_counts /
        (length(pitcher_rows) * axis_widths[[j]])
      n_axis_points <- grid_dimensions[j]
      data.frame(
        feature = feature_names[j],
        value = rep(grid_axes[[j]], times = 2L),
        density = c(
          model_marginal_density[[j]],
          baseline_marginal_density
        ),
        distribution = rep(c("RFCDE", "Empirical"), each = n_axis_points)
      )
    }))

    # observed_point is 1 x 2; observed_marginals has one row per feature.
    observed <- valid_data[sample_row, feature_names, drop = FALSE]
    observed_point <- data.frame(
      x = observed[[feature_names[1L]]],
      y = observed[[feature_names[2L]]]
    )
    observed_marginals <- data.frame(
      feature = feature_names,
      value = as.numeric(observed[1L, feature_names, drop = TRUE])
    )

    joint_plot <- function(density_column, title) {
      ggplot2::ggplot(
        joint_plot_data,
        ggplot2::aes(
          x = .data[[feature_names[1L]]],
          y = .data[[feature_names[2L]]],
          fill = .data[[density_column]]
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
          high = if (density_column == "rfcde_density") "#2166AC" else "#B2182B",
          name = "Density"
        ) +
        ggplot2::labs(
          title = title,
          x = feature_names[1L],
          y = feature_names[2L]
        ) +
        ggplot2::theme_minimal()
    }

    model_joint_plot <- joint_plot("rfcde_density", "RFCDE joint density")
    baseline_joint_plot <- joint_plot(
      "baseline_density", "Empirical joint density"
    )
    marginal_plot <- ggplot2::ggplot(
      marginal_plot_data,
      ggplot2::aes(x = value, y = density, color = distribution)
    ) +
      ggplot2::geom_line(linewidth = 0.7) +
      ggplot2::geom_vline(
        data = observed_marginals,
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
        title = "Marginal densities",
        x = NULL,
        y = "Density",
        color = NULL
      ) +
      ggplot2::theme_minimal()

    metadata <- valid_data[sample_row, plot_metadata_columns, drop = FALSE]
    title <- sprintf(
      "Pitcher ID: %s | Batter: %s\nGame ID: %s | Event ID: %s",
      pitcher_identity,
      metadata$batter_name,
      metadata$game_id,
      metadata$event_index
    )
    event_plot <- gridExtra::arrangeGrob(
      model_joint_plot,
      baseline_joint_plot,
      marginal_plot,
      layout_matrix = matrix(c(1L, 2L, 3L, 3L), nrow = 2L, byrow = TRUE),
      top = grid::textGrob(title, gp = grid::gpar(fontsize = 13))
    )

    safe_token <- function(value) {
      gsub("[^A-Za-z0-9_-]+", "_", as.character(value))
    }
    output_path <- file.path(
      output_dir,
      sprintf(
        "pitcher_%s_game_%s_event_%s_row_%d.png",
        safe_token(pitcher_identity),
        safe_token(metadata$game_id),
        safe_token(metadata$event_index),
        valid_rows[sample_row]
      )
    )
    ggplot2::ggsave(
      filename = output_path,
      plot = event_plot,
      width = 13,
      height = 9,
      dpi = 160
    )
    output_path
  }) |>
    unlist(use.names = FALSE)
}

years = c(2026)
source("R/data_loader.R")
player <- get_players(years, "./data")
player_name <- player |>
  dplyr::select(player_id, name_full)
pitcher_fullname <- "Bailey Ober"
pitcher_id <- player_name |>
    dplyr::filter(name_full == pitcher_fullname) |>
    dplyr::pull(player_id)
plot_pitcher_examples(pitcher_id)