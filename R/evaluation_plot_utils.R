# The function samples 10 events for the named pitcher and saves one PNG per
# feature pair plus a pitch-location PNG. `cde_unit` selects density or cell
# probability mass for the joint and marginal comparisons.
#' Plot sampled events against their RFCDE and empirical distributions.
#' @param pitcher_name Character scalar full name of the pitcher.
#' @param player_name Data frame with unique `player_id` and `name_full` columns.
#' @param plot_context Named list containing the evaluation data, grids, predictions, baseline bins, plot metadata columns, output directory, and default CDE unit.
#' @param pitch_type Optional character scalar restricting events to one pitch type.
#' @param bat_side Optional character scalar restricting events to `"L"` or `"R"`.
#' @param event_keys Optional data frame with `game_id` and `event_index` columns selecting exact events in order.
#' @param seed Optional integer seed used when randomly sampling events.
#' @param viz_subdir Character scalar output subdirectory relative to the context's results directory.
#' @param cde_unit Character scalar, either `"density"` or `"mass"`; defaults to the context's CDE unit.
#' @param n_examples Positive integer maximum number of events to plot.
#' @return A list of character vectors containing the PNG paths created for each sampled event.
plot_pitcher_examples <- function(
    pitcher_name,
    player_name = NULL,
    plot_context = NULL,
    pitch_type = NULL,
    bat_side = NULL,
    event_keys = NULL,
    seed = NULL,
    viz_subdir = "examples_viz",
    cde_unit = NULL,
    n_examples = 10L
) {
  context_fields <- c(
    "results_dir", "required_columns", "plot_metadata_columns",
    "feature_names", "valid_data", "valid_pred", "grid", "cell_volumes",
    "model_mass", "baseline_data", "baseline_linear_bin",
    "baseline_bin_matrix", "grid_dimensions", "axis_widths", "grid_axes",
    "cde_unit"
  )
  if (!is.list(plot_context) ||
      !all(context_fields %in% names(plot_context))) {
    stop("plot_context must provide all required evaluation and plotting fields.")
  }
  if (is.null(player_name)) {
    player_name <- plot_context$player_name
  }
  if (!is.data.frame(player_name) ||
      !all(c("player_id", "name_full") %in% names(player_name))) {
    stop("player_name must contain player_id and name_full columns, or plot_context must provide player_name.")
  }
  results_dir <- plot_context$results_dir
  required_columns <- plot_context$required_columns
  plot_metadata_columns <- plot_context$plot_metadata_columns
  feature_names <- plot_context$feature_names
  valid_data <- plot_context$valid_data
  valid_pred <- plot_context$valid_pred
  grid <- plot_context$grid
  cell_volumes <- plot_context$cell_volumes
  model_mass <- plot_context$model_mass
  baseline_data <- plot_context$baseline_data
  baseline_linear_bin <- plot_context$baseline_linear_bin
  baseline_bin_matrix <- plot_context$baseline_bin_matrix
  grid_dimensions <- plot_context$grid_dimensions
  axis_widths <- plot_context$axis_widths
  grid_axes <- plot_context$grid_axes
  if (is.null(cde_unit)) cde_unit <- plot_context$cde_unit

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
  if (!is.null(bat_side) &&
      (length(bat_side) != 1L || is.na(bat_side) ||
       !bat_side %in% c("L", "R"))) {
    stop("bat_side must be NULL, 'L', or 'R'.")
  }
  if (!is.null(bat_side) && !"bat_side" %in% names(valid_data)) {
    stop("valid_data must include bat_side when bat_side filtering is requested.")
  }
  candidate_rows <- which(
    as.character(valid_data$pitcher_id) == as.character(pitcher_id)
  )
  if (!is.null(pitch_type)) {
    candidate_rows <- candidate_rows[
      as.character(valid_data$pitch_type[candidate_rows]) ==
        as.character(pitch_type)
    ]
  }
  if (!is.null(bat_side)) {
    candidate_rows <- candidate_rows[
      as.character(valid_data$bat_side[candidate_rows]) ==
        as.character(bat_side)
    ]
  }
  if (!length(candidate_rows)) {
    stop(sprintf(
      "No valid batted-ball events found for pitcher %s with the requested filters.",
      pitcher_name
    ))
  }

  output_dir <- file.path(results_dir, viz_subdir)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(output_dir)) {
    stop("Could not create the examples_viz output directory.")
  }

  if (!is.null(event_keys)) {
    if (!is.data.frame(event_keys) ||
        !all(c("game_id", "event_index") %in% names(event_keys))) {
      stop("event_keys must be a data frame containing game_id and event_index.")
    }
    if (!nrow(event_keys)) {
      stop("event_keys must contain at least one event.")
    }
    if (anyNA(event_keys$game_id) || anyNA(event_keys$event_index)) {
      stop("event_keys cannot contain missing game_id or event_index values.")
    }
    if (!all(c("game_id", "event_index") %in% names(valid_data))) {
      stop("valid_data must include game_id and event_index for explicit event selection.")
    }
    requested_key <- paste(
      as.character(event_keys$game_id),
      as.character(event_keys$event_index),
      sep = "\034"
    )
    if (anyDuplicated(requested_key)) {
      stop("event_keys must contain unique game_id + event_index combinations.")
    }
    valid_key <- paste(
      as.character(valid_data$game_id),
      as.character(valid_data$event_index),
      sep = "\034"
    )
    if (anyDuplicated(valid_key)) {
      stop("valid_data contains duplicate game_id + event_index combinations.")
    }
    selected_rows <- match(requested_key, valid_key)
    missing_keys <- is.na(selected_rows)
    if (any(missing_keys)) {
      stop(sprintf(
        "event_keys contains %d event(s) absent from valid_data.",
        sum(missing_keys)
      ))
    }
    selected_rows <- selected_rows[selected_rows %in% candidate_rows]
    if (length(selected_rows) != nrow(event_keys)) {
      stop("One or more event_keys do not match the requested pitcher, pitch type, and batter-handedness filters.")
    }
    sampled_rows <- selected_rows
  } else {
    if (length(n_examples) != 1L || is.na(n_examples) ||
        !is.finite(n_examples) || n_examples < 1L ||
        n_examples != as.integer(n_examples)) {
      stop("n_examples must be a positive integer.")
    }
    if (!is.null(seed) &&
        (length(seed) != 1L || is.na(seed) ||
         !is.finite(seed) || seed != as.integer(seed))) {
      stop("seed must be NULL or a finite integer.")
    }
    n_sample <- min(as.integer(n_examples), length(candidate_rows))
    if (n_sample < n_examples) {
      warning(sprintf(
        "Pitcher %s has only %d prediction-covered events; plotting those.",
        pitcher_name, n_sample
      ))
    }
    if (!is.null(seed)) set.seed(as.integer(seed))
    sampled_rows <- sample(candidate_rows, size = n_sample)
  }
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
    #' Convert a plot-label value to a filesystem-safe character token.
    #' @param value Atomic value to sanitize for use in a filename.
    #' @return A character scalar with non-alphanumeric punctuation replaced by underscores.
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

      #' Draw a joint-density ggplot for one prediction value column.
      #' @param value_column Character scalar naming the value column in `pair_plot_data`.
      #' @param plot_title Character scalar title for the plot.
      #' @return A ggplot object with grid-cell tiles and the observed response point.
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
