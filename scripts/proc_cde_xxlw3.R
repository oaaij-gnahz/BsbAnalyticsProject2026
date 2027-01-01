source("R/xlw3.R")
source("R/xxlw3_utils.R")
source("R/evaluation_utils.R")
source("R/data_loader.R")

# identifier for xLW3 model result
xlw3_proc_idstr <- "xgb20261222"
rfcde_results_dir <- "output/rfcde_mvpy20261222_fullbigger"
xlw3_model_path <- sprintf("output/xlw3/xlw3_model_xgb_%s.rds", xlw3_proc_idstr)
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

load_required_rds <- function(path) {
  if (!file.exists(path)) {
    stop(sprintf("Required input file does not exist: %s", path))
  }
  readRDS(path)
}

cat("Loading XLW3 model...\n")
xlw3_model <- load_required_rds(xlw3_model_path)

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

model_data <- cde_data[prediction_rows, , drop = FALSE]

cat("Estimating xxLW3 from pitch trajectories...\n")
estimates <- estimate_xxlw3(
  cde_bat = cde_bat,
  grid_bat = grid_bat,
  xlw3_model = xlw3_model,
  include_iqr = include_iqr
)
model_data$xlw3 <- predict_xlw3(model_data, xlw3_model)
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

cat("Calculating batted-ball-level model performance metrics")
event_metrics <- regression_metrics(
  truth = battedball_xxlw3$xlw3,
  prediction = battedball_xxlw3$xxlw3
)

cat(sprintf(
  paste0(
    "Batted-ball-level metrics (xxLW3 vs xLW3): R-squared %.4f, ",
    "Pearson's R %.4f, RMSE %.4f (n=%d)\n"
  ),
  event_metrics$r_squared,
  event_metrics$pearson_r,
  event_metrics$rmse,
  event_metrics$n_events
))

cat("Summarizing pitcher/pitch type...\n")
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

cat("Loading player names")
years = c(2026)
player <- get_players(years, "./data")
player_name <- player |>
  dplyr::select(player_id, name_full)

pitcher_pitch_xxlw3 <- pitcher_pitch_xxlw3 |>
  dplyr::left_join(player_name, by = dplyr::join_by(pitcher_id == player_id))

pitcher_pitch_metrics <- regression_metrics(
  truth = pitcher_pitch_xxlw3$avg_xlw3,
  prediction = pitcher_pitch_xxlw3$avg_xxlw3
)
cat(sprintf(
  paste0(
    "Pitcher-pitch-type-level metrics (avg xxLW3 vs avg xLW3): ",
    "R-squared %.4f, Pearson's R %.4f, RMSE %.4f (n=%d)\n"
  ),
  pitcher_pitch_metrics$r_squared,
  pitcher_pitch_metrics$pearson_r,
  pitcher_pitch_metrics$rmse,
  pitcher_pitch_metrics$n_events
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

# Look at ranks
pitcher_pitch_xxlw3_with_ranks <- pitcher_pitch_xxlw3 |>
  dplyr::mutate(
    rank_xlw3 = dplyr::min_rank(dplyr::desc(.data$avg_xlw3)),
    rank_xxlw3 = dplyr::min_rank(dplyr::desc(.data$avg_xxlw3))
  )

pitcher_pitch_rank_data <- pitcher_pitch_xxlw3_with_ranks |>
  dplyr::filter(
    is.finite(.data$rank_xlw3),
    is.finite(.data$rank_xxlw3),
    !is.na(.data$pitch_type)
  )

pitcher_pitch_rank_data |>
  plot_scatters(
    "rank_xlw3", "rank_xxlw3", "pitch_family",
    "xLW3 rank (higher value = rank 1)",
    "xxLW3 rank (higher value = rank 1)",
    "Pitch family",
    file.path(
      rfcde_ana_dir,
      sprintf("pitcher_pitch_xlw3_xxlw3_rank_scatter_%s.png", xlw3_proc_idstr)
    )
  )


# Pitches/pitch types that outperforms their xxlw3 most
pitcher_pitch_xxlw3 |>
  dplyr::filter(n_batted_balls >= 40) |>
  dplyr::arrange(avg_residual_xxlw3) |>
  dplyr::select(name_full, pitch_type, n_batted_balls, avg_xxlw3, avg_residual_xxlw3) |>
  head(5) |> 
  gt::gt() |>
  gt::gtsave(file.path(
      rfcde_ana_dir,
      sprintf("overachievers.html")
    ))
# Pitches/pitch types that underperforms their xxlw3 most
pitcher_pitch_xxlw3 |>
  dplyr::filter(n_batted_balls >= 40) |>
  dplyr::arrange(-avg_residual_xxlw3) |>
  dplyr::select(name_full, pitch_type, n_batted_balls, avg_xxlw3, avg_residual_xxlw3) |>
  head(5) |> 
  gt::gt() |>
  gt::gtsave(file.path(
      rfcde_ana_dir,
      sprintf("underachievers.html")
    ))
# Pitches/pitch types that has lowest xxlw3 (expected to induce poor contact)
pitcher_pitch_xxlw3 |>
  dplyr::filter(n_batted_balls >= 40) |>
  dplyr::arrange(avg_xxlw3) |>
  dplyr::select(name_full, pitch_type, n_batted_balls, avg_xxlw3, avg_xlw3, avg_residual_xxlw3) |>
  head(5) |> 
  gt::gt() |>
  gt::gtsave(file.path(
      rfcde_ana_dir,
      sprintf("leaderboard_xxlw3_top_pitchers.html")
    ))
# Pitches/pitch types that has highest xxlw3 (expected to give up solid contact)
pitcher_pitch_xxlw3 |>
  dplyr::filter(n_batted_balls >= 40) |>
  dplyr::arrange(-avg_xxlw3) |>
  dplyr::select(name_full, pitch_type, n_batted_balls, avg_xxlw3, avg_xlw3, avg_residual_xxlw3) |>
  head(5) |> 
  gt::gt() |>
  gt::gtsave(file.path(
      rfcde_ana_dir,
      sprintf("leaderboard_xxlw3_btm_pitchers.html")
    ))

# fit residuals to pitcher, batter and others
fit <- lme4::lmer(residual_xxlw3 ~ (1 | batter_id) + (1 | pitcher_id) + (1 | batter_id:pitcher_id), data = battedball_xxlw3)
var_component <- as.data.frame(lme4::VarCorr(fit))
# check intercept shifts by pitcher/batter
ranefs <- lme4::ranef(fit)
ranefs_df <- as.data.frame(ranefs)
pitcher_effect_df <- ranefs_df |>
  dplyr::filter(grpvar == "pitcher_id") |>
  dplyr::mutate(
    pitcher_id = as.integer(as.character(grp)),
    effect_mean = condval,
    effect_sd = condsd
    ) |>
  dplyr::select(pitcher_id, effect_mean, effect_sd)

batter_effect_df <- ranefs_df |>
  dplyr::filter(grpvar == "batter_id") |>
  dplyr::mutate(
    batter_id = as.integer(as.character(grp)),
    effect_mean = condval,
    effect_sd = condsd
    ) |>
  dplyr::select(batter_id, effect_mean, effect_sd)
batter_nbattedballs <- battedball_xxlw3 |>
  dplyr::group_by(batter_id) |>
  dplyr::summarise(n_batted_balls = dplyr::n())
batter_effect_df <- batter_effect_df |>
  dplyr::left_join(batter_nbattedballs, by = dplyr::join_by(batter_id == batter_id)) |>
  dplyr::left_join(player_name, by = dplyr::join_by(batter_id == player_id))
batter_effect_df |>
  dplyr::arrange(-effect_mean) |>
  head(10)


# join the pitcher effect table with xxLW3 table (all pitch types aggregated)
pitcher_agg_xxlw3_with_effect <- pitcher_pitch_xxlw3 |>
  dplyr::left_join(pitcher_effect_df, by = dplyr::join_by(pitcher_id == pitcher_id) ) |>
  dplyr::group_by(pitcher_id) |>
  dplyr::summarise(
    name_full = dplyr::first(name_full),
    n_batted_balls_total = sum(n_batted_balls),
    effect_mean = dplyr::first(effect_mean),
    effect_sd = dplyr::first(effect_sd),
    avg_xxlw3 = sum(n_batted_balls * avg_xxlw3) / n_batted_balls_total,
    avg_residual_xxlw3 = sum(n_batted_balls * avg_residual_xxlw3) / n_batted_balls_total,
    )

pitcher_agg_xxlw3_with_effect |>
  dplyr::filter(n_batted_balls_total >= 40) |>
  dplyr::arrange(effect_mean) |>
  dplyr::select(pitcher_id, name_full, effect_mean, effect_sd, n_batted_balls_total, avg_xxlw3, avg_residual_xxlw3) |>
  head(10) |>
  gt::gt() |>
  gt::gtsave(file.path(
    rfcde_ana_dir,
    sprintf("leaderboard_xxlw3_residual_randomEffect_top_pitchers.html")
    ))

pitcher_agg_xxlw3_with_effect |>
  dplyr::filter(n_batted_balls_total >= 40) |>
  dplyr::arrange(-effect_mean) |>
  dplyr::select(pitcher_id, name_full, effect_mean, effect_sd, n_batted_balls_total, avg_xxlw3, avg_residual_xxlw3) |>
  head(10) |>
  gt::gt() |>
  gt::gtsave(file.path(
    rfcde_ana_dir,
    sprintf("leaderboard_xxlw3_residual_randomEffect_btm_pitchers.html")
    ))

# save pitcher and batter effects
write.csv(
  pitcher_agg_xxlw3_with_effect,
  file = file.path(
    rfcde_ana_dir,
    sprintf("residual_randomEffect_pitcher.csv")
  ),
  row.names = FALSE
)
write.csv(
  batter_effect_df,
  file = file.path(
    rfcde_ana_dir,
    sprintf("residual_randomEffect_batter.csv")
  ),
  row.names = FALSE
)
# var_signal_3 = var_component |>
#   dplyr::filter(grp == "batter_id") |>
#   dplyr::pull(vcov)
# var_noise_3 = var_component |>
#   dplyr::filter(grp == "Residual") |>
#   dplyr::pull(vcov)
# print(var_signal_3) # \sigma^2_\eta