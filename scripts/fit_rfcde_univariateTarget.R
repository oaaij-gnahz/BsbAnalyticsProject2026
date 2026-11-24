source("R/data_loader.R")
source("R/utils.R")
# remove.packages("RFCDE")
devtools::load_all("~/R/my_external_libs/RFCDE/r")
require("RFCDE")
data_dir_statsapi <- "./data"
data_dir_baseballsavant <- "./data"
battedball_feature <- "spray_angle"
results_dir <- "output/rfcde_univariates_intense/"
years <- list(2026)
load(file="output/processed_data20261118.RData")

if (!dir.exists(results_dir)) {
  dir.create(results_dir, recursive = TRUE)
}
#%% RFCDE Parameters
n_trees <- 500      # Number of trees in the forest
mtry <- 2           # Number of variables to potentially split at in each node
node_size <- 200     # Smallest node size
n_basis <- 15       # Number of basis functions
bandwidth <- "auto"    # Kernel bandwith - used for prediction only


#%% Specify features
input_feature_names <- c(
  "plate_x", "plate_z", "release_speed", "induced_vert_break",
  "horz_break", "release_pos_x", "release_pos_z", "plate_time"
)
output_feature_names <- c("launch_speed", "launch_angle", "spray_angle")

data_with_valid_input <- data_agg_battedball |>
  dplyr::filter(
    dplyr::if_all(dplyr::all_of(input_feature_names), ~ !is.na(.x))
  )
rdspath <- file.path(results_dir, "data_with_valid_input.rds")
saveRDS(data_with_valid_input, file = rdspath)
features_in_good <- data_with_valid_input |>
  dplyr::select(dplyr::all_of(input_feature_names)) |>
  as.matrix()


preds_by_feature <- list()
for (i_bf in seq_along(output_feature_names)) {
  out_feature_name <- output_feature_names[[i_bf]]
  feature_names <- c(input_feature_names, out_feature_name) 
  model_data <- data_with_valid_input |>
    dplyr::filter(
      dplyr::if_all(dplyr::all_of(feature_names), ~ !is.na(.x))
    )
  features_in <- model_data |>
    dplyr::select(dplyr::all_of(input_feature_names)) |>
    as.matrix()
  features_out <- model_data |>
    dplyr::select(out_feature_name) |>
    as.matrix()
  print(sprintf("[INFO] Fitting %s", out_feature_name))
  print(sprintf("[INFO] %d/%d qualifying batted ball events has non-NA feature values",
    nrow(model_data), nrow(data_agg_battedball)))
  cat("Input feature size:", dim(features_in), "\n")
  cat("Output feature size:", dim(features_out), "\n")

  # train it
  print(sprintf("[INFO] Fitting RFCDE"))
  start <- Sys.time()
  rfcde_fit <- RFCDE::RFCDE(
    features_in, features_out,
    n_trees = n_trees, mtry = mtry, 
    node_size = node_size, n_basis = n_basis, 
    fit_oob = FALSE
    )
  print(sprintf("RFCDE fitted in %.2f secs\n",
    as.numeric(difftime(Sys.time(), start, unit = "secs"))
  ))
  grid_out_cde <- make_feature_histogram_grid(features_out)# make grid
  cde_grid_matrix <- do.call(rbind, grid_out_cde$centers) |> t()
  print(sprintf("[INFO] Predicting with RFCDE"))
  start <- Sys.time()
  cde_pred <- predict(
    rfcde_fit, features_in_good,
    response = "CDE", z_grid = cde_grid_matrix, bandwidth = bandwidth
    )
  print(sprintf("RFCDE predictions done in %.2f secs\n",
    as.numeric(difftime(Sys.time(), start, unit = "secs"))
  ))
  rdspath <- file.path(results_dir, sprintf("cde_preds_%s.rds", out_feature_name))
  saveRDS(cde_pred, file = rdspath)
  rdspath <- file.path(results_dir, sprintf("cde_grid_matrix_%s.rds", out_feature_name))
  saveRDS(cde_grid_matrix, file = rdspath)
  preds_by_feature[[out_feature_name]] <- list(
    pred = cde_pred,
    grid = cde_grid_matrix
  )
}

#%% join the predictions and group analysis
source("R/cde_proc.R")

feature_to_inspect <- "spray_angle"
cde_pred        <- preds_by_feature[[feature_to_inspect]]$pred
cde_grid_matrix <- preds_by_feature[[feature_to_inspect]]$grid

bound_df <- cbind_cde_data(data_with_valid_input, cde_pred)
cde_cols <- bound_df$cde_cols
model_data_cde <- bound_df$model_data_cde

group_avg <- model_data_cde |>
  dplyr::group_by(pitcher_id, pitch_type, bat_side) |>
  dplyr::summarise(
    n_batted_balls = dplyr::n(),
    dplyr::across(dplyr::all_of(cde_cols), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

moments <- conditional_density_moments(group_avg, cde_grid_matrix)

moments$mean[1, ]       # mean for the first group
moments$covariance[, , 1] # covariance matrix for the first group
cov <- moments$covariance

moments$cov_trace <- covariance_traces(moments$covariance)
group_avg$avg_response <- moments$mean[, 1, drop = TRUE]
group_avg$var_response <- moments$cov_trace
group_avg$std_response <- sqrt(group_avg$var_response)

player <- get_players(years, data_dir_statsapi)
player_name <- player |>
  dplyr::select(player_id, name_full)

group_avg |>
  dplyr::filter(n_batted_balls > 20) |>
  dplyr::select(pitcher_id, pitch_type, n_batted_balls, avg_response, std_response) |>
  dplyr::left_join(player_name, by = dplyr::join_by(pitcher_id == player_id)) |>
  dplyr::arrange(std_response) |>
  dplyr::select(name_full, pitch_type, n_batted_balls, avg_response, std_response) |>
  dplyr::rename(
    !!sprintf("avg_%s", feature_to_inspect) := avg_response, 
    !!sprintf("std_%s", feature_to_inspect) := std_response) |>
  head(10)

iqr <- conditional_density_iqr(group_avg, cde_grid_matrix)
group_avg_with_iqr <- group_avg |>
  dplyr::mutate(
    !!sprintf("iqr_%s", feature_to_inspect) := iqr$iqr,
    !!sprintf("q25_%s", feature_to_inspect) := iqr$q25,
    !!sprintf("q75_%s", feature_to_inspect) := iqr$q75,
  )
group_avg_with_iqr |>
  dplyr::filter(n_batted_balls > 20) |>
  dplyr::left_join(player_name, by = dplyr::join_by(pitcher_id == player_id)) |>
  dplyr::select(pitcher_id, name_full, pitch_type, n_batted_balls, dplyr::contains("iqr"), dplyr::contains("q25"), dplyr::contains("q75")) |>
  dplyr::arrange(-.data[[sprintf("iqr_%s", feature_to_inspect)]]) |>
  head(10) |>
  gt::gt() |> gt::as_latex() |> sprintf() |> cat()

# 
plot_and_save_onepitch <- function(
    df_group_avg, df_model_data_cde, df_player_name, cde_grid_matrix, pitcher_fullname, 
    pitch_type, bat_side, save_path, x_label, title_str = NULL
  ){
  font_size = 20
  if (is.null(title_str)) {
    title_str <- "Observed distribution"
  }
  pitcher_id <- df_player_name |>
    dplyr::filter(name_full == pitcher_fullname) |>
    dplyr::pull(player_id)
  plot_obj <- plot_group_cde_histograms(
    df_group_avg,
    df_model_data_cde,
    cde_grid_matrix,
    pitcher_id,
    pitch_type,
    bat_side,
    df_player_name,
    x_label,
    title_str,
    n = 10L
  )
  ggplot2::ggsave(
    filename = save_path,
    plot = plot_obj,
    device = ragg::agg_png,
    width = 9,
    height = 6,
    units = "in",
    dpi = 300
  )
}

plot_and_save_onepitch(
  group_avg, model_data_cde, player_name, cde_grid_matrix, 
  "Cristopher Sánchez", "SI", "R", 
  sprintf("%s/sanchez_rfcdeUnivariate_%s_SI.png", results_dir, feature_to_inspect), 
  feature_to_inspect, title_str = "Cristopher Sanchez | SI | R"
)

plot_and_save_onepitch(
  group_avg, model_data_cde, player_name, cde_grid_matrix, 
  "Cristopher Sánchez", "CH", "R", 
  sprintf("%s/sanchez_rfcdeUnivariate_%s_CH.png", results_dir, feature_to_inspect), 
  feature_to_inspect, title_str = "Cristopher Sanchez | CH | R"
)