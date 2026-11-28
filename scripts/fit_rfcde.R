source("R/data_loader.R")
source("R/utils.R")
# remove.packages("RFCDE")
devtools::load_all("~/R/my_external_libs/RFCDE/r")
require("RFCDE")
data_dir_statsapi <- "./data"
data_dir_baseballsavant <- "./data"
results_dir <- "output/rfcde_bivariate/"
years <- list(2026)
load(file="output/processed_data20261118.RData")

if (!dir.exists(results_dir)) {
  dir.create(results_dir, recursive = TRUE)
}
#%% RFCDE Parameters
n_trees <- 100      # Number of trees in the forest
mtry <- 2           # Number of variables to potentially split at in each node
node_size <- 500     # Smallest node size
n_basis <- 5       # Number of basis functions
bandwidth <- "auto"    # Kernel bandwith - used for prediction only

# Specify features
input_feature_names <- c(
  "plate_x", "plate_z", "release_speed", "induced_vert_break",
  "horz_break", "release_pos_x", "release_pos_z", "plate_time"
)
output_feature_names <- c("launch_speed", "launch_angle")
writeLines(
  paste(output_feature_names, collapse = ","),
  file.path(results_dir, "response_features.txt")
)
# get data with valid input variable values
data_with_valid_input <- data_agg_battedball |>
  dplyr::filter(
    dplyr::if_all(dplyr::all_of(input_feature_names), ~ !is.na(.x))
  )
rdspath <- file.path(results_dir, "data_with_valid_input.rds")
saveRDS(data_with_valid_input, file = rdspath)
features_in_good <- data_with_valid_input |>
  dplyr::select(dplyr::all_of(input_feature_names)) |>
  as.matrix()

# get data with valid input and response variable values to train the data
model_data <- data_with_valid_input |>
  dplyr::filter(
    dplyr::if_all(dplyr::all_of(output_feature_names), ~ !is.na(.x))
  )
features_in <- model_data |>
  dplyr::select(dplyr::all_of(input_feature_names)) |>
  as.matrix()
features_out <- model_data |>
  dplyr::select(dplyr::all_of(output_feature_names)) |>
  as.matrix()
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

# run prediction on the whole set
grid_out_cde <- make_feature_histogram_grid(features_out)# make grid
cde_grid_matrix <- do.call(rbind, grid_out_cde$centers) |> t()
z_grid <- expand.grid(
  lapply(seq_len(ncol(cde_grid_matrix)), function(i) cde_grid_matrix[, i])
)
print(sprintf("[INFO] Predicting with RFCDE"))
start <- Sys.time()
cde_pred <- predict(
  rfcde_fit, features_in,
  response = "CDE", z_grid = z_grid, bandwidth = bandwidth
  )
print(sprintf("RFCDE predictions done in %.2f secs\n",
  as.numeric(difftime(Sys.time(), start, unit = "secs"))
))

rdspath <- file.path(results_dir, "cde_preds.rds")
saveRDS(cde_pred, file = rdspath)
rdspath <- file.path(results_dir, "cde_grid_matrix.rds")
saveRDS(cde_grid_matrix, file = rdspath)

#%% join the predictions and group analysis
source("R/cde_proc.R")

bound_df <- cbind_cde_data(model_data, cde_pred)
cde_cols <- bound_df$cde_cols
model_data_cde <- bound_df$model_data_cde

#%% calculate mean and dispersion
group_avg <- model_data_cde |>
  dplyr::group_by(pitcher_id, pitch_type, bat_side) |>
  dplyr::summarise(
    n_batted_balls = dplyr::n(),
    dplyr::across(dplyr::all_of(cde_cols), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

moments <- conditional_density_moments(group_avg, z_grid)

# TODO calculate and mutate columns for mean and var for each response variable
# cov <- moments$covariance
moments$cov_trace <- covariance_traces(moments$covariance)
response_avg_colnames = list()
response_std_colnames = list()
for (i_feature in seq_along(output_feature_names)) {
  response_varname <- output_feature_names[[i_feature]]
  response_avg_colname <- sprintf("avg_estim_%s", response_varname)
  response_std_colname <- sprintf("std_estim_%s", response_varname)
  group_avg[[response_avg_colname]] <- moments$mean[, i_feature, drop = TRUE]
  group_avg[[response_std_colname]] <- sqrt(moments$covariance[i_feature, i_feature, , drop = TRUE])
  response_avg_colnames[[length(response_avg_colnames)+1]] <- response_avg_colname
  response_std_colnames[[length(response_std_colnames)+1]] <- response_std_colname
}
response_avg_colnames <- as.character(unlist(response_avg_colnames))
response_std_colnames <- as.character(unlist(response_std_colnames))
group_avg$cov_trace <- moments$cov_trace

# visualize players
player <- get_players(years, data_dir_statsapi)
player_name <- player |>
  dplyr::select(player_id, name_full)

group_avg |>
  dplyr::filter(n_batted_balls > 20) |>
  dplyr::select(
    pitcher_id, pitch_type, n_batted_balls,
    dplyr::all_of(response_avg_colnames),
    dplyr::all_of(response_std_colnames),
    cov_trace
    ) |>
  dplyr::left_join(player_name, by = dplyr::join_by(pitcher_id == player_id)) |>
  dplyr::arrange(cov_trace) |>
  dplyr::select(
    name_full, pitch_type, n_batted_balls, 
    dplyr::all_of(response_avg_colnames), 
    dplyr::all_of(response_std_colnames), 
    cov_trace
    ) |>
  head(10) |>
  gt::gt() |> gt::as_latex() |> sprintf() |> cat()