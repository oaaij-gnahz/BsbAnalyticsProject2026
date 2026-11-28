source("R/data_loader.R")
source("R/utils.R")
require("RcppCNPy")
require("jsonlite")
# remove.packages("RFCDE")
# devtools::load_all("~/R/my_external_libs/RFCDE/r")
# require("RFCDE")
data_dir_statsapi <- "./data"
data_dir_baseballsavant <- "./data"
results_dir <- "output/rfcde_mvpy/"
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
output_feature_names <- c("launch_speed", "launch_angle", "spray_angle")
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

grid_out_cde <- make_feature_histogram_grid(features_out)# make grid
cde_grid_matrix <- do.call(rbind, grid_out_cde$centers) |> t()
# save input/output/parameters
print(sprintf("[INFO] Saving feature matrices/vectors to .npy files for Python"))
RcppCNPy::npySave(
  file.path(results_dir, "features_in_train.npy"),
  features_in, mode="w", checkPath=TRUE
)
RcppCNPy::npySave(
  file.path(results_dir, "features_in_full.npy"),
  features_in_good, mode="w", checkPath=TRUE
)
RcppCNPy::npySave(
  file.path(results_dir, "features_out_train.npy"),
  features_out, mode="w", checkPath=TRUE
)
RcppCNPy::npySave(
  file.path(results_dir, "cde_grid_matrix.npy"),
  cde_grid_matrix, mode="w", checkPath=TRUE
)
jsonlite::write_json(
  list(
    n_trees = n_trees,
    mtry = mtry,
    node_size = node_size,
    n_basis = n_basis,
    bandwidth = bandwidth
  ),
  path = file.path(results_dir, "model_parameters.json"),
  auto_unbox = TRUE,
  pretty = TRUE
)


# fit and predict
print(sprintf("[INFO] Running RFCDE in Python"))
start <- Sys.time()

python <- Sys.which("python")
status <- system2(
  command = python,
  args = c(
    "PY/rfcde_core.py",
    "--data_dir",
    shQuote(results_dir)
  ),
  stdout = "",
  stderr = ""
)
if (status != 0L) {
  stop("Python script failed with exit status: ", status)
}
print(sprintf("RFCDE done in %.2f secs\n",
  as.numeric(difftime(Sys.time(), start, unit = "secs"))
))

#%% join the predictions and group analysis
source("R/cde_proc.R")
cde_pred <- RcppCNPy::npyLoad(
  file.path(results_dir, "cde_pred.npy")
)
bound_df <- cbind_cde_data(data_with_valid_input, cde_pred)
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

moments <- conditional_density_moments(group_avg, cde_grid_matrix)
# TODO calculate and mutate columns for mean and var for each response variable