source("R/data_loader.R")
source("R/utils.R")
require("RcppCNPy")
require("jsonlite")
# remove.packages("RFCDE")
# devtools::load_all("~/R/my_external_libs/RFCDE/r")
# require("RFCDE")
data_dir_statsapi <- "./data"
data_dir_baseballsavant <- "./data"
results_dir <- "output/rfcde_mvpy20261204_9to3/"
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
HELDOUT_SPLIT_NUM <- 5L
HELDOUT_SPLIT_IDX <- 5L
DEBUG_DATASIZE <- -1 # 0 or negative for no debugging

# Specify features
input_feature_names <- c(
  "plate_x", "plate_z", "release_speed", "induced_vert_break",
  "horz_break", "release_pos_x", "release_pos_z", "plate_time", "extension"
)
output_feature_names <- c("launch_speed", "launch_angle", "spray_angle")
writeLines(
  paste(output_feature_names, collapse = ","),
  file.path(results_dir, "response_features.txt")
)
if (DEBUG_DATASIZE > 0){
  data_agg_battedball <- data_agg_battedball[1:DEBUG_DATASIZE, , drop = FALSE]
}
# Keep finite predictor rows and preserve their source order for temporal folds.
input_matrix <- as.matrix(
  data_agg_battedball[, input_feature_names, drop = FALSE]
)

data_with_valid_input <- data_agg_battedball[
  rowSums(is.finite(input_matrix)) == ncol(input_matrix), , drop = FALSE
]
if (!all(c("game_id", "event_index") %in% names(data_with_valid_input))) {
  stop("The input data must contain game_id and event_index for split metadata.")
}
rdspath <- file.path(results_dir, "data_with_valid_input.rds")
saveRDS(data_with_valid_input, file = rdspath)
features_in_good <- data_with_valid_input |>
  dplyr::select(dplyr::all_of(input_feature_names)) |>
  as.matrix()

# Select eligible response rows, then split contiguously in saved-table order.
response_matrix <- as.matrix(
  data_with_valid_input[, output_feature_names, drop = FALSE]
)
if (!is.numeric(response_matrix)) {
  stop("All response features must be numeric.")
}
eligible_indices <- which(
  rowSums(is.finite(response_matrix)) == ncol(response_matrix)
)
split <- make_contiguous_holdout_split(
  eligible_indices,
  HELDOUT_SPLIT_NUM,
  HELDOUT_SPLIT_IDX
)
train_indices <- split$train_indices
heldout_indices <- split$heldout_indices
model_data <- data_with_valid_input[train_indices, , drop = FALSE]
features_in <- model_data |>
  dplyr::select(dplyr::all_of(input_feature_names)) |>
  as.matrix()
features_out <- model_data |>
  dplyr::select(dplyr::all_of(output_feature_names)) |>
  as.matrix()
print(sprintf("[INFO] %d/%d qualifying batted ball events has non-NA feature values",
  length(train_indices)+length(heldout_indices), nrow(data_agg_battedball)))
cat("Input feature size:", dim(features_in), "\n")
cat("Output feature size:", dim(features_out), "\n")
cat("Train rows:", length(train_indices),
    " Held-out rows:", length(heldout_indices), "\n")

split_manifest <- list(
  heldout_split_num = HELDOUT_SPLIT_NUM,
  heldout_split_idx = HELDOUT_SPLIT_IDX,
  eligible_indices = split$eligible_indices,
  fold_id = split$fold_id,
  train_indices = train_indices,
  heldout_indices = heldout_indices,
  train_event_keys = data_with_valid_input[
    train_indices, c("game_id", "event_index"), drop = FALSE
  ],
  heldout_event_keys = data_with_valid_input[
    heldout_indices, c("game_id", "event_index"), drop = FALSE
  ]
)
saveRDS(split_manifest, file.path(results_dir, "split_manifest.rds"))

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
  file.path(results_dir, "features_in_train_row_indices.npy"),
  as.integer(train_indices), mode="w", checkPath=TRUE
)
RcppCNPy::npySave(
  file.path(results_dir, "features_in_full_row_indices.npy"),
  seq_len(nrow(data_with_valid_input)), mode="w", checkPath=TRUE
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
    bandwidth = bandwidth,
    heldout_split_num = HELDOUT_SPLIT_NUM,
    heldout_split_idx = HELDOUT_SPLIT_IDX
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

#%% sanity check post-RFCDE
source("R/cde_proc.R")
cde_pred <- RcppCNPy::npyLoad(
  file.path(results_dir, "cde_pred.npy")
)
prediction_indices <- as.integer(RcppCNPy::npyLoad(
  file.path(results_dir, "prediction_row_indices.npy"), type="integer"
))
if (nrow(cde_pred) != length(prediction_indices) ||
    anyDuplicated(prediction_indices) ||
    any(prediction_indices < 1L | prediction_indices > nrow(data_with_valid_input))) {
  stop("Prediction row indices do not align with data_with_valid_input.")
}
