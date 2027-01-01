source("R/data_loader.R")
source("R/utils.R")
source("R/splithalf_utils.R")
require("RcppCNPy")
require("jsonlite")
# remove.packages("RFCDE")
# devtools::load_all("~/R/my_external_libs/RFCDE/r")
# require("RFCDE")
data_dir_statsapi <- "./data"
data_dir_baseballsavant <- "./data"
results_dir <- "output/rfcde_mvpy20261228_fullbigger_splithalf_stablization/"
years <- list(2026)
preproc_idstr <- "20261222"
data_agg_battedball <- readRDS(file.path(
  "output/preprocessed_data",
  sprintf("data_agg_battedball_%s.rds", preproc_idstr)
))

if (!dir.exists(results_dir)) {
  dir.create(results_dir, recursive = TRUE)
}
#%% RFCDE Parameters
n_trees <- 500      # Number of trees in the forest
mtry <- 2           # Number of variables to potentially split at in each node
node_size <- 500     # Smallest node size
n_basis <- 15       # Number of basis functions
bandwidth <- "auto"    # Kernel bandwith - used for prediction only
N_SPLITS <- 5L
DEBUG_DATASIZE <- -1 # 0 or negative for no debugging
DEBUG_SEED <- 20261222L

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
if (!is.numeric(DEBUG_DATASIZE) || length(DEBUG_DATASIZE) != 1L ||
    !is.finite(DEBUG_DATASIZE) ||
    DEBUG_DATASIZE != as.integer(DEBUG_DATASIZE)) {
  stop("DEBUG_DATASIZE must be a single finite integer.")
}

# Split by game date before filtering so fold indices refer to the source data.
season_splits <- split_events_by_game_date(
  data_agg_battedball,
  n_splits = N_SPLITS,
  game_id_col = "game_id",
  game_date_col = "game_date"
)

input_matrix <- as.matrix(
  data_agg_battedball[, input_feature_names, drop = FALSE]
)
input_finite <- rowSums(is.finite(input_matrix)) == ncol(input_matrix)
response_matrix_all <- as.matrix(
  data_agg_battedball[, output_feature_names, drop = FALSE]
)
if (!is.numeric(response_matrix_all)) {
  stop("All response features must be numeric.")
}
response_finite <- rowSums(is.finite(response_matrix_all)) ==
  ncol(response_matrix_all)
eligible_all <- input_finite & response_finite

if (!all(c("game_id", "event_index", "game_date") %in%
         names(data_agg_battedball))) {
  stop("The input data must contain game_id, event_index, and game_date for split metadata.")
}

input_source_indices <- which(input_finite)
data_with_valid_input <- data_agg_battedball[
  input_source_indices, , drop = FALSE
]
response_matrix <- response_matrix_all[input_source_indices, , drop = FALSE]
eligible_indices <- which(
  rowSums(is.finite(response_matrix)) == ncol(response_matrix)
)
if (DEBUG_DATASIZE > 0L) {
  n_eligible <- length(eligible_indices)
  if (DEBUG_DATASIZE > n_eligible) {
    stop(sprintf(
      "DEBUG_DATASIZE (%d) exceeds the number of eligible contact events (%d).",
      DEBUG_DATASIZE, n_eligible
    ))
  }
  set.seed(DEBUG_SEED)
  sampled_positions <- sort(
    eligible_indices[sample.int(length(eligible_indices), DEBUG_DATASIZE)]
  )
  data_with_valid_input <- data_with_valid_input[
    sampled_positions, , drop = FALSE
  ]
  input_source_indices <- input_source_indices[sampled_positions]
  response_matrix <- response_matrix[sampled_positions, , drop = FALSE]
  eligible_indices <- seq_len(nrow(data_with_valid_input))
  cat(sprintf(
    "[DEBUG] Randomly sampled %d of %d eligible contact events (seed=%d).\n",
    DEBUG_DATASIZE, n_eligible, DEBUG_SEED
  ))
}
fold_by_source_row <- integer(nrow(data_agg_battedball))
for (fold_idx in seq_len(N_SPLITS)) {
  fold_by_source_row[season_splits$splits[[fold_idx]]$row_indices] <- fold_idx
}

split_summary <- do.call(rbind, lapply(seq_len(N_SPLITS), function(fold_idx) {
  fold <- season_splits$splits[[fold_idx]]
  fold_rows <- fold$row_indices
  eligible_fold_indices <- eligible_indices[
    fold_by_source_row[input_source_indices[eligible_indices]] == fold_idx
  ]
  data.frame(
    split = fold_idx,
    start_date = as.character(fold$start_date),
    end_date = as.character(fold$end_date),
    n_games = fold$n_games,
    n_events = fold$n_rows,
    n_events_finite_input = sum(input_finite[fold_rows]),
    n_events_finite_response = sum(response_finite[fold_rows]),
    n_events_finite_input_and_response = sum(eligible_all[fold_rows]),
    n_train_events = length(eligible_indices) - length(eligible_fold_indices),
    n_test_events = length(eligible_fold_indices)
  )
}))
write.csv(
  split_summary,
  file.path(results_dir, "split_summary.csv"),
  row.names = FALSE
)

saveRDS(data_with_valid_input, file.path(results_dir, "data_with_valid_input.rds"))
features_in_good <- data_with_valid_input |>
  dplyr::select(dplyr::all_of(input_feature_names)) |>
  as.matrix()
python <- Sys.which("python")
if (!nzchar(python)) {
  stop("Could not find Python executable on PATH.")
}

for (fold_idx in seq_len(N_SPLITS-1)) {
  fold <- season_splits$splits[[fold_idx]]
  fold_id_for_eligible <- fold_by_source_row[
    input_source_indices[eligible_indices]
  ]
  heldout_indices <- eligible_indices[fold_id_for_eligible > fold_idx]
  train_indices <- eligible_indices[fold_id_for_eligible <= fold_idx]
  if (!length(train_indices) || !length(heldout_indices)) {
    stop(sprintf(
      "Split %d must have at least one eligible training and testing event.",
      fold_idx
    ))
  }

  split_results_dir <- file.path(results_dir, paste0("cum_split", fold_idx))
  dir.create(split_results_dir, recursive = TRUE, showWarnings = FALSE)
  cat(sprintf(
    paste0(
      "[INFO] Split %d/%d: %s through %s; %d games, %d events; ",
      "%d finite-input events, %d finite-response events, %d eligible events; ",
      "%d training (season to end-date of split) and %d held-out ",
      "(after end-date) eligible events.\n"
    ),
    fold_idx, N_SPLITS, as.character(fold$start_date),
    as.character(fold$end_date), fold$n_games, fold$n_rows,
    sum(input_finite[fold$row_indices]),
    sum(response_finite[fold$row_indices]),
    sum(eligible_all[fold$row_indices]),
    length(train_indices), length(heldout_indices)
  ))

  model_data <- data_with_valid_input[train_indices, , drop = FALSE]
  features_in <- model_data |>
    dplyr::select(dplyr::all_of(input_feature_names)) |>
    as.matrix()
  features_out <- model_data |>
    dplyr::select(dplyr::all_of(output_feature_names)) |>
    as.matrix()
  cat("Input feature size:", dim(features_in), "\n")
  cat("Output feature size:", dim(features_out), "\n")

  split_manifest <- list(
    heldout_split_num = N_SPLITS,
    heldout_split_idx = fold_idx,
    eligible_indices = eligible_indices,
    fold_id = fold_id_for_eligible,
    train_indices = train_indices,
    heldout_indices = heldout_indices,
    train_event_keys = data_with_valid_input[
      train_indices, c("game_id", "event_index"), drop = FALSE
    ],
    heldout_event_keys = data_with_valid_input[
      heldout_indices, c("game_id", "event_index"), drop = FALSE
    ]
  )
  saveRDS(split_manifest, file.path(split_results_dir, "split_manifest.rds"))
  saveRDS(
    data_with_valid_input,
    file.path(split_results_dir, "data_with_valid_input.rds")
  )

  grid_out_cde <- make_feature_histogram_grid(features_out, bins = 10L)
  cde_grid_matrix <- do.call(rbind, grid_out_cde$centers) |> t()
  cat(sprintf("[INFO] Saving split %d feature matrices for Python.\n", fold_idx))
  RcppCNPy::npySave(
    file.path(split_results_dir, "features_in_train.npy"),
    features_in, mode = "w", checkPath = TRUE
  )
  RcppCNPy::npySave(
    file.path(split_results_dir, "features_in_full.npy"),
    features_in_good, mode = "w", checkPath = TRUE
  )
  RcppCNPy::npySave(
    file.path(split_results_dir, "features_in_train_row_indices.npy"),
    as.integer(train_indices), mode = "w", checkPath = TRUE
  )
  RcppCNPy::npySave(
    file.path(split_results_dir, "features_in_full_row_indices.npy"),
    seq_len(nrow(data_with_valid_input)), mode = "w", checkPath = TRUE
  )
  RcppCNPy::npySave(
    file.path(split_results_dir, "features_out_train.npy"),
    features_out, mode = "w", checkPath = TRUE
  )
  RcppCNPy::npySave(
    file.path(split_results_dir, "cde_grid_matrix.npy"),
    cde_grid_matrix, mode = "w", checkPath = TRUE
  )
  jsonlite::write_json(
    list(
      n_trees = n_trees,
      mtry = mtry,
      node_size = node_size,
      n_basis = n_basis,
      bandwidth = bandwidth,
      heldout_split_num = N_SPLITS,
      heldout_split_idx = fold_idx
    ),
    path = file.path(split_results_dir, "model_parameters.json"),
    auto_unbox = TRUE,
    pretty = TRUE
  )

  cat(sprintf("[INFO] Running RFCDE in Python for split %d/%d.\n",
              fold_idx, N_SPLITS))
  start <- Sys.time()
  status <- system2(
    command = python,
    args = c(
      "PY/rfcde_core.py",
      "--data_dir",
      shQuote(split_results_dir)
    ),
    stdout = "",
    stderr = ""
  )
  if (status != 0L) {
    stop(sprintf(
      "Python script failed for split %d with exit status: %d",
      fold_idx, status
    ))
  }
  cat(sprintf(
    "[INFO] Split %d RFCDE completed in %.2f seconds.\n",
    fold_idx,
    as.numeric(difftime(Sys.time(), start, units = "secs"))
  ))

  cde_pred <- RcppCNPy::npyLoad(
    file.path(split_results_dir, "cde_pred.npy")
  )
  prediction_indices <- as.integer(RcppCNPy::npyLoad(
    file.path(split_results_dir, "prediction_row_indices.npy"),
    type = "integer"
  ))
  if (nrow(cde_pred) != length(prediction_indices) ||
      anyDuplicated(prediction_indices) ||
      any(prediction_indices < 1L |
          prediction_indices > nrow(data_with_valid_input))) {
    stop(sprintf(
      "Prediction row indices do not align for split %d.",
      fold_idx
    ))
  }
}
