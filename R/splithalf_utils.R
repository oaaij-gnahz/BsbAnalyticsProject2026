#' Split events into chronological game-date folds
#'
#' Games are ordered by date and assigned contiguously to `n_splits` folds.
#' Fold boundaries are chosen to keep the number of games in each fold as
#' balanced as possible, while never splitting games played on the same date
#' across folds. Consequently, folds may differ in size when a date's games
#' cannot be divided without violating the same-day constraint.
#'
#' @param data Event-level data containing game identifiers and dates.
#' @param n_splits Number of chronological folds. Defaults to 2 (split-half).
#' @param game_id_col Column containing game identifiers.
#' @param game_date_col Column containing game dates.
#'
#' @return A list containing the split configuration and one entry per fold.
#'   Each fold entry includes its source row indices, game identifiers, game
#'   count, row count, and date range.
split_events_by_game_date <- function(
    data,
    n_splits = 2L,
    game_id_col = "game_id",
    game_date_col = "date"
) {
  is_scalar_integer <- function(value) {
    is.numeric(value) && length(value) == 1L && is.finite(value) &&
      value == floor(value)
  }

  if (!is.data.frame(data)) {
    stop("data must be a data frame.")
  }
  if (!is_scalar_integer(n_splits) || n_splits < 2L) {
    stop("n_splits must be an integer greater than or equal to 2.")
  }
  n_splits <- as.integer(n_splits)
  required_cols <- c(game_id_col, game_date_col)
  if (!all(required_cols %in% names(data))) {
    stop(sprintf(
      "data must contain game ID and date columns: %s.",
      paste(required_cols, collapse = ", ")
    ))
  }
  if (nrow(data) == 0L) {
    stop("data must contain at least one event row.")
  }

  game_ids <- as.character(data[[game_id_col]])
  game_dates <- as.Date(as.character(data[[game_date_col]]))
  if (anyNA(game_ids) || any(!nzchar(game_ids))) {
    stop("Game identifiers must be present for every event row.")
  }
  if (anyNA(game_dates)) {
    stop("Game dates must be present and parseable for every event row.")
  }

  game_table <- unique(data.frame(
    game_id = game_ids,
    game_date = game_dates,
    stringsAsFactors = FALSE
  ))
  if (anyDuplicated(game_table$game_id)) {
    stop("Each game_id must map to exactly one game date.")
  }
  game_table <- game_table[order(game_table$game_date, game_table$game_id), ]
  date_groups <- sort(unique(game_table$game_date))
  if (length(date_groups) < n_splits) {
    stop("n_splits cannot exceed the number of distinct game dates.")
  }

  games_per_date <- tabulate(
    match(game_table$game_date, date_groups),
    nbins = length(date_groups)
  )
  cumulative_games <- cumsum(games_per_date)
  cut_positions <- integer(n_splits - 1L)
  previous_cut <- 0L

  for (fold_idx in seq_len(n_splits - 1L)) {
    min_cut <- previous_cut + 1L
    max_cut <- length(date_groups) - (n_splits - fold_idx)
    candidates <- seq.int(min_cut, max_cut)
    target_games <- nrow(game_table) * fold_idx / n_splits
    cut_position <- candidates[
      which.min(abs(cumulative_games[candidates] - target_games))
    ]
    cut_positions[fold_idx] <- cut_position
    previous_cut <- cut_position
  }

  date_fold_id <- integer(length(date_groups))
  fold_starts <- c(1L, cut_positions + 1L)
  fold_ends <- c(cut_positions, length(date_groups))
  for (fold_idx in seq_len(n_splits)) {
    date_fold_id[seq.int(fold_starts[fold_idx], fold_ends[fold_idx])] <-
      fold_idx
  }
  game_fold_id <- date_fold_id[match(game_table$game_date, date_groups)]

  splits <- lapply(seq_len(n_splits), function(fold_idx) {
    fold_games <- game_table$game_id[game_fold_id == fold_idx]
    row_indices <- which(game_ids %in% fold_games)
    fold_dates <- game_table$game_date[game_fold_id == fold_idx]
    list(
      split = fold_idx,
      game_ids = fold_games,
      row_indices = as.integer(row_indices),
      n_games = length(fold_games),
      n_rows = length(row_indices),
      start_date = min(fold_dates),
      end_date = max(fold_dates)
    )
  })

  list(
    n_splits = n_splits,
    game_id_col = game_id_col,
    game_date_col = game_date_col,
    splits = splits
  )
}
