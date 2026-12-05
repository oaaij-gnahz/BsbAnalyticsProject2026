make_feature_histogram_grid <- function(x, bins = 20L) {
  if (!is.matrix(x) || !is.numeric(x) || ncol(x) == 0L) {
    stop("x must be a non-empty numeric matrix.")
  }

  d <- ncol(x)
  if (length(bins) != 1L && length(bins) != d) {
    stop("bins must have length 1 or one value per column of x.")
  }
  if (length(bins) == 1L) bins <- rep(bins, d)
  if (any(!is.finite(bins)) || any(bins < 1) || any(bins != floor(bins))) {
    stop("bins must contain positive integers.")
  }
  bins <- as.integer(bins)

  # Use only rows with finite values in every dimension.
  x <- x[apply(is.finite(x), 1L, all), , drop = FALSE]
  if (nrow(x) == 0L) stop("x has no rows with finite values in every column.")

  breaks <- lapply(seq_len(d), function(j) {
    limits <- range(x[, j])
    if (limits[1L] == limits[2L]) limits <- limits + c(-0.5, 0.5)
    seq(limits[1L], limits[2L], length.out = bins[j] + 1L)
  })

  centers <- lapply(breaks, function(b) (b[-1L] + b[-length(b)]) / 2)


  list(
    breaks = breaks,
    centers = centers
  )
}

make_contiguous_holdout_split <- function(
    eligible_indices,
    split_num = 0L,
    split_idx = 1L
) {
  is_scalar_integer <- function(value) {
    is.numeric(value) && length(value) == 1L && is.finite(value) &&
      value == floor(value)
  }
  if (!is.numeric(eligible_indices) || any(!is.finite(eligible_indices)) ||
      any(eligible_indices < 1) ||
      any(eligible_indices != floor(eligible_indices)) ||
      anyDuplicated(eligible_indices)) {
    stop("eligible_indices must contain unique positive integer row positions.")
  }
  if (!is_scalar_integer(split_num) || split_num < 0) {
    stop("split_num must be a non-negative integer.")
  }
  if (!is_scalar_integer(split_idx) || split_idx < 1) {
    stop("split_idx must be a positive integer.")
  }
  eligible_indices <- as.integer(eligible_indices)
  split_num <- as.integer(split_num)
  split_idx <- as.integer(split_idx)
  if (!length(eligible_indices)) {
    stop("At least one eligible row is required for model training.")
  }
  if (split_num == 0L) {
    return(list(
      eligible_indices = eligible_indices,
      train_indices = eligible_indices,
      heldout_indices = integer(),
      fold_id = integer(length(eligible_indices))
    ))
  }
  if (split_num < 2L) {
    stop("Enabled holdout requires split_num >= 2.")
  }
  if (split_idx > split_num) {
    stop("split_idx must be between 1 and split_num.")
  }
  if (length(eligible_indices) < split_num) {
    stop("split_num cannot exceed the number of eligible rows.")
  }

  fold_sizes <- rep.int(length(eligible_indices) %/% split_num, split_num)
  remainder <- length(eligible_indices) %% split_num
  if (remainder > 0L) {
    fold_sizes[seq_len(remainder)] <- fold_sizes[seq_len(remainder)] + 1L
  }
  fold_id <- rep.int(seq_len(split_num), fold_sizes)
  heldout_mask <- fold_id == split_idx
  list(
    eligible_indices = eligible_indices,
    train_indices = eligible_indices[!heldout_mask],
    heldout_indices = eligible_indices[heldout_mask],
    fold_id = fold_id
  )
}