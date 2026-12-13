read_tsv <- function(path) {
  read.delim(path, check.names = FALSE)
}

read_reference <- function(path) {
  ref <- read_tsv(path)
  stopifnot(names(ref)[1] == "feature_id")
  stopifnot(!anyNA(ref$feature_id), !anyDuplicated(ref$feature_id))
  reference <- as.matrix(ref[, -1, drop = FALSE])
  rownames(reference) <- ref$feature_id
  reference
}

fit_panel <- function(reference, counts) {
  stopifnot(is.numeric(reference), nrow(reference) > 0, ncol(reference) > 0)
  stopifnot(all(is.finite(reference)), all(reference >= 0))
  stopifnot(!is.null(rownames(reference)), !anyNA(rownames(reference)))
  stopifnot(!anyDuplicated(rownames(reference)))
  stopifnot(!is.null(colnames(reference)), !anyNA(colnames(reference)))
  stopifnot(!anyDuplicated(colnames(reference)), all(nzchar(colnames(reference))))
  stopifnot(!"sample_id" %in% colnames(reference))
  stopifnot(names(counts)[1] == "feature_id", ncol(counts) > 1)
  stopifnot(!anyDuplicated(names(counts)), all(nzchar(names(counts))))
  stopifnot(!anyNA(counts$feature_id), !anyDuplicated(counts$feature_id))
  stopifnot(setequal(rownames(reference), counts$feature_id))

  # Match features by ID, not by row order.
  rows <- match(rownames(reference), counts$feature_id)
  observed <- as.matrix(counts[rows, -1, drop = FALSE])
  stopifnot(is.numeric(observed), all(is.finite(observed)))
  stopifnot(all(observed >= 0), all(observed == floor(observed)))
  stopifnot(all(colSums(observed) > 0))

  ids <- rownames(reference)
  stopifnot(all(grepl("^[^:]+:[0-9]+-[0-9]+$", ids)))
  chr <- sub(":.*", "", ids)
  start <- as.numeric(sub("^[^:]+:([0-9]+)-[0-9]+$", "\\1", ids))
  end <- as.numeric(sub(".*-", "", ids))
  width <- end - start
  stopifnot(all(is.finite(width)), all(width > 0))
  for (chromosome in unique(chr)) {
    idx <- which(chr == chromosome)
    idx <- idx[order(start[idx])]
    stopifnot(all(start[idx][-1] >= head(cummax(end[idx]), -1)))
  }

  # Restore interval signal and normalize each column.
  profiles <- reference * width
  stopifnot(all(is.finite(profiles)), all(colSums(profiles) > 0))
  profiles <- sweep(profiles, 2, colSums(profiles), "/")
  mixtures <- sweep(observed, 2, colSums(observed), "/")

  rank <- qr(profiles)$rank
  if (rank < ncol(profiles)) warning("Rank-deficient reference")

  coefficients <- matrix(0, nrow = ncol(mixtures), ncol = ncol(profiles))
  rownames(coefficients) <- colnames(mixtures)
  colnames(coefficients) <- colnames(profiles)

  for (i in seq_len(ncol(mixtures))) {
    fit <- nnls::nnls(profiles, mixtures[, i])
    beta <- coef(fit)
    stopifnot(fit$mode == 1, all(is.finite(beta)), all(beta >= 0))
    stopifnot(sum(beta) > 0)
    coefficients[i, ] <- beta
  }

  # NNLS does not constrain the coefficient sum.
  fractions <- sweep(coefficients, 1, rowSums(coefficients), "/")
  stopifnot(all(abs(rowSums(fractions) - 1) < 1e-10))

  raw_error <- mixtures - profiles %*% t(coefficients)
  error <- mixtures - profiles %*% t(fractions)
  qc <- data.frame(
    sample_id = rownames(fractions),
    panel_events = unname(colSums(observed)),
    coefficient_sum = unname(rowSums(coefficients)),
    raw_fit_rmse = sqrt(colMeans(raw_error^2)),
    normalized_fit_rmse = sqrt(colMeans(error^2))
  )

  list(fractions = fractions, coefficients = coefficients, qc = qc,
       rank = rank, condition = kappa(profiles, exact = TRUE),
       profiles = profiles)
}
