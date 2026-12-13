#!/usr/bin/env Rscript
# Standalone demonstration on fully synthetic accessibility profiles.
# Run from the repository root with Rscript scripts/run_demo.R.
read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
write_tsv <- function(x, path) write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)

fit_panel <- function(reference, counts) {
  stopifnot(is.matrix(reference), is.numeric(reference), nrow(reference) > 0L,
            ncol(reference) > 0L, all(is.finite(reference)), all(reference >= 0),
            !is.null(rownames(reference)), !anyNA(rownames(reference)),
            !anyDuplicated(rownames(reference)), !is.null(colnames(reference)),
            !anyNA(colnames(reference)), all(nzchar(colnames(reference))),
            !anyDuplicated(colnames(reference)),
            !"sample_id" %in% colnames(reference),
            is.data.frame(counts), ncol(counts) >= 2L,
            identical(names(counts)[1L], "feature_id"), !anyDuplicated(names(counts)),
            all(nzchar(names(counts))), !anyNA(counts$feature_id),
            !anyDuplicated(counts$feature_id),
            setequal(rownames(reference), counts$feature_id))
  ids <- rownames(reference)
  stopifnot(all(grepl("^[^:]+:[0-9]+-[0-9]+$", ids)))
  chr <- sub(":.*", "", ids)
  lo <- as.numeric(sub("^[^:]+:([0-9]+)-[0-9]+$", "\\1", ids))
  hi <- as.numeric(sub(".*-", "", ids))
  widths <- hi - lo
  stopifnot(all(is.finite(widths)), all(widths > 0))
  for (idx in split(seq_along(ids), chr)) {
    idx <- idx[order(lo[idx], hi[idx])]
    if (length(idx) > 1L) stopifnot(all(lo[idx][-1L] >= head(cummax(hi[idx]), -1L)))
  }
  aligned <- as.matrix(counts[match(ids, counts$feature_id), -1L, drop = FALSE])
  stopifnot(is.numeric(aligned), all(is.finite(aligned)), all(aligned >= 0),
            all(aligned == floor(aligned)), all(colSums(aligned) > 0))
  integrated <- reference * widths
  stopifnot(all(is.finite(integrated)), all(colSums(integrated) > 0))
  P <- sweep(integrated, 2L, colSums(integrated), "/")
  Y <- sweep(aligned, 2L, colSums(aligned), "/")
  if (qr(P)$rank < ncol(P)) warning("Rank-deficient reference: coefficients may not be identifiable.")
  B <- matrix(NA_real_, nrow = ncol(Y), ncol = ncol(P),
              dimnames = list(colnames(Y), colnames(P)))
  for (i in seq_len(ncol(Y))) {
    fitted <- nnls::nnls(P, Y[, i])
    beta <- as.numeric(coef(fitted))
    stopifnot(fitted$mode == 1L, all(is.finite(beta)), all(beta >= 0), sum(beta) > 0)
    B[i, ] <- beta
  }
  fractions <- sweep(B, 1L, rowSums(B), "/")
  stopifnot(all(abs(rowSums(fractions) - 1) < 1e-10))
  raw_resid <- Y - P %*% t(B)
  resid <- Y - P %*% t(fractions)
  qc <- data.frame(sample_id = rownames(B), panel_events = unname(colSums(aligned)),
                   coefficient_sum = unname(rowSums(B)),
                   raw_fit_rmse = sqrt(colMeans(raw_resid^2)),
                   normalized_fit_rmse = sqrt(colMeans(resid^2)),
                   check.names = FALSE)
  list(fractions = fractions, coefficients = B, qc = qc,
       rank = qr(P)$rank, condition = kappa(P, exact = TRUE))
}

benchmark <- function(fit, truth, scenarios, output_dir) {
  pred <- fit$fractions
  stopifnot(identical(names(truth)[1L], "sample_id"), !anyDuplicated(truth$sample_id),
            setequal(names(truth)[-1L], colnames(pred)),
            setequal(truth$sample_id, rownames(pred)), !anyDuplicated(scenarios$sample_id),
            setequal(scenarios$sample_id, rownames(pred)))
  actual <- as.matrix(truth[match(rownames(pred), truth$sample_id), colnames(pred), drop = FALSE])
  scenario <- scenarios[match(rownames(pred), scenarios$sample_id), , drop = FALSE]
  stopifnot(is.numeric(actual), all(is.finite(actual)), all(actual >= 0),
            all(abs(rowSums(actual) - 1) < 1e-10),
            all(scenario$panel_events == fit$qc$panel_events))
  group <- ifelse(scenario$scenario == "exact_smoke_test", "Clean",
                  paste0("Noisy: ", scenario$panel_events, " events"))
  labels <- c("Clean", "Noisy: 500 events", "Noisy: 2000 events")
  stopifnot(setequal(group, labels))
  abs_error <- abs(pred - actual)
  mae <- do.call(rbind, lapply(labels, function(g) {
    data.frame(scenario = g, cell_type = colnames(pred),
               MAE = unname(colMeans(abs_error[group == g, , drop = FALSE])),
               n_mixtures = sum(group == g))
  }))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  as_table <- function(x) data.frame(sample_id = rownames(x), x, check.names = FALSE)
  write_tsv(as_table(pred), file.path(output_dir, "panel_signal_fractions.tsv"))
  write_tsv(as_table(fit$coefficients), file.path(output_dir, "nnls_coefficients.tsv"))
  write_tsv(fit$qc, file.path(output_dir, "sample_fit_qc.tsv"))
  write_tsv(mae, file.path(output_dir, "per_cell_type_mae.tsv"))
  write_tsv(data.frame(reference_rank = fit$rank, condition_number = fit$condition,
                       R = R.version.string, nnls = as.character(packageVersion("nnls"))),
            file.path(output_dir, "run_metadata.tsv"))
  # Plot all four cell types, with each scenario in a separate panel.
  grDevices::png(file.path(output_dir, "true_vs_estimated.png"), width = 1800,
                 height = 750, res = 170)
  on.exit(grDevices::dev.off(), add = TRUE)
  par(mfrow = c(1, 3), mar = c(4, 4, 3, 1), oma = c(2.5, 0, 0, 0))
  colors <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7")
  for (g in labels) {
    rows <- group == g
    plot(NA, xlim = c(0, 1), ylim = c(0, 1), asp = 1,
         xlab = "True signal fraction", ylab = "Estimated signal fraction", main = g)
    abline(0, 1, col = "grey55", lty = 2)
    for (j in seq_len(ncol(pred))) points(actual[rows, j], pred[rows, j],
                                         col = colors[j], pch = 16 + j, cex = 0.9)
    if (g == "Clean") legend("topleft", legend = colnames(pred), col = colors,
                              pch = 17:20, bty = "n", cex = 0.75)
  }
  mtext("Synthetic matched-reference mixtures; not biological validation", side = 1,
        outer = TRUE, line = 0.5, cex = 0.85)
  invisible(mae)
}

run_demo <- function(output_dir = "results") {
  if (!requireNamespace("nnls", quietly = TRUE)) stop("Install R package nnls first.")
  source("scripts/prepare_panel.R", local = TRUE)
  ref <- readRDS("data/panel.rds")$marker_signature
  fit <- fit_panel(ref, read_tsv("data/mixture_counts.tsv"))
  benchmark(fit, read_tsv("data/truth.tsv"), read_tsv("data/scenarios.tsv"), output_dir)
  message("Results written to ", output_dir)
  invisible(fit)
}

if (sys.nframe() == 0L) run_demo()
