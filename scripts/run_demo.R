source("scripts/nnls.R")

reference <- read_reference("data/reference.tsv")
counts <- read_tsv("data/mixture_counts.tsv")
truth <- read_tsv("data/truth.tsv")
scenarios <- read_tsv("data/scenarios.tsv")

fit <- fit_panel(reference, counts)
predicted <- fit$fractions
samples <- rownames(predicted)
types <- colnames(predicted)

stopifnot(!anyDuplicated(truth$sample_id), setequal(samples, truth$sample_id))
stopifnot(setequal(types, names(truth)[-1]))
stopifnot(!anyDuplicated(scenarios$sample_id))
stopifnot(setequal(samples, scenarios$sample_id))

# Match truth and scenario labels to the fitted samples.
actual <- as.matrix(truth[match(samples, truth$sample_id), types, drop = FALSE])
scenarios <- scenarios[match(samples, scenarios$sample_id), ]
stopifnot(all(is.finite(actual)), all(actual >= 0))
stopifnot(all(abs(rowSums(actual) - 1) < 1e-10))
stopifnot(all(scenarios$panel_events == fit$qc$panel_events))

group <- paste("Noisy:", scenarios$panel_events, "events")
group[scenarios$scenario == "exact_smoke_test"] <- "Clean"
labels <- c("Clean", "Noisy: 500 events", "Noisy: 2000 events")
stopifnot(setequal(group, labels))

mae <- data.frame()
for (label in labels) {
  rows <- group == label
  error <- abs(predicted[rows, , drop = FALSE] - actual[rows, , drop = FALSE])
  mae <- rbind(mae, data.frame(
    scenario = label, cell_type = types,
    MAE = unname(colMeans(error)), n_mixtures = sum(rows)
  ))
}

dir.create("results", showWarnings = FALSE)
write_tsv <- function(x, name) {
  write.table(x, file.path("results", name), sep = "\t",
              row.names = FALSE, quote = FALSE)
}

write_tsv(data.frame(sample_id = samples, predicted), "panel_signal_fractions.tsv")
write_tsv(data.frame(sample_id = samples, fit$coefficients), "nnls_coefficients.tsv")
write_tsv(fit$qc, "sample_fit_qc.tsv")
write_tsv(mae, "per_cell_type_mae.tsv")
metadata <- data.frame(
  reference_rank = fit$rank,
  condition_number = fit$condition,
  R = R.version.string,
  nnls = as.character(packageVersion("nnls"))
)
write_tsv(metadata, "run_metadata.tsv")

source("scripts/plot_results.R")

source("scripts/plot_diagnostics.R")
