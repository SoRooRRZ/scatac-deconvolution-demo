# Run from the repository root: Rscript tests/test_demo.R
source("scripts/run_demo.R")
stopifnot(requireNamespace("nnls", quietly = TRUE))
source("scripts/prepare_panel.R")
reference <- readRDS("data/panel.rds")$marker_signature
counts <- read_tsv("data/mixture_counts.tsv")
truth <- read_tsv("data/truth.tsv")
fit <- fit_panel(reference, counts)
stopifnot(identical(dim(fit$fractions), c(20L, 4L)), fit$rank == 4L)
clean <- grep("^clean_", rownames(fit$fractions))
expected <- as.matrix(truth[match(rownames(fit$fractions), truth$sample_id),
                            colnames(fit$fractions), drop = FALSE])
stopifnot(max(abs(fit$fractions[clean, ] - expected[clean, ])) < 1e-8)
# Changing the feature row order must not alter estimates.
reordered <- fit_panel(reference, counts[rev(seq_len(nrow(counts))), , drop = FALSE])
stopifnot(isTRUE(all.equal(fit$fractions, reordered$fractions, tolerance = 1e-12)))
# Reject missing features and zero-event mixtures.
expect_error <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
expect_error(fit_panel(reference, counts[-1L, ]))
zero <- counts; zero[[2L]] <- 0L
expect_error(fit_panel(reference, zero))
cat("Smoke test, alignment, invalid-input and repeatability checks passed.\n")
