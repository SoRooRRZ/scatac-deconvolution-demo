source("scripts/nnls.R")

reference <- read_reference("data/reference.tsv")
counts <- read_tsv("data/mixture_counts.tsv")
truth <- read_tsv("data/truth.tsv")
fit <- fit_panel(reference, counts)

stopifnot(identical(dim(fit$fractions), c(20L, 4L)), fit$rank == 4)
stopifnot(all(fit$fractions >= 0))
stopifnot(all(abs(rowSums(fit$fractions) - 1) < 1e-10))

clean <- grep("^clean_", rownames(fit$fractions))
rows <- match(rownames(fit$fractions), truth$sample_id)
actual <- as.matrix(truth[rows, colnames(fit$fractions)])
stopifnot(max(abs(fit$fractions[clean, ] - actual[clean, ])) < 1e-8)

# Reversing feature order should not change the estimates.
reversed <- counts[nrow(counts):1, ]
second_fit <- fit_panel(reference, reversed)
stopifnot(isTRUE(all.equal(fit$fractions, second_fit$fractions, tolerance = 1e-12)))

expect_error <- function(expr) {
  stopifnot(inherits(try(expr, silent = TRUE), "try-error"))
}
expect_error(fit_panel(reference, counts[-1, ]))
zero <- counts
zero[, 2] <- 0
expect_error(fit_panel(reference, zero))
cat("All tests passed.\n")
