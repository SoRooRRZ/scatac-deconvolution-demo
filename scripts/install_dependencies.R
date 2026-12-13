# Single non-base R dependency. Actual installed version is recorded in run_metadata.tsv.
if (!requireNamespace("nnls", quietly = TRUE)) {
  install.packages("nnls", repos = "https://cloud.r-project.org")
}
