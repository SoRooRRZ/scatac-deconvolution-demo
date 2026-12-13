# Run from the demo root: Rscript scripts/prepare_panel.R
# Only base R is required. Convert the transparent TSV into the existing solver's RDS contract.
ref <- read.delim("data/reference.tsv", check.names = FALSE,
                  colClasses = c("character", rep("numeric", 4)))
stopifnot(identical(names(ref), c("feature_id", "B_cell", "T_cell", "Monocyte", "Endothelial")),
          nrow(ref) == 100L, !anyNA(ref$feature_id), !anyDuplicated(ref$feature_id))
marker_signature <- as.matrix(ref[, -1L, drop = FALSE])
rownames(marker_signature) <- ref$feature_id
stopifnot(all(is.finite(marker_signature)), all(marker_signature >= 0))
panel <- list(marker_signature = marker_signature)
saveRDS(panel, "data/panel.rds")
stopifnot(identical(readRDS("data/panel.rds"), panel))
cat("Created data/panel.rds:", nrow(marker_signature), "features x",
    ncol(marker_signature), "cell types\n")
