profiles <- fit$profiles
type_labels <- gsub("_", " ", types)

# Plot the normalized reference used by NNLS.
png("results/signature_heatmap.png", width = 1050, height = 1100, res = 150)
par(mar = c(7, 5, 3, 7))
n <- nrow(profiles)
palette <- hcl.colors(60, "YlGnBu")
image(seq_along(types), seq_len(n), t(profiles[n:1, ] * 100),
      col = palette, axes = FALSE, xlab = "", ylab = "",
      main = "Synthetic signature matrix")
axis(1, at = seq_along(types), labels = type_labels, las = 2)
axis(2, at = c(88, 63, 38, 13), labels = type_labels, las = 2, cex.axis = 0.8)
abline(h = c(25.5, 50.5, 75.5), col = "white", lwd = 1.5)
mtext("Enriched feature block", side = 2, line = 3.5)
box()
legend("topright", inset = c(-0.27, 0), xpd = TRUE, bty = "n",
       legend = sprintf("%.2f%%", seq(min(profiles), max(profiles), length.out = 5) * 100),
       fill = palette[c(1, 16, 30, 45, 60)], title = "Panel signal",
       cex = 0.8)
dev.off()

correlation <- cor(profiles)
png("results/profile_correlation.png", width = 1050, height = 950, res = 150)
par(mar = c(7, 7, 3, 2))
image(1:4, 1:4, correlation[, 4:1], col = hcl.colors(101, "Blue-Red 3"),
      zlim = c(-1, 1), axes = FALSE, xlab = "", ylab = "",
      main = "Reference profile correlation")
axis(1, at = 1:4, labels = type_labels, las = 2)
axis(2, at = 1:4, labels = rev(type_labels), las = 2)
for (i in 1:4) {
  for (j in 1:4) {
    value <- correlation[i, j]
    text(i, 5 - j, sprintf("%.2f", value),
         col = ifelse(abs(value) > 0.75, "white", "black"))
  }
}
box()
dev.off()

low <- which(scenarios$panel_events == 500)
high <- which(scenarios$panel_events == 2000)
low <- low[order(samples[low])]
high <- high[order(samples[high])]
stopifnot(isTRUE(all.equal(actual[low, ], actual[high, ], check.attributes = FALSE)))

png("results/mixture_composition.png", width = 1500, height = 1200, res = 150)
par(mfrow = c(3, 1), mar = c(2.7, 5, 2.5, 1), oma = c(2, 0, 0, 0))
barplot(t(actual[low, ]) * 100, col = colors, border = NA,
        ylim = c(0, 100), names.arg = 1:8, main = "Ground truth",
        ylab = "Signal (%)")
barplot(t(predicted[low, ]) * 100, col = colors, border = NA,
        ylim = c(0, 100), names.arg = 1:8, main = "NNLS: 500 events",
        ylab = "Signal (%)")
barplot(t(predicted[high, ]) * 100, col = colors, border = NA,
        ylim = c(0, 100), names.arg = 1:8, main = "NNLS: 2,000 events",
        ylab = "Signal (%)", xlab = "Mixture")
par(xpd = NA)
legend("bottom", inset = c(0, -0.58), legend = type_labels,
       fill = colors, border = NA, horiz = TRUE, bty = "n")
dev.off()

overall <- tapply(mae$MAE, mae$scenario, mean) * 100
by_type <- rbind(mae$MAE[mae$scenario == labels[2]],
                 mae$MAE[mae$scenario == labels[3]]) * 100

png("results/mae_comparison.png", width = 1500, height = 700, res = 150)
par(mfrow = c(1, 2), mar = c(7, 5, 3, 1))
barplot(overall[labels], names.arg = c("Exact", "500", "2,000"),
        col = c("grey75", "#D55E00", "#0072B2"), ylim = c(0, 4),
        main = "Overall error", ylab = "MAE (percentage points)",
        xlab = "Panel events")
barplot(by_type, beside = TRUE, names.arg = type_labels, las = 2,
        col = c("#D55E00", "#0072B2"), ylim = c(0, 4),
        main = "Error by cell type", ylab = "MAE (percentage points)")
legend("topright", legend = c("500 events", "2,000 events"),
       fill = c("#D55E00", "#0072B2"), bty = "n", cex = 0.8)
dev.off()
