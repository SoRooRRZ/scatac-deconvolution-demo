png("results/true_vs_estimated.png", width = 1800, height = 750, res = 170)
par(mfrow = c(1, 3), mar = c(4, 4, 3, 1), oma = c(2.5, 0, 0, 0))
colors <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7")

for (label in labels) {
  rows <- group == label
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), asp = 1,
       xlab = "True signal fraction", ylab = "Estimated signal fraction",
       main = label)
  abline(0, 1, col = "grey55", lty = 2)
  for (j in seq_along(types)) {
    points(actual[rows, j], predicted[rows, j], col = colors[j], pch = 16 + j)
  }
  if (label == "Clean") {
    legend("topleft", legend = types, col = colors, pch = 17:20, bty = "n", cex = 0.75)
  }
}
mtext("Synthetic matched-reference mixtures; not biological validation",
      side = 1, outer = TRUE, line = 0.5, cex = 0.85)
dev.off()
