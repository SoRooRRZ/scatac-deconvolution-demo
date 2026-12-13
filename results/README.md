# Results

The committed figure and MAE table come from [GitHub Actions run 49105172556](https://github.com/SoRooRRZ/scatac-deconvolution-demo/actions/runs/49105172556), commit `a879a4e5b46723f3279d3ef81eef64ded2cb371b`. The inputs are simulated and use a matched reference.

- [true_vs_estimated.png](true_vs_estimated.png): true and estimated signal fractions.
- [per_cell_type_mae.tsv](per_cell_type_mae.tsv): mean absolute error by cell type and scenario.

Run `Rscript scripts/run_demo.R` from the repository root to reproduce these files and generate predictions, raw coefficients, fit diagnostics and run metadata. The reference had rank 4 and a condition number of 2.185 in the verified run.
