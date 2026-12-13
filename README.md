# NNLS deconvolution of synthetic accessibility profiles

This project explores how well non-negative least squares (NNLS) recovers known mixture fractions from a reference of chromatin-accessibility profiles. It is related to my MSc research on scATAC-seq-based cfDNA deconvolution.

The demo uses simulated data only: 100 features, four illustrative cell types and 20 mixtures.

## Results

![True versus estimated signal fractions for exact and noisy synthetic mixtures](results/true_vs_estimated.png)

*True and NNLS-estimated signal fractions for each cell type in the three simulation scenarios. The dashed line indicates perfect agreement.*

| Scenario | Mixtures | Mean absolute error |
| --- | ---: | ---: |
| Exact counts | 4 | < 0.000001 |
| 500 events | 8 | 0.02777 |
| 2,000 events | 8 | 0.01026 |

For the eight matched noisy compositions, increasing the sampling depth from 500 to 2,000 events reduced mean absolute error from 2.78 to 1.03 percentage points (about 63%). Exact mixtures serve as a sanity check, not independent validation.

The figure and [per-cell-type MAE table](results/per_cell_type_mae.tsv) are outputs of the [verified R run](https://github.com/SoRooRRZ/scatac-deconvolution-demo/actions/runs/49124042674) (R 4.4.2, nnls 1.6).

| Cell type | MAE (500 events) | MAE (2,000 events) |
| --- | ---: | ---: |
| B cell | 0.03247 | 0.01087 |
| T cell | 0.03013 | 0.01296 |
| Monocyte | 0.01812 | 0.01195 |
| Endothelial | 0.03038 | 0.00526 |

[Additional figures](results/README.md) show the synthetic signature, Pearson correlations between profiles, mixture compositions and error comparisons.

## Quick start

Requirements: R (tested with 4.4.2) and the [nnls](https://cran.r-project.org/package=nnls) package (tested with 1.6). No other R packages are needed.

Clone the repository and run these commands from its root:

```bash
git clone https://github.com/SoRooRRZ/scatac-deconvolution-demo.git
cd scatac-deconvolution-demo
Rscript scripts/install_dependencies.R
Rscript tests/test_demo.R
Rscript scripts/run_demo.R
```

The test script should print `All tests passed.` The benchmark writes five figures and five TSV files to `results/`.

All four input TSVs are included. No CATlas download, server access or RDS conversion is required. Python is optional and is only needed to regenerate the synthetic data (see [data documentation](data/README.md)).

The installer uses CRAN rather than a version lock. The actual R and nnls versions are recorded in `results/run_metadata.tsv`. The [GitHub Actions workflow](.github/workflows/demo.yml) uses R 4.4.2.

## Method

1. Match the mixture and reference rows by feature ID.
2. Multiply accessibility by interval width, then normalize the reference and count columns to sum to one.
3. Fit each mixture using NNLS: minimize the squared error between the observed and predicted signal with nonnegative coefficients.
4. Divide the fitted coefficients by their sum and compare them with the known fractions.

The estimated values are signal fractions among the four modeled profiles, not absolute cell fractions. The fit itself does not impose a sum-to-one constraint. A fit with a zero coefficient sum or invalid input is rejected rather than reported as a valid mixture.

## Files

- `data/`: synthetic reference, mixture counts, true fractions and scenario labels.
- `scripts/nnls.R`: input checks, normalization and NNLS.
- `scripts/run_demo.R`: evaluation and result tables.
- `scripts/plot_results.R`: true-versus-estimated scatter plot.
- `scripts/plot_diagnostics.R`: reference and benchmark plots.
- `scripts/generate_synthetic_inputs.py`: regenerate the inputs (seed 20261213).
- `tests/`: tests for exact mixtures, feature alignment and invalid inputs.

See [data/README.md](data/README.md) for the simulation details. See the [results guide](results/README.md) for output definitions and figures.

## Limitations

The mixtures were generated from the same reference used to fit them. This experiment examines sampling noise, not independent donor variation. It does not test actual CATlas measurements, unknown cell types or clinical cfDNA samples.

## References and license

The solver uses the Lawson–Hanson algorithm through the R package [nnls](https://doi.org/10.32614/CRAN.package.nnls), by Katharine M. Mullen and Ivo H. M. van Stokkum. Its license is GPL (>= 2); the package is installed separately from CRAN, not bundled here.

This repository is public for research portfolio review. A separate reuse license for the demo has not yet been selected.
