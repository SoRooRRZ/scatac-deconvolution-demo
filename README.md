# Synthetic scATAC-inspired deconvolution with NNLS

A small, self-contained computational biology demo exploring the recovery of known signal fractions from mixtures of chromatin-accessibility profiles. It uses synthetic data to illustrate a reference-based NNLS workflow motivated by MSc research on cfDNA deconvolution. No patient data, actual CATlas measurements or unpublished thesis results are included.

## Quick start

From the repository root, with R installed:

```sh
Rscript scripts/install_dependencies.R
Rscript tests/test_demo.R
Rscript scripts/run_demo.R
```

The committed input TSVs are sufficient to run the demo. Optional regeneration uses `python scripts/generate_synthetic_inputs.py` (Python standard library; seed `20261213`). The demo generates its RDS input automatically. The single non-base R dependency is `nnls`; the actual package and R versions are recorded in `results/run_metadata.tsv`.

## Method

The reference contains 100 simulated nonoverlapping genomic-style features and four illustrative cell-type profiles. For reference matrix A and feature widths w, each column of the width-adjusted matrix is normalized to sum to one, giving P. For each mixture, its integer counts are matched to reference rows by feature ID and normalized to obtain y. The model solves

`minimize ||P b - y||² subject to b >= 0`.

The fitted coefficients b are divided by their positive sum to obtain selected-panel signal fractions. A zero or invalid solution is rejected. This is post-fit normalization, not a sum-to-one constraint in the optimization. Reference rank and condition number are reported with residual diagnostics.

## Synthetic benchmark design

| Scenario | Mixtures | Events per mixture |
| --- | ---: | ---: |
| Exact smoke test | 4 | 20,000 |
| Multinomial sampling | 8 | 500 |
| Multinomial sampling | 8 | 2,000 |

The two noisy scenarios use identical ground-truth compositions at different sampling depths. The four exact mixtures are implementation sanity checks, not independent validation. See [data documentation](data/README.md) for matrix orientations, simulation details and the random seed.

## Outputs and status

Running the R workflow creates `results/true_vs_estimated.png`, `results/per_cell_type_mae.tsv`, estimated fractions, raw coefficients and fit diagnostics. The included tests check recovery of exact mixtures, feature-order invariance, invalid inputs and repeatability. A GitHub Actions workflow is provided to execute the tests and benchmark in a fresh R environment.

**Initial release candidate:** the synthetic inputs have been generated and inspected; execution of this standalone R workflow and its tests has not yet been verified. Numerical results and the figure will be reported only after successful execution.

## Limitations

- The simulated features and cell-type labels are illustrative, not empirical accessibility profiles.
- Mixtures are generated from the same reference used for fitting; only sampling variability is examined.
- The target is a fraction of signal conditional on the selected panel and modeled profiles, not an absolute biological cell or cfDNA fraction.
- Independent-donor generalization, unknown cell types and clinical accuracy are not evaluated.

## Context

The workflow is a standalone implementation of a reference-based NNLS baseline, developed as a portfolio demonstration of an approach used in ongoing MSc biotechnology research. It is not a release of the original thesis pipeline.
