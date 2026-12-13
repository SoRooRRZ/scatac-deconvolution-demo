# Results

All figures and the [MAE table](per_cell_type_mae.tsv) come from the [verified R run](https://github.com/SoRooRRZ/scatac-deconvolution-demo/actions/runs/49124042674), commit `bee5c69ad8647ccd72f78cfe3488ed37abadfe84` (R 4.4.2, nnls 1.6). The data are synthetic.

## Reference

![Signature matrix](signature_heatmap.png)

The 100 features are grouped into four blocks of 25. Values are percentages of each cell type's normalized panel signal, as used by NNLS. Enrichment and shared B/T signal were introduced during simulation.

![Reference correlations](profile_correlation.png)

Pearson correlations across the 100 features. B and T cells have the highest off-diagonal correlation (0.09). The reference has rank 4 and a condition number of 2.19.

## Mixtures

![True versus estimated compositions](mixture_composition.png)

The same eight mixture compositions are compared at 500 and 2,000 simulated events.

![True versus estimated fractions](true_vs_estimated.png)

The dashed line indicates perfect agreement. Exact mixtures serve as a sanity check.

![MAE comparison](mae_comparison.png)

Mean absolute error is reported in percentage points. The average error was lower at 2,000 events for this set of mixtures. This does not establish accuracy on independent biological samples.

## Reproduce

Run `Rscript scripts/run_demo.R` from the repository root to generate all five figures, predictions, coefficients, fit diagnostics and the MAE table.

### Output tables

| File | Contents |
| --- | --- |
| `panel_signal_fractions.tsv` | Estimated normalized fractions, one row per mixture |
| `nnls_coefficients.tsv` | Raw nonnegative coefficients before normalization |
| `sample_fit_qc.tsv` | Event count, coefficient sum and fit RMSE before and after coefficient normalization |
| `per_cell_type_mae.tsv` | Mean absolute error by scenario and cell type, in fraction units (multiply by 100 for percentage points) |
| `run_metadata.tsv` | Reference rank, condition number, R and nnls versions |

Only the five selected figures and MAE table are tracked as example results. The remaining tables are generated on execution and included in the CI artifact.
