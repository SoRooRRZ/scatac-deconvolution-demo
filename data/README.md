# Synthetic demo inputs

All values and coordinates are simulated; no CATlas measurements, human genome coordinates, patient data or thesis results are included. Cell-type names are illustrative labels, not validated biological profiles. The target is the fraction of signal among the four modeled profiles on the selected panel, not the fraction of cells or DNA in a clinical sample.

| File | Orientation | Dimensions (excluding IDs) |
| --- | --- | --- |
| `reference.tsv` | feature × cell type | 100 × 4 |
| `panel.rds` (generated locally) | list containing numeric matrix `marker_signature`, same as reference | 100 × 4 |
| `mixture_counts.tsv` | feature × mixture | 100 × 20 |
| `truth.tsv` | mixture × cell type | 20 × 4 |
| `scenarios.tsv` | one row per mixture, scenario and event total | 20 rows |

## Preparation

From the demo root, run `Rscript scripts/prepare_panel.R` (base R only). This creates the RDS required by the standalone NNLS solver. The TSVs are already supplied; optional regeneration uses `python scripts/generate_synthetic_inputs.py` (Python standard library, seed 20261213; generated with Python 3.13). Regeneration overwrites the synthetic TSVs; rerun the R conversion afterwards.

## Simulation

100 nonoverlapping fictional intervals of widths 200–600 bp are distributed across four blocks of 25 features. Each type has an enriched block, with additional B/T cross-signal by design. These are synthetic features, not discovered markers. Let S be the per-feature integrated signal (positive integers, each column summing to 1000), w the interval width, and A = S / w the saved reference. The solver's width correction and column normalization yield P = S / 1000. Ground truth p sums to one and q = P p is a probability vector over features.

The four `clean_*` mixtures contain exact integer counts 20000 q; they are smoke tests only. Sixteen `noisy_*` mixtures use multinomial sampling from q at 500 or 2000 panel events, with eight identical truth scenarios at each depth. These are finite sampling noise experiments using a matched reference; they do not simulate independent donor variation or clinical cfDNA. Counts deliberately have a different feature-row order from the reference; align by `feature_id`, not position. Align predictions to truth by sample ID and cell-type names.

No claim of deconvolution accuracy or biological validation is made here; the standalone R solver has not yet been executed on this bundle.
