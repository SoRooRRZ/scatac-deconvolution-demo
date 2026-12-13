# Synthetic data

All coordinates and measurements are simulated. The cell-type names are illustrative. No CATlas files, patient data or other external datasets are needed.

| File | First column | Remaining columns |
| --- | --- | --- |
| `reference.tsv` | `feature_id` | 4 cell types (100 rows) |
| `mixture_counts.tsv` | `feature_id` | 20 mixtures (100 rows) |
| `truth.tsv` | `sample_id` | 4 true fractions (20 rows) |
| `scenarios.tsv` | `sample_id` | `scenario`, `panel_events` (20 rows) |

Feature IDs use `chromosome:start-end` with fictional chromosome names and zero-based, half-open intervals. They are unique and nonoverlapping. The reference contains finite nonnegative values; mixture counts are nonnegative integers. Each mixture has a positive total count, and each truth row sums to one. The solver aligns feature IDs rather than relying on row order. Sample IDs and cell-type names are used to align predictions and truth.

## Simulation

The 100 intervals have widths of 200–600 bp. Each cell type has an enriched block of 25 features; B and T cells also share some signal.

Integrated reference counts sum to 1,000 per cell type. The saved reference divides these counts by interval width. The solver multiplies by width and normalizes columns to obtain a probability profile for each type. Multiplying these profiles by the known fractions gives the mixture probability vector.

Four clean mixtures use exact counts (20,000 events). Eight matched compositions are sampled independently with multinomial noise at 500 and 2,000 events. The count rows are shuffled to check feature alignment.

## Regenerate

From the repository root:

```bash
python scripts/generate_synthetic_inputs.py
```

The script uses the Python standard library (seed 20261213) and overwrites the four input TSVs. Regeneration is optional; the committed files are the inputs used for the reported benchmark.

These data were generated for this demo. No separate data reuse license has been assigned.
