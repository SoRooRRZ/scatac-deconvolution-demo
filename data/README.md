# Synthetic data

All coordinates and measurements are simulated. The cell-type names are illustrative.

| File | Rows × columns (excluding IDs) |
| --- | --- |
| reference.tsv | 100 features × 4 cell types |
| mixture_counts.tsv | 100 features × 20 mixtures |
| truth.tsv | 20 mixtures × 4 cell types |
| scenarios.tsv | 20 mixtures; scenario and event count |

The 100 nonoverlapping intervals have widths of 200–600 bp. Each cell type has an enriched block of 25 features; B and T cells also share some signal.

Integrated reference counts sum to 1,000 per cell type. The saved reference divides these counts by interval width. The solver reverses that correction and normalizes columns to obtain a probability profile for each type. Multiplying these profiles by the known fractions gives the mixture probability vector.

Four clean mixtures use exact counts (20,000 events). Eight matched compositions are sampled with multinomial noise at 500 and 2,000 events. The counts are shuffled by feature ID to check row alignment.

To regenerate the four TSVs, run from the repository root:

```bash
python scripts/generate_synthetic_inputs.py
```

The Python standard library is sufficient (seed 20261213). The data contain no real scATAC-seq or cfDNA measurements.
