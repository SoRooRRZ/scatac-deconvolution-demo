import csv
import random
from pathlib import Path

random.seed(20261213)

data = Path(__file__).resolve().parents[1] / "data"
data.mkdir(exist_ok=True)
types = ["B_cell", "T_cell", "Monocyte", "Endothelial"]
n = 100
total = 1000


def write_tsv(name, header, rows):
    with (data / name).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


widths = [random.randrange(200, 601) for i in range(n)]
ids = []
for i in range(n):
    start = 1000 * (i + 1)
    ids.append(f"chrSynthetic1:{start}-{start + widths[i]}")

# Enrich one block per type and allow shared B/T signal.
reference = [[1, 1, 1, 1] for i in range(n)]
for k in range(4):
    weights = []
    for i in range(n):
        block = i // 25
        enrichment = 1
        if block == k:
            enrichment = 8
        elif block < 2 and k < 2:
            enrichment = 3
        weights.append(enrichment * random.lognormvariate(0, 0.45))

    for i in random.choices(range(n), weights=weights, k=total - n):
        reference[i][k] += 1

rows = []
for i in range(n):
    values = [format(v / widths[i], ".17g") for v in reference[i]]
    rows.append([ids[i]] + values)
write_tsv("reference.tsv", ["feature_id"] + types, rows)

clean = [
    (100, 0, 0, 0), (0, 60, 40, 0),
    (25, 25, 25, 25), (10, 0, 30, 60)
]
noisy = [
    (70, 10, 10, 10), (10, 70, 10, 10),
    (10, 10, 70, 10), (10, 10, 10, 70),
    (50, 50, 0, 0), (0, 20, 50, 30),
    (25, 25, 25, 25), (5, 15, 30, 50)
]

samples = []
for j, fractions in enumerate(clean, 1):
    samples.append((f"clean_{j:02d}", fractions, 20000, False))
for depth in (500, 2000):
    for j, fractions in enumerate(noisy, 1):
        samples.append((f"noisy_{depth:04d}_{j:02d}", fractions, depth, True))

counts = []
truth = []
scenarios = []
names = []
for name, fractions, depth, noise in samples:
    weights = []
    for row in reference:
        weights.append(sum(row[k] * fractions[k] for k in range(4)))
    assert sum(weights) == 100 * total

    if noise:
        observed = [0] * n
        for i in random.choices(range(n), weights=weights, k=depth):
            observed[i] += 1
        scenario = "multinomial_sampling"
    else:
        # Exact integer counts for the smoke test.
        observed = [depth * w // (100 * total) for w in weights]
        assert all(depth * w % (100 * total) == 0 for w in weights)
        scenario = "exact_smoke_test"

    assert sum(observed) == depth
    counts.append(observed)
    names.append(name)
    truth.append([name] + [f"{p / 100:.2f}" for p in fractions])
    scenarios.append([name, scenario, depth])

# Shuffle the count rows to test feature alignment.
order = list(range(n))
random.shuffle(order)
rows = []
for i in order:
    rows.append([ids[i]] + [sample[i] for sample in counts])

write_tsv("mixture_counts.tsv", ["feature_id"] + names, rows)
write_tsv("truth.tsv", ["sample_id"] + types, truth)
write_tsv("scenarios.tsv", ["sample_id", "scenario", "panel_events"], scenarios)
