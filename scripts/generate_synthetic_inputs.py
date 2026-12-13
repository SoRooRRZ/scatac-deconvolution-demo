#!/usr/bin/env python3
"""Generate synthetic selected-panel profiles and known mixtures (stdlib only)."""
import csv
import random
from pathlib import Path

SEED = 20261213
TYPES = ['B_cell', 'T_cell', 'Monocyte', 'Endothelial']
N = 100
MASS = 1000
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'


def write_tsv(path, header, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def generate():
    rng = random.Random(SEED)
    DATA.mkdir(parents=True, exist_ok=True)
    widths = [rng.randrange(200, 601) for _ in range(N)]
    ids = [f'chrSynthetic1:{1000*(i+1)}-{1000*(i+1)+w}' for i, w in enumerate(widths)]
    # Each type has its own enriched block; B/T also share elevated signal.
    # Integer integrated signal totals exactly MASS per type.
    integrated = [[1]*len(TYPES) for _ in range(N)]
    for k in range(len(TYPES)):
        weights = []
        for i in range(N):
            block = i // 25
            enrichment = 8 if block == k else (3 if block < 2 and k < 2 else 1)
            weights.append(enrichment * rng.lognormvariate(0, 0.45))
        for i in rng.choices(range(N), weights=weights, k=MASS-N):
            integrated[i][k] += 1
    # The R solver multiplies reference values by feature width then closes columns.
    write_tsv(DATA/'reference.tsv', ['feature_id', *TYPES],
              ([ids[i], *[format(v/widths[i], '.17g') for v in integrated[i]]] for i in range(N)))

    clean = [(100,0,0,0), (0,60,40,0), (25,25,25,25), (10,0,30,60)]
    noisy = [(70,10,10,10), (10,70,10,10), (10,10,70,10), (10,10,10,70),
             (50,50,0,0), (0,20,50,30), (25,25,25,25), (5,15,30,50)]
    samples = []
    for j, p in enumerate(clean, 1):
        samples.append((f'clean_{j:02d}', p, 20000, False))
    for depth in (500, 2000):
        for j, p in enumerate(noisy, 1):
            samples.append((f'noisy_{depth:04d}_{j:02d}', p, depth, True))
    counts = []
    for name, p, depth, stochastic in samples:
        numer = [sum(a*b for a,b in zip(row,p)) for row in integrated]
        denom = 100*MASS
        assert sum(numer) == denom
        if stochastic:
            obs = [0]*N
            for i in rng.choices(range(N), weights=numer, k=depth):
                obs[i] += 1
        else:
            assert all((depth*x) % denom == 0 for x in numer)
            obs = [depth*x//denom for x in numer]
        assert sum(obs) == depth
        counts.append(obs)
    # Deliberately shuffle the count row order to exercise feature-ID alignment.
    order = list(range(N)); rng.shuffle(order)
    write_tsv(DATA/'mixture_counts.tsv', ['feature_id', *[s[0] for s in samples]],
              ([ids[i], *[col[i] for col in counts]] for i in order))
    write_tsv(DATA/'truth.tsv', ['sample_id', *TYPES],
              ([name, *[f'{x/100:.2f}' for x in p]] for name,p,_,_ in samples))
    write_tsv(DATA/'scenarios.tsv', ['sample_id','scenario','panel_events'],
              ([name, 'multinomial_sampling' if stochastic else 'exact_smoke_test', depth]
               for name,_,depth,stochastic in samples))


if __name__ == '__main__':
    generate()
    print(f'Generated synthetic TSVs in {DATA} (seed={SEED}).')
