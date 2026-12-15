"""Regenerate the Ct values in columns 'U (Unmethylated target DNA)' and 'B_Ct (Background)'
of Data Sheet S1 (sheet Results) with NumPy, and compare every cell with the published file.

One generator, seeded once: np.random.default_rng(12345) (PCG64). The first 382 normal draws
make column U (rows 2-383), the next 382 make column B_Ct (rows 2-383). Each generated value,
rounded to 3 decimals, must equal the published cell.

Writes compare.csv and exits non-zero if any cell differs.
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
N = 382

# --- the generator ------------------------------------------------------------------
rng = np.random.default_rng(12345)
U_gen = rng.normal(27.874826, 2.010294, N)   # stream positions 0-381
B_gen = rng.normal(27.91571, 2.32738, N)     # stream positions 382-763

# --- the published values -----------------------------------------------------------
rows = list(csv.DictReader(open(HERE / 'data_sheet_s1_results.csv', encoding='utf-8')))
assert len(rows) == N
COLS = [('U (Unmethylated target DNA)', U_gen, 0),
        ('B_Ct (Background)', B_gen, N)]

out = []
ok = {c: 0 for c, _, _ in COLS}
for i, r in enumerate(rows):
    rec = {'sheet_row': r['sheet_row'], 'Sample ID': r['Sample ID'],
           'U_stream_position': i, 'B_Ct_stream_position': N + i}
    for col, gen, pos0 in COLS:
        pub = float(r[col])
        g = float(gen[i])
        d = pub - g
        rec[f'{col}_published'] = r[col]
        rec[f'{col}_generated'] = repr(g)
        rec[f'{col}_diff'] = '0' if d == 0 else f'{d:.2e}'
        ok[col] += round(g, 3) == pub
    out.append(rec)

with open(HERE / 'compare.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

total = 0
for col, gen, pos0 in COLS:
    print(f"{col}: {ok[col]} of {N} cells equal the generated value rounded to 3 decimals "
          f"(rows 2-{N + 1}, stream positions {pos0}-{pos0 + N - 1})")
    total += ok[col]
print(f'largest |published - generated|: {max(abs(float(r[c]) - float(g[i])) for i, r in enumerate(rows) for c, g, _ in COLS):.6f}')
print('wrote compare.csv')
print(f'{total} of {2 * N} published Ct values reproduced by np.random.default_rng(12345).')
sys.exit(0 if total == 2 * N else 1)
