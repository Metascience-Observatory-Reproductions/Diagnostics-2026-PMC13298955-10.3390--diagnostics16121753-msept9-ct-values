"""Consistency checks on Data Sheet S1 that need no random-number generator.

Reads data_sheet_s1_results.csv, data_sheet_s1_standard_curve.csv and figure_comparison.csv
(written by make_overlays.py). Prints numbered observations.

The sheet has no group column. The paper's group sizes (142 CRC, 62 polyps, 178 controls) are
taken as rows 2-143, 144-205 and 206-383; observation 4 shows that this order reproduces the
medians and IQRs the paper prints.
"""

import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / 'data_sheet_s1_results.csv', encoding='utf-8')))
sc = list(csv.DictReader(open(HERE / 'data_sheet_s1_standard_curve.csv', encoding='utf-8')))
B = np.array([float(r['B_Ct (Background)']) for r in rows])
M = np.array([float(r['M (Methylated target DNA)']) for r in rows])
U = np.array([float(r['U (Unmethylated target DNA)']) for r in rows])
G = np.array([float(r['Calibrated methylation %']) for r in rows])
dct = M - U
score = 100.0 / (1.0 + 2.0 ** dct)
GROUPS = {'CRC': (0, 142), 'Polyps': (142, 204), 'Controls': (204, 382)}
# Section 3.5 of the paper: median (IQR) of the methylation percentage
PAPER = {'CRC': (15.2, 8.89, 25.07), 'Polyps': (8.05, 5.62, 11.31), 'Controls': (5.35, 2.15, 7.25)}

print('1. Formula columns. In sheet Results, \'Δct (M-U)\' is =C-D, \'2^ΔCt\' is =POWER(2,E) and '
      '\'Methylation Score (%)\' is =1/(1+F) in every row:',
      all(r['Δct (M-U)'] == f"=C{r['sheet_row']}-D{r['sheet_row']}" for r in rows),
      all(r['Methylation Score (%)'] == f"=1/(1+F{r['sheet_row']})" for r in rows))

sb = np.array([float(r['Δct (M-U)']) for r in sc])
print(f'2. Sheet Standard Curve, column \'Δct (M-U)\' (rows 15-396): {int((sb == dct).sum())} of {len(sb)} '
      'values equal M - U of the same participant to the last bit (pasted values of the Results difference).')

C = (sb + 1.3485) / -1.4405
c = 2 ** C / (1 + 2 ** C)
same = np.abs(G - c) < 1e-12
print(f'3. \'Calibrated methylation %\' (stored numbers, not formulas) equals the Standard Curve sheet\'s '
      f'c = 2^x/(1+2^x), x = (Δct + 1.3485)/-1.4405, in {int(same.sum())} of 382 rows; the other rows '
      f'({", ".join("G" + rows[i]["sheet_row"] for i in np.where(~same)[0])}) hold 0.')

print('4. Methylation score 100/(1+2^(M-U)) by group, computed from the sheet, against Section 3.5 '
      '("median = 15.2%, IQR 8.89-25.07"; "8.05%, IQR 5.62-11.31"; "5.35%, IQR 2.15-7.25"):')
for g, (a, b) in GROUPS.items():
    q1, med, q3 = np.percentile(score[a:b], [25, 50, 75])
    p = PAPER[g]
    print(f'   {g:8s} rows {a + 2}-{b + 1} (n={b - a}): median {med:.3f}, IQR {q1:.2f}-{q3:.2f}; '
          f'paper {p[0]}, {p[1]}-{p[2]}')
pos = score >= 10.01
print(f'5. Positive at the paper\'s cutoff (>= 10.01%): CRC {int(pos[0:142].sum())}/142 = '
      f'{100 * pos[0:142].mean():.1f}% (paper: "mSEPT9 detected 73.2% of CRC cases"); polyps '
      f'{int(pos[142:204].sum())}/62; controls {int(pos[204:].sum())}/178.')
print(f'   The same cutoff on \'Calibrated methylation %\' gives CRC {int((G[:142] * 100 >= 10.01).sum())}/142, '
      'so the paper\'s figures follow the ΔCt score, as Supplementary Methods File 1 states.')

print(f'6. Correlations: U with M r = {np.corrcoef(U, M)[0, 1]:.3f}; B_Ct with M r = {np.corrcoef(B, M)[0, 1]:.3f}; '
      f'B_Ct with U r = {np.corrcoef(B, U)[0, 1]:.3f}. B_Ct enters no formula of the workbook.')
print('   M - U by group: ' + ', '.join(f'{g} mean {dct[a:b].mean():.2f} (SD {dct[a:b].std(ddof=1):.2f})' for g, (a, b) in GROUPS.items()))
print(f'7. Column summaries: U mean {U.mean():.3f}, SD {U.std(ddof=1):.3f}, range {U.min()}-{U.max()}; '
      f'B_Ct mean {B.mean():.3f}, SD {B.std(ddof=1):.3f}, range {B.min()}-{B.max()}; '
      f'M mean {M.mean():.3f}, SD {M.std(ddof=1):.3f}, range {M.min()}-{M.max()}.')


def ndec(s):
    return len(s.split('.')[1]) if '.' in s else 0


print('8. Decimals stored (at most 3 in every cell: values rounded to 3 decimals, trailing zeros dropped):')
for col in ['U (Unmethylated target DNA)', 'B_Ct (Background)', 'M (Methylated target DNA)']:
    cnt = {k: sum(ndec(r[col]) == k for r in rows) for k in (0, 1, 2, 3)}
    print(f'   {col}: ' + ', '.join(f'{v} cells with {k}' for k, v in cnt.items() if v))
both = int(((M > 33) & (U > 33)).sum())
print(f'9. Supplementary Methods File 1 Ct rule "Exclude if both methylated and unmethylated Ct > 33": '
      f'{both} of 382 rows has both M and U > 33. Values above 33: U {int((U > 33).sum())}, '
      f'M {int((M > 33).sum())}, B_Ct {int((B > 33).sum())} (the sheet calls B_Ct "Background"; the '
      'methods do not say which reaction it is).')

fc = list(csv.DictReader(open(HERE / 'figure_comparison.csv', encoding='utf-8')))
ok = sum(int(r['agrees']) for r in fc)
print(f'10. Figure 4A (raster): {ok} of {len(fc)} box statistics (Q1, median, Q3 of three groups) read off '
      f'the published boxes agree with the sheet\'s values within ±{fc[0]["tolerance"]} %; '
      f'largest difference {max(abs(float(r["diff_figure_minus_file"])) for r in fc):.2f} % '
      f'({[r["group"] + " " + r["statistic"] for r in fc if abs(float(r["diff_figure_minus_file"])) == max(abs(float(x["diff_figure_minus_file"])) for x in fc)][0]}).')

# 11. Column M and Δct against the continuation of the same stream. The replay's stream is
# np.random.default_rng(12345); U and B_Ct use draws 0-763. Fit each column as a + b*z on every
# later window of 382 standard-normal draws (start 764-5763) and on the windows before it.
z = np.random.default_rng(12345).standard_normal(764 + 5000 + 382)
best = {}
for name, y in (('M', M), ('Δct', dct)):
    worst = []
    for k in range(0, 764 + 5000 + 1):
        x = z[k:k + 382]
        A = np.vstack([np.ones(382), x]).T
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        worst.append((np.abs(y - A @ coef).max(), k))
    best[name] = min(worst)
print('11. Column M and Δct (M - U) fitted as a + b*z on every window of 382 consecutive draws of '
      'np.random.default_rng(12345) starting at draws 0-5764: smallest largest-residual '
      + '; '.join(f'{n} {r:.3f} (window start {k})' for n, (r, k) in best.items())
      + ' (a reproduced column would be below 0.0005).')
