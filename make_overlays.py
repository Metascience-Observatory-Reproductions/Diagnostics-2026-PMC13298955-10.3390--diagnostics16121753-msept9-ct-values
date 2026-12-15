"""Draw the Data Sheet S1 methylation scores on Figure 4A of the article (raster figure).

Reads the article PDF from sources/ (not redistributed; see README), data_sheet_s1_results.csv
and compare.csv. Writes overlays/figure_4a_overlay.png and figure_comparison.csv.

Figure 4A plots "Methylated SEPT9 Level(%)" for CRC (n=142), Polyps (n=62) and Non-Cancerous
Controls (n=178) as box plots with jittered points. The sheet has no group column; the group
sizes in the paper (142, 62, 178) are taken as rows 2-143, 144-205 and 206-383, the order under
which the sheet reproduces the medians and IQRs printed in Section 3.5 (see checks.py).

Plotted value per participant: Methylation Score (%) = 100 / (1 + 2^dCt), dCt = M - U, computed
from the sheet (column 'Methylation Score (%)' is the formula =1/(1+F) with F = 2^(C-D)).
U is a column replay.py reproduces; M is not reproduced.

Axis calibration: the figure's own labelled ticks only. In the embedded image (4176 x 3012 px)
the grid line of the tick labelled 0 is centred on pixel row 1078.5 and the grid line of the tick
labelled 40 on pixel row 482.5 (each measured as the centre of the 6-px grey line across the
panel). No value from the sheet was used to place the axis.
"""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pymupdf

HERE = Path(__file__).resolve().parent
PDF = HERE / 'sources' / '10.3390--diagnostics16121753.pdf'
PAGE = 17                 # 0-based page index of Figure 4 in the article PDF
TICK_0_ROW = 1078.5       # image row of the grid line at the tick labelled 0
TICK_40_ROW = 482.5       # image row of the grid line at the tick labelled 40
CROP = (0, 0, 2030, 1290)     # panel A in image pixels (x0, y0, x1, y1)
SCALE = 0.72              # 4176 px span 501 pt on the page: 0.72 gives about 6 px per point
TOL = 0.3                 # agreement tolerance in axis units (% methylation), about 4.5 image px
# x-extent of each box, read from the image (left and right box edges, image px)
BOXES = {'CRC': (502, 798), 'Polyps': (990, 1276), 'Non-Cancerous Controls': (1470, 1756)}
GROUP_ROWS = {'CRC': (0, 142), 'Polyps': (142, 204), 'Non-Cancerous Controls': (204, 382)}


def y_px(v):
    """axis value (%) -> image row, from the two labelled ticks"""
    return TICK_0_ROW + (TICK_40_ROW - TICK_0_ROW) * v / 40.0


def v_of(y):
    return (y - TICK_0_ROW) / (TICK_40_ROW - TICK_0_ROW) * 40.0


def load_image():
    doc = pymupdf.open(PDF)
    page = doc[PAGE]
    xref = max(page.get_images(), key=lambda im: im[2] * im[3])[0]
    pix = pymupdf.Pixmap(doc, xref)
    img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)[:, :, :3]
    return img.copy()


def box_lines(img, x0, x1):
    """rows of the dark horizontal lines (box edges and median) inside one box, as centres"""
    dark = img[:, x0 + 5:x1 - 5].max(axis=2) < 110
    rows = np.where(dark.sum(axis=1) > 0.8 * (x1 - x0 - 10))[0]
    rows = rows[(rows > y_px(60)) & (rows < TICK_0_ROW)]
    groups, cur = [], [rows[0]]
    for r in rows[1:]:
        if r == cur[-1] + 1:
            cur.append(r)
        else:
            groups.append(cur)
            cur = [r]
    groups.append(cur)
    return [float(np.mean(g)) for g in groups]


def main():
    data = list(csv.DictReader(open(HERE / 'data_sheet_s1_results.csv', encoding='utf-8')))
    M = np.array([float(r['M (Methylated target DNA)']) for r in data])
    U = np.array([float(r['U (Unmethylated target DNA)']) for r in data])
    score = 100.0 / (1.0 + 2.0 ** (M - U))
    cmp_rows = list(csv.DictReader(open(HERE / 'compare.csv', encoding='utf-8')))
    u_repro = np.array([round(float(r['U (Unmethylated target DNA)_generated']), 3)
                        == float(r['U (Unmethylated target DNA)_published']) for r in cmp_rows])

    img = load_image()
    out = []
    stats = {}
    for g, (a, b) in GROUP_ROWS.items():
        v = score[a:b]
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        lines = box_lines(img, *BOXES[g])          # top (Q3), median, bottom (Q1)
        fig_q3, fig_med, fig_q1 = [v_of(y) for y in (lines[0], lines[1], lines[-1])]
        stats[g] = (q1, med, q3)
        for name, fv, pv in [('Q1', q1, fig_q1), ('median', med, fig_med), ('Q3', q3, fig_q3)]:
            out.append({'panel': '4A', 'group': g, 'rows': f'{a + 2}-{b + 1}', 'n_file': b - a,
                        'n_U_reproduced': int(u_repro[a:b].sum()), 'statistic': name,
                        'file_value': f'{fv:.2f}', 'figure_value': f'{pv:.2f}',
                        'diff_figure_minus_file': f'{pv - fv:+.2f}', 'tolerance': TOL,
                        'agrees': int(abs(pv - fv) <= TOL)})
    with open(HERE / 'figure_comparison.csv', 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)
    n_ok = sum(r['agrees'] for r in out)

    x0, y0, x1, y1 = CROP
    crop = img[y0:y1, x0:x1]
    h, w_ = crop.shape[:2]
    fig, axes = plt.subplots(1, 2, figsize=(2 * w_ * SCALE / 100, h * SCALE / 100 + 0.9), dpi=100)
    for ax in axes:
        ax.imshow(crop, extent=(x0, x1, y1, y0))
        ax.set_xlim(x0, x1)
        ax.set_ylim(y1, y0)
        ax.axis('off')
    axes[0].set_title('Figure 4A as published', fontsize=15)
    ax = axes[1]
    for g, (a, b) in GROUP_ROWS.items():
        bx0, bx1 = BOXES[g]
        q1, med, q3 = stats[g]
        for v in (q1, med, q3):
            ax.plot([bx0 - 25, bx1 + 25], [y_px(v)] * 2, color='red', lw=1.6)
        ax.plot([bx0 - 25] * 2, [y_px(q1), y_px(q3)], color='red', lw=1.6)
        ax.plot([bx1 + 25] * 2, [y_px(q1), y_px(q3)], color='red', lw=1.6)
        xs = bx1 + 45
        for v in score[a:b]:
            ax.plot([xs, xs + 45], [y_px(v)] * 2, color='#1f3fbf', lw=0.6)
    ax.plot([], [], color='red', lw=1.6, label='Q1, median, Q3 recomputed from Data Sheet S1')
    ax.plot([], [], color='#1f3fbf', lw=0.8, label='each methylation score in the sheet (100/(1+2^(M-U)))')
    ax.legend(loc='upper right', fontsize=11, framealpha=0.9)
    ax.set_title(f'Fig. 4A: {n_ok} of {len(out)} box statistics equal the sheet\'s values (±{TOL} %)',
                 fontsize=15)
    fig.tight_layout()
    (HERE / 'overlays').mkdir(exist_ok=True)
    fig.savefig(HERE / 'overlays' / 'figure_4a_overlay.png', dpi=100)
    print(f'Fig. 4A: {n_ok} of {len(out)} box statistics agree within {TOL} %; wrote overlays/figure_4a_overlay.png')


if __name__ == '__main__':
    main()
