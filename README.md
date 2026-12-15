# Reproducing data in "Hypoxia Associated Integration of Epigenetic, Metabolic, and Immune Biomarkers in Blood and Urine for Early Colorectal Cancer Detection: A Multimarker Panel" with a random number generator

**Summary**

- Two of the three qPCR Ct columns in Supplementary Data Sheet S1 (sheet `Results`), `U (Unmethylated target DNA)` and `B_Ct (Background)`, are reproduced exactly: all 764 cells (382 participants × 2 columns) equal NumPy normal draws from `np.random.default_rng(12345)`, rounded to 3 decimals.
- One program seeded once makes both columns: draws 0–381 give U (as `27.874826 + 2.010294 z`), draws 382–763 give B_Ct (as `27.91571 + 2.32738 z`).
- The paper presents the sheet as "Raw data for plasma methylated SEPT9 (mSEPT9) quantification" from "382 participants (142 CRC, 62 polyps, 178 non-cancer controls)". It does not say that any values were simulated.
- The methylation scores the sheet derives from U and the (not reproduced) M column give the group medians and IQRs printed in Section 3.5, the 73.2% CRC detection rate, and the boxes of Figure 4A (9 of 9 box statistics within ±0.3 %).

## Paper

Christopher Birigwa, Bing Qu, Yongqing Tong, Teng Zuo, Wenzheng Yuan, Qingbo Wang, Wei Song, Weiwei Wan, Jing Xiong, Jianfei Luo, Qiang Tong. "Hypoxia Associated Integration of Epigenetic, Metabolic, and Immune Biomarkers in Blood and Urine for Early Colorectal Cancer Detection: A Multimarker Panel". *Diagnostics* 16(12), 1753 (2026). DOI: [10.3390/diagnostics16121753](https://doi.org/10.3390/diagnostics16121753). Europe PMC: [PMC13298955](https://europepmc.org/article/PMC/PMC13298955).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the article's supplementary material at <https://www.mdpi.com/article/10.3390/diagnostics16121753/s1> (also in the PMC Open Access package of [PMC13298955](https://europepmc.org/article/PMC/PMC13298955), file `diagnostics-16-01753-s001.zip`). Open `Data Sheet S1-Raw Data for mSEPT9 Biomarker.xlsx`, sheet `Results`. The reproduced cells are column D, `U (Unmethylated target DNA)`, cells D2:D383, and column B, `B_Ct (Background)`, cells B2:B383. `data_sheet_s1_results.csv` in this repository is a transcription of the whole sheet (formula cells as their formulas), and `data_sheet_s1_standard_curve.csv` transcribes column B of sheet `Standard Curve`, rows 15–396.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Diagnostics-2026-PMC13298955-10.3390--diagnostics16121753-msept9-ct-values.git
   cd Diagnostics-2026-PMC13298955-10.3390--diagnostics16121753-msept9-ct-values
   ```
3. **Install.** Python 3, then:
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's `Generator` with the PCG64 bit generator (`np.random.default_rng`). NumPy guarantees this stream for a given seed only within a version series; it has reproduced these values on recent NumPy releases.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   U (Unmethylated target DNA): 382 of 382 cells equal the generated value rounded to 3 decimals (rows 2-383, stream positions 0-381)
   B_Ct (Background): 382 of 382 cells equal the generated value rounded to 3 decimals (rows 2-383, stream positions 382-763)
   largest |published - generated|: 0.000499
   wrote compare.csv
   764 of 764 published Ct values reproduced by np.random.default_rng(12345).
   ```
   Success is the last line `764 of 764 ...` and exit status 0. It writes `compare.csv`, with the published value, the generated value and their difference for every cell.
5. **Check it by hand, without this repository's code.** Paste into a Python session:
   ```python
   import numpy as np
   rng = np.random.default_rng(12345)
   U = rng.normal(27.874826, 2.010294, 382)   # column U
   B = rng.normal(27.91571, 2.32738, 382)     # column B_Ct
   print(np.round(U[:3], 3))
   print(np.round(B[:3], 3))
   ```
   It prints:
   ```
   [25.013 30.415 26.125]
   [28.08  24.451 26.659]
   ```
   These equal sheet `Results` cells D2 = 25.013, D3 = 30.415, D4 = 26.125 (U, Sample ID 1–3) and B2 = 28.08, B3 = 24.451, B4 = 26.659 (B_Ct, Sample ID 1–3).

## Dataset

Data Sheet S1 has one row per participant (Sample ID 1–382) with columns `B_Ct (Background)`, `M (Methylated target DNA)`, `U (Unmethylated target DNA)`, `Δct (M-U)` (formula `=C-D`), `2^ΔCt (Relative Methylation)` (`=POWER(2,E)`), `Calibrated methylation %` (stored numbers) and `Methylation Score (%)` (`=1/(1+F)`). The sheet has no diagnosis column.

What the paper says about it:

- Supplementary Materials: "Supplementary Data Sheet S1: Raw data for plasma methylated SEPT9 (mSEPT9) quantification. The file contains two sheets: ‘Results’ with sample IDs, Ct values for background (B_Ct), methylated (M) and unmethylated (U) target DNA, ΔCt (M-U), 2^ΔCt, calibrated methylation percentage, and calculated methylation score (%)." and "All data are from 382 participants (142 CRC, 62 polyps, 178 non-cancer controls)."
- 2.1. Study Design and Participants: "Between March 2023 and January 2025, a total of 382 participants were prospectively enrolled at the Department of Gastrointestinal Surgery, Renmin Hospital of Wuhan University".
- 2.3. Detection and Quantification of Plasma Methylated SEPT9: "Methylation scores were calculated as 100/[1 + 2 ΔCt ], where ΔCt (Ct m − Ct u ) reflects the relative abundance of methylated (Ct m ) versus unmethylated (Ct u ) DNA."
- Data Availability Statement: "The original contributions presented in this study are included in the article/Supplementary Material. Further inquiries can be directed to the corresponding author."

The only random procedure the paper names is "bootstrap resampling (1000 iterations)" (2.8. Statistical Analysis) for model validation. Searches of the article for "simulat", "synthetic", "seed", "hypothetic", "random" and "example" find no statement that Ct values were generated. The software named in 2.8 is "IBM SPSS Statistics (version 26.0, IBM Corp., Armonk, NY, USA)" and R 4.2.1; the reproduced stream is NumPy's.

## Finding

```python
import numpy as np

N_PARTICIPANTS = 382
rng = np.random.default_rng(12345)

# Draws 0-381: column 'U (Unmethylated target DNA)', rows 2-383
U = rng.normal(27.874826, 2.010294, N_PARTICIPANTS)

# Draws 382-763: column 'B_Ct (Background)', rows 2-383
B_Ct = rng.normal(27.91571, 2.32738, N_PARTICIPANTS)

# The sheet stores each value rounded to 3 decimals
U = np.round(U, 3)
B_Ct = np.round(B_Ct, 3)

for sample_id in range(1, N_PARTICIPANTS + 1):
    print(sample_id, B_Ct[sample_id - 1], U[sample_id - 1])
```

- **Distributions.** Both columns are normal: U with mean 27.874826 and SD 2.010294, B_Ct with mean 27.91571 and SD 2.32738 (the roundest constants that reproduce every cell). The published U values span 21.603–33.138 and B_Ct 21.258–35.39.
- **Stream positions.** U is draws 0–381 and B_Ct draws 382–763 of one stream, in participant order. Nothing in the two columns is out of order or skipped.
- **Derived columns.** `Δct (M-U)`, `2^ΔCt`, `Methylation Score (%)` and `Calibrated methylation %` are computed from M and the rounded U (the sheet's own formulas, and the pasted Standard Curve values; `checks.py` 1–3). They are not reproduced themselves, because M is not.
- **B_Ct** enters no formula of the workbook.
- The paper does not say that any of these values were simulated.

Run and check it as described under "How to reproduce".

## Published vs generated values

<table>
<tr><th rowspan="2">sheet row</th><th rowspan="2">Sample ID</th><th colspan="3">U (Unmethylated target DNA)</th><th colspan="3">B_Ct (Background)</th></tr>
<tr><th>draw</th><th>published</th><th>generated</th><th>draw</th><th>published</th><th>generated</th></tr>
<tr><td>2</td><td>1</td><td>0</td><td>25.013</td><td>25.013</td><td>382</td><td>28.08</td><td>28.080</td></tr>
<tr><td>3</td><td>2</td><td>1</td><td>30.415</td><td>30.415</td><td>383</td><td>24.451</td><td>24.451</td></tr>
<tr><td>4</td><td>3</td><td>2</td><td>26.125</td><td>26.125</td><td>384</td><td>26.659</td><td>26.659</td></tr>
<tr><td>5</td><td>4</td><td>3</td><td>27.354</td><td>27.354</td><td>385</td><td>25.266</td><td>25.266</td></tr>
<tr><td>6</td><td>5</td><td>4</td><td>27.723</td><td>27.723</td><td>386</td><td>25.103</td><td>25.103</td></tr>
<tr><td>7</td><td>6</td><td>5</td><td>26.385</td><td>26.385</td><td>387</td><td>24.409</td><td>24.409</td></tr>
<tr><td colspan="8">rows 8-380: see <code>compare.csv</code></td></tr>
<tr><td>381</td><td>380</td><td>379</td><td>25.755</td><td>25.755</td><td>761</td><td>30.142</td><td>30.142</td></tr>
<tr><td>382</td><td>381</td><td>380</td><td>25.822</td><td>25.822</td><td>762</td><td>31.064</td><td>31.064</td></tr>
<tr><td>383</td><td>382</td><td>381</td><td>29.234</td><td>29.234</td><td>763</td><td>27.786</td><td>27.786</td></tr>
</table>

The largest |published − generated| over all 764 cells is 0.000499, below the half-step 0.0005 of three printed decimals.

## Figure 4 compared with Data Sheet S1

Figure 4A ("mSEPT9", y axis "Methylated SEPT9 Level(%)") shows box plots with jittered points for CRC (n=142), Polyps (n=62) and Non-Cancerous Controls (n=178). The sheet has no group column; rows 2–143, 144–205 and 206–383 are taken as the three groups, the order under which the sheet gives the paper's printed medians and IQRs. The plotted value is the methylation score 100/(1+2^(M−U)). The figure is a raster image; the axis is calibrated on its grid lines at the ticks labelled 0 and 40, and box lines are read off the image (`make_overlays.py`).

| panel | group | rows | n | Q1 file / figure | median file / figure | Q3 file / figure | agree (±0.3 %) |
|---|---|---|---|---|---|---|---|
| 4A | CRC | 2–143 | 142 | 8.89 / 8.89 | 15.22 / 15.20 | 25.07 / 25.00 | 3 of 3 |
| 4A | Polyps | 144–205 | 62 | 5.62 / 5.54 | 8.05 / 8.09 | 11.31 / 11.31 | 3 of 3 |
| 4A | Non-Cancerous Controls | 206–383 | 178 | 2.15 / 2.18 | 5.34 / 5.13 | 7.25 / 7.21 | 3 of 3 |

- **Panel 4A plots the sheet's values.** All nine box statistics agree within ±0.3 %; the largest difference is the controls' median line (0.21 % lower in the figure, about 3 image pixels, comparable to the median line's own thickness). Every U value behind the panel is a reproduced cell.

## Figure overlays

Left: the published panel. Right: the same panel with the Q1, median and Q3 recomputed from Data Sheet S1 (red) and every participant's methylation score from the sheet as a short blue dash beside its group's box.

![Fig. 4A: published, and with the Data Sheet S1 values drawn on top](overlays/figure_4a_overlay.png)

Fig. 4A of Birigwa et al. 2026 (CC BY 4.0), with the Data Sheet S1 values drawn on top.

## Supporting observations (`python checks.py`)

1. In sheet `Results`, `Δct (M-U)`, `2^ΔCt` and `Methylation Score (%)` are formulas in every row (`=C-D`, `=POWER(2,E)`, `=1/(1+F)`).
2. Sheet `Standard Curve`, column `Δct (M-U)` (rows 15–396): 382 of 382 values equal M − U of the same participant to the last bit.
3. `Calibrated methylation %` equals the Standard Curve calibration (ΔCT = −1.3485 − 1.4405 log2[c/(1−c)]) solved for c in 380 of 382 rows; G11 and G23 hold 0.
4. Methylation score by group, computed from the sheet: CRC median 15.218, IQR 8.89–25.07; polyps 8.047, 5.62–11.31; controls 5.345, 2.15–7.25. Section 3.5 prints "median = 15.2%, IQR 8.89–25.07", "8.05%, IQR 5.62–11.31" and "5.35%, IQR 2.15–7.25".
5. At the paper's cutoff (≥10.01%) the sheet gives 104/142 = 73.2% positive CRC cases; the paper reports "mSEPT9 detected 73.2% of CRC cases". Polyps 19/62, controls 11/178.
6. U correlates with M (r = 0.760); B_Ct is uncorrelated with M (r = −0.042) and U (r = −0.071).
7. Column summaries: U mean 27.828, SD 1.988; B_Ct mean 27.971, SD 2.399; M mean 31.519, SD 2.504.
8. Every U, B_Ct and M cell has at most 3 decimals (U: 352 with 3, 28 with 2, 2 with 1), consistent with values rounded to 3 decimals with trailing zeros dropped.
9. Supplementary Methods File 1 states the rule "Exclude if both methylated and unmethylated Ct > 33"; 1 of the 382 rows has both M and U above 33. M exceeds 33 in 110 rows, U in 1, B_Ct in 6.
10. Figure 4A: 9 of 9 box statistics agree with the sheet within ±0.3 % (above).
11. Column M and ΔCt fitted as a + b·z on every 382-draw window of `default_rng(12345)` from draw 0 to 5,764: the smallest largest-residual is 5.919 (M) and 5.368 (ΔCt); a reproduced column would be below 0.0005.

## Not explained

- **Column M (Methylated target DNA)** is not reproduced. M − U differs systematically between the three row groups (mean 2.56, 3.54 and 4.65 for rows 2–143, 144–205 and 206–383) and correlates with U (r = 0.76), as expected if M was built as U plus a group-dependent ΔCt. Neither M nor ΔCt matched any generator and seed of the detector's index (`screen/`), nor any window of the same `default_rng(12345)` stream up to draw 6,145 (`checks.py` 11: smallest largest-residual 5.9 for M, 5.4 for ΔCt).
- **The constants** 27.874826/2.010294 and 27.91571/2.32738 are not round numbers; they are the roundest values that reproduce every cell. How they were chosen is not known.
- **The group order.** The sheet has no group column; that rows 2–143, 144–205 and 206–383 are CRC, polyps and controls is inferred from observation 4, not stated.
- Data Sheets S2 (DiAcSpm ELISA) and S3 (blood counts): their concentration, lymphocyte, neutrophil, monocyte and platelet columns were screened here together with M and ΔCt (`screen/`, 7 columns, deep CPU screen) and gave no match.

## Open checks

- Whether an earlier version of this work (thesis, preprint or conference abstract by the first or senior author) exists with the same Ct data; none was searched for.
- Tables S1–S17 (supplementary PDFs) and Table 4 report further statistics from the same cohort; they were not recomputed here.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-12).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

- `rng.normal(loc, scale, n)` of NumPy's `Generator` returns `loc + scale * z` with `z` the standard-normal (ziggurat) draws of the same stream, bit for bit; the two calls in the Finding are therefore the same as one `rng.standard_normal(764)` split into halves.
- The published cells are binary floats of the 3-decimal numbers; `replay.py` compares `round(generated, 3)` with them, and every difference is below 0.0005.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Data Sheet S1, sheet Results, column 'B_Ct (Background)', B2:B383 | `rng = np.random.default_rng(12345)`, then `rng.normal(27.91571, 2.32738, 764)` | — | 382–763 | 382 of 382 |
| F1B2 | Data Sheet S1, sheet Results, column 'U (Unmethylated target DNA)', D2:D383 | `rng = np.random.default_rng(12345)`, then `rng.normal(27.874826, 2.010294, 382)` | — | 0–381 | 382 of 382 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (here NumPy `Generator` / PCG64, ziggurat method, one value per draw).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this description |
| `data_sheet_s1_results.csv` | transcription of Data Sheet S1, sheet `Results` (all 382 rows, formula cells as formulas) |
| `data_sheet_s1_standard_curve.csv` | transcription of Data Sheet S1, sheet `Standard Curve`, column `Δct (M-U)` |
| `replay.py` | regenerates U and B_Ct with NumPy and compares every cell; writes `compare.csv` |
| `compare.csv` | published, generated and difference for every reproduced cell |
| `checks.py` | consistency checks and recomputed summaries (no generator) |
| `make_overlays.py` | draws the sheet's values on Figure 4A; writes `overlays/` and `figure_comparison.csv` |
| `figure_comparison.csv` | Figure 4A box statistics, sheet vs figure |
| `overlays/figure_4a_overlay.png` | Figure 4A as published and with the sheet's values drawn on top |
| `screen/` | `rngdetect screen` input and output for the columns the original screen did not report |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py   # needs the article PDF in sources/
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding). "This study received institutional support from Renmin Hospital of Wuhan University. No external funding was received from public, commercial, or not-for-profit agencies."
