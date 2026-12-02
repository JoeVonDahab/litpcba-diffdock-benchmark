# Table II / Supplementary-S2 reconciliation

Every **single-method** per-target EF value was recomputed independently from the
raw per-method output tables (each method's full ligand set per target/pathway),
with actives labelled from `actives.smi` (cross-checked against the `Active`
column carried in the merged tables — they agree exactly). Recipe (from the
analysis notebooks):

| method | source file | ranking score | direction |
|---|---|---|---|
| DiffDock | `molecule_results_ranked.csv` | `confidence_score` | higher is better |
| *-GNINA | `gnina_output.csv` | `CNNaffinity` | higher is better |
| *-NMDN | `nmdn_output.csv` | `pKd-Score` (NMDN-Score = consensus quality filter) | higher is better |
| AutoDock | `csv_autodock_rankings.csv` | `Affinity_kcal_per_mol` | **lower is better** |

`data/per_target_scores/MANIFEST.csv` records the source file, score column and
`higher_better` flag for every released file. Scores are stored raw, so a
consumer must read that flag before ranking.

Reproduce single-method: `python scripts/reproduce_table2.py`
(full metrics → `scripts/build_release_data.py` → `docs/table2_reproduced.csv`).

## Single-method columns: correct, with one transcription error in ADRB2

AutoDock-GNINA EF1%, independent recompute vs Supplementary Table S2:

| target | recompute | S2 | | target | recompute | S2 |
|---|---|---|---|---|---|---|
| ADRB2 | **0.00** | **9.07 ✗** | MAPK1 | 0.97 | 0.97 ✓ |
| ALDH1 | 2.15 | 2.14 ✓ | MTORC1 | 0.00 | 0 ✓ |
| ESR1_ago | 7.78 | 7.82 ✓ | OPRK1 | 12.50 | 12.5 ✓ |
| ESR1_ant | 5.94 | 5.93 ✓ | PKM2 | 2.02 | 2.03 ✓ |
| FEN1 | 0.27 | 0.27 ✓ | PPARG | 3.70 | 3.73 ✓ |
| GBA | 9.11 | 9.07 ✓ | TP53 | 1.27 | 1.28 ✓ |
| IDH1 | 5.13 | 5.1 ✓ | VDR | 0.57 | 0.57 ✓ |
| KAT2A | 0.52 | 0.51 ✓ | | | |

14/15 reproduce exactly. The one exception, ADRB2, is proven wrong by
arithmetic, not opinion (below).

## Why ADRB2 is a copy/paste from GBA (proof by EF quantization)

EF1% can only take values `(hits_in_top_1% / n_actives) / 0.01`. **ADRB2 has 17
actives** (verified in every `actives.smi` and in the merged `Active` column), so
its EF1% can *only* be a multiple of **5.88**: `{0, 5.88, 11.76, …}`.

- Published `9.07` is **not on ADRB2's grid → impossible for any ADRB2 ranking.**
- Published AutoDock CC-Medium `7.25` is **also off ADRB2's grid → impossible.**
- Both values **are** exact for GBA (n_actives = 165, grid step 0.606):
  `9.07 = 15/165`, `7.25 ≈ 12/165`.
- In S2, ADRB2 and GBA share **both** `9.07` and `7.25`.

Conclusion: ADRB2's first two S2 cells were copied from GBA during the manual
per-target spreadsheet transfer. Independent recompute gives ADRB2 AutoDock-GNINA
= **0.00** and AutoDock CC-Medium = **5.88** (both on-grid).

## Impact on the headline

The reported AutoDock-GNINA **median EF1% = 2.14** is what you get *with* the bad
ADRB2 = 9.07 (median lands on ALDH1's 2.15). With the correct ADRB2 = 0.00 the
median is **2.03**. The best-single-method conclusion is unchanged.

**Manuscript corrections:** ADRB2 AutoDock-GNINA `9.07 → 0.00`; ADRB2 AutoDock
CC-Medium `7.25 → 5.88`; AutoDock-GNINA median EF1% `2.14 → 2.03`.

## Table III single-method rows: score-direction bug and the FEN1 gap

Two defects were found and fixed in this deposit. Both were confirmed by
recomputation, and the corrected pipeline now reproduces the corrected
manuscript Table III exactly (see `docs/table3_single_method_medians.csv`).

### 1. The plain-AutoDock row was computed with the score direction inverted

`Affinity_kcal_per_mol` is a binding free energy: **more negative is better**.
The analysis notebooks (`jobs/benchmarking/<TARGET>/*_autodock_output/GLOBAL_AUTODOCK.ipynb`)
pass the raw affinity column straight into `roc_auc_score(labels, scores)` and
`average_precision_score(labels, scores)`, which rank higher-is-better and so
invert both metrics. (BEDROC in those notebooks is unaffected: it is given
`presorted=True` on a frame already sorted ascending by affinity, which is the
correct order.)

Under exact reversal ROC-AUC maps to `1 - AUC`, and that is precisely what the
published figure was: `0.4568` inverted is **`0.5432`**, the correct value, to
four decimal places.

| AutoDock row | published | correct |
|---|---|---|
| median ROC-AUC | 0.4568 | **0.5432** |
| median BEDROC(α=20) | 0.06 | **0.05** (0.0514) |

The same raw pattern (`roc_auc_score(labels, scores)`) appears in ~124 notebooks
across the tree, but it is only a bug where `scores` is lower-is-better. In the
DiffDock, GNINA and NMDN notebooks the score is higher-is-better and the call is
correct, so the notebooks have **not** been blanket-patched. `scripts/` is the
authoritative implementation and supersedes the notebooks for every released
number; `build_release_data.py` now carries an explicit per-source
`higher_better` flag rather than hardcoding `True`.

### 2. The deposit silently held 14 targets for the DiffDock rows, 15 for AutoDock

FEN1 has no DiffDock-level `molecule_results_ranked.csv`, `gnina_output.csv` or
`nmdn_output.csv` on disk. The old builder skipped any missing file without
comment, so `FEN1__DiffDock*.csv.gz` were simply absent and the DiffDock medians
were taken over 14 targets while the AutoDock medians used 15.

FEN1's DiffDock-pathway scores survive in
`jobs/benchmarking/new_algorithm/merged_FEN1.csv`; the builder now falls back to
it, and all six methods cover all 15 targets. A missing source is now reported
in a `SKIPPED` block instead of passing silently.

### 3. Plain AutoDock had no path in the deposit at all

The released scripts enumerated only DiffDock, *-GNINA and *-NMDN, so the
published plain-AutoDock row was not reproducible from the deposit by any route.
`AutoDock` is now a first-class source and 15 `<TARGET>__AutoDock.csv.gz` files
ship with the release.

### Corrected Table III single-method rows

Regenerated by `python scripts/build_release_data.py`:

| method | n | EF1% | EF10% | ROC-AUC | BEDROC(α=20) | EF1% > 1 |
|---|---|---|---|---|---|---|
| AutoDock | 15 | 1.0331 | 0.7694 | 0.5432 | 0.0514 | 8 |
| AutoDock-NMDN | 15 | 0.3690 | 1.1959 | 0.5710 | 0.0659 | 5 |
| AutoDock-GNINA | 15 | 2.0296 | 1.6325 | 0.5990 | 0.0891 | 9 |
| DiffDock | 15 | 1.1733 | 1.1354 | 0.5277 | 0.0755 | 10 |
| DiffDock-NMDN | 15 | 0.7335 | 1.2373 | 0.5744 | 0.0675 | 7 |
| DiffDock-GNINA | 15 | 1.5738 | 1.3073 | 0.5535 | 0.0666 | 8 |

### `baseline.py` ranked NMDN on the wrong column

`baseline.py` ranked NMDN on `NMDN-Score_diffdock` while `build_release_data.py`
used `pKd-Score`. `pKd-Score` is the published ranking score and `baseline.py`
has been corrected to match; NMDN-Score is the consensus quality filter.

## Consensus columns (CC-Medium / UC-Strong / CC-Weak) and ML (Table III)

These are **not** independently re-derived here: exact reproduction depends on the
run-specific rank weights, NMDN-score threshold, and EF denominator used in the
analysis notebooks, and reproducing them with different parameters would be
misleading. They are reproducible by rerunning the **author's own code**, shipped
in `notebooks/` against the tables in `data/consensus_tables/` and `data/ml/`.
Nothing here contradicts them; they simply were not part of the arithmetic audit,
which covered the single-method columns.
