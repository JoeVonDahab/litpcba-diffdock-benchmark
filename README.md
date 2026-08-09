# Benchmarking single-pose docking, consensus rescoring, and supervised ML on LIT-PCBA

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21860606.svg)](https://doi.org/10.5281/zenodo.21860606)
[![Code: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Data: CC BY 4.0](https://img.shields.io/badge/data-CC--BY--4.0-green.svg)](https://creativecommons.org/licenses/by/4.0/)

Reproducibility deposit for **AAPSJ-D-26-00302** — a benchmark of DiffDock, AutoDock-GPU,
GNINA and DiffDock-NMDN across 15 LIT-PCBA targets (578,295 ligand–target pairs;
10,008 actives, 568,287 inactives).

Everything needed to regenerate every reported number is here: per-method scores,
consensus and ML input tables, both multi-pose control experiments, and the scripts.

![Workflow](docs/figures/workflow.png)

---

## Headline results

**AutoDock-GNINA is the strongest single method** (median EF1% 2.03), but enrichment is
weak and strongly target-dependent throughout.

**Multi-pose rescoring does not fix it.** Two controls on TP53, ESR1_ant and PPARG
rescored every pose rather than the one retained pose — 20 DiffDock poses and all 10
AutoDock runs per ligand, independently scored by GNINA and NMDN:

| Pathway | EF1% improved | unchanged | worse |
|---|---|---|---|
| DiffDock (20 poses) | 1 / 6 | 5 / 6 | 0 / 6 |
| AutoDock (10 runs) | 2 / 6 | 1 / 6 | 3 / 6 |

Every one of those differences is **one or two compounds** moving in or out of the top 1%
— each target has only 24–90 actives, so EF1% moves in steps of 1.5–4 units and cannot
resolve an effect smaller than a single recovered ligand. Both controls report absolute
hit counts alongside EF for this reason.

---

## Where things are

| I want… | Look at |
|---|---|
| per-method scores for one target | `data/per_target_scores/<TARGET>__<METHOD>.csv.gz` — `[ligand_id, score, active]` |
| the consensus / ML feature table | `data/consensus_tables/<TARGET>__merged.csv.gz` |
| the DiffDock multi-pose control | `data/multipose_experiment/` (+ its `FINDINGS.md`) |
| the AutoDock multi-pose control | `data/multipose_experiment_autodock/` (+ `scripts/`) |
| a clean metric matrix for all 15 targets | `docs/table2_reproduced.csv` |
| why ADRB2 changed between versions | `docs/RECONCILIATION.md` |
| per-target ligand/active counts | `docs/targets.csv` |

---

## Reproduce

```bash
pip install -r requirements.txt

python scripts/reproduce_table2.py      # Table II single-method EF1%, independent recompute
python scripts/build_release_data.py    # full metric matrix -> docs/table2_reproduced.csv
```

Consensus (Table II consensus rows) and the Table III ML re-ranking run from the
notebooks against `data/consensus_tables/*.csv.gz` — see `notebooks/README.md`.

`reproduce_table2.py` and `build_release_data.py` point `BENCH` at the original working
tree; to run purely from this deposit, point them at `data/per_target_scores/`.

---

## Accuracy audit

The single-method columns reproduce the published table **14/15**. The exception is a
spreadsheet transcription error in the **ADRB2** row: its AutoDock-GNINA `9.07` and
AutoDock CC-Medium `7.25` were copied from GBA, and both are arithmetically impossible
for ADRB2's 17 actives.

| | published | corrected |
|---|---|---|
| ADRB2 AutoDock-GNINA EF1% | 9.07 | **0.00** |
| ADRB2 AutoDock CC-Medium EF1% | 7.25 | **5.88** |
| AutoDock-GNINA median EF1% | 2.14 | **2.03** |

Full per-cell proof: [`docs/RECONCILIATION.md`](docs/RECONCILIATION.md).

---

## Two things to know before reusing the data

**NMDN emits two scores.** `NMDN-Score` is a mixture-density distance likelihood used as
a pose-quality filter in the consensus strategies; `pKd-Score` is the predicted affinity
used to rank ligands in the single-method NMDN rows. They are not interchangeable.

**The ML numbers are not a fair head-to-head.** Table III EF is computed on a validation
subset under a within-target `GroupShuffleSplit` — not held-out-target. Subgroups of the
same target appear in both train and validation, so the models see target-specific
labels that the docking rows never had. See `notebooks/README.md`.

---

## Source data & license

Built on **LIT-PCBA** (Tran-Nguyen et al., *J Chem Inf Model* 2020,
[doi:10.1021/acs.jcim.0c00155](https://doi.org/10.1021/acs.jcim.0c00155)).

Code MIT ([`LICENSE`](LICENSE)) · derived data CC BY 4.0.

## Citation

Cite both the manuscript and this deposit:

```bibtex
@dataset{abodahab_litpcba_benchmark,
  author    = {Abo-Dahab, Youssef and Xiang, Xiaoqiang and Chun, Joanne and Zhao, Liang},
  title     = {LIT-PCBA docking, rescoring, consensus, ML and multi-pose control data},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.21860606},
  url       = {https://doi.org/10.5281/zenodo.21860606}
}
```

See also [`CITATION.cff`](CITATION.cff).
