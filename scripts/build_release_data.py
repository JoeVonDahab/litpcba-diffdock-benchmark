"""Build the deposit from the RAW per-method output tables (each method's full
ligand set per target/pathway) — the authoritative single-method source.

For every (target, method) it writes data/per_target_scores/<target>__<method>.csv.gz
with columns [ligand_id, score, active] (sanitized: id, score, 0/1 label only),
and computes full metrics (EF1%, EF10%, ROC-AUC, BEDROC20) into
docs/table2_reproduced.csv. Labels come from actives.smi.

Ranking recipe (from the analysis notebooks):
  DiffDock     molecule_results_ranked.csv  confidence_score        (higher is better)
  *-GNINA      gnina_output.csv             CNNaffinity             (higher is better)
  *-NMDN       nmdn_output.csv              pKd-Score               (higher is better;
                                            NMDN-Score is the consensus quality filter)
  AutoDock     csv_autodock_rankings.csv    Affinity_kcal_per_mol   (LOWER is better)

Direction matters. `score` is stored raw, exactly as the method emits it, so a
consumer MUST read data/per_target_scores/MANIFEST.csv for each method's
`higher_better` flag before ranking. Treating the AutoDock affinity column as
higher-is-better inverts every rank-based metric (ROC-AUC maps to 1 - AUC).

FEN1 has no DiffDock-level molecule_results_ranked.csv / gnina_output.csv /
nmdn_output.csv on disk; its DiffDock-pathway scores survive only inside
jobs/benchmarking/new_algorithm/merged_FEN1.csv, so that file is used as the
fallback source for FEN1's three DiffDock rows. Without it the DiffDock rows
silently cover 14 targets while the AutoDock rows cover 15.
"""
import pandas as pd, numpy as np, glob, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from metrics import all_metrics

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = "/home/joe/projects/drug_repurposing/jobs/benchmarking"
OUT = os.path.join(HERE, "..", "data", "per_target_scores")
DOCS = os.path.join(HERE, "..", "docs")
MERGED_FEN1 = os.path.join(BENCH, "new_algorithm", "merged_FEN1.csv")
TARGETS = ["ADRB2","ALDH1","ESR1_ago","ESR1_ant","FEN1","GBA","IDH1","KAT2A",
           "MAPK1","MTORC1","OPRK1","PKM2","PPARG","TP53","VDR"]

# method -> column in merged_FEN1.csv (FEN1 DiffDock-pathway fallback)
FEN1_FALLBACK = {
    "DiffDock":       "confidence_score",
    "DiffDock-GNINA": "CNNaffinity_diffdock",
    "DiffDock-NMDN":  "pKd-Score_diffdock",
}

# plain-AutoDock ranking table: filename varies by target
AUTODOCK_RANK_FILES = ("csv_autodock_rankings.csv", "docking_results_ranked_this.csv")


def active_ids(t):
    s = set()
    for p in glob.glob(f"{BENCH}/{t}/**/actives.smi", recursive=True):
        for line in open(p):
            w = line.split()
            if len(w) >= 2:
                s.add(w[-1].strip())
        break
    return s


def id_series(df):
    for c in ("drug", "molecule_name", "Compound"):
        if c in df:
            return df[c].astype(str)
    return df["lig"].astype(str).apply(
        lambda p: os.path.basename(str(p)).split("_best_pose")[0].split(".")[0])


def autodir(t):
    d = sorted(glob.glob(f"{BENCH}/{t}/*_autodock_output"))
    return d[0] if d else None


def autodock_rank_path(ad):
    for fn in AUTODOCK_RANK_FILES:
        p = os.path.join(ad, fn)
        if os.path.exists(p):
            return p
    return None


def sources(t):
    """(method, path, score column, higher_better)."""
    dd, ad = f"{BENCH}/{t}", autodir(t)
    src = [
        ("DiffDock",       os.path.join(dd, "molecule_results_ranked.csv"), "confidence_score", True),
        ("DiffDock-GNINA", os.path.join(dd, "gnina_output.csv"),            "CNNaffinity",      True),
        ("DiffDock-NMDN",  os.path.join(dd, "nmdn_output.csv"),             "pKd-Score",        True),
    ]
    # FEN1's DiffDock-pathway tables do not exist; fall back to the merged file.
    src = [(m, p, c, h) if os.path.exists(p)
           else (m, MERGED_FEN1, FEN1_FALLBACK[m], h) if (t == "FEN1" and m in FEN1_FALLBACK)
           else (m, p, c, h)
           for (m, p, c, h) in src]
    if ad:
        src += [
            ("AutoDock-GNINA", os.path.join(ad, "gnina_output.csv"), "CNNaffinity", True),
            ("AutoDock-NMDN",  os.path.join(ad, "nmdn_output.csv"),  "pKd-Score",   True),
        ]
        rank = autodock_rank_path(ad)
        if rank:
            # Affinity in kcal/mol: more negative binds better -> LOWER is better.
            src += [("AutoDock", rank, "Affinity_kcal_per_mol", False)]
    return src


def main():
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(DOCS, exist_ok=True)
    for f in glob.glob(os.path.join(OUT, "*.csv.gz")):
        os.remove(f)
    rows, manifest, missing = [], [], []
    for t in TARGETS:
        acts = active_ids(t)
        for meth, path, col, higher in sources(t):
            if not os.path.exists(path):
                missing.append((t, meth, "file missing", path))
                continue
            df = pd.read_csv(path, low_memory=False)
            if col not in df.columns:
                missing.append((t, meth, f"column {col} missing", path))
                continue
            out = pd.DataFrame({
                "ligand_id": id_series(df).values,
                "score": pd.to_numeric(df[col], errors="coerce").values,
            })
            out = out[np.isfinite(out["score"].values)]
            out["active"] = out["ligand_id"].isin(acts).astype(int)
            if out["active"].sum() == 0:
                missing.append((t, meth, "no actives matched", path))
                continue
            out.to_csv(os.path.join(OUT, f"{t}__{meth}.csv.gz"), index=False,
                       compression="gzip")
            m = all_metrics(out["active"].values, out["score"].values,
                            higher_better=higher)
            rows.append({"target": t, "method": meth, "higher_better": higher, **m})
            manifest.append({"target": t, "method": meth,
                             "file": f"{t}__{meth}.csv.gz",
                             "source_file": os.path.basename(path),
                             "score_column": col, "higher_better": higher})
            print(f"{t:9s} {meth:15s} EF1%={m['EF1%']:7.3f}  n={m['n']:>7d}  "
                  f"na={m['n_actives']:>5d}  higher_better={higher}")

    tab = pd.DataFrame(rows)
    tab.to_csv(os.path.join(DOCS, "table2_reproduced.csv"), index=False)
    pd.DataFrame(manifest).to_csv(os.path.join(OUT, "MANIFEST.csv"), index=False)

    order = ["AutoDock", "AutoDock-NMDN", "AutoDock-GNINA",
             "DiffDock", "DiffDock-NMDN", "DiffDock-GNINA"]
    summary = []
    for meth in order:
        sub = tab[tab["method"] == meth]
        if sub.empty:
            continue
        summary.append({
            "method": meth,
            "n_targets": int(len(sub)),
            "median_EF1%": round(float(sub["EF1%"].median()), 4),
            "median_EF10%": round(float(sub["EF10%"].median()), 4),
            "median_ROC_AUC": round(float(sub["ROC_AUC"].median()), 4),
            "median_BEDROC20": round(float(sub["BEDROC20"].median()), 4),
            "n_success_EF1_gt_1": int((sub["EF1%"] > 1).sum()),
        })
    sm = pd.DataFrame(summary)
    sm.to_csv(os.path.join(DOCS, "table3_single_method_medians.csv"), index=False)
    print("\nTable III single-method rows (medians across targets):")
    print(sm.to_string(index=False))

    if missing:
        print("\nSKIPPED (no output written):")
        for t, meth, why, path in missing:
            print(f"  {t:9s} {meth:15s} {why}  [{path}]")


if __name__ == "__main__":
    main()
