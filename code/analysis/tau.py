#!/usr/bin/env python3
"""Tau tissue specificity (Yanai et al. 2005) of every bulk RNA-seq counts row.

Port of the original submission's tau script to the revision's
counts: results/bulk_rnaseq/counts.tsv (569 libraries, read pairs, GENCODE vM33 genes
plus the Unreviewed Comprehensive smORFs as pan_id rows).

    tau = sum(1 - x_i / max(x)) / (n - 1)     over the n tissue means of CPM

Changes from the original, on purpose:
  - library size = assigned pairs on GENCODE genes only (gene_type != "smORF"): counting
    used -O, so a smORF's reads also count for its host gene
  - CPM per library, then the mean per tissue (the original took CPM of mean raw counts,
    which weights deep libraries; depth here runs 6.6M-129M pairs)
  - 14 tissues: the original 11 plus Cerebel, Cortex and Tendon (EDL/Gas/TA tendons
    pooled); the 9 skeletal muscles pool to Muscle, as before
  - expression floor: rows whose highest tissue mean is < 1 CPM get Tau NaN (low_expr)
  - QC exclusions: libraries in results/bulk_rnaseq/excluded_libraries.tsv are dropped (sex check,
    foreign-tissue carryover), as in the Figure 4 DESeq2 models
Tissue comes from the library name (Tissue_Sex_Exercise_ZT_S#); no sample table
covers Cerebel or Cortex.

    code/analysis/tau.py        (from the project root)

Writes results/figures/figure2/data/tau_scores.tsv: one row per counts row, with Tau, tau_driver,
low_expr, log2CPM_<tissue> (log2 of mean CPM + 1) and log2CPM_muscle_<subtype>, and the same as
log2RPKM_* (mean CPM / CDS kb from gene_annotation.tsv `length`; Figure 2 plots these to match the
per-kb Ribo-seq density). Tau and the floor use CPM: tau is unchanged by a per-row length.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

ROOT = rp.ROOT
COUNTS = rp.BULK / "counts.tsv"
ANNOT = rp.BULK / "gene_annotation.tsv"
EXCLUDED = rp.BULK / "excluded_libraries.tsv"
OUT = rp.fig_data("figure2") / "tau_scores.tsv"

MIN_CPM = 1.0        # floor on the highest tissue mean CPM

# library-name code -> skeletal muscle subtype (pooled to "Muscle")
MUSCLE_CODES = {"BF": "Biceps femoris", "Dia": "Diaphragm", "EDL": "EDL", "Gas": "Gastrocnemius",
                "Quad": "Quadriceps", "SM": "Semimembranosus", "ST": "Semitendinosus",
                "Sol": "Soleus", "TA": "Tibialis anterior"}
TENDON_CODES = {"EDLTen", "GasTen", "TATen"}
RENAME = {"Kid": "Kidney"}
# column order: brain/endocrine, organs, adipose, muscle, tendon (as figure1.py)
TISSUES = ["Cortex", "Cerebel", "Hypothal", "Pituitary", "Adrenal", "Heart", "Lung", "Liver",
           "Kidney", "BrownAdip", "epididWAT", "inguinWAT", "Muscle", "Tendon"]


def collapse_tissue(code):
    if code in MUSCLE_CODES:
        return "Muscle"
    if code in TENDON_CODES:
        return "Tendon"
    return RENAME.get(code, code)


def calculate_tau(expression_row):
    """Tau of one row of tissue expression (CPM); NaN if max is 0. Unchanged from example_tau.py."""
    max_expr = expression_row.max()
    if max_expr == 0 or np.isnan(max_expr):
        return np.nan
    normalized = expression_row / max_expr
    n = len(expression_row)
    tau = (1 - normalized).sum() / (n - 1)
    return min(1.0, max(0.0, tau))


def get_tau_driver(expression_row):
    """Tissue with the highest expression, or NaN. Unchanged from example_tau.py."""
    if expression_row.max() > 0:
        return expression_row.idxmax()
    return np.nan


def main():
    # the example's documented toy case
    toy = calculate_tau(pd.Series({"Brain": 100, "Heart": 5, "Liver": 2, "Muscle": 1, "Kidney": 3}))
    assert abs(toy - 0.9725) < 1e-9, toy
    print(f"toy check: tau = {toy:.4f} (expected 0.9725)")

    annot = pd.read_csv(ANNOT, sep="\t", dtype=str)
    counts = pd.read_csv(COUNTS, sep="\t", index_col=0)
    counts = counts.astype(np.int32)
    excl = pd.read_csv(EXCLUDED, sep="\t")["sample"]
    missing = sorted(set(excl) - set(counts.columns))
    if missing:
        raise SystemExit(f"excluded_libraries.tsv names libraries not in counts.tsv: {missing}")
    counts = counts.drop(columns=list(excl))
    print(f"excluded {len(excl)} libraries (excluded_libraries.tsv): {', '.join(excl)}")
    if not (counts.index == annot["gene_id"]).all():
        raise SystemExit("counts.tsv and gene_annotation.tsv rows differ")
    is_smorf = (annot["gene_type"] == "smORF").to_numpy()
    print(f"{counts.shape[0]:,} rows ({is_smorf.sum():,} smORF, {(~is_smorf).sum():,} GENCODE), "
          f"{counts.shape[1]} libraries")

    codes = counts.columns.str.split("_").str[0]
    tissue = pd.Series([collapse_tissue(c) for c in codes], index=counts.columns)
    unknown = sorted(set(tissue) - set(TISSUES))
    if unknown:
        raise SystemExit(f"unmapped tissue codes: {unknown}")
    print("libraries per tissue:")
    for t in TISSUES:
        print(f"  {t:<10} {(tissue == t).sum()}")

    libsize = counts.loc[~is_smorf].sum(axis=0).astype(float)
    print(f"library size (GENCODE pairs): min {libsize.min():,.0f}, median {libsize.median():,.0f}, "
          f"max {libsize.max():,.0f}")
    cpm = counts.div(libsize, axis=1) * 1e6

    mean_cpm = cpm.T.groupby(tissue).mean().T[TISSUES]
    sub_cols = [c for c, k in zip(counts.columns, codes) if k in MUSCLE_CODES]
    sub_cpm = cpm[sub_cols].T.groupby(codes[codes.isin(list(MUSCLE_CODES))].map(MUSCLE_CODES)).mean().T
    sub_cpm = sub_cpm[list(MUSCLE_CODES.values())]

    tau = mean_cpm.apply(calculate_tau, axis=1)
    driver = mean_cpm.apply(get_tau_driver, axis=1)
    low = mean_cpm.max(axis=1) < MIN_CPM
    tau[low] = np.nan

    out = annot[["gene_id", "gene_type", "gene_name", "host_gene", "smorf_type", "blastoff_class",
                 "comprehensive_in", "primary_in"]].set_index("gene_id")
    out["Tau"] = tau
    out["tau_driver"] = driver
    out["low_expr"] = low
    out = out.join(np.log2(mean_cpm + 1).add_prefix("log2CPM_"))
    out = out.join(np.log2(sub_cpm + 1).add_prefix("log2CPM_muscle_"))
    kb = annot.set_index("gene_id")["length"].astype(float) / 1e3
    out = out.join(np.log2(mean_cpm.div(kb, axis=0) + 1).add_prefix("log2RPKM_"))
    out = out.join(np.log2(sub_cpm.div(kb, axis=0) + 1).add_prefix("log2RPKM_muscle_"))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT, sep="\t", float_format="%.6g")

    print("\n" + "=" * 60)
    print("TAU SUMMARY")
    print("=" * 60)
    for label, m in (("all", np.ones(len(out), bool)), ("smORF", is_smorf), ("GENCODE", ~is_smorf)):
        t = out["Tau"][m]
        print(f"{label:<8} rows {m.sum():>6,}  below floor {low[m].sum():>6,}  "
              f"tau>0.8 {(t > 0.8).sum():>6,}  tau>0.9 {(t > 0.9).sum():>6,}  tau<0.2 {(t < 0.2).sum():>6,}")
    assert out["Tau"].dropna().between(0, 1).all()
    print("\ntau_driver of tau > 0.9 rows:")
    print(out.loc[out["Tau"] > 0.9, "tau_driver"].value_counts().to_string())
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
