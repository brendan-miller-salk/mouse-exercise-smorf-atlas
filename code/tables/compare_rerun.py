"""Compare each run's old results/ with results_rerun/ (2026-11-20 rerun at workflow commit 335c92a).

Run on the cluster from the project root with the score env's python:
    PYTHONNOUSERSITE=1 <score python> code/tables/compare_rerun.py liver muscle adipose/bat ...

ORFs are matched on (chrom, start, end, strand, aa_seq). The negative-binomial above-CDS-median
test is new, so above_cds_median / cds_median_fdr are expected to change; every other column
should match if the rerun reproduces the old run.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

KEY = ["chrom", "start", "end", "strand", "aa_seq"]
EXPECTED = {"above_cds_median", "cds_median_fdr"}
SKIP = {"ucsc"}


def same(a, b):
    if pd.api.types.is_numeric_dtype(a) and pd.api.types.is_numeric_dtype(b):
        a, b = a.astype(float).to_numpy(), b.astype(float).to_numpy()
        return np.isclose(a, b, rtol=1e-6, atol=1e-9, equal_nan=True)
    return (a.fillna("<NA>").astype(str).to_numpy() == b.fillna("<NA>").astype(str).to_numpy())


def with_rank(d):
    # A few ORFs share coordinates and sequence (different gene/type); number them within the key
    # so the merge pairs them one-to-one instead of cross-joining.
    d = d.sort_values(KEY + ["gene_id", "smorf_type", "host_gene_name", "isoform_group"],
                      key=lambda s: s.astype(str)).copy()
    d["dup_rank"] = d.groupby(KEY).cumcount()
    return d


def compare(run):
    old = with_rank(pd.read_csv(rp.run_results(run) / "orfs.csv", low_memory=False))
    new = with_rank(pd.read_csv(rp.run_dir(run) / "results_rerun" / "orfs.csv", low_memory=False))
    print(f"\n### {run}")
    print(f"rows: old {len(old):,}  new {len(new):,}")
    for name, d in (("old", old), ("new", new)):
        dup = d.duplicated(KEY).sum()
        if dup:
            print(f"  {name}: {dup} duplicate keys")
    m = old.merge(new, on=KEY + ["dup_rank"], how="outer", suffixes=("_old", "_new"), indicator=True)
    only_old = (m["_merge"] == "left_only").sum()
    only_new = (m["_merge"] == "right_only").sum()
    both = m[m["_merge"] == "both"]
    print(f"matched {len(both):,}; only old {only_old:,}; only new {only_new:,}")

    sets = pd.DataFrame({
        "old": old["orf_set"].value_counts(), "new": new["orf_set"].value_counts()}).fillna(0).astype(int)
    sm_old = old[old["is_smorf"].astype(str).str.lower().isin(["true", "1"])]
    sm_new = new[new["is_smorf"].astype(str).str.lower().isin(["true", "1"])]
    sets["smorf_old"] = sm_old["orf_set"].value_counts()
    sets["smorf_new"] = sm_new["orf_set"].value_counts()
    print(sets.fillna(0).astype(int).to_string())

    for name, d in (("old", sm_old), ("new", sm_new)):
        prim = d[d["orf_set"] == "primary"]
        flag = prim["above_cds_median"].astype(str).str.lower().isin(["true", "1"]).sum()
        print(f"  {name}: Primary smORFs above CDS median = {flag:,}")

    if only_old or only_new:
        for side, s in (("only-old", "left_only"), ("only-new", "right_only")):
            sub = m[m["_merge"] == s]
            col = "orf_set_old" if s == "left_only" else "orf_set_new"
            smc = "is_smorf_old" if s == "left_only" else "is_smorf_new"
            sm = sub[sub[smc].astype(str).str.lower().isin(["true", "1"])]
            print(f"  {side} by set: {sub[col].value_counts().to_dict()}; smORFs: {sm[col].value_counts().to_dict()}")

    for c in ("price_p", "unique_rpkm", "pif"):
        a, b = both[f"{c}_old"].astype(float), both[f"{c}_new"].astype(float)
        d = ~same(a, b)
        if d.any():
            rel = ((a[d] - b[d]).abs() / a[d].abs().clip(lower=1e-300)).median()
            nan_flip = int((a[d].isna() != b[d].isna()).sum())
            print(f"  {c}: {int(d.sum())} differ; median relative change {rel:.2g}; NaN<->value {nan_flip}")

    cols = [c for c in old.columns if c not in KEY and c not in SKIP and c != "dup_rank" and c in new.columns]
    diffs = {}
    for c in cols:
        n = int((~same(both[f"{c}_old"], both[f"{c}_new"])).sum())
        if n:
            diffs[c] = n
    unexpected = {c: n for c, n in diffs.items() if c not in EXPECTED}
    print(f"  matched rows differing, expected cols: { {c: diffs[c] for c in diffs if c in EXPECTED} }")
    print(f"  matched rows differing, other cols:    {unexpected or 'none'}")
    if "orf_set" in unexpected:
        ct = pd.crosstab(both["orf_set_old"], both["orf_set_new"])
        print(ct.to_string())

    so = pd.read_csv(rp.run_results(run) / "summary.csv").astype(str)
    sn = pd.read_csv(rp.run_dir(run) / "results_rerun" / "summary.csv").astype(str)
    a = set(map(tuple, so.values)); b = set(map(tuple, sn.values))
    gone = sorted(a - b); added = sorted(b - a)
    print(f"  summary.csv lines changed: {len(gone)} old-only, {len(added)} new-only")
    for r in gone[:12]:
        print("    - " + ",".join(r))
    for r in added[:12]:
        print("    + " + ",".join(r))


for run in sys.argv[1:]:
    compare(run)
