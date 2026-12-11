#!/usr/bin/env python3
"""Ribo-seq density of every Unreviewed Comprehensive smORF in all 9 Ribo-seq datasets.

For Figure 2's mini heatmaps, which need one measure that compares across tissues
(orfs.csv `ppm` is scaled per run, and `unique_rpkm` covers only unshared sequence).

    density = P-sites in the smORF's blocks (incl. stop) / (P-sites in annotated
              Ensembl CDS / 1e6) / (length nt / 1000)

Libraries are pooled per tissue, and the depth normaliser is the one in
code/analysis/smorf_cartoons.py (CDS_TOT). Every tissue is measured, whether or not it
called the smORF. Blocks come from scoring/orf_candidates.bed12 of a tissue where
the smORF is Comprehensive (pan_id fixes the structure across tissues).
Rows are the smORF rows of results/bulk_rnaseq/gene_annotation.tsv.

    code/analysis/ribo_density.py        (from the project root)

density_<tissue> (used by Figure 2 D-J; pre-submission review 2026-11-18) is the smORF's OWN signal:
in-frame P-sites from uniquely mapped reads (results/psites/unique/) on its own sequence (nt that no
Ensembl CDS reads in the smORF's frame, smorf_cartoons.own_mask), per million unique CDS P-sites, per kb
of own sequence. NaN when the smORF has no own sequence (e.g. exact TrEMBL matches). The all-read
density above (every frame, multimappers, whole ORF) is kept as density_all_<tissue>: for psORFs and
CDS-overlapping smORFs it is mostly the parent's / host's signal.

Writes results/figures/figure2/data/ribo_density.tsv: pan_id, length_nt, own_nt, then per dataset psites_all_,
density_all_, psites_own_ (unique in-frame P-sites on own nt) and density_.
"""
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

ROOT = rp.ROOT
sys.path.insert(0, str(rp.SCRIPTS))
import smorf_cartoons as sc  # noqa: E402

OUT = rp.fig_data("figure2") / "ribo_density.tsv"


def main():
    annot = pd.read_csv(rp.BULK / "gene_annotation.tsv", sep="\t", dtype=str)
    pans = set(annot.loc[annot["gene_type"] == "smORF", "gene_id"])
    print(f"{len(pans):,} Unreviewed Comprehensive smORFs (bulk counts rows)", flush=True)

    allr = pd.read_csv(rp.CATALOG / "orfs.csv",
                       usecols=["pan_id", "tissue", "orf_id", "orf_set", "chrom", "strand"])
    allr = allr[allr["pan_id"].isin(pans) & allr["orf_set"].isin(["primary", "comprehensive"])]
    order = {t: i for i, (t, _, _) in enumerate(sc.TISSUES)}
    rep = (allr.assign(_o=allr["tissue"].map(order)).sort_values(["pan_id", "_o"])
           .drop_duplicates("pan_id"))
    missing = pans - set(rep["pan_id"])
    if missing:
        raise SystemExit(f"{len(missing)} pan_ids have no Comprehensive row, e.g. {sorted(missing)[:3]}")

    blocks = {}
    for t, _, _ in sc.TISSUES:
        sub = rep[rep["tissue"] == t]
        if sub.empty:
            continue
        b = sc.read_bed12(f"{rp.run_results(sc.RUN_DIR[t])}/scoring/orf_candidates.bed12", set(sub["orf_id"]))
        for pan, oid in zip(sub["pan_id"], sub["orf_id"]):
            if oid not in b:
                raise SystemExit(f"{t} {oid} missing from orf_candidates.bed12")
            blocks[pan] = b[oid]
    print(f"blocks for {len(blocks):,} smORFs", flush=True)

    _, _, _, _, ens = sc.load_ensembl()
    cds_iv = defaultdict(list)
    by_key = defaultdict(list)
    for tx in ens.values():
        cds_iv[(tx["chrom"], tx["strand"])] += tx["cds"]
        if tx["cds"]:
            by_key[(tx["chrom"], tx["strand"])].append(tx)
    cds_iv = {k: np.array(sc.merge(v)) for k, v in cds_iv.items() if v}
    # index CDS-bearing transcripts by span so own_mask only sees overlapping ones
    idx = {k: (np.array([t["cds"][0][0] for t in v]), np.array([t["cds"][-1][1] for t in v]), v)
           for k, v in by_key.items()}
    del ens

    def own(p):
        r = {"chrom": rep.at[p, "chrom"], "strand": rep.at[p, "strand"]}
        blk = blocks[p]
        lo, hi = blk[0][0], blk[-1][1]
        st, en, tx = idx.get((r["chrom"], r["strand"]), (np.array([]), np.array([]), []))
        near = [tx[i] for i in np.nonzero((st < hi) & (en > lo))[0]]
        return sc.own_mask(r, blk, {(r["chrom"], r["strand"]): near})

    def oriented(ps, p):
        """Per-nt counts over the smORF's blocks, 5'->3'."""
        c = np.concatenate([ps.counts(rep.at[p, "chrom"], rep.at[p, "strand"], s, e) for s, e in blocks[p]])
        return c if rep.at[p, "strand"] == "+" else c[::-1]

    rep = rep.set_index("pan_id")
    out = pd.DataFrame(index=sorted(pans))
    out.index.name = "pan_id"
    out["length_nt"] = [sum(e - s for s, e in blocks[p]) for p in out.index]
    masks = {p: own(p) for p in out.index}                           # own nt, 5'->3'
    keep = {p: m & (np.arange(len(m)) % 3 == 0) for p, m in masks.items()}   # own nt at codon position 1
    out["own_nt"] = [int(masks[p].sum()) for p in out.index]
    print(f"own sequence: {(out['own_nt'] > 0).sum():,} smORFs have some, "
          f"{(out['own_nt'] == out['length_nt']).sum():,} are all own", flush=True)
    own_kb = out["own_nt"].where(out["own_nt"] > 0) / 1e3
    for t, _, _ in sc.TISSUES:
        ps = sc.PSites(f"{rp.run_results(sc.RUN_DIR[t])}/psites")
        cds_tot = ps.in_intervals(cds_iv)
        n = np.array([oriented(ps, p).sum() for p in out.index])
        out[f"psites_all_{t}"] = n
        out[f"density_all_{t}"] = n * (1e6 / cds_tot) / (out["length_nt"] / 1e3)
        del ps
        pu = sc.PSites(f"{rp.run_results(sc.RUN_DIR[t])}/psites/unique")
        cds_u = pu.in_intervals(cds_iv)
        nu = np.array([oriented(pu, p)[keep[p]].sum() for p in out.index])
        out[f"psites_own_{t}"] = nu
        out[f"density_{t}"] = nu * (1e6 / cds_u) / own_kb
        print(f"{t}: {cds_tot:,.0f} CDS P-sites ({cds_u:,.0f} unique); smORFs with own unique in-frame "
              f"P-sites {(nu > 0).sum():,}, median own density {out[f'density_{t}'][nu > 0].median():.2f}", flush=True)
        del pu

    OUT.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUT, sep="\t", float_format="%.6g")
    print(f"wrote {OUT} ({len(out):,} rows)")


if __name__ == "__main__":
    main()
