#!/usr/bin/env python3
"""Per run: the ORFs currently passing a unique-read rule, with everything needed to recompute it.

In scope (orfs.csv orf_set comprehensive or primary):
  R1  psORFs (smorf_type or smorf_type_annotator in unique_evidence_types) -> they pass the psORF rule
  R2  counted ORFs (unique_reads not NA) -> they pass the RPKM gate
  R3  above_cds_median True
Per ORF: positions (the workflow's parse_bed12), in-frame own nucleotides (the workflow's CdsMask on the run's
Ensembl GTF, frame-aware as unshared_frame: aware), body / free-body in-frame nucleotides, and the
count_annotation.gtf rows. Also the BH family for R3 (every Primary smORF's stored k, n).

  python unique5p_scope.py --runs heart liver ... --outdir DIR [--test-r2 N --test-r3 N]
writes DIR/<run>/scope.pkl and DIR/<run>/scope.tsv.
"""
import argparse
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parent))
import unique5p_common as C  # noqa: E402


def truthy(s):
    return s.astype(str).isin(["True", "1", "1.0"])


def count_rows(gtf, wanted):
    out = {}
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            if len(f) < 9 or f[2] != "CDS" or 'gene_id "orf_' not in f[8]:
                continue
            gid = f[8].split('gene_id "', 1)[1].split('"', 1)[0]
            if gid in wanted:
                out.setdefault(gid, []).append((int(f[3]) - 1, int(f[4])))
    return {k: sorted(v) for k, v in out.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", nargs="+", default=list(C.RUNS))
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--test-r2", type=int, default=0, help="test only: keep R1, sample N R2-only ORFs")
    ap.add_argument("--test-r3", type=int, default=0, help="test only: and N R3-only ORFs")
    ap.add_argument("--with-control", action="store_true",
                    help="also every Reviewed Primary smORF, rules or not (spike_check.py control)")
    a = ap.parse_args()
    so = C.import_workflow_score_orfs()
    gtfs = {C.config_value(t, "gtf") for t in a.runs}
    frames = {C.config_value(t, "unshared_frame", "aware") for t in a.runs}
    assert len(gtfs) == 1 and len(frames) == 1, (gtfs, frames)
    gtf = gtfs.pop()
    print(f"CdsMask from {gtf} (frame_aware={frames == {'aware'}})", file=sys.stderr, flush=True)
    mask = so.CdsMask(gtf, frame_aware=(frames.pop() == "aware"))
    comb = pd.read_csv(rp.CATALOG / "orfs.csv", usecols=["pan_id", "tissue", "orf_id"],
                       dtype=str)

    for tag in a.runs:
        rd = rp.run_results(C.RUNS[tag])
        types = C.config_value(tag, "unique_evidence_types", "[]").strip("[]").replace(" ", "").split(",")
        o = pd.read_csv(rd / "orfs.csv", low_memory=False, dtype={"orf_id": str})
        sc = pd.read_csv(rd / "scoring/orf_scores_annotated.tsv", sep="\t", low_memory=False,
                         usecols=["orf_id", "smorf_type", "smorf_type_annotator", "body_codons",
                                  "body_inframe_psites_unique", "free_body_codons",
                                  "free_body_inframe_psites_unique", "unshared_nt",
                                  "unshared_inframe_psites_unique"])
        sc = sc.rename(columns={c: f"sc_{c}" for c in sc.columns if c != "orf_id"})
        o = o.merge(sc, on="orf_id", how="left")
        pan = comb[comb.tissue == tag].set_index("orf_id")["pan_id"]
        o["pan_id"] = o["orf_id"].map(pan)
        live = o["orf_set"].isin(["comprehensive", "primary"])
        o["R1"] = live & (o["sc_smorf_type"].isin(types) | o["sc_smorf_type_annotator"].isin(types))
        o["R2"] = live & o["unique_reads"].notna()
        o["R3"] = truthy(o["above_cds_median"])
        o["is_smorf_b"] = truthy(o["is_smorf"])
        o["primary_smorf"] = (o["orf_set"] == "primary") & o["is_smorf_b"]
        ctrl = o.primary_smorf & (o.blastoff_class == "sp_identical") if a.with_control else False
        scope = o[o.R1 | o.R2 | o.R3 | ctrl].copy()
        if a.test_r2 or a.test_r3:
            rng = np.random.default_rng(1)
            r2o = scope[scope.R2 & ~scope.R1 & ~scope.R3]
            r3o = scope[scope.R3 & ~scope.R1 & ~scope.R2]
            keep = set(scope[scope.R1].orf_id)
            keep |= set(rng.choice(r2o.orf_id.to_numpy(), min(a.test_r2, len(r2o)), replace=False))
            keep |= set(rng.choice(r3o.orf_id.to_numpy(), min(a.test_r3, len(r3o)), replace=False))
            scope = scope[scope.orf_id.isin(keep)].copy()
        wanted = set(scope.orf_id)
        segs = count_rows(rd / "counting/count_annotation.gtf", wanted)
        orfs = {}
        for orf in so.parse_bed12(str(rd / "scoring/orf_candidates.bed12"), keep_extra_cols=False):
            if orf.name not in wanted:
                continue
            pos = orf.positions
            n = pos.size // 3
            idx = np.arange(pos.size)
            own = ~mask.shared(orf.chrom, orf.strand, pos)
            body_idx = np.arange(3, 3 * (n - 1), 3) if n > 2 else np.zeros(0, int)
            cov = mask.covered(orf.chrom, orf.strand, pos)[:3 * n]
            free_codon = ~cov.reshape(n, 3).any(axis=1) if n else np.zeros(0, bool)
            free_idx = body_idx[free_codon[body_idx // 3]] if body_idx.size else body_idx
            orfs[orf.name] = dict(
                orf_id=orf.name, chrom=orf.chrom, strand=orf.strand,
                lo=int(pos.min()), hi=int(pos.max()) + 1,
                own_inf=set(pos[own & (idx % 3 == 0)].tolist()),
                body_inf=set(pos[body_idx].tolist()),
                free_body_inf=set(pos[free_idx].tolist()),
                count_segs=segs.get(orf.name, []),
                unshared_nt=int(own.sum()), body_codons=int(body_idx.size), free_body_codons=int(free_idx.size))
        missing = wanted - set(orfs)
        assert not missing, f"{tag}: {len(missing)} scope ORFs not in orf_candidates.bed12"
        geo = pd.DataFrame([{k: v for k, v in d.items() if k in ("orf_id", "unshared_nt", "body_codons",
                                                                    "free_body_codons")} for d in orfs.values()])
        geo["n_count_segs"] = [len(orfs[i]["count_segs"]) for i in geo.orf_id]
        scope = scope.merge(geo.rename(columns={c: f"re_{c}" for c in geo.columns if c != "orf_id"}),
                            on="orf_id", how="left")
        # counts.tsv: per-sample stored counts, feature length and the RPKM library size
        ct = pd.read_csv(rd / "counts.tsv", sep="\t")
        smp = [c for c in ct.columns if c not in ("feature_id", "feature_type", "length_nt")
               and not c.startswith("rpkm_")]
        lib_m = ct[smp].to_numpy().sum() / 1e6
        cts = ct[ct.feature_type != "canonical"].set_index("feature_id")
        scope["count_length_nt"] = scope.orf_id.map(cts["length_nt"])
        for s in smp:
            scope[f"stored_count_{s}"] = scope.orf_id.map(cts[s])
        thr = pd.read_csv(rd / "scoring/thresholds.tsv", sep="\t").iloc[0]
        fam = o[o.primary_smorf][["orf_id", "blastoff_class", "sc_body_codons", "sc_body_inframe_psites_unique",
                                  "sc_free_body_codons", "sc_free_body_inframe_psites_unique",
                                  "above_cds_median", "cds_median_fdr", "cds_median_density_ratio"]].copy()
        meta = dict(run=tag, samples=C.samples(tag), count_samples=smp, lib_m=lib_m,
                    med=float(thr["cds_median_density_unique"]), tot=float(thr["inframe_cds_psites_unique"]),
                    fdr=float(C.config_value(tag, "cds_median_fdr", 0.05)),
                    min_rpkm=float(C.config_value(tag, "min_unique_rpkm", 5)),
                    min_inframe=int(C.config_value(tag, "unique_min_inframe_psites", 5)),
                    types=types, test=bool(a.test_r2 or a.test_r3))
        out = Path(a.outdir) / tag
        out.mkdir(parents=True, exist_ok=True)
        keep_cols = ["orf_id", "pan_id", "orf_set", "smorf_type", "sc_smorf_type", "sc_smorf_type_annotator",
                     "host_gene_name", "blastoff_class", "is_smorf_b", "aa_length", "R1", "R2", "R3",
                     "unshared_inframe_psites_unique", "unique_reads", "unique_rpkm", "above_cds_median",
                     "cds_median_density_ratio", "cds_median_fdr", "sc_unshared_nt", "sc_body_codons",
                     "sc_body_inframe_psites_unique", "sc_free_body_codons", "sc_free_body_inframe_psites_unique",
                     "re_unshared_nt", "re_body_codons", "re_free_body_codons", "re_n_count_segs",
                     "count_length_nt"] + [f"stored_count_{s}" for s in smp]
        scope[keep_cols].to_csv(out / "scope.tsv", sep="\t", index=False)
        with open(out / "scope.pkl", "wb") as fh:
            pickle.dump(dict(meta=meta, orfs=[orfs[i] for i in scope.orf_id], family=fam), fh)
        geo_ok = ((scope.re_unshared_nt == scope.sc_unshared_nt) & (scope.re_body_codons == scope.sc_body_codons)
                  & (scope.re_free_body_codons == scope.sc_free_body_codons)).mean()
        print(f"{tag}: scope {len(scope):,} ORFs (R1 {scope.R1.sum():,}, R2 {scope.R2.sum():,}, "
              f"R3 {scope.R3.sum():,}); Primary smORF family {len(fam):,}; geometry matches stored "
              f"unshared_nt/body_codons/free_body_codons for {geo_ok:.2%}", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
