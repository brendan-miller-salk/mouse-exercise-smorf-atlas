#!/usr/bin/env python3
"""Spike test: does an ORF's unique-read evidence survive removing its single biggest position?

Genuine translation spreads unique reads along an ORF; artifacts pile them on one spot (Gm7808: 54 of
56 unique in-frame P-sites on one nt, PCR-duplicated reads made unique by an untemplated 5' base). For every ORF currently passing a workflow rule that uses uniquely
mapped reads, the evidence is split by position and the rule re-applied without the top 1 and top 2
positions:
  R1 psORF rule     unique in-frame P-sites in own sequence (position = P-site)  >= unique_min_inframe_psites
  R2 RPKM gate      unique reads on the count_annotation.gtf rows (position = read 5' end), RPKM > min_unique_rpkm
  R3 CDS median     unique in-frame P-sites on (free) body codons, Poisson + BH over the run's Primary smORFs
Per-read logic, scopes and BH are the 5'-base check's (unique5p_common / unique5p_summary), which reproduce
the workflow's stored values exactly; the summary re-checks that before reporting anything.
Control: Reviewed Primary smORFs (genuine proteins), same >= 5-after-removal test on body P-sites.

  python spike_check.py lib --index N              one library (N = 0..23, Slurm array task)
  python spike_check.py summary                    pool, validate, apply, write unique_read_check/spike/
"""
import argparse
import os
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parent))
import unique5p_common as C  # noqa: E402

WORK = Path(os.environ.get("SPIKE_WORK", os.path.join(tempfile.gettempdir(), "spike")))   # per-library position tables
OUT = rp.ROOT / "unique_read_check" / "spike"
METRICS = C.METRICS                  # uinf_own, body_inf, free_body_inf, count_reads
LIBS = [(t, s) for t in C.RUNS for s in C.samples(t)]


def lib(index):
    import pysam
    tag, smp = LIBS[index]
    out = WORK / tag / f"{smp}.positions.tsv"
    sc = C.load_scope(WORK / tag / "scope.pkl")
    off = C.kept_offsets(tag, smp)
    acc = defaultdict(int)                               # (orf_id, metric, pos) -> reads
    bam = pysam.AlignmentFile(str(C.bam_path(tag, smp)))
    for cl in C.clusters(sc["orfs"]):
        for r, hits in C.iter_cluster(bam, cl, off):
            p = C.psite(r, off)
            five = r.reference_end - 1 if r.is_reverse else r.reference_start
            for o, c in hits:
                for i, m in enumerate(METRICS):
                    if c[i]:
                        acc[(o["orf_id"], i, five if m == "count_reads" else p)] += 1
    tmp = out.with_suffix(".part")
    with open(tmp, "w") as fh:
        fh.write("orf_id\tmetric\tpos\tn\n")
        for (oid, i, pos), n in acc.items():
            fh.write(f"{oid}\t{METRICS[i]}\t{pos}\t{n}\n")
    tmp.rename(out)
    print(f"{tag} {smp}: {len(acc):,} (ORF, metric, position) cells", file=sys.stderr)


def summary(runs):
    import numpy as np
    import pandas as pd
    from unique5p_summary import bh_flags
    OUT.mkdir(parents=True, exist_ok=True)
    val, rows, ctrl = [], [], []
    for tag in runs:
        sc = C.load_scope(WORK / tag / "scope.pkl")
        meta = sc["meta"]
        s = pd.read_csv(WORK / tag / "scope.tsv", sep="\t", low_memory=False).set_index("orf_id")
        pos = pd.concat([pd.read_csv(WORK / tag / f"{x}.positions.tsv", sep="\t") for x in meta["samples"]])
        pos = pos.groupby(["orf_id", "metric", "pos"], as_index=False)["n"].sum()
        pos = pos.sort_values(["orf_id", "metric", "n"], ascending=[True, True, False])
        g = pos.groupby(["orf_id", "metric"])
        pos["rank"] = g.cumcount()
        st = pd.DataFrame({"tot": g["n"].sum(), "npos": g["n"].size(), "top1": g["n"].first(),
                           "top2": pos[pos["rank"] < 2].groupby(["orf_id", "metric"])["n"].sum(),
                           "top1pos": g["pos"].first() + 1}).unstack("metric")      # 1-based mm39
        st.columns = [f"{a}_{b}" for a, b in st.columns]
        s = s.join(st)
        for m in METRICS:
            for c in ("tot", "npos", "top1", "top2"):
                col = f"{c}_{m}"
                s[col] = s[col].fillna(0) if col in s else 0

        # validation: pooled totals must equal the workflow's stored values
        def check(name, mask, rec, sto):
            ok = (rec[mask].astype(float) == sto[mask].astype(float)) | (rec[mask].isna() & sto[mask].isna())
            val.append(dict(run=tag, check=name, n=int(mask.sum()), agree=int(ok.sum())))
        allm = pd.Series(True, index=s.index)
        check("unshared_inframe_psites_unique", allm, s.tot_uinf_own, s.unshared_inframe_psites_unique)
        check("unique_reads (R2)", s.R2, s.tot_count_reads, s.unique_reads)
        check("body_inframe_psites_unique", allm, s.tot_body_inf, s.sc_body_inframe_psites_unique)
        check("free_body_inframe_psites_unique", allm, s.tot_free_body_inf, s.sc_free_body_inframe_psites_unique)

        min_ps = float(C.config_value(tag, "unique_min_inframe_psites", 5))
        min_rpkm = float(C.config_value(tag, "min_unique_rpkm", 5))
        kb = s.count_length_nt / 1e3
        fam0 = sc["family"].set_index("orf_id")
        fam0["own"] = (fam0.blastoff_class.astype(str) == "sp_identical") | (fam0.sc_free_body_codons == fam0.sc_body_codons)
        fam0["k_stored"] = np.where(fam0.own, fam0.sc_body_inframe_psites_unique, fam0.sc_free_body_inframe_psites_unique)
        ins = fam0.index.intersection(s.index)
        own = fam0.loc[ins, "own"].to_numpy()
        for k in (1, 2):
            r1_after = s[f"tot_uinf_own"] - s[f"top{k}_uinf_own"]
            r1_fail = s.R1 & (r1_after < min_ps)
            r2_after = (s.tot_count_reads - s[f"top{k}_count_reads"]) / kb / meta["lib_m"]
            r2_fail = s.R2 & ~(r2_after > min_rpkm)
            excl = r1_fail | r2_fail
            fam = fam0[~fam0.index.isin(s.index[excl & (s.orf_set == "primary")])].copy()
            ik = fam.index.intersection(ins)
            drop = np.where(fam.loc[ik, "own"], s.loc[ik, f"top{k}_body_inf"], s.loc[ik, f"top{k}_free_body_inf"])
            fam["k_new"] = fam["k_stored"]
            fam.loc[ik, "k_new"] = fam.loc[ik, "k_stored"] - drop
            _, q, f = bh_flags(fam, "k_new", meta["med"], meta["tot"], meta["fdr"])
            flag_after = pd.Series(f, index=fam.index).reindex(s.index, fill_value=False).astype(bool)
            s[f"R1_after_top{k}"], s[f"R1_fail_top{k}"] = r1_after, r1_fail
            s[f"rpkm_after_top{k}"], s[f"R2_fail_top{k}"] = r2_after, r2_fail
            s[f"excluded_top{k}"] = excl
            s[f"flag_after_top{k}"] = flag_after
            s[f"flag_lost_top{k}"] = (s.above_cds_median.astype(str) == "True") & ~flag_after

        # control: Reviewed Primary smORFs (genuine proteins), >= min_ps body P-sites after removal
        rv = s[(s.blastoff_class == "sp_identical") & (s.orf_set == "primary")]
        rv = rv[rv.tot_body_inf >= min_ps]
        for grp, x in (("Reviewed Primary smORFs (control)", rv),
                       ("psORFs passing R1", s[s.R1])):
            ev = x.tot_body_inf if grp.startswith("Rev") else x.tot_uinf_own
            t1 = x.top1_body_inf if grp.startswith("Rev") else x.top1_uinf_own
            t2 = x.top2_body_inf if grp.startswith("Rev") else x.top2_uinf_own
            for lo, hi in ((min_ps, 10), (10, 20), (20, np.inf), (min_ps, np.inf)):
                b = (ev >= lo) & (ev < hi)
                ctrl.append(dict(run=tag, group=grp, evidence=f"{int(lo)}-{'' if hi == np.inf else int(hi) - 1}",
                                 n=int(b.sum()), fail_top1=int((b & (ev - t1 < min_ps)).sum()),
                                 fail_top2=int((b & (ev - t2 < min_ps)).sum()),
                                 median_top_frac=float((t1 / ev)[b].median()) if b.any() else np.nan))
        s["run"] = tag
        rows.append(s.reset_index())

    v = pd.DataFrame(val)
    v["exact"] = v.n == v.agree
    v.to_csv(OUT / "validation.tsv", sep="\t", index=False)
    print(v.to_string(index=False))
    if not v.exact.all():
        print("VALIDATION FAILED: pooled position counts do not reproduce the workflow's stored values; nothing else written.")
        sys.exit(3)

    a = pd.concat(rows, ignore_index=True)
    for m in ("uinf_own", "count_reads"):
        a[f"top_frac_{m}"] = a[f"top1_{m}"] / a[f"tot_{m}"].replace(0, np.nan)
    keep = ["run", "orf_id", "pan_id", "orf_set", "smorf_type", "host_gene_name", "blastoff_class", "aa_length",
            "R1", "R2", "R3", "unshared_inframe_psites_unique", "npos_uinf_own", "top1_uinf_own", "top_frac_uinf_own",
            "top1pos_uinf_own", "unique_reads", "unique_rpkm", "npos_count_reads", "top1_count_reads",
            "top_frac_count_reads", "top1pos_count_reads", "above_cds_median", "cds_median_fdr"] + \
        [f"{c}_top{k}" for k in (1, 2) for c in ("R1_after", "R1_fail", "rpkm_after", "R2_fail", "excluded",
                                                 "flag_after", "flag_lost")]
    a[keep].to_csv(OUT / "spike_per_orf.tsv", sep="\t", index=False)
    ch = a[a.excluded_top1 | a.excluded_top2 | a.flag_lost_top1 | a.flag_lost_top2]
    ch[keep].to_csv(OUT / "spike_changed.tsv", sep="\t", index=False)
    pd.DataFrame(ctrl).to_csv(OUT / "controls.tsv", sep="\t", index=False)

    # per run, then unique smORFs (pan_id) across runs
    sm = a[a.is_smorf_b.astype(str) == "True"]
    by = []
    for k in (1, 2):
        for tag, x in sm.groupby("run", sort=False):
            by.append(dict(removed=f"top{k}", run=tag, scope=int((x.R1 | x.R2 | x.R3).sum()),
                           R1_psORF_excluded=int(x[f"R1_fail_top{k}"].sum()),
                           R2_rpkm_excluded=int((x[f"R2_fail_top{k}"] & ~x[f"R1_fail_top{k}"]).sum()),
                           comprehensive_lost=int(x[f"excluded_top{k}"].sum()),
                           primary_lost=int((x[f"excluded_top{k}"] & (x.orf_set == "primary")).sum()),
                           flags_lost=int(x[f"flag_lost_top{k}"].sum())))
    byrun = pd.DataFrame(by)

    cat = pd.read_csv(rp.CATALOG / "orfs.csv", low_memory=False, dtype=str, keep_default_na=False,
                      usecols=["pan_id", "is_smorf", "comprehensive_in", "primary_in", "above_cds_median_in"])
    cat = cat[cat.is_smorf == "True"].drop_duplicates("pan_id").set_index("pan_id")
    uniq = []
    for k in (1, 2):
        for name, col, flag in (("Comprehensive smORFs", "comprehensive_in", f"excluded_top{k}"),
                                ("Primary smORFs", "primary_in", f"excluded_top{k}"),
                                ("> CDS median smORFs", "above_cds_median_in", f"flag_lost_top{k}")):
            before = {p: set(v.split(",")) if v else set() for p, v in cat[col].items()}
            hit = sm[sm[flag] & (sm.orf_set == "primary")] if col == "primary_in" else sm[sm[flag]]
            after = dict(before)
            for p, rs in hit.groupby("pan_id")["run"].agg(set).items():
                if p in after:
                    after[p] = after[p] - rs
            nb = sum(1 for v in before.values() if v)
            na = sum(1 for v in after.values() if v)
            uniq.append(dict(removed=f"top{k}", set=name, before=nb, after=na, lost=nb - na))
    uq = pd.DataFrame(uniq)
    byrun.to_csv(OUT / "summary_by_run.tsv", sep="\t", index=False)
    uq.to_csv(OUT / "summary_catalogue.tsv", sep="\t", index=False)
    ct = pd.DataFrame(ctrl)
    ctb = ct.groupby(["group", "evidence"], sort=False)[["n", "fail_top1", "fail_top2"]].sum()
    gm = a[(a.pan_id == "pan_141649") & (a.run == "muscle")]
    print("\n== by run (smORFs)\n" + byrun.to_string(index=False))
    print("\n== unique smORFs across runs\n" + uq.to_string(index=False))
    print("\n== controls, all runs (fail = < threshold after removal)\n" + ctb.to_string())
    print("\n== Gm7808 pan_141649 muscle\n" + gm[["R1", "R2", "unshared_inframe_psites_unique", "R1_after_top1",
                                                  "R1_fail_top1", "unique_rpkm", "rpkm_after_top1",
                                                  "R2_fail_top1"]].to_string(index=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("lib")
    p.add_argument("--index", type=int, required=True)
    p = sub.add_parser("summary")
    p.add_argument("--runs", nargs="+", default=list(C.RUNS))
    a = ap.parse_args()
    lib(a.index) if a.cmd == "lib" else summary(a.runs)


if __name__ == "__main__":
    main()
