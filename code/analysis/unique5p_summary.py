#!/usr/bin/env python3
"""Validation and outcome tables for the 5'-terminal-base uniqueness check.

Per run, the per-library metrics (unique5p_metrics.py) are pooled over libraries.
Validation (untrimmed): recomputed values must equal the workflow's stored ones:
  uinf_own      == orfs.csv unshared_inframe_psites_unique        (every scope ORF; R1 is the rule)
  count_reads   == counts.tsv per library, and orfs.csv unique_reads (R2 ORFs); unique_rpkm likewise
  body_inf / free_body_inf == orf_scores_annotated body_/free_body_inframe_psites_unique
  above_cds_median: p, BH q and flags recomputed over the run's Primary smORFs == stored
Exact standard: counts and flags identical, unique_rpkm and cds_median_fdr equal to floating-point
rounding (1e-9 / 1e-6 relative). Validation tables are written first (validation_by_run.tsv); if any
run is not exact, VALIDATION_FAILED.txt is written, the script exits 3 and no trimmed outcome is computed.
Trimmed outcomes use deltas: new = stored - (recomputed orig - recomputed tk), so a validation
mismatch cannot pose as a trimming effect. lib_m, CDS median and CDS depth (R3 lambda) are kept
fixed; the BH family is the Primary smORFs that stay Primary, out-of-scope ones keep their p.

  python unique5p_summary.py --workdir SCRATCH --outdir unique_read_check [--runs ...] [--validate-only]
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parent))
import unique5p_common as C  # noqa: E402


def bh_flags(fam, k_col, med, tot, fdr):
    n = np.where(fam["own"], fam["sc_body_codons"], fam["sc_free_body_codons"]).astype(float)
    k = fam[k_col].to_numpy(float)
    ok = n > 0
    p = np.full(len(fam), np.nan)
    p[ok] = stats.poisson.sf(k[ok] - 1, med * n[ok] * tot / 1e6)
    q = np.full(len(fam), np.nan)
    if ok.any():
        q[ok] = stats.false_discovery_control(p[ok], method="bh")
    return p, q, ok & (q < fdr)


def pooled_metrics(wd, tag, samples, suffix="metrics.tsv"):
    parts = [pd.read_csv(wd / tag / f"{s}.{suffix}", sep="\t") for s in samples]
    m = pd.concat(parts, ignore_index=True)
    per_sample = m.pivot(index="orf_id", columns="sample", values="count_reads_orig")
    num = [c for c in m.columns if c not in ("orf_id", "sample")]
    return m.groupby("orf_id")[num].sum(), per_sample


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--runs", nargs="+", default=list(C.RUNS))
    ap.add_argument("--validate-only", action="store_true",
                    help="validation tables only (exit 3 if any check is not exact)")
    ap.add_argument("--suffix", default="metrics.tsv", help="per-library metrics file: <sample>.<suffix>")
    a = ap.parse_args()
    wd, od = Path(a.workdir), Path(a.outdir)
    od.mkdir(parents=True, exist_ok=True)
    val_rows, mism, outcome_rows, values, status_rows, runs_data = [], [], [], [], [], []
    for tag in a.runs:
        sc = C.load_scope(wd / tag / "scope.pkl")
        meta, fam0 = sc["meta"], sc["family"].copy()
        s = pd.read_csv(wd / tag / "scope.tsv", sep="\t", low_memory=False).set_index("orf_id")
        m, per_sample = pooled_metrics(wd, tag, meta["samples"], a.suffix)
        s = s.join(m)
        s["above_before"] = s["above_cds_median"].astype(str) == "True"

        # ---------------- validation ----------------
        def check(name, mask, rec, sto, tol=0.0):
            rec, sto = rec[mask].astype(float), sto[mask].astype(float)
            both_na = rec.isna() & sto.isna()
            ok = both_na | (np.abs(rec - sto) <= tol * np.maximum(1, np.abs(sto)))
            val_rows.append(dict(run=tag, check=name, n=int(mask.sum()), agree=int(ok.sum()),
                                 rate=float(ok.mean()) if mask.sum() else np.nan))
            for oid in rec.index[~ok]:
                mism.append(dict(run=tag, check=name, orf_id=oid, recomputed=rec[oid], stored=sto[oid]))

        allm = pd.Series(True, index=s.index)
        check("unshared_inframe_psites_unique (all scope ORFs)", allm, s.uinf_own_orig, s.unshared_inframe_psites_unique)
        check("unshared_inframe_psites_unique (R1 psORFs)", s.R1, s.uinf_own_orig, s.unshared_inframe_psites_unique)
        check("unique_reads (R2)", s.R2, s.count_reads_orig, s.unique_reads)
        for smp in meta["count_samples"]:
            check(f"unique_reads {smp} (R2, counts.tsv)", s.R2,
                  per_sample.reindex(s.index)[smp] if smp in per_sample else pd.Series(np.nan, index=s.index),
                  s[f"stored_count_{smp}"])
        kb = s.count_length_nt / 1e3
        check("unique_rpkm (R2)", s.R2, s.count_reads_orig / kb / meta["lib_m"], s.unique_rpkm, tol=1e-9)
        check("body_inframe_psites_unique (all scope ORFs)", allm, s.body_inf_orig, s.sc_body_inframe_psites_unique)
        check("free_body_inframe_psites_unique (all scope ORFs)", allm, s.free_body_inf_orig,
              s.sc_free_body_inframe_psites_unique)
        fam = fam0.set_index("orf_id")
        fam["own"] = (fam.blastoff_class.astype(str) == "sp_identical") | (fam.sc_free_body_codons == fam.sc_body_codons)
        fam["k_stored"] = np.where(fam.own, fam.sc_body_inframe_psites_unique, fam.sc_free_body_inframe_psites_unique)
        ins = fam.index.intersection(s.index)
        fam["k_orig"] = fam["k_stored"]
        k_re = np.where(fam.loc[ins, "own"], s.loc[ins, "body_inf_orig"], s.loc[ins, "free_body_inf_orig"])
        fam.loc[ins, "k_orig"] = k_re
        _, q0, f0 = bh_flags(fam, "k_orig", meta["med"], meta["tot"], meta["fdr"])
        stored_flag = fam.above_cds_median.astype(str) == "True"
        check("cds_median_fdr (Primary smORFs, BH recomputed)", pd.Series(True, index=fam.index),
              pd.Series(q0, index=fam.index), fam.cds_median_fdr, tol=1e-6)
        check("above_cds_median flag (Primary smORFs)", pd.Series(True, index=fam.index),
              pd.Series(f0.astype(float), index=fam.index), stored_flag.astype(float))

        runs_data.append((tag, s, fam, meta, kb))

    # ---------------- validation tables first; stop unless every check is exact ----------------
    vr = pd.DataFrame(val_rows)
    vr.to_csv(od / "validation_summary.tsv", sep="\t", index=False)
    pd.DataFrame(mism, columns=["run", "check", "orf_id", "recomputed", "stored"]).to_csv(
        od / "validation_mismatches.tsv", sep="\t", index=False)
    byrun = vr.groupby("run", sort=False).agg(checks=("check", "size"), orf_comparisons=("n", "sum"),
                                              agreeing=("agree", "sum"), min_rate=("rate", "min")).reset_index()
    byrun["exact"] = byrun["agreeing"] == byrun["orf_comparisons"]
    byrun.to_csv(od / "validation_by_run.tsv", sep="\t", index=False)
    print("VALIDATION (untrimmed recomputation vs the workflow's stored values; exact = every ORF agrees)\n"
          + byrun.to_string(index=False), file=sys.stderr)
    flag = od / "VALIDATION_FAILED.txt"
    if not byrun["exact"].all():
        bad = vr[vr["agree"] < vr["n"]]
        msg = ("VALIDATION FAILED: the untrimmed recomputation does not reproduce the workflow's stored values "
               f"in run(s) {', '.join(byrun.loc[~byrun.exact, 'run'])}. No trimmed results were computed.\n"
               + bad.to_string(index=False) + f"\nPer-ORF mismatches: {od / 'validation_mismatches.tsv'}\n")
        flag.write_text(msg)
        print(msg, file=sys.stderr)
        sys.exit(3)
    if flag.exists():
        flag.unlink()
    print("VALIDATION PASSED: every check exact in every run", file=sys.stderr)
    if a.validate_only:
        return

    for tag, s, fam, meta, kb in runs_data:
        if "uinf_own_t1" not in s:
            sys.exit(f"{tag}: metrics files lack trimmed (t1/t2) columns")
        sf = wd / tag
        for smp in meta["samples"]:
            p = sf / f"{smp}.status.counts.tsv"
            if p.exists():
                t = pd.read_csv(p, sep="\t")
                t.insert(0, "sample", smp)
                t.insert(0, "run", tag)
                status_rows.append(t)

        # ---------------- trimmed outcomes ----------------
        for v in ("t1", "t2"):
            d_uinf = s.uinf_own_orig - s[f"uinf_own_{v}"]
            d_cnt = s.count_reads_orig - s[f"count_reads_{v}"]
            d_body = s.body_inf_orig - s[f"body_inf_{v}"]
            d_free = s.free_body_inf_orig - s[f"free_body_inf_{v}"]
            new_uinf = s.unshared_inframe_psites_unique - d_uinf
            new_reads = s.unique_reads - d_cnt
            new_rpkm = new_reads / kb / meta["lib_m"]
            r1_fail = s.R1 & (new_uinf < meta["min_inframe"])
            r2_fail = s.R2 & ~(new_rpkm > meta["min_rpkm"])
            excl = r1_fail | r2_fail
            famv = fam.copy()
            famv = famv[~famv.index.isin(s.index[excl])]          # left Primary: out of the BH family
            ins_v = famv.index.intersection(s.index)
            dk = pd.Series(np.where(famv.loc[ins_v, "own"], d_body[ins_v], d_free[ins_v]), index=ins_v)
            famv["k_new"] = famv["k_stored"] - dk.reindex(famv.index).fillna(0)
            _, qn, fn = bh_flags(famv, "k_new", meta["med"], meta["tot"], meta["fdr"])
            flag_after = pd.Series(False, index=s.index)
            q_after = pd.Series(np.nan, index=s.index)
            hit = famv.index.intersection(s.index)
            flag_after[hit] = pd.Series(fn, index=famv.index)[hit]
            q_after[hit] = pd.Series(qn, index=famv.index)[hit]
            out_scope = ~famv.index.isin(s.index)
            gained_out = int((fn & out_scope & ~(famv.above_cds_median.astype(str) == "True").to_numpy()).sum())
            vals = pd.DataFrame({
                "run": tag, "variant": v, "orf_id": s.index, "pan_id": s.pan_id,
                "smorf_type": s.smorf_type, "host_gene_name": s.host_gene_name,
                "blastoff_class": s.blastoff_class, "is_smorf": s.is_smorf_b, "aa_length": s.aa_length,
                "orf_set_before": s.orf_set, "rules": [",".join(r for r in ("R1", "R2", "R3") if s.at[i, r])
                                                      for i in s.index],
                "unshared_inframe_psites_unique_before": s.unshared_inframe_psites_unique,
                "unshared_inframe_psites_unique_after": new_uinf,
                "unique_reads_before": s.unique_reads, "unique_reads_after": new_reads,
                "unique_rpkm_before": s.unique_rpkm, "unique_rpkm_after": new_rpkm,
                "above_cds_median_before": s.above_before, "above_cds_median_after": flag_after,
                "cds_median_fdr_before": s.cds_median_fdr, "cds_median_fdr_after": q_after,
                "psORF_rule_fail": r1_fail, "rpkm_gate_fail": r2_fail,
                "reads_contrib": s.reads_contrib, f"reads_artifact_dependent": s[f"reads_lost_{v}"],
                "reads_moved_or_unmapped": s[f"reads_other_{v}"], "reads_ctrl_fail": s.reads_ctrl_fail,
            }).reset_index(drop=True)
            vals["orf_set_after"] = np.where(vals.psORF_rule_fail | vals.rpkm_gate_fail, "excluded",
                                             vals.orf_set_before)
            vals["flag_lost"] = vals.above_cds_median_before & ~vals.above_cds_median_after
            vals["flag_gained"] = ~vals.above_cds_median_before & vals.above_cds_median_after
            values.append(vals)
            sm = vals[vals.is_smorf]
            ex = sm[sm.orf_set_after == "excluded"]
            outcome_rows.append(dict(
                run=tag, variant=v,
                scope_orfs=len(vals),
                comprehensive_smorfs_excluded=len(ex),
                by_psORF_rule_only=int((ex.psORF_rule_fail & ~ex.rpkm_gate_fail).sum()),
                by_rpkm_gate_only=int((~ex.psORF_rule_fail & ex.rpkm_gate_fail).sum()),
                by_both=int((ex.psORF_rule_fail & ex.rpkm_gate_fail).sum()),
                primary_smorfs_dropping_out=int((ex.orf_set_before == "primary").sum()),
                above_cds_median_flags_lost=int(sm.flag_lost.sum()),
                flags_lost_by_dropout=int((sm.flag_lost & (sm.orf_set_after == "excluded")).sum()),
                flags_lost_reviewed=int((sm.flag_lost & (sm.blastoff_class == "sp_identical")).sum()),
                flags_gained=int(sm.flag_gained.sum()),
                flags_gained_outside_scope=gained_out,
                reviewed_in_scope=int((vals.blastoff_class == "sp_identical").sum()),
                reviewed_touched=int(((vals.blastoff_class == "sp_identical") &
                                      (vals.reads_artifact_dependent > 0)).sum()),
                non_smorf_psORFs_excluded=int((~vals.is_smorf & (vals.orf_set_after == "excluded")).sum()),
                orfs_with_artifact_reads=int((vals.reads_artifact_dependent > 0).sum()),
            ))

    if status_rows:
        st = pd.concat(status_rows, ignore_index=True)
        st.to_csv(od / "read_status.tsv", sep="\t", index=False)
    allv = pd.concat(values, ignore_index=True)
    allv.to_csv(od / "orf_values.tsv.gz", sep="\t", index=False)
    changed = allv[(allv.orf_set_after != allv.orf_set_before) | allv.flag_lost | allv.flag_gained]
    changed.to_csv(od / "changed_orfs.tsv", sep="\t", index=False)
    out = pd.DataFrame(outcome_rows)
    # unique by pan_id across runs, smORFs only
    sm = allv[allv.is_smorf]
    for v in ("t1", "t2"):
        x = sm[sm.variant == v]
        ex = x[x.orf_set_after == "excluded"]
        out = pd.concat([out, pd.DataFrame([dict(
            run="all (unique pan_id)", variant=v, scope_orfs=x.pan_id.nunique(),
            comprehensive_smorfs_excluded=ex.pan_id.nunique(),
            by_psORF_rule_only=ex[ex.psORF_rule_fail & ~ex.rpkm_gate_fail].pan_id.nunique(),
            by_rpkm_gate_only=ex[~ex.psORF_rule_fail & ex.rpkm_gate_fail].pan_id.nunique(),
            by_both=ex[ex.psORF_rule_fail & ex.rpkm_gate_fail].pan_id.nunique(),
            primary_smorfs_dropping_out=ex[ex.orf_set_before == "primary"].pan_id.nunique(),
            above_cds_median_flags_lost=x[x.flag_lost].pan_id.nunique(),
            flags_lost_by_dropout=x[x.flag_lost & (x.orf_set_after == "excluded")].pan_id.nunique(),
            flags_lost_reviewed=x[x.flag_lost & (x.blastoff_class == "sp_identical")].pan_id.nunique(),
            flags_gained=x[x.flag_gained].pan_id.nunique(),
            reviewed_in_scope=x[x.blastoff_class == "sp_identical"].pan_id.nunique(),
            reviewed_touched=x[(x.blastoff_class == "sp_identical") & (x.reads_artifact_dependent > 0)].pan_id.nunique(),
            orfs_with_artifact_reads=x[x.reads_artifact_dependent > 0].pan_id.nunique())])], ignore_index=True)
    out.to_csv(od / "summary_by_run.tsv", sep="\t", index=False)
    # pan level: does the pan_id leave the combined Comprehensive / Primary catalogue?
    comb = pd.read_csv(rp.CATALOG / "orfs.csv",
                       usecols=["pan_id", "comprehensive_in", "primary_in"], dtype=str).drop_duplicates("pan_id")
    comb = comb.set_index("pan_id")
    rows = []
    for v in ("t1", "t2"):
        x = changed[changed.variant == v]
        for pan, g in x.groupby("pan_id"):
            ci = set(str(comb.at[pan, "comprehensive_in"]).split(",")) - {"nan", ""} if pan in comb.index else set()
            pi = set(str(comb.at[pan, "primary_in"]).split(",")) - {"nan", ""} if pan in comb.index else set()
            gone = set(g[g.orf_set_after == "excluded"].run)
            rows.append(dict(variant=v, pan_id=pan, smorf_type=g.smorf_type.iloc[0], host=g.host_gene_name.iloc[0],
                             blastoff_class=g.blastoff_class.iloc[0], runs_changed=",".join(sorted(set(g.run))),
                             comprehensive_in_before=",".join(sorted(ci)), comprehensive_in_after=",".join(sorted(ci - gone)),
                             primary_in_before=",".join(sorted(pi)), primary_in_after=",".join(sorted(pi - gone)),
                             leaves_combined_comprehensive=bool(ci) and not (ci - gone),
                             leaves_combined_primary=bool(pi) and not (pi - gone),
                             flags_lost_in=",".join(sorted(set(g[g.flag_lost].run)))))
    pd.DataFrame(rows).to_csv(od / "changed_pan_ids.tsv", sep="\t", index=False)
    print(out.to_string(index=False), file=sys.stderr)


if __name__ == "__main__":
    main()
