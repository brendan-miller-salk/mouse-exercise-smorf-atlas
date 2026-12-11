"""Per-dataset sensitivity of each tier on annotated CDS.

Run on the cluster from the project dir with the score env's python (read-only; prints a TSV to stdout):
  python code/tables/cds_pass_rate.py > results/supplementary_tables/inputs/cds_pass_rate.tsv     (Table S3a input)

Well-covered CDS = rows of results/riboseq_runs/<run>/scoring/cds_calibration.tsv with psites_total >= the run's
min_psites (100): pooled P-sites (all reads, all of the run's libraries, any frame) over the CDS incl. stop.
This is exactly the set the workflow fits thresholds on (score_orfs.calibrate). One CDS per gene: the
transcript with the longest complete CDS (score_orfs.cds_from_gtf).

Primary pass = pif >= thr.pif & uniformity >= thr.uniformity & dropoff >= thr.dropoff, as
score_orfs.apply_thresholds; an unmeasurable score (NaN) fails.

Caller support (the Comprehensive criterion), from results/riboseq_runs/<run>/catalogue/cohort.catalogue.{tsv,bed12}
(already filtered: PRICE BH FDR <= 0.1, RiboCode at its own p cut-off):
  exact = a catalogue ORF has the CDS's exact exon chain (start..stop), i.e. the same identity rule
          the catalogue uses for smORFs;
  stop  = a catalogue ORF ends at the CDS's stop codon (same strand), i.e. the CDS frame is called,
          perhaps from another start or isoform. RiboCode sees one isoform per gene (AGAT longest),
          which need not be the workflow's longest-CDS transcript, so exact understates RiboCode.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402
from repo_paths import ENSEMBL_GTF, ORF_WORKFLOW_SCRIPTS  # noqa: E402
sys.path.insert(0, str(ORF_WORKFLOW_SCRIPTS))
from score_orfs import cds_from_gtf  # noqa: E402

RUNS = ["heart", "liver", "muscle", "brain", "kidney", "lung",
        "adipose/beige", "adipose/wat", "adipose/bat"]
GTF = str(ENSEMBL_GTF)
BINS = [(100, 300), (300, 1000), (1000, np.inf)]


def merge_blocks(blocks):
    out = []
    for s, e in sorted(blocks):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return tuple(tuple(b) for b in out)


def positions_to_blocks(pos):
    p = np.sort(pos)
    br = np.where(np.diff(p) != 1)[0]
    starts = np.r_[p[0], p[br + 1]]
    ends = np.r_[p[br], p[-1]] + 1
    return tuple(zip(starts.tolist(), ends.tolist()))


def stop_pos(strand, blocks):
    return blocks[-1][1] if strand == "+" else blocks[0][0]


print("parsing GTF CDS ...", file=sys.stderr)
CDS = {}
for o in cds_from_gtf(GTF):
    bl = positions_to_blocks(o.positions)
    CDS[o.name] = (o.chrom, o.strand, bl, stop_pos(o.strand, bl))


def catalogue_keys(run):
    tsv = pd.read_csv(rp.run_results(run) / "catalogue" / "cohort.catalogue.tsv", sep="\t",
                      usecols=["orf_id", "called_by_price", "called_by_ribocode"])
    calls = tsv.set_index("orf_id")
    exact = {"price": set(), "ribocode": set()}
    stop = {"price": set(), "ribocode": set()}
    with open(rp.run_results(run) / "catalogue" / "cohort.catalogue.bed12") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            chrom, s0, oid, strand = f[0], int(f[1]), f[3], f[5]
            sizes = [int(x) for x in f[10].rstrip(",").split(",")]
            starts = [int(x) for x in f[11].rstrip(",").split(",")]
            bl = merge_blocks([(s0 + a, s0 + a + b) for a, b in zip(starts, sizes)])
            c = calls.loc[oid]
            for caller in ("price", "ribocode"):
                if c[f"called_by_{caller}"] == 1:
                    exact[caller].add((chrom, strand, bl))
                    stop[caller].add((chrom, strand, stop_pos(strand, bl)))
    return exact, stop


def rate(mask):
    return round(float(mask.mean()), 4) if len(mask) else np.nan


rows = []
for run in RUNS:
    print(run, file=sys.stderr)
    thr = pd.read_csv(rp.run_results(run) / "scoring" / "thresholds.tsv", sep="\t").iloc[0]
    cds = pd.read_csv(rp.run_results(run) / "scoring" / "cds_calibration.tsv", sep="\t")
    w = cds[cds["psites_total"] >= float(thr["min_psites"])].copy()
    assert len(w) == int(thr["n_cds_used"]), (run, len(w), thr["n_cds_used"])
    for m in ("pif", "uniformity", "dropoff"):
        w[f"pass_{m}"] = w[m] >= float(thr[m])           # NaN -> False, as the workflow
    w["primary"] = w.pass_pif & w.pass_uniformity & w.pass_dropoff

    exact, stop = catalogue_keys(run)
    miss = [t for t in w.orf_id if t not in CDS]
    assert not miss, (run, miss[:5])
    key_x = w.orf_id.map(lambda t: (CDS[t][0], CDS[t][1], CDS[t][2]))
    key_s = w.orf_id.map(lambda t: (CDS[t][0], CDS[t][1], CDS[t][3]))
    for c in ("price", "ribocode"):
        w[f"x_{c}"] = key_x.isin(exact[c])
        w[f"s_{c}"] = key_s.isin(stop[c])
    w["comp_exact"] = w.x_price | w.x_ribocode
    w["comp_stop"] = w.s_price | w.s_ribocode
    small = w[(w.n_codons - 1) <= 150]

    r = {"dataset": run.replace("adipose/", "adipose_"),
         "n_cds_wellcovered": len(w),
         "thr_pif": round(float(thr.pif), 4), "thr_uniformity": round(float(thr.uniformity), 4),
         "thr_dropoff": round(float(thr.dropoff), 4),
         "primary_pass": rate(w.primary),
         "pif_pass": rate(w.pass_pif), "uniformity_pass": rate(w.pass_uniformity),
         "dropoff_pass": rate(w.pass_dropoff),
         "dropoff_unmeasurable": rate(w.dropoff.isna()),
         "dropoff_pass_if_measurable": rate(w.loc[w.dropoff.notna(), "pass_dropoff"]),
         "comprehensive_exact": rate(w.comp_exact),
         "comprehensive_stop": rate(w.comp_stop),
         "price_exact": rate(w.x_price), "ribocode_exact": rate(w.x_ribocode),
         "price_stop": rate(w.s_price), "ribocode_stop": rate(w.s_ribocode),
         "primary_and_comprehensive_stop": rate(w.primary & w.comp_stop)}
    for lo, hi in BINS:
        b = w[(w.psites_total >= lo) & (w.psites_total < hi)]
        tag = f"{lo}_{'inf' if hi == np.inf else int(hi)}"
        r[f"n_{tag}"] = len(b)
        r[f"primary_pass_{tag}"] = rate(b.primary)
        r[f"comprehensive_stop_{tag}"] = rate(b.comp_stop)
    r["n_cds_le150aa"] = len(small)
    r["primary_pass_le150aa"] = rate(small.primary)
    r["comprehensive_stop_le150aa"] = rate(small.comp_stop)

    # sanity: the same Primary rate on the archived pre-rerun outputs (the first submission's numbers)
    try:
        t0 = pd.read_csv(rp.run_dir(run) / "results_2026-09" / "scoring" / "thresholds.tsv", sep="\t").iloc[0]
        c0 = pd.read_csv(rp.run_dir(run) / "results_2026-09" / "scoring" / "cds_calibration.tsv", sep="\t")
        c0 = c0[c0.psites_total >= float(t0.min_psites)]
        r["primary_pass_prererun"] = rate((c0.pif >= t0.pif) & (c0.uniformity >= t0.uniformity)
                                          & (c0.dropoff >= t0.dropoff))
    except FileNotFoundError:
        r["primary_pass_prererun"] = np.nan
    rows.append(r)

pd.DataFrame(rows).to_csv(sys.stdout, sep="\t", index=False)
