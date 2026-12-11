"""Per-library Ribo-seq QC table (supplementary sheet S_library_qc), one row per library sequenced,
including libraries sequenced but not used in a run.

Run on the cluster from the project root with the score env's python (pandas + numpy):
  python code/tables/library_qc_table.py --out results/supplementary_tables/inputs/
Writes <out>/library_qc.tsv, the Table S2b input of code/tables/build_supp_tables_standalone.py.

Sources per library (used libraries: results/riboseq_runs/<run>/):
  preprocess/trim/<lib>_trimming_report.json    input reads, reads with adapter, reads after trimming
  preprocess/adapter_report.tsv                 adapter and its fraction in the first 1M reads
  preprocess/sortmerna/<lib>.sortmerna.log      rRNA removed (reads passing SortMeRNA's E-value)
  align/reference/<lib>/Log.final.out           STAR, Ensembl-only index: the genome BAM behind P-sites,
                                                PRICE input and the strand check
  align/hybrid/<lib>/Log.final.out              STAR, hybrid index (Ensembl + novel): RiboCode input
  qc/strand_report.tsv                          featureCounts on annotated CDS, -s 1 vs -s 2 (unique reads)
  psites/psite_report.tsv (+ check/<lib>_lengths.tsv)   the workflow's P-site check
  psites/unique/<lib>_{fw,rc}.bedgraph          P-sites of uniquely mapped reads, kept lengths only,
                                                intersected here with annotated CDS (index/reference.filtered.gtf)
  callers/ribocode/<lib>_pre_config.txt, <lib>.txt     RiboCode metaplots lengths and its ORF calls
Libraries not used:
  liver 479-31                liver/results_2026-09/ (the 2026-09 liver run, which stopped at its P-site check).
                              Its P-site check summary is recomputed here with the current psite_check.py
                              (same thresholds) from that run's aggregate metagene profile and offsets.
"""
import argparse
import gzip
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402
from repo_paths import ORF_WORKFLOW_DIR, SITE  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True)
ap.add_argument("--root", default=str(rp.ROOT))
ap.add_argument("--workflow", default=None, help="the ORF-calling workflow checkout (default: repo_paths.ORF_WORKFLOW_DIR)")
args = ap.parse_args()
ROOT = Path(args.root).resolve()
OUT = Path(args.out)
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(Path(args.workflow or ORF_WORKFLOW_DIR).resolve() / "workflow/scripts"))
import psite_check as pc  # noqa: E402

RUNS = [("Heart", "heart"), ("Muscle (quadriceps)", "muscle"), ("Liver", "liver"), ("Brain", "brain"),
        ("Kidney", "kidney"), ("Lung", "lung"), ("BAT", "adipose/bat"), ("Beige", "adipose/beige"),
        ("WAT", "adipose/wat")]

# config/riboseq_runs/heart/README_split_fastq.md: each study library is a block of reads cut from one ENA run
HEART_SRC = {"mm_heart_001_B_Ri": "ERR3367792 block 4", "mm_heart_002_B_Ri": "ERR3367792 block 5",
             "mm_heart_003_B_Ri": "ERR3367792 block 6", "mm_heart_004_S_Ri": "ERR3367796 block 4",
             "mm_heart_005_S_Ri": "ERR3367796 block 5", "mm_heart_006_S_Ri": "ERR3367796 block 6"}

NOT_USED = {
    "liver": [("479-31", str(rp.run_dir("liver") / "fastq" / "479-31_S28_R1_001.fastq.gz"),
               rp.run_dir("liver") / "results_2026-09",
               "Sequenced but excluded: no read length yielded a usable P-site offset. Its values come from an "
               "earlier run that lacked some later checks")],
}


def first_header_acc(fq):
    try:
        with gzip.open(fq, "rt") as fh:
            m = re.match(r"@([SE]RR\d+)", fh.readline())
            return m.group(1) if m else ""
    except OSError:
        return ""


def source(run, lib, fq):
    if run == "heart":
        return f"Public: ENA ERP111489 ({HEART_SRC.get(lib, '')})"
    if run in ("muscle", "liver"):
        return "This study"
    if run in ("brain", "kidney", "lung"):
        acc = first_header_acc(fq)
        return f"Public: GEO GSE94982 ({acc})" if acc else "Public: GEO GSE94982"
    acc = re.search(r"(SRR\d+)", fq)
    return f"Public: SRA PRJNA812862 ({acc.group(1)})" if acc else "Public: SRA PRJNA812862"


def trim_stats(res, lib):
    p = res / f"preprocess/trim/{lib}_trimming_report.json"
    if not p.exists():
        return {}
    proc = json.load(open(p))["read_processing"]
    return {"input_reads": proc["total_reads"], "trim_adapter_reads_pct": 100 * proc["reads_with_adapter"] / proc["total_reads"],
            "reads_after_trim": proc["reads_written"]}


def adapter_stats(res, lib):
    p = res / "preprocess/adapter_report.tsv"
    if not p.exists():
        return {}
    t = pd.read_csv(p, sep="\t", dtype=str).set_index("sample")
    if lib not in t.index:
        p = res / f"preprocess/adapter_check/{lib}.tsv"
        if not p.exists():
            return {}
        t = pd.read_csv(p, sep="\t", dtype=str).set_index("sample")
    r = t.loc[lib]
    how = "auto-detected" if r["mode"] == "auto" else "set in config"
    return {"adapter": f"{r['adapter']} ({how})", "adapter_first1M_pct": 100 * float(r["fraction_with_adapter"])}


def sortmerna_stats(res, lib):
    p = res / f"preprocess/sortmerna/{lib}.sortmerna.log"
    if not p.exists():
        return {}
    txt = p.read_text(errors="replace")
    tot = re.findall(r"Total reads = (\d+)", txt)
    rr = re.findall(r"Total reads passing E-value threshold = (\d+)", txt)
    keep = re.findall(r"Total reads failing E-value threshold = (\d+)", txt)
    if not (tot and rr and keep):
        return {}
    return {"rrna_pct": 100 * int(rr[-1]) / int(tot[-1]), "reads_after_rrna": int(keep[-1])}


def star_stats(res, lib, ref, tag):
    p = res / f"align/{ref}/{lib}/Log.final.out"
    if not p.exists():
        return {}
    kv = {}
    for line in p.read_text().splitlines():
        if "|" in line:
            k, v = line.split("|", 1)
            kv[k.strip()] = v.strip()
    pct = lambda k: float(kv[k].rstrip("%"))
    out = {f"{tag}_input": int(kv["Number of input reads"]),
           f"{tag}_unique_n": int(kv["Uniquely mapped reads number"]),
           f"{tag}_unique_pct": pct("Uniquely mapped reads %"),
           f"{tag}_multi_pct": pct("% of reads mapped to multiple loci") + pct("% of reads mapped to too many loci")}
    return out


def strand_stats(res, lib):
    p = res / "qc/strand_report.tsv"
    if p.exists():
        t = pd.read_csv(p, sep="\t", dtype=str).set_index("sample")
    else:
        p = res / f"qc/strand/{lib}.tsv"
        if not p.exists():
            return {}
        t = pd.read_csv(p, sep="\t", dtype=str).set_index("sample")
    if lib not in t.index:
        p = res / f"qc/strand/{lib}.tsv"
        if not p.exists():
            return {}
        t = pd.read_csv(p, sep="\t", dtype=str).set_index("sample")
    r = t.loc[lib]
    return {"strand_call": r["call"], "strand_sense_pct": 100 * float(r["sense_fraction"]),
            "cds_reads_sense": int(r["sense_reads"])}


def psite_stats(res, lib, recompute=False):
    """The workflow's P-site check. recompute=True: rebuild the summary with the current psite_check.py."""
    if recompute:
        off = res / f"psites/offsets/{lib}_p_offsets.txt"
        prof = res / f"psites/offsets/{lib}_metagene_profiles.txt"
        if not (off.exists() and prof.exists()):
            return {}
        profiles = pd.read_csv(prof, sep="\t", comment="#")
        offsets = pc.read_offsets(off)
        t = pc.judge(pc.length_table(profiles, offsets), 0.015, 0.45, 100, (10, 16))
        s = pc.summarize(lib, t, 20000, 0.5, pc.start_peak_ratio(profiles, offsets, (10, 16)), 12)
    else:
        p = res / "psites/psite_report.tsv"
        if not p.exists():
            return {}
        rep = pd.read_csv(p, sep="\t", dtype=str).set_index("sample")
        if lib not in rep.index:
            return {}
        s = rep.loc[lib].fillna("").to_dict()
    kl = [x for x in str(s["kept_lengths"]).split(",") if x]
    ko = [x for x in str(s["kept_offsets"]).split(",") if x]
    num = lambda v: float(v) if str(v) not in ("", "nan") else np.nan
    return {"start_codon_reads": int(float(s["start_codon_reads"])),
            "dominant_length": int(float(s["dominant_length"])) if str(s["dominant_length"]) != "" else np.nan,
            "kept_lengths": ", ".join(f"{a} ({b})" for a, b in zip(kl, ko)) if kl else "none",
            "kept_share_pct": 100 * num(s["kept_share"]),
            "kept_frame0_pct": 100 * num(s["kept_frame0"]),
            "start_peak_ratio": num(s["start_peak_ratio"]),
            "psite_status": s["status"], "psite_reason": str(s["reason"])}


_cds_cache = {}


def cds_intervals(gtf):
    """Merged annotated-CDS intervals per (chrom, strand), 0-based half-open, with cumulative lengths."""
    key = os.path.getsize(gtf)  # every run uses the same filtered Ensembl 110 GTF; size is a cheap identity check
    if key in _cds_cache:
        return _cds_cache[key]
    awk = subprocess.run(["awk", "-F", "\t", 'BEGIN{OFS="\\t"} $3=="CDS"{print $1,$4-1,$5,$7}', str(gtf)],
                         capture_output=True, text=True, check=True).stdout
    df = pd.DataFrame([l.split("\t") for l in awk.splitlines()], columns=["chrom", "s", "e", "strand"])
    df[["s", "e"]] = df[["s", "e"]].astype(np.int64)
    out = {}
    for (c, st), g in df.groupby(["chrom", "strand"]):
        g = g.sort_values("s")
        S, E = [], []
        for s, e in zip(g.s.values, g.e.values):
            if S and s <= E[-1]:
                E[-1] = max(E[-1], e)
            else:
                S.append(s); E.append(e)
        S, E = np.array(S), np.array(E)
        C = np.concatenate([[0], np.cumsum(E - S)])
        out[(c, st)] = (S, E, C)
    _cds_cache[key] = out
    return out


def covered_below(x, S, E, C):
    """Number of CDS bases at positions < x, vectorised over x."""
    k = np.searchsorted(E, x, side="right")
    base = C[k]
    part = np.zeros_like(x)
    m = k < len(S)
    part[m] = np.clip(x[m] - S[k[m]], 0, None)
    return base + part


def cds_psites(res, lib):
    fw, rc = res / f"psites/unique/{lib}_fw.bedgraph", res / f"psites/unique/{lib}_rc.bedgraph"
    gtf = res / "index/reference.filtered.gtf"
    if not (fw.exists() and rc.exists() and gtf.exists()):
        return {}
    cds = cds_intervals(gtf)
    tot = inc = mt = 0.0
    for path, st in [(fw, "+"), (rc, "-")]:
        bg = pd.read_csv(path, sep="\t", header=None, comment="#", names=["chrom", "s", "e", "v"], dtype=str)
        bg = bg[~bg.chrom.str.startswith("track")].astype({"s": np.int64, "e": np.int64, "v": float})
        tot += float((bg.v * (bg.e - bg.s)).sum())
        mt += float((bg.v * (bg.e - bg.s))[bg.chrom == "chrM"].sum())
        for c, g in bg.groupby("chrom"):
            if (c, st) not in cds:
                continue
            S, E, C = cds[(c, st)]
            ov = covered_below(g.e.values.astype(np.int64), S, E, C) - covered_below(g.s.values.astype(np.int64), S, E, C)
            inc += float((g.v.values * ov).sum())
    return {"unique_psites": int(round(tot)), "unique_psites_cds": int(round(inc)),
            "unique_psites_cds_pct": 100 * inc / tot if tot else np.nan,
            "unique_psites_chrM_pct": 100 * mt / tot if tot else np.nan}


def ribocode_stats(res, lib):
    p = res / f"callers/ribocode/{lib}_pre_config.txt"
    if not p.exists():
        return {"ribocode_lengths": "", "ribocode_run": "no metaplots output"}
    acc = []
    for line in p.read_text().splitlines():
        m = re.match(r"#\s+(\d+)\t([\d.]+)%\t(\d+)\t", line)
        if m:
            acc.append((int(m.group(1)), m.group(2), int(m.group(3))))
    acc.sort()
    lens = ", ".join(f"{L} ({o})" for L, _, o in acc) if acc else "none"
    orfs = res / f"callers/ribocode/{lib}.txt"
    if not acc:
        return {"ribocode_lengths": lens, "ribocode_run": "no: no read length passed metaplots; RiboCode skipped"}
    if not orfs.exists():
        return {"ribocode_lengths": lens, "ribocode_run": "no: the run stopped before RiboCode (metaplots only)"}
    n = max(sum(1 for _ in open(orfs)) - 1, 0) if orfs.stat().st_size else 0
    return {"ribocode_lengths": lens, "ribocode_run": "yes", "ribocode_orfs": n}


rows = []
for disp, run in RUNS:
    d = rp.run_dir(run)
    res = rp.run_results(run)
    samples = pd.read_csv(d / "samples.tsv", sep="\t", dtype=str)
    libs = [(r.sample, r.fastq, res, True, "") for r in samples.itertuples()]
    libs += [(lib, fq, ROOT / where, False, note) for lib, fq, where, note in NOT_USED.get(run, [])]
    for lib, fq, rdir, used, note in libs:
        row = {"dataset": disp, "library": lib, "source": source(run, lib, str(ROOT / fq) if not fq.startswith("/") else fq),
               "used": "yes" if used else "no", "note": note}
        for f in (trim_stats, adapter_stats, sortmerna_stats, strand_stats, ribocode_stats):
            row.update(f(rdir, lib))
        row.update(star_stats(rdir, lib, "reference", "star_ref"))
        row.update(star_stats(rdir, lib, "hybrid", "star_hyb"))
        if used:
            row.update(psite_stats(rdir, lib))
            row.update(cds_psites(rdir, lib))
        elif run == "liver":
            row.update(psite_stats(rdir, lib, recompute=True))
        if used and row.get("psite_status") == "FAIL":
            row["note"] = ("P-site check FAIL is a warning (psite_check: warn): scored on its kept read lengths. "
                           + row["note"]).strip()
        if run == "muscle" and not used:
            row["psite_status"] = "not run"
            row["psite_reason"] = "the 2026-09-22 run pre-dates the P-site check"
        rows.append(row)
        print(f"{run}\t{lib}\tdone", file=sys.stderr)

cols = ["dataset", "library", "source", "used", "note",
        "input_reads", "adapter", "adapter_first1M_pct", "trim_adapter_reads_pct", "reads_after_trim",
        "rrna_pct", "reads_after_rrna",
        "star_ref_input", "star_ref_unique_n", "star_ref_unique_pct", "star_ref_multi_pct",
        "star_hyb_unique_pct", "star_hyb_multi_pct",
        "strand_call", "strand_sense_pct", "cds_reads_sense",
        "start_codon_reads", "dominant_length", "kept_lengths", "kept_share_pct", "kept_frame0_pct",
        "start_peak_ratio", "psite_status", "psite_reason",
        "unique_psites", "unique_psites_cds", "unique_psites_cds_pct", "unique_psites_chrM_pct",
        "ribocode_run", "ribocode_lengths", "ribocode_orfs"]
t = pd.DataFrame(rows).reindex(columns=cols)
t.to_csv(OUT / "library_qc.tsv", sep="\t", index=False, float_format="%.4f")
print(t[["dataset", "library", "used", "input_reads", "star_ref_unique_pct", "psite_status",
         "unique_psites_cds_pct", "ribocode_run"]].to_string(), file=sys.stderr)
