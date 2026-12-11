#!/usr/bin/env python3
"""One library: each scope ORF's unique-read metrics, from the original genome BAM, with all reads
(orig) and without the reads that are artifact-dependent at trim 1 / trim 2 (t0 = U, tk = M in the
status file). Without --status only orig is computed (validation before any realignment).
Metrics (see unique5p_common): uinf_own (R1), body_inf and free_body_inf (R3), count_reads (R2).
Also per ORF: contributing reads, and how many of them are artifact-dependent / moved / unmapped.

  python unique5p_metrics.py --scope DIR/<run>/scope.pkl --sample S [--status S.status.tsv.gz] --out S.metrics.tsv
"""
import argparse
import gzip
import sys
from pathlib import Path

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
import unique5p_common as C  # noqa: E402


def load_status(path):
    lost = {1: set(), 2: set()}
    other = {1: set(), 2: set()}          # V or S at trim k (reported, not removed)
    ctrl = set()                          # t0 not U: the realignment did not reproduce the read
    with gzip.open(path, "rt") as fh:
        next(fh)
        for line in fh:
            name, c0, c1, c2 = line.rstrip("\n").split("\t")
            q = name.split("~", 1)[0]
            if c0 != "U":
                ctrl.add(q)
                continue
            for k, c in ((1, c1), (2, c2)):
                if c == "M":
                    lost[k].add(q)
                elif c in "VS":
                    other[k].add(q)
    return lost, other, ctrl


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scope", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--status")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    sc = C.load_scope(a.scope)
    tag = sc["meta"]["run"]
    off = C.kept_offsets(tag, a.sample)
    lost, other, ctrl = load_status(a.status) if a.status else ({1: set(), 2: set()}, {1: set(), 2: set()}, set())
    variants = C.VARIANTS if a.status else ("orig",)
    bam = pysam.AlignmentFile(str(C.bam_path(tag, a.sample)))
    cols = ["orf_id", "sample"] + [f"{m}_{v}" for v in variants for m in C.METRICS] + \
        ["reads_contrib", "reads_lost_t1", "reads_lost_t2", "reads_other_t1", "reads_other_t2", "reads_ctrl_fail"]
    tmp = a.out + ".part"
    with open(tmp, "w") as out:
        out.write("\t".join(cols) + "\n")
        acc = {o["orf_id"]: {v: [0, 0, 0, 0] for v in variants} for o in sc["orfs"]}
        cnt = {o["orf_id"]: [0, 0, 0, 0, 0, 0] for o in sc["orfs"]}
        for cl in C.clusters(sc["orfs"]):
            for r, hits in C.iter_cluster(bam, cl, off):
                q = r.query_name
                keep = {"orig": True, "t1": q not in lost[1], "t2": q not in lost[2]}
                flags = (1, not keep["t1"], not keep["t2"], q in other[1], q in other[2], q in ctrl)
                for o, c in hits:
                    n = cnt[o["orf_id"]]
                    for i, f in enumerate(flags):
                        n[i] += f
                    for v in variants:
                        if keep[v]:
                            av = acc[o["orf_id"]][v]
                            for i in range(4):
                                av[i] += c[i]
        for o in sc["orfs"]:
            oid = o["orf_id"]
            out.write("\t".join([oid, a.sample] + [str(x) for v in variants for x in acc[oid][v]]
                                + [str(int(x)) for x in cnt[oid]]) + "\n")
    Path(tmp).rename(a.out)
    print(f"{tag} {a.sample}: metrics for {len(sc['orfs']):,} ORFs ({'orig, t1, t2' if a.status else 'orig only'})",
          file=sys.stderr)


if __name__ == "__main__":
    main()
