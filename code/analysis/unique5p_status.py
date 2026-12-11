#!/usr/bin/env python3
"""One library: classify each realigned copy (~t0/~t1/~t2) from STAR's unsorted BAM
(--outSAMunmapped Within).
  U  unique (NH 1) at the original locus: same chrom, strand and 3' end
  V  unique, but elsewhere
  M  multi-mapped: NH > 1, or unmapped for mapping to too many loci (uT:A:3)
  S  unmapped otherwise (uT 0/1/2: no seed / too short / too many mismatches)
Writes <out>: one row per read with any copy not U (name, t0, t1, t2), and <out>.counts.tsv.
A read is artifact-dependent at trim k if t0 = U and tk = M.

  python unique5p_status.py --bam STAR/Aligned.out.bam --extract-stats S.fq.stats.tsv --out S.status.tsv.gz
"""
import argparse
import gzip
import os
import sys
from collections import Counter

import pysam


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--extract-stats", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    with open(a.extract_stats) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        row = dict(zip(hdr, fh.readline().rstrip("\n").split("\t")))
    n_reads = int(row["reads_extracted"])
    noted = {}                     # base -> {k: code} for copies that are not U
    multi_seen = set()             # (base, k) already counted as M
    n_records = Counter()          # (k, code) -> copies
    bam = pysam.AlignmentFile(a.bam, check_sq=False)
    for r in bam:
        base, k = r.query_name.rsplit("~t", 1)
        k = int(k)
        if r.is_unmapped:
            code = "M" if r.has_tag("uT") and str(r.get_tag("uT")) == "3" else "S"
        elif r.get_tag("NH") > 1:
            if (base, k) in multi_seen:
                continue
            multi_seen.add((base, k))
            code = "M"
        else:
            _, chrom, strand, end3 = base.rsplit("~", 3)
            s = "-" if r.is_reverse else "+"
            e = r.reference_start if r.is_reverse else r.reference_end - 1
            code = "U" if (r.reference_name == chrom and s == strand and e == int(end3)) else "V"
        n_records[(k, code)] += 1
        if code != "U":
            noted.setdefault(base, {})[k] = code
    lost = {k: sum(1 for d in noted.values() if d.get(0, "U") == "U" and d.get(k) == "M") for k in (1, 2)}
    # counts first, status last and renamed into place: a resubmitted job trusts only a complete status
    with open(a.out.replace(".tsv.gz", "") + ".counts.tsv", "w") as fh:
        fh.write("variant\treads_extracted\tU\tV\tM\tS\tcopies_seen\tartifact_dependent\n")
        for k in (0, 1, 2):
            c = {x: n_records[(k, x)] for x in "UVMS"}
            fh.write(f"t{k}\t{n_reads}\t{c['U']}\t{c['V']}\t{c['M']}\t{c['S']}\t{sum(c.values())}\t"
                     f"{lost.get(k, '')}\n")
            if sum(c.values()) != n_reads:
                print(f"WARNING t{k}: {sum(c.values())} copies classified, {n_reads} reads extracted",
                      file=sys.stderr)
    with gzip.open(a.out + ".part", "wt") as fh:
        fh.write("read\tt0\tt1\tt2\n")
        for base, d in noted.items():
            fh.write(f"{base}\t{d.get(0, 'U')}\t{d.get(1, 'U')}\t{d.get(2, 'U')}\n")
    os.replace(a.out + ".part", a.out)
    print(f"{a.bam}: t0 control U {n_records[(0, 'U')]:,}/{n_reads:,}; artifact-dependent t1 {lost[1]:,}, "
          f"t2 {lost[2]:,}", file=sys.stderr)


if __name__ == "__main__":
    main()
