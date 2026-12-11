#!/usr/bin/env python3
"""One library: every uniquely mapped (MAPQ 255) sense read that adds to a scope ORF's R1/R2/R3
metric, written once as FASTQ in three copies: untrimmed (~t0, the STAR control), 5' nt removed
(~t1) and 2 nt removed (~t2). The read's original sequence is rebuilt from the BAM (EndToEnd
alignment, so SEQ is the whole read; reverse-strand records are reverse-complemented back).
Read names carry the original locus: <name>~<chrom>~<strand>~<3' end, 0-based>~t<k>.

  python unique5p_extract.py --scope DIR/<run>/scope.pkl --sample S --out DIR/<run>/<S>.fq
"""
import argparse
import sys
from collections import Counter
from pathlib import Path

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
import unique5p_common as C  # noqa: E402

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scope", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--out", required=True, help="FASTQ (plain); <out>.stats.tsv next to it")
    a = ap.parse_args()
    sc = C.load_scope(a.scope)
    tag = sc["meta"]["run"]
    off = C.kept_offsets(tag, a.sample)
    bam = pysam.AlignmentFile(str(C.bam_path(tag, a.sample)))
    seen = set()
    lengths, nfetched = Counter(), 0
    tmp = a.out + ".part"
    with open(tmp, "w") as fq:
        for cl in C.clusters(sc["orfs"]):
            for r, _ in C.iter_cluster(bam, cl, off):
                nfetched += 1
                if r.query_name in seen:
                    continue
                seen.add(r.query_name)
                assert r.get_tag("NH") == 1, r.query_name
                seq = r.query_sequence
                q = r.query_qualities
                qual = pysam.qualities_to_qualitystring(q) if q is not None else "I" * len(seq)
                if r.is_reverse:
                    seq, qual = seq.translate(COMP)[::-1], qual[::-1]
                key = C.read_key(r)
                lengths[len(seq)] += 1
                for k in (0, 1, 2):
                    fq.write(f"@{key}~t{k}\n{seq[k:]}\n+\n{qual[k:]}\n")
    Path(tmp).rename(a.out)
    with open(a.out + ".stats.tsv", "w") as fh:
        fh.write("run\tsample\treads_extracted\tcontributing_records\n")
        fh.write(f"{tag}\t{a.sample}\t{len(seen)}\t{nfetched}\n")
        fh.write("#length\treads\n" + "".join(f"#{k}\t{v}\n" for k, v in sorted(lengths.items())))
    print(f"{tag} {a.sample}: {len(seen):,} reads extracted ({nfetched:,} contributing records)",
          file=sys.stderr)


if __name__ == "__main__":
    main()
