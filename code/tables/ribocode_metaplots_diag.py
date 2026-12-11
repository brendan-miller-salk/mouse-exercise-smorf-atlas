#!/usr/bin/env python
"""Why RiboCode's metaplots step passed no read length in libraries the workflow's P-site check kept.

Runs inside the RiboCode 1.2.15 container (python, pysam, numpy, RiboCode). For one library's transcriptome BAM it
repeats metaplots' counting (5' ends within 50 nt of the start codon of one transcript per coding gene, chosen by
RiboCode's own filter_transcript; forward-strand reads; lengths 24-36) and its frame test (extract_frame and
test_frame over the 17 codons from the start codon) at every read length and every candidate offset, and reports
the statistics without metaplots' cutoffs (frame 0 >= 65% of reads, both p-values < 0.001). Three countings
in one pass over the BAM:
    all       every record, as metaplots counts them
    primary   secondary and supplementary records dropped (one record per read)
    unique    reads with NH == 1 only

    python ribocode_metaplots_diag.py ANNOT_DIR BAM LIBRARY OUT_TSV

ANNOT_DIR and BAM come from rerunning the ORF-calling workflow on a dataset (they are not deposited): the run's
index/ribocode/annotation (RiboCode's prepare_transcripts output) and align/hybrid/<library>/Aligned.toTranscriptome.out.bam.
It was run on the five libraries RiboCode skipped (liver 479-45, BAT_RPF2, beige_RPF1, beige_RPF2, WAT_RPF2) and,
as controls, on three it ran on (BAT_RPF1, WAT_RPF1, liver 479-33), whose "all" rows reproduce the read lengths,
offsets, frame counts and p-values RiboCode recorded for them. The eight outputs, concatenated (one header; the
'#library  key  value' read counts at the end), are
    results/supplementary_tables/inputs/ribocode_metaplots_diag.tsv
The STAR Methods (ORF calling) quote its offset-12, 28-nt rows of the four adipocyte libraries: 'all' for metaplots'
own counting, 'unique' for reads aligned to a single transcript.
"""
import sys
from collections import Counter, defaultdict

import numpy as np
import pysam
from RiboCode.detectORF import extract_frame, test_frame
from RiboCode.metaplots import filter_transcript
from RiboCode.prepare_transcripts import load_transcripts_pickle

MODES = ("all", "primary", "unique")
MIN_LEN, MAX_LEN = 24, 36            # metaplots' defaults
F0_CUT, PV_CUT = 0.65, 0.001         # metaplots' defaults


def pval(x):
    return float(getattr(x, "pvalue", x))


def main(annot, bam, lib, out):
    genes, tx = load_transcripts_pickle(f"{annot}/transcripts.pickle")
    tids = filter_transcript(genes, tx)
    start = {m: defaultdict(lambda: np.zeros(101, dtype=int)) for m in MODES}
    nlen = {m: Counter() for m in MODES}
    rec = Counter()
    for r in pysam.AlignmentFile(bam):
        if r.is_unmapped:
            continue
        rec["records"] += 1
        rec["secondary"] += r.is_secondary or r.is_supplementary
        nh = r.get_tag("NH") if r.has_tag("NH") else 1
        rec["nh_gt1"] += nh > 1
        if r.is_reverse:                 # metaplots' default -s yes: forward-strand reads only
            continue
        tid = r.reference_name
        if tid not in tids:
            continue
        rec["on_selected"] += 1
        keep = {"all": True, "primary": not (r.is_secondary or r.is_supplementary), "unique": nh == 1}
        L = r.query_length
        d = r.reference_start - tx[tid].startcodon.start
        for m in MODES:
            if not keep[m]:
                continue
            nlen[m][L] += 1
            if MIN_LEN <= L <= MAX_LEN and abs(d) <= 50:
                start[m][L][50 + d] += 1
    with open(out, "w") as fh:
        fh.write("library\tmode\tlength\treads\tshare\toffset\tf0\tf1\tf2\tf0_percent\tpvalue1\tpvalue2\tpasses\n")
        for m in MODES:
            tot = sum(nlen[m].values())
            for L in sorted(start[m]):
                dens = start[m][L]
                if dens.sum() < 10:
                    continue
                for i in range(4, min(L, 20)):          # metaplots' candidate offsets
                    f0, f1, f2 = extract_frame(dens[50 - i:50 - i + 51])
                    if f0.sum() < 10:
                        continue
                    pct = f0.sum() / (f0.sum() + f1.sum() + f2.sum())
                    pv1, pv2, _ = test_frame(f0, f1, f2)
                    ok = pct >= F0_CUT and pval(pv1) < PV_CUT and pval(pv2) < PV_CUT
                    fh.write(f"{lib}\t{m}\t{L}\t{nlen[m][L]}\t{nlen[m][L] / tot:.4f}\t{i}\t{f0.sum()}\t{f1.sum()}\t"
                             f"{f2.sum()}\t{pct:.4f}\t{pval(pv1):.3g}\t{pval(pv2):.3g}\t{ok}\n")
        for k, v in rec.items():
            fh.write(f"#{lib}\t{k}\t{v}\n")


if __name__ == "__main__":
    main(*sys.argv[1:5])
