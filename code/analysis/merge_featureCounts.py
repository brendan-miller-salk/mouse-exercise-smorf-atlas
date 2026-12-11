#!/usr/bin/env python3
"""results/bulk_rnaseq/per_bam/<library>.txt (one per BAM) -> one matrix for DESeq2.

  counts.tsv           gene_id x 569 libraries (read pairs; sample = BAM name without
                       'Aligned.sortedByCoord.out.bam')
  gene_annotation.tsv  gene_id, length (CDS nt featureCounts used), gene_type ('smORF' for
                       catalogue smORFs), gene_name, and for smORFs host_gene, smorf_type,
                       blastoff_class, comprehensive_in, primary_in (from the GTF's gene rows)
  summary.tsv          featureCounts assignment status x library
  completeness.tsv     per library: pairs counted now vs reads counted by the Dec 2024 run
                       (featureCount.sh on the original /project BAMs, each mate counted),
                       ratio (~0.5 when intact), status ok / low / no_output / no_old_run.
                       counts.tsv keeps ok and no_old_run (3 old summaries were blanked by the
                       /project migration). The 24 BAMs on its INCOMPLETE list were realigned
                       (STAR); 2 libraries have no usable FASTQs.

Counted with -O, so a read over a smORF also counts for its host gene: estimate DESeq2 size
factors on the GENCODE genes only (gene_type != 'smORF', controlGenes).
"""
import glob
import gzip
import os
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

ROOT = str(rp.ROOT)
OUT = str(rp.BULK)
GTF = os.path.join(rp.CATALOG, "gencode.vM33.primary_assembly.with_unreviewed_smorfs.gtf.gz")
ATTR = re.compile(r'(\S+) "([^"]*)"')
KEEP = ["gene_type", "gene_name", "host_gene", "smorf_type", "blastoff_class",
        "comprehensive_in", "primary_in"]


def sample(col):
    return os.path.basename(col).removesuffix("Aligned.sortedByCoord.out.bam")


# the Dec 2024 featureCounts summaries (site data; only the completeness check reads them)
OLD = os.environ.get("BULK_OLD_SUMMARIES", os.path.join(rp.SITE, "bulk_transcriptome", "featureCount_summaries"))
MIN_RATIO, MAX_RATIO = 0.45, 0.60      # pairs now / reads then, for an intact BAM


def old_reads(f):
    """Total reads in a Dec 2024 summary, or None if it is missing or blank (3 were blanked by
    the migration)."""
    try:
        t = pd.read_csv(f, sep="\t")
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return None
    return t.iloc[:, 1].sum() if t.shape[1] > 1 else None


expected = [sample(l.strip()) for l in open(f"{OUT}/bam_list.txt") if l.strip()]
files = sorted(glob.glob(f"{OUT}/per_bam/*.txt"))
present = {sample(os.path.basename(f).removesuffix(".txt")): f for f in files}
counts, summ, ann = [], [], None
for f in files:
    t = pd.read_csv(f, sep="\t", comment="#")
    t = t.set_index("Geneid")
    if ann is None:
        ann = t[["Length"]].rename(columns={"Length": "length"})
    elif not t.index.equals(ann.index):
        sys.exit(f"{f}: gene order differs from the first file")
    counts.append(t.drop(columns=["Chr", "Start", "End", "Strand", "Length"]))
    summ.append(pd.read_csv(f + ".summary", sep="\t").set_index("Status"))
m = pd.concat(counts, axis=1)
m.columns = [sample(c) for c in m.columns]
s = pd.concat(summ, axis=1)
s.columns = [sample(c) for c in s.columns]
if m.columns.duplicated().any():
    sys.exit(f"{m.columns.duplicated().sum()} libraries appear twice")

rows = []
for lib in expected:
    old_f = f"{OLD}/{lib}Aligned.sortedByCoord.out.bam.txt.summary"
    old = old_reads(old_f)
    new = int(s[lib].sum()) if lib in s else None
    ratio = new / old if new is not None and old else None
    status = ("no_output" if new is None else "no_old_run" if old is None
              else "ok" if MIN_RATIO <= ratio <= MAX_RATIO else "low" if ratio < MIN_RATIO else "high")
    rows.append(dict(library=lib, pairs_now=new, reads_dec2024=old,
                     ratio=None if ratio is None else round(ratio, 4), status=status))
comp = pd.DataFrame(rows).set_index("library")
comp.to_csv(f"{OUT}/completeness.tsv", sep="\t")
# no_old_run is kept: every BAM was scanned for the migration's zeroed chunks (2026-09-30), so a
# blank old summary no longer means an unchecked BAM.
KEPT = {"ok", "no_old_run"}
keep = comp.index[comp["status"].isin(KEPT)]
print("completeness: " + ", ".join(f"{k} {v}" for k, v in comp["status"].value_counts().items()), file=sys.stderr)
for lib, r in comp[comp["status"] != "ok"].iterrows():
    print(f"  {'kept' if r['status'] in KEPT else 'left out'} {lib}: {r['status']} (ratio {r['ratio']})",
          file=sys.stderr)
m = m[[c for c in m.columns if c in set(keep)]]

attrs = {}
with gzip.open(GTF, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.split("\t", 9)
        if f[2] == "gene":
            a = dict(ATTR.findall(f[8]))
            attrs[a["gene_id"]] = {k: a.get(k, "") for k in KEEP}
# Keep only features still in the GTF: a catalogue filter change (2026-11-17, psORF distinct-codon
# rule) drops smORFs without a recount. Counted with -O and no --fraction, so every remaining
# feature's count is unchanged. A GTF smORF missing from per_bam means a recount is needed
# (non-coding GENCODE genes have no CDS rows, so -t CDS never outputs them).
uncounted = [g for g, a in attrs.items() if a["gene_type"] == "smORF" and g not in ann.index]
if uncounted:
    sys.exit(f"{len(uncounted)} GTF smORFs not in per_bam (e.g. {uncounted[:3]}): rerun featureCounts")
gone = ann.index[~ann.index.isin(list(attrs))]
if len(gone):
    print(f"dropping {len(gone):,} per_bam features no longer in the GTF (e.g. {list(gone[:3])})",
          file=sys.stderr)
ann, m = ann.drop(index=gone), m.drop(index=gone)
ann = ann.join(pd.DataFrame.from_dict(attrs, orient="index"))
ann.index.name = m.index.name = "gene_id"

m.to_csv(f"{OUT}/counts.tsv", sep="\t")
ann.to_csv(f"{OUT}/gene_annotation.tsv", sep="\t")
s.to_csv(f"{OUT}/summary.tsv", sep="\t")
is_sm = ann["gene_type"] == "smORF"
print(f"{m.shape[0]:,} genes ({int(is_sm.sum()):,} smORFs) x {m.shape[1]} libraries; "
      f"median assigned pairs {int(s.loc['Assigned'].median()):,}; smORFs with >= 10 pairs in "
      f"any library {int((m[is_sm.values] >= 10).any(axis=1).sum()):,}", file=sys.stderr)
