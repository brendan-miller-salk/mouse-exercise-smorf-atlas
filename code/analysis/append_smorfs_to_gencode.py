#!/usr/bin/env python3
"""GENCODE vM33 GTF + the combined Unreviewed smORFs, for bulk RNA-seq counting.

Writes results/catalog/gencode.vM33.primary_assembly.with_unreviewed_smorfs.gtf.gz:
GENCODE unchanged, then one gene per Unreviewed Comprehensive smORF
(results/catalog/unreviewed_smorfs.gtf, the union over tissues). Per smORF: a gene
row, then its transcript / exon / CDS / start_codon / stop_codon rows, with
gene_id = transcript_id = gene_name = pan_id, gene_type = transcript_type "smORF",
host_gene from orfs.csv, and the catalogue's attributes (smorf_type, blastoff_class,
comprehensive_in, primary_in). Exon rows are the ORF itself, stop codon included.

Reviewed smORFs are left out: each is an annotated Swiss-Prot CDS, already in GENCODE.
Same assembly (GRCm39) and contig names as the Ribo-seq runs; GENCODE vM33 == Ensembl 110.

Counting (featureCounts): use -O (or HTSeq --nonunique all). A smORF lies inside its host
gene's exons, so without -O every read over it is ambiguous and the host gene loses it.
With -O those reads count for both, so estimate DESeq2 size factors on GENCODE genes only
(controlGenes). A smORF's RNA-seq count is its transcript's coverage over the ORF, not
translation.
"""
import argparse
import collections
import gzip
import re
import sys

import pandas as pd

from pathlib import Path

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402
from repo_paths import GENCODE_GTF, GENOME_FAI  # noqa: E402

ATTR = re.compile(r'(\S+) "([^"]*)"')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gencode", default=str(GENCODE_GTF))
    ap.add_argument("--smorf-gtf", default=str(rp.CATALOG / "unreviewed_smorfs.gtf"))
    ap.add_argument("--orfs", default=str(rp.CATALOG / "orfs.csv"))
    ap.add_argument("--genome-fai", default=str(GENOME_FAI),
                    help="GENCODE's primary-assembly genome; every smORF contig must be in it")
    ap.add_argument("--out", default=str(rp.CATALOG / "gencode.vM33.primary_assembly.with_unreviewed_smorfs.gtf.gz"))
    a = ap.parse_args()
    # the header names the smORF GTF relative to the repository, as when this ran from its root
    try:
        smorf_gtf_label = Path(a.smorf_gtf).resolve().relative_to(rp.ROOT)
    except ValueError:
        smorf_gtf_label = a.smorf_gtf

    host = (pd.read_csv(a.orfs, usecols=["pan_id", "host_gene_name"], dtype=str, keep_default_na=False)
            .query("host_gene_name != ''").drop_duplicates("pan_id").set_index("pan_id")["host_gene_name"])

    rows = collections.defaultdict(list)          # pan_id -> [fields]
    for line in open(a.smorf_gtf):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        rows[dict(ATTR.findall(f[8]))["transcript_id"]].append(f)

    seqs, gene_ids, n_gencode = set(), set(), 0
    with gzip.open(a.out, "wt", compresslevel=6) as out, gzip.open(a.gencode, "rt") as gc:
        for line in gc:
            if line.startswith("#"):
                out.write(line)
                continue
            f = line.split("\t", 9)
            seqs.add(f[0])
            if f[2] == "gene":
                gene_ids.add(ATTR.search(f[8]).group(2))
                n_gencode += 1
            out.write(line)
        clash = sorted(set(rows) & gene_ids)
        genome = {l.split("\t")[0] for l in open(a.genome_fai)}
        contig = {pan: fs[0][0] for pan, fs in rows.items()}
        off = sorted(set(contig.values()) - genome)
        if clash or off:
            sys.exit(f"append_smorfs_to_gencode: id clash {clash[:3]} / contigs not in the genome {off[:3]}")
        bare = collections.Counter(c for c in contig.values() if c not in seqs)
        if bare:   # in the primary-assembly FASTA, but GENCODE annotates nothing there
            print("append_smorfs_to_gencode: smORFs on contigs GENCODE does not annotate: "
                  + ", ".join(f"{c} {n}" for c, n in sorted(bare.items())), file=sys.stderr)
        out.write(f"##smORFs: {len(rows)} Unreviewed Comprehensive smORFs appended from "
                  f"{smorf_gtf_label} (smORF catalogue; gene_type smORF)\n")
        kinds = collections.Counter()
        for pan, fs in rows.items():
            if not any(f[2] == "exon" for f in fs):
                sys.exit(f"append_smorfs_to_gencode: {pan} has no exon rows")
            extra = {k: v for k, v in ATTR.findall(fs[0][8]) if k not in ("gene_id", "transcript_id")}
            g = (f'gene_id "{pan}"; gene_type "smORF"; gene_name "{pan}";'
                 + (f' host_gene "{host[pan]}";' if pan in host else "")
                 + "".join(f' {k} "{v}";' for k, v in extra.items()))
            t = (f'gene_id "{pan}"; transcript_id "{pan}"; gene_type "smORF"; gene_name "{pan}"; '
                 f'transcript_type "smORF"; transcript_name "{pan}";'
                 + (f' host_gene "{host[pan]}";' if pan in host else "")
                 + "".join(f' {k} "{v}";' for k, v in extra.items()))
            lo, hi = min(int(f[3]) for f in fs), max(int(f[4]) for f in fs)
            chrom, strand = fs[0][0], fs[0][6]
            out.write("\t".join([chrom, "smORF_catalog", "gene", str(lo), str(hi), ".", strand, ".", g]) + "\n")
            for f in fs:
                out.write("\t".join(f[:8] + [t]) + "\n")
                kinds[f[2]] += 1
    print(f"append_smorfs_to_gencode: {n_gencode:,} GENCODE genes + {len(rows):,} smORF genes "
          f"({', '.join(f'{v:,} {k}' for k, v in kinds.items())}) -> {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
