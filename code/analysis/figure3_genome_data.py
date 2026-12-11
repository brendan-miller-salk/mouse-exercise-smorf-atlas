#!/usr/bin/env python3
"""Genome coordinates for Figure 3 A (circos) and C (chr11 zoom). Needs the references
(repo_paths.RIBOSEQ_REFS); Figure 3 reads its outputs from results/figures/figure3/data/ without them.

    python code/analysis/figure3_genome_data.py        (from the project root, score env python)

Writes results/figures/figure3/data/
  genome_chrom_sizes.tsv   chrom, len         GRCm39 chr1-19 and chrX (UCSC names), from the genome .fai
  genome_genes.tsv         gene_id (unversioned), gene_name, chrom, start, end, strand, biotype:
                           every protein-coding and lncRNA gene of Ensembl 110 (== GENCODE vM33), 1-based
Rerun only if the references change.
"""
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402
from repo_paths import REFS  # noqa: E402

ROOT = rp.ROOT
OUT = rp.fig_data("figure3")
OUT.mkdir(parents=True, exist_ok=True)

KEEP = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
fai = pd.read_csv(REFS / "GRCm39.primary_assembly.genome.fa.fai", sep="\t", header=None, usecols=[0, 1],
                  names=["chrom", "len"])
fai = fai[fai["chrom"].isin(KEEP)].set_index("chrom").loc[KEEP].reset_index()
fai.to_csv(OUT / "genome_chrom_sizes.tsv", sep="\t", index=False)

rows = []
with open(REFS / "ensembl110.GRCm39.chr.gtf") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        p = line.split("\t", 9)
        if p[2] != "gene":
            continue
        bt = re.search(r'gene_biotype "([^"]+)"', p[8])
        if not bt or bt.group(1) not in ("protein_coding", "lncRNA"):
            continue
        gid = re.search(r'gene_id "([^"]+)"', p[8]).group(1)
        nm = re.search(r'gene_name "([^"]+)"', p[8])
        chrom = p[0] if p[0].startswith("chr") else f"chr{p[0]}"
        rows.append((gid, nm.group(1) if nm else gid, chrom, int(p[3]), int(p[4]), p[6], bt.group(1)))
genes = pd.DataFrame(rows, columns=["gene_id", "gene_name", "chrom", "start", "end", "strand", "biotype"])
genes = genes[genes["chrom"].isin(KEEP)]
genes.to_csv(OUT / "genome_genes.tsv", sep="\t", index=False)
print(f"wrote {OUT}/genome_chrom_sizes.tsv ({len(fai)} chroms), genome_genes.tsv ({len(genes)} genes: "
      f"{genes['biotype'].value_counts().to_dict()})")
