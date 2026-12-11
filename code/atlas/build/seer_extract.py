#!/usr/bin/env python
"""SEER plasma proteomics tables (seer/supplementary_tables/*.xlsx) -> small TSVs that build_atlas_data.py reads.

Runs where the xlsx files are (they stay out of git); the TSVs are committed for the build to read
after `git pull`. Needs openpyxl, e.g.

    ~/miniconda/bin/python3 -I code/atlas/build/seer_extract.py

Inputs (seer/supplementary_tables/)                     Output (code/atlas/build/seer/)
  TableS1_novel_peptides.xlsx  "Novel peptides"           plasma_peptides.tsv   110 reported peptides (tier A/B)
  TableS2_novel_protein_products.xlsx                     plasma_products.tsv   85 products
  TableS3_differential_abundance.xlsx  "All contrasts"    plasma_de.tsv         limma rows of the novel products
                                       "Summary"          (contrast definitions joined in)
"""
import os
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = str(rp.ROOT)
SRC = f"{ROOT}/seer/supplementary_tables"
OUT = f"{HERE}/seer"

PEPTIDE_COLS = {"Peptide": "peptide", "Length (aa)": "length", "Tier": "tier", "Class-specific q-value": "q",
                "Best Percolator score": "percolator", "PSMs (q ≤ 0.01)": "psms", "Runs (q ≤ 0.01)": "runs",
                "Mice (q ≤ 0.01)": "mice", "Nanoparticles": "nanoparticles",
                "Prosit spectral angle": "spectral_angle",
                "Single-residue difference from UniProt (peptide→UniProt@position)": "single_residue_diff",
                "Product ID": "product_id"}
PRODUCT_COLS = {"Product ID": "product_id", "Product name": "product_name", "Tier": "product_tier",
                "Peptides (n)": "n_product_peptides", "Peptides": "product_peptides",
                "Source transcript": "source_transcript", "Strand": "product_strand",
                "Genomic coordinates": "product_coords", "Methionine-initiated": "met_initiated",
                "Length (aa)": "product_length", "Closest UniProt protein": "closest_uniprot",
                "Closest annotated gene": "closest_gene", "Global identity (%)": "global_identity",
                "Identity over product, end gaps free (%)": "identity_over_product",
                "Secretion class": "secretion_class", "Quantified": "quantified"}
DE_COLS = {"Contrast": "contrast", "Feature": "product_id", "Peptides quantified (n)": "n_quantified",
           "log2 fold change": "log2fc", "Average log2 abundance": "avg_log2", "Moderated t": "t",
           "P value": "p", "BH-adjusted P value": "padj", "Direction": "direction"}


def pick(d, cols, what):
    miss = [c for c in cols if c not in d.columns]
    if miss:
        sys.exit(f"{what}: columns missing {miss}")
    return d[list(cols)].rename(columns=cols)


def main():
    os.makedirs(OUT, exist_ok=True)
    pep = pick(pd.read_excel(f"{SRC}/TableS1_novel_peptides.xlsx", "Novel peptides"), PEPTIDE_COLS, "S1")
    prod = pick(pd.read_excel(f"{SRC}/TableS2_novel_protein_products.xlsx", "Novel protein products"),
                PRODUCT_COLS, "S2")
    de = pd.read_excel(f"{SRC}/TableS3_differential_abundance.xlsx", "All contrasts")
    de = pick(de[de["Feature class"] == "Novel protein product"], DE_COLS, "S3")
    summ = pd.read_excel(f"{SRC}/TableS3_differential_abundance.xlsx", "Summary")
    de["definition"] = de["contrast"].map(dict(zip(summ["Contrast"], summ["Definition"])))

    if pep["peptide"].duplicated().any() or prod["product_id"].duplicated().any():
        sys.exit("duplicate peptide or product id")
    if set(pep["product_id"]) - set(prod["product_id"]):
        sys.exit("S1 peptides name products missing from S2")
    if de["definition"].isna().any():
        sys.exit("S3 contrasts missing from the Summary sheet")
    if set(pep["tier"]) - {"A", "B"}:
        sys.exit(f"unexpected tiers {set(pep['tier'])}")

    pep.to_csv(f"{OUT}/plasma_peptides.tsv", sep="\t", index=False)
    prod.to_csv(f"{OUT}/plasma_products.tsv", sep="\t", index=False)
    de.to_csv(f"{OUT}/plasma_de.tsv", sep="\t", index=False)
    print(f"{len(pep)} peptides ({pep['tier'].value_counts().to_dict()}), {len(prod)} products, "
          f"{len(de)} DE rows over {de['contrast'].nunique()} contrasts -> {os.path.relpath(OUT, ROOT)}/")


if __name__ == "__main__":
    main()
