#!/usr/bin/env python3
"""Reviewed smORF pan_id -> exact-match UniProt accession -> results/localization/reviewed/reviewed_smorfs_ids.tsv

Rebuild after every combine_results.py (pan_ids renumber), then run code/analysis/reviewed_uniprot_sl.py.
Rows = the pan_ids of results/catalog/reviewed_smorfs.pep, in its order; fields from orfs.csv.
  canonical_acc   blastoff_acc without an isoform suffix (-N): the UniProt entry to fetch
  is_isoform_acc  the ORF matches a non-displayed isoform
  is_primary      Primary in at least one run
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

ids = [l[1:].split()[0] for l in open(rp.CATALOG / "reviewed_smorfs.pep") if l.startswith(">")]
d = pd.read_csv(rp.CATALOG / "orfs.csv", low_memory=False,
                usecols=["pan_id", "blastoff_acc", "blastoff_gene", "host_gene_name", "gene_id", "aa_length",
                         "comprehensive_in", "primary_in", "aa_seq"])
d = d[d["pan_id"].isin(ids)].drop_duplicates("pan_id").set_index("pan_id").loc[ids].reset_index()
if d["blastoff_acc"].isna().any():
    raise SystemExit(f"Reviewed pan_ids without blastoff_acc: {d.loc[d['blastoff_acc'].isna(), 'pan_id'].tolist()[:5]}")
d["canonical_acc"] = d["blastoff_acc"].str.replace(r"-\d+$", "", regex=True)
d["is_isoform_acc"] = d["blastoff_acc"].str.contains(r"-\d+$")
d["is_primary"] = d["primary_in"].notna() & (d["primary_in"].astype(str) != "")
cols = ["pan_id", "blastoff_acc", "canonical_acc", "is_isoform_acc", "blastoff_gene", "host_gene_name", "gene_id",
        "aa_length", "is_primary", "comprehensive_in", "primary_in", "aa_seq"]
d[cols].to_csv(rp.LOCALIZATION / "reviewed" / "reviewed_smorfs_ids.tsv", sep="\t", index=False)
print(f"wrote results/localization/reviewed/reviewed_smorfs_ids.tsv: {len(d)} Reviewed smORFs, "
      f"{d['canonical_acc'].nunique()} entries, {int(d['is_isoform_acc'].sum())} isoform accessions")
