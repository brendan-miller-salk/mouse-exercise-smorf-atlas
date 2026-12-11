#!/usr/bin/env python
"""smORFs added to the atlas for their plasma peptides although excluded in every Ribo-seq dataset.

The atlas holds every Comprehensive smORF. It also holds each smORF (is_smorf) that is `excluded` in every dataset
but whose protein contains a reported (tier A/B) plasma proteomics peptide (code/atlas/build/seer/plasma_peptides.tsv),
I and L treated as equal: 24 pan_ids on 2026-11-30. One definition, used by
code/analysis/smorf_cartoons.py --pan (which pan_ids to draw) and build_atlas_data.py (which rows to add).
pan_ids are renumbered by combine_results.py, so the list is computed, never stored.

    python code/atlas/build/plasma_extras.py          # prints the pan_ids, comma-separated
"""
import os
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = str(rp.ROOT)
ORFS = f"{rp.CATALOG}/orfs.csv"
PEPTIDES = f"{HERE}/seer/plasma_peptides.tsv"


def plasma_extra_pans(orfs=ORFS, peptides=PEPTIDES):
    """Sorted pan_ids: is_smorf, excluded in every dataset, protein holds a reported plasma peptide (I = L)."""
    d = pd.read_csv(orfs, usecols=["pan_id", "orf_set", "is_smorf", "aa_seq"], dtype=str, keep_default_na=False)
    d = d[d["is_smorf"] == "True"]
    supported = set(d.loc[d["orf_set"] != "excluded", "pan_id"])
    u = d[~d["pan_id"].isin(supported)].drop_duplicates("pan_id")
    seq = pd.Series(u["aa_seq"].str.rstrip("*").str.replace("I", "L", regex=False).to_numpy(), index=u["pan_id"])
    hay = "\n".join(seq)
    out = set()
    for p in pd.read_csv(peptides, sep="\t")["peptide"]:
        q = p.replace("I", "L")
        if q in hay:
            out |= set(seq.index[seq.str.contains(q, regex=False)])
    return sorted(out)


if __name__ == "__main__":
    pans = plasma_extra_pans()
    print(f"{len(pans)} excluded smORFs hold a reported plasma peptide", file=sys.stderr)
    print(",".join(pans))
