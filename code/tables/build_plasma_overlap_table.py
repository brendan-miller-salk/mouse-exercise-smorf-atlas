#!/usr/bin/env python
"""Table S6: plasma proteomics peptides in Ribo-seq smORFs (built by build_supp_tables_standalone.py,
which calls build(); run alone for a quick look).

Every reported (tier A/B) non-UniProt plasma peptide (SEER Table S1, via code/atlas/build/seer/plasma_peptides.tsv) is
searched as a substring of every smORF protein (is_smorf) in results/catalog/orfs.csv, all nine Ribo-seq
datasets, every orf_set; I and L count as the same residue (mass spectrometry cannot tell them apart). smORFs only:
ORFs longer than 150 codons are not part of this table or the text.

  Sheet "Peptides"     one row per reported peptide (110): whether a Comprehensive or an excluded smORF contains it
  Sheet "Short ORFs"   one row per peptide x smORF (is_smorf) that contains it: the 24 peptides in 30 smORFs,
                       with the per-dataset Ribo-seq evidence and, for excluded ones, why they were excluded

"Comprehensive" = Comprehensive or Primary in at least one dataset.
Table S6 (build_supp_tables_standalone.py calls build()).

Run (needs pandas + openpyxl):
  python -I code/tables/build_plasma_overlap_table.py [--outdir DIR]
"""
import argparse
import sys
from pathlib import Path

import pandas as pd
from openpyxl import Workbook

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

ROOT = rp.ROOT
sys.path.insert(0, str(Path(__file__).resolve().parent))
from supp_tables_style import autosize, write_header, write_title  # noqa: E402

COMB = rp.CATALOG / "orfs.csv"
SEER = rp.ATLAS / "build" / "seer"
STEM = "Table_plasma_riboseq_overlap"
LABEL = {"heart": "Heart", "liver": "Liver", "muscle": "Skeletal muscle", "brain": "Brain", "kidney": "Kidney",
         "lung": "Lung", "beige": "Beige adipocytes", "wat": "White adipocytes", "bat": "Brown adipocytes"}
ORDER = list(LABEL)
SET_RANK = {"primary": 0, "comprehensive": 1, "excluded": 2}
SET_WORD = {"primary": "Primary", "comprehensive": "Comprehensive", "excluded": "Excluded"}
REASON = {   # the workflow's 'failed' text -> the words in the Methods
    "psORF: fewer than 5 in-frame P-sites from uniquely mapped reads on at least 3 codons outside annotated CDS":
        "fewer than 5 in-frame unique P-sites on its own sequence",
    "pooled RPKM 5 or less outside flanked annotated CDS": "own-sequence RPKM 5 or less",
    "iORF: no sequence outside annotated CDS": "no sequence outside the annotated CDS",
}
# Stated in the text; the build fails if a number stops reproducing.
VERIFY = {"reported peptides": 110, "in a Comprehensive smORF": 3, "in any smORF": 24,
          "smORFs holding a peptide": 30, "Comprehensive smORFs holding a peptide": 6}

COLS = ["pan_id", "tissue", "orf_set", "is_smorf", "aa_length", "aa_seq", "chrom", "start", "end", "strand",
        "smorf_type", "host_gene_name", "callers", "failed", "unshared_inframe_psites_unique", "unique_rpkm",
        "blastoff_class", "blastoff_gene", "comprehensive_in", "primary_in", "tissues"]


def reason(f):
    f = str(f or "")
    if "excluded: " not in f:
        return ""
    r = f.split("excluded: ", 1)[1].split(";")[0].strip()
    return REASON.get(r, r)


def tissues(s):
    return ", ".join(LABEL[t] for t in ORDER if t in set(s))


def build(out, stem=STEM, label="", csv_only=False):
    """Compute, verify and write the two sheets; returns (peptides, short_orfs). `label` prefixes the titles
    ("Table S6. "). Exits on a VERIFY mismatch."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)

    pep = pd.read_csv(SEER / "plasma_peptides.tsv", sep="\t")
    prod = pd.read_csv(SEER / "plasma_products.tsv", sep="\t").set_index("product_id")
    d = pd.read_csv(COMB, usecols=COLS, low_memory=False)
    d["is_smorf"] = d["is_smorf"].astype(str).str.lower().eq("true")
    d = d[d["is_smorf"]]
    u = d.drop_duplicates("pan_id").set_index("pan_id")
    seq = u["aa_seq"].fillna("").str.rstrip("*").str.replace("I", "L", regex=False)
    supported = set(d.loc[d["orf_set"] != "excluded", "pan_id"])

    hits = []
    for p in pep.itertuples(index=False):
        q = p.peptide.replace("I", "L")
        for pan in seq.index[seq.str.contains(q, regex=False)]:
            i = seq[pan].find(q)
            hits.append({"peptide": p.peptide, "pan_id": pan, "start": i + 1, "end": i + len(q)})
    h = pd.DataFrame(hits)
    h["supported"] = h["pan_id"].isin(supported)

    # Sheet 1: one row per reported peptide
    flag = lambda m: set(h.loc[m, "peptide"])  # noqa: E731
    sets = {"Comprehensive smORF": flag(h.supported), "Excluded smORF only": flag(~h.supported) - flag(h.supported)}
    s1 = pep[["peptide", "tier", "product_id"]].copy()
    s1["product_name"] = s1["product_id"].map(prod["product_name"])
    s1["smORFs containing it"] = s1["peptide"].map(
        h.groupby("peptide")["pan_id"].agg(lambda s: ", ".join(sorted(set(s))))).fillna("")

    def summary(p):
        for k, v in sets.items():
            if p in v:
                return k
        return "No smORF"
    s1["In a smORF"] = s1["peptide"].map(summary)
    s1 = s1.rename(columns={"peptide": "Peptide", "tier": "Tier", "product_id": "Plasma product",
                            "product_name": "Plasma product name"})
    order = {k: i for i, k in enumerate(list(sets) + ["No smORF"])}
    s1 = s1.sort_values(["In a smORF", "Tier", "Peptide"],
                        key=lambda c: c.map(order) if c.name == "In a smORF" else c).reset_index(drop=True)
    s1 = s1[["Peptide", "Tier", "Plasma product", "Plasma product name", "In a smORF", "smORFs containing it"]]

    # Sheet 2: one row per peptide x smORF
    sh = h.merge(pep[["peptide", "tier", "product_id"]], on="peptide")
    per = d[d["pan_id"].isin(set(sh["pan_id"]))].copy()
    per["reason"] = per["failed"].map(reason)
    rows = []
    for r in sh.itertuples(index=False):
        x = per[per["pan_id"] == r.pan_id]
        o = u.loc[r.pan_id]
        best = min(x["orf_set"], key=SET_RANK.get)
        own = pd.to_numeric(x["unshared_inframe_psites_unique"], errors="coerce")
        top = x.loc[own.idxmax()] if own.notna().any() else None
        by = {}
        for t, w in zip(x["tissue"], x["reason"]):
            if w:
                by.setdefault(w, []).append(t)
        why = "; ".join(f"{w} ({tissues(ts)})" for w, ts in sorted(by.items(), key=lambda kv: -len(kv[1])))
        rows.append({
            "Peptide": r.peptide, "Tier": r.tier, "Plasma product": r.product_id,
            "Plasma product name": prod.at[r.product_id, "product_name"],
            "Entry (pan_id)": r.pan_id, "Best set": SET_WORD[best],
            "Comprehensive in": tissues(x.loc[x["orf_set"] != "excluded", "tissue"]),
            "Primary in": tissues(x.loc[x["orf_set"] == "primary", "tissue"]),
            "Datasets with this ORF": tissues(x["tissue"]),
            "Callers": ", ".join(sorted({c for v in x["callers"].fillna("") for c in str(v).split("+") if c})),
            "smORF type": o["smorf_type"], "Host gene": o["host_gene_name"], "Length (aa)": int(o["aa_length"]),
            "Peptide residues": f"{r.start}-{r.end}",
            "Locus (mm39)": f"{o['chrom']}:{int(o['start']) + 1:,}-{int(o['end']):,} ({o['strand']})",
            "UniProt match": o["blastoff_class"], "UniProt gene": o["blastoff_gene"],
            "Max own-sequence in-frame unique P-sites": None if top is None else int(own.max()),
            "  in dataset": "" if top is None else LABEL[top["tissue"]],
            "Why excluded (datasets)": why,
        })
    s2 = pd.DataFrame(rows).sort_values(["Best set", "Tier", "Plasma product", "Entry (pan_id)"],
                                        key=lambda c: c.map({"Primary": 0, "Comprehensive": 1, "Excluded": 2})
                                        if c.name == "Best set" else c)
    s2 = s2.reset_index(drop=True)

    got = {"reported peptides": len(s1),
           "in a Comprehensive smORF": len(sets["Comprehensive smORF"]),
           "in any smORF": len(sets["Comprehensive smORF"] | sets["Excluded smORF only"]),
           "smORFs holding a peptide": sh["pan_id"].nunique(),
           "Comprehensive smORFs holding a peptide": sh.loc[sh["pan_id"].isin(supported), "pan_id"].nunique()}
    bad = [f"{k}: {got[k]} (expected {v})" for k, v in VERIFY.items() if got[k] != v]
    for k, v in got.items():
        print(f"  [{'ok ' if VERIFY.get(k) == v else 'FAIL'}] {k}: {v}")
    if bad:
        sys.exit("VERIFY failed: " + "; ".join(bad))

    s1.to_csv(out / f"{stem}_peptides.csv", index=False)
    s2.to_csv(out / f"{stem}_short_orfs.csv", index=False)
    if csv_only:
        return s1, s2
    wb = Workbook()
    wb.remove(wb.active)
    for df, name, title, desc in [
        (s1, "Peptides", f"{label}Plasma peptides in Ribo-seq smORFs",
         "Each reported (tier A or B) plasma peptide absent from UniProt, searched in the protein of every smORF "
         "(150 codons or fewer) of the nine Ribo-seq datasets, whatever its evidence set (I and L treated as equal). "
         "Comprehensive smORF: the peptide lies in a smORF that is Comprehensive (or Primary) in at least one dataset. "
         "Excluded smORF only: it lies only in smORFs excluded in every dataset."),
        (s2, "Short ORFs", f"{label}smORFs containing a plasma peptide",
         "One row per peptide and smORF that contains it. Excluded smORFs were called (RiboCode or PRICE) but failed "
         "the own-sequence rules in every dataset; the reason is given per dataset. Own-sequence P-sites: in-frame "
         "P-sites from uniquely mapped reads on the nucleotides no annotated CDS reads in this frame, highest dataset."),
    ]:
        ws = wb.create_sheet(name)
        write_title(ws, title, desc, len(df.columns), 4)
        write_header(ws, 3, [str(c) for c in df.columns], 30)
        for i, row in enumerate(df.itertuples(index=False), start=4):
            for j, v in enumerate(row, start=1):
                if not pd.isna(v) and v != "":
                    ws.cell(i, j, v.item() if hasattr(v, "item") else v)
        autosize(ws, df)
        ws.freeze_panes = "B4"
        ws.auto_filter.ref = f"A3:{ws.cell(3, len(df.columns)).coordinate}{len(df) + 3}"
    wb.save(out / f"{stem}.xlsx")
    print(f"  wrote {stem}.xlsx ({len(s1)} peptides, {len(s2)} peptide x smORF rows) and two .csv companions")
    return s1, s2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=str(rp.SUPP_TABLES))
    build(ap.parse_args().outdir)


if __name__ == "__main__":
    main()
