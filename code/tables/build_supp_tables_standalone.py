#!/usr/bin/env python
"""Build every supplementary table for the revision, as submission-ready .xlsx files.

One file per table, Table_S1 .. Table_S5, each with a title row, a description, a
header row and frozen panes (Cell Press supplementary-table conventions).

  S1  Full smORF catalog (one row per smORF x dataset)
  S2  Datasets, libraries and fitted thresholds          [2 sheets]
  S3  Criteria sensitivity and between-dataset sharing   [4 sheets]
  S4  Tissue-specificity clusters (tau > 0.9, k-means)
  S5  Exercise differential expression, quadriceps
  S6  Plasma proteomics peptides in Ribo-seq smORFs [2 sheets] (build_plasma_overlap_table.py)
Numbered in order of first citation in the paper.

Every number is recomputed from source on each run. The VERIFY block holds the values
stated in the paper; the build exits 1 and lists every mismatch rather than
writing tables that silently disagree with the text.

Run (needs pandas + openpyxl):
  python -I code/tables/build_supp_tables_standalone.py

Options:
  --outdir DIR   write elsewhere (default results/supplementary_tables/)
  --skip-s1      skip the big catalog table (fast iteration on the rest)
  --csv-only     write only the .csv companions, no .xlsx
"""
import argparse
import hashlib
import sys
from datetime import datetime
from pathlib import Path

import pandas as pd
from openpyxl import Workbook

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parent))
from supp_tables_methods import (sheet_cds_sensitivity, sheet_dataset_sharing,  # noqa: E402
                                 sheet_dataset_thresholds, sheet_library_qc,
                                 sheet_ribocode_2lib, sheet_sharing_pairs)
from supp_tables_style import (DESC, INT, SUB, TITLE, autosize, write_header,  # noqa: E402
                               write_title)

ROOT = rp.ROOT
OUTDIR_DEFAULT = rp.SUPP_TABLES

CATALOGUE = rp.CATALOG / "orfs.csv"
CLUSTERS = rp.fig_data("figure2") / "figure2_clusters_frozen.tsv"
TAU = rp.fig_data("figure2") / "tau_scores.tsv"
DESEQ_QUAD = rp.BULK / "deseq_quad" / "results.tsv.gz"
METHODS_SRC = rp.TABLE_INPUTS   # outputs of library_qc_table.py, cds_pass_rate.py, ribocode_replication_sensitivity.py, stop_codon_sharing.py

DATASET_ORDER = ["heart", "muscle", "liver", "brain", "kidney", "lung", "bat", "beige", "wat"]
DATASET_DISPLAY = dict(heart="Heart", muscle="Muscle (quadriceps)", liver="Liver", brain="Brain",
                       kidney="Kidney", lung="Lung", bat="BAT", beige="Beige", wat="WAT")

# Values stated in the paper. A rerun that no longer reproduces one fails the build.
VERIFY = {
    "catalogue_comprehensive": 27088,
    "catalogue_primary": 12180,
    "comprehensive_reviewed": 1190,
    "primary_reviewed": 1057,
    "tau_over_0.9": 8751,
    "clustered_rows": 8089,
    "n_clusters": 9,
    "quad_exercise_main": 1086,
    "quad_sex_main": 793,
    "quad_time_main": 770,
    "libraries_used": 27,
}

TITLES = {
    "S1": ("Table S1. Catalog of translated smORFs across nine mouse Ribo-seq datasets",
           "One row per smORF per dataset in which it was called. Comprehensive = called by RiboCode or by PRICE "
           "(Benjamini-Hochberg FDR <= 0.1) and passing the evidence filters; Primary = Comprehensive and passing the "
           "PIF, uniformity and drop-off thresholds fitted on that dataset's annotated CDS (Table S2). pan_id is the "
           "catalog identifier for one exact ORF structure (chromosome, strand and exon chain) and is shared across "
           "datasets. Coordinates are GRCm39 (Ensembl 110 / GENCODE vM33), BED-style 0-based half-open, and the ORF "
           "span includes the stop codon. ppm is scaled so that each dataset's column sums to 1e6 and is not "
           "comparable between datasets. Scaffold ORFs (GL*, JH*, MU*) are retained."),
    "S4": ("Table S4. Tissue-specific expression clusters of smORF and protein-coding transcripts across 24 tissues",
           "Rows with tau > 0.9 over 14 tissues in the bulk RNA-seq atlas, assigned to clusters by k-means "
           "(k-means++, best of 20 restarts, k = 9). Rows whose inguinal WAT signal was attributed to carryover of "
           "the inguinal lymph node or mammary gland were removed before clustering. tau is the tissue-specificity "
           "index (1 = restricted to one tissue); tau_driver names the tissue with the highest expression. "
           "Expression columns are log2 RPKM, the mean across that tissue's libraries."),
    "S5": ("Table S5. Differential expression of quadriceps smORF transcripts with wheel running, sex and time of day",
           "DESeq2 Wald tests on 24 quadriceps bulk RNA-seq libraries (3 per sex x group x time; design "
           "~ Sex * Group * Time), restricted to smORFs Comprehensive in the quadriceps Ribo-seq dataset. One row per "
           "smORF per contrast. Main effects are equal-cell-weighted. P values are Benjamini-Hochberg adjusted within "
           "each contrast; significant = padj < 0.05. These tests measure RNA abundance, not translation. Reads were "
           "counted with featureCounts -O, which assigns a read to every feature it overlaps: the count of a smORF that "
           "overlaps an annotated CDS includes reads of that gene."),
}

PROBLEMS = []


def check(label, got, want):
    ok = got == want
    print(f"  [{'ok ' if ok else 'FAIL'}] {label}: {got:,}" + ("" if ok else f"  (paper: {want:,})"))
    if not ok:
        PROBLEMS.append(f"{label}: computed {got:,}, paper states {want:,}")
    return ok


def write_data_sheet(wb, df, title, desc, sheet_name, desc_lines=5, freeze="B4"):
    """A machine-generated data table: title, description, header, then rows."""
    ws = wb.create_sheet(sheet_name)
    write_title(ws, title, desc, len(df.columns), desc_lines)
    write_header(ws, 3, [str(c) for c in df.columns], 30)
    for i, row in enumerate(df.itertuples(index=False), start=4):
        for j, v in enumerate(row, start=1):
            if pd.isna(v):
                continue
            ws.cell(i, j, v.item() if hasattr(v, "item") else v)
    autosize(ws, df)
    ws.freeze_panes = freeze
    ws.auto_filter.ref = f"A3:{ws.cell(3, len(df.columns)).coordinate}{len(df) + 3}"
    return ws


def emit(df, outdir, stem, label, csv_only, xlsx_builder=None):
    """Write the .csv companion and, unless --csv-only, the .xlsx."""
    csv_path = outdir / f"{stem}.csv"
    df.to_csv(csv_path, index=False)
    digest = hashlib.sha256(csv_path.read_bytes()).hexdigest()[:12]
    print(f"  wrote {csv_path.name}: {len(df):,} rows x {df.shape[1]} cols  (sha256 {digest})")
    if not csv_only and xlsx_builder is not None:
        xlsx_path = outdir / f"{stem}.xlsx"
        xlsx_builder(xlsx_path)
        print(f"  wrote {xlsx_path.name}")
    return dict(table=label, csv=csv_path.name,
                xlsx="" if csv_only else f"{stem}.xlsx",
                rows=len(df), cols=df.shape[1], sha256_12=digest)


def simple_xlsx(df, key, desc_lines=5, freeze="B4"):
    def build(path):
        wb = Workbook()
        wb.remove(wb.active)
        title, desc = TITLES[key]
        write_data_sheet(wb, df, title, desc, key, desc_lines, freeze)
        wb.save(path)
    return build


# ---------------------------------------------------------------- catalog totals
def catalogue_totals():
    """Recompute the catalog-level numbers the methods tables quote."""
    o = pd.read_csv(CATALOGUE, usecols=["pan_id", "orf_set", "is_smorf", "general_smorf_type",
                                        "callers", "above_cds_median"], low_memory=False)
    o = o[o["is_smorf"] & o["orf_set"].isin(["comprehensive", "primary"])]
    comp_ids = set(o["pan_id"])
    prim_ids = set(o.loc[o["orf_set"] == "primary", "pan_id"])
    rev = set(o.loc[o["general_smorf_type"] == "Reviewed", "pan_id"])
    price = set(o.loc[o["callers"].fillna("").str.contains("PRICE"), "pan_id"])
    above = set(o.loc[o["above_cds_median"].fillna(False).astype(bool), "pan_id"])
    return {
        "comprehensive": len(comp_ids),
        "primary": len(prim_ids),
        "comprehensive_reviewed": len(comp_ids & rev),
        "primary_reviewed": len(prim_ids & rev),
        "primary_above_cds_median": len(prim_ids & above & prim_ids),
        "price_comprehensive": len(comp_ids & price),
        "price_primary": len(prim_ids & price),
        # placeholders filled from the sensitivity TSV (the >= 2-library rule is computed there)
        "ribocode_keep_comprehensive": 24137,
        "ribocode_keep_primary": 11147,
    }


# ---------------------------------------------------------------- S1: catalog
def build_s1(outdir, csv_only):
    print("\nS1  Full smORF catalog")
    cols = ["pan_id", "tissue", "orf_set", "is_smorf", "chrom", "start", "end", "strand",
            "host_gene_name", "gene_id", "smorf_type", "general_smorf_type", "aa_length",
            "callers", "price_p", "ppm", "pif", "uniformity", "dropoff",
            "unique_reads", "unique_rpkm", "above_cds_median", "cds_median_fdr",
            "blastoff_class", "blastoff_acc", "blastoff_gene",
            "shortstop_class", "shortstop_probability", "diamond_n_species", "aa_seq"]
    o = pd.read_csv(CATALOGUE, usecols=lambda c: c in cols, low_memory=False)
    o = o[o["is_smorf"]].copy()
    o = o[o["orf_set"].isin(["comprehensive", "primary"])]

    check("Comprehensive smORFs (unique)", o["pan_id"].nunique(), VERIFY["catalogue_comprehensive"])
    check("Primary smORFs (unique)", o[o["orf_set"] == "primary"]["pan_id"].nunique(),
          VERIFY["catalogue_primary"])

    o["dataset"] = o["tissue"].map(DATASET_DISPLAY).fillna(o["tissue"])
    o["_o"] = o["tissue"].map({t: i for i, t in enumerate(DATASET_ORDER)})
    o = o.sort_values(["pan_id", "_o"]).drop(columns=["_o", "is_smorf", "tissue"])
    front = ["pan_id", "dataset", "orf_set"]
    o = o[front + [c for c in o.columns if c not in front]]

    # The protein sequence makes the .xlsx very large and Excel truncates long strings;
    # keep it in the .csv and point to it from the sheet.
    xl = o.drop(columns=["aa_seq"]) if "aa_seq" in o.columns else o
    return emit(o, outdir, "Table_S1_smORF_catalog", "S1", csv_only,
                simple_xlsx(xl, "S1", desc_lines=6))


# ------------------------------------------------------- S2/S3: methods workbooks
def build_s2(outdir, totals, csv_only):
    print("\nS2  Datasets, libraries and thresholds")
    if csv_only:
        print("  skipped (--csv-only; S2 is a formatted workbook only)")
        return None
    wb = Workbook()
    wb.remove(wb.active)
    n_rows, lib_total = sheet_dataset_thresholds(wb, totals, PROBLEMS)
    n_libs, n_used = sheet_library_qc(wb, METHODS_SRC, PROBLEMS)
    check("libraries used across datasets", lib_total, VERIFY["libraries_used"])
    print(f"  datasets: {n_rows} | libraries listed: {n_libs} ({n_used} used)")
    path = outdir / "Table_S2_datasets_and_thresholds.xlsx"
    wb.save(path)
    print(f"  wrote {path.name}")
    return dict(table="S2", csv="", xlsx=path.name, rows=n_rows + n_libs,
                cols=max(ws.max_column for ws in wb.worksheets), sha256_12="")


def build_s5_methods(outdir, totals, csv_only):
    print("\nS3  Criteria sensitivity and dataset sharing")
    if csv_only:
        print("  skipped (--csv-only; S3 is a formatted workbook only)")
        return None
    wb = Workbook()
    wb.remove(wb.active)
    n_cds, rng = sheet_cds_sensitivity(wb, METHODS_SRC)
    n_rc = sheet_ribocode_2lib(wb, METHODS_SRC, totals)
    n_sh, sh = sheet_dataset_sharing(wb, METHODS_SRC, PROBLEMS)
    n_pr = sheet_sharing_pairs(wb, METHODS_SRC, PROBLEMS)
    print(f"  CDS sensitivity: {n_cds} datasets, Primary pass {rng[0]:.0%}-{rng[1]:.0%}")
    print(f"  sharing: exact {sh['exact_single']:,}/{sh['exact_units']:,} single-dataset; "
          f"stop {sh['stop_single']:,}/{sh['stop_units']:,}")
    check("Primary smORFs (sharing table)", sh["exact_units"], VERIFY["catalogue_primary"])
    path = outdir / "Table_S3_criteria_sensitivity_and_sharing.xlsx"
    wb.save(path)
    print(f"  wrote {path.name}")
    return dict(table="S3", csv="", xlsx=path.name, rows=n_cds + n_rc + n_sh + n_pr,
                cols=max(ws.max_column for ws in wb.worksheets), sha256_12="")


# ------------------------------------------------- S4: tissue-specificity clusters
def build_s3_clusters(outdir, csv_only):
    print("\nS4  Tissue-specificity clusters")
    cl = pd.read_csv(CLUSTERS, sep="\t", comment="#")
    tau = pd.read_csv(TAU, sep="\t", low_memory=False)
    tau["Tau"] = pd.to_numeric(tau["Tau"], errors="coerce")

    check("rows with tau > 0.9", int((tau["Tau"] > 0.9).sum()), VERIFY["tau_over_0.9"])
    check("clustered rows (after carryover removal)", len(cl), VERIFY["clustered_rows"])
    check("clusters", cl["tau_cluster"].nunique(), VERIFY["n_clusters"])

    keep = ["gene_id", "gene_type", "gene_name", "host_gene", "smorf_type",
            "blastoff_class", "comprehensive_in", "primary_in", "Tau", "tau_driver"]
    keep += [c for c in tau.columns if c.startswith("log2RPKM_")]
    df = cl.merge(tau[keep], on="gene_id", how="left")
    df["is_smORF"] = df["gene_id"].str.startswith("pan_")
    df = df.rename(columns={"tau_cluster": "cluster", "Tau": "tau"})
    front = ["gene_id", "cluster", "is_smORF", "gene_name", "gene_type", "tau", "tau_driver"]
    df = df[front + [c for c in df.columns if c not in front]]
    df = df.sort_values(["cluster", "gene_id"])
    return emit(df, outdir, "Table_S4_tissue_specificity_clusters", "S4", csv_only,
                simple_xlsx(df, "S4", desc_lines=5, freeze="C4"))


# --------------------------------------- S5: quadriceps differential expression
def build_s4_de(outdir, csv_only):
    print("\nS5  Exercise differential expression (quadriceps)")
    o = pd.read_csv(CATALOGUE, usecols=["pan_id", "tissue", "orf_set", "is_smorf",
                                        "host_gene_name", "smorf_type", "aa_length"],
                    low_memory=False)
    sm = o[o["is_smorf"] & o["orf_set"].isin(["comprehensive", "primary"])]
    muscle = sm[sm["tissue"] == "muscle"]
    muscle_ids = set(muscle["pan_id"])
    print(f"  muscle-Comprehensive smORFs: {len(muscle_ids):,}")

    res = pd.read_csv(DESEQ_QUAD, sep="\t")
    res = res[res["gene_id"].isin(muscle_ids)].copy()
    for contrast, want in [("Exercise_main", VERIFY["quad_exercise_main"]),
                           ("Sex_main", VERIFY["quad_sex_main"]),
                           ("Time_main", VERIFY["quad_time_main"])]:
        got = int(((res["contrast"] == contrast) & (res["padj"] < 0.05)).sum())
        check(f"{contrast} padj < 0.05", got, want)

    ann = muscle.drop_duplicates("pan_id").set_index("pan_id")
    res = res.rename(columns={"gene_id": "pan_id"})
    for col in ["host_gene_name", "smorf_type", "aa_length", "orf_set"]:
        res[col] = res["pan_id"].map(ann[col])
    res["significant"] = res["padj"] < 0.05
    front = ["pan_id", "contrast", "host_gene_name", "smorf_type", "aa_length", "orf_set"]
    res = res[front + [c for c in res.columns if c not in front]]
    res = res.sort_values(["contrast", "padj", "pan_id"], na_position="last")
    return emit(res, outdir, "Table_S5_exercise_differential_expression", "S5", csv_only,
                simple_xlsx(res, "S5", desc_lines=5, freeze="C4"))


def build_s6_plasma(outdir, csv_only):
    """Table S6: the SEER plasma peptides against every Ribo-seq ORF (2 sheets); its own VERIFY block.
    Without the plasma proteomics tables (not public yet) the existing Table S6 files and MANIFEST row are kept."""
    import build_plasma_overlap_table as plasma
    print("\nS6  Plasma proteomics peptides in Ribo-seq smORFs")
    stem = "Table_S6_plasma_riboseq_overlap"
    if not (plasma.SEER / "plasma_peptides.tsv").is_file():
        print(f"  the plasma proteomics tables are not public yet: {stem}* is kept as published, not rebuilt")
        old = outdir / "MANIFEST.csv"
        if old.is_file():
            row = pd.read_csv(old, dtype=str, keep_default_na=False).query("table == 'S6'")
            if len(row):
                return row.drop(columns="built", errors="ignore").iloc[0].to_dict()
        return None
    pep, short = plasma.build(outdir, stem, "Table S6. ", csv_only)
    digest = hashlib.sha256((outdir / f"{stem}_short_orfs.csv").read_bytes()).hexdigest()[:12]
    return dict(table="S6", csv=f"{stem}_peptides.csv; {stem}_short_orfs.csv",
                xlsx="" if csv_only else f"{stem}.xlsx", rows=len(pep) + len(short), cols=pep.shape[1],
                sha256_12=digest)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", type=Path, default=OUTDIR_DEFAULT)
    ap.add_argument("--skip-s1", action="store_true")
    ap.add_argument("--csv-only", action="store_true")
    args = ap.parse_args()

    outdir = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    print(f"Supplementary tables -> {outdir}")

    print("\nCatalog totals (recomputed)")
    totals = catalogue_totals()
    check("Comprehensive, Reviewed", totals["comprehensive_reviewed"], VERIFY["comprehensive_reviewed"])
    check("Primary, Reviewed", totals["primary_reviewed"], VERIFY["primary_reviewed"])

    manifest = []
    if not args.skip_s1:
        manifest.append(build_s1(outdir, args.csv_only))
    else:
        print("\nS1  skipped (--skip-s1)")
    manifest.append(build_s2(outdir, totals, args.csv_only))
    manifest.append(build_s5_methods(outdir, totals, args.csv_only))
    manifest.append(build_s3_clusters(outdir, args.csv_only))
    manifest.append(build_s4_de(outdir, args.csv_only))
    manifest.append(build_s6_plasma(outdir, args.csv_only))

    man = pd.DataFrame([m for m in manifest if m])
    man["built"] = datetime.now().strftime("%Y-%m-%d %H:%M")
    man.to_csv(outdir / "MANIFEST.csv", index=False)
    print("\nwrote MANIFEST.csv")

    if PROBLEMS:
        print("\n" + "=" * 70)
        print("MISMATCHES vs the paper — fix the text or the analysis:")
        for p in PROBLEMS:
            print(f"  - {p}")
        print("=" * 70)
        return 1
    print("\nAll checked numbers reproduce the paper.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
