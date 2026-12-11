#!/usr/bin/env python
"""Build every file the atlas app reads (code/atlas/data/) and stage its assets (code/atlas/assets/).

One row per Comprehensive smORF (pan_id), from the current results/catalog/ and
the project's derived tables. Rerun after any catalogue change: nothing here is edited
by hand. Fails loudly when an input disagrees with the catalogue (pan_id sets, cartoon
index, per-pan_id constants).

    export PYTHONNOUSERSITE=1
    python code/atlas/build/build_atlas_data.py            (pandas, numpy, pyarrow; on the cluster the atlas env)
    ... --no-cartoons      # before code/analysis/smorf_cartoons.py --comprehensive has run (dev only)
    ... --strict-mtime     # fail (not warn) when a derived input is older than orfs.csv

Inputs                                                   Output (code/atlas/data/)
  results/catalog/orfs.csv                            smorfs.csv.gz (DATA_FILE), per_tissue_scores.{parquet,csv.gz}
  results/catalog/{reviewed,unreviewed}_smorfs.{gtf,pep,nuc}   downloads/smorfs.{gtf,bed,pep,nuc}.gz (BED from pan_id_keys.tsv)
  results/catalog/cartoons/{index.tsv,profiles.npz,*.png}      profiles.parquet, profile_norm.tsv, assets/,
                                                           (ribo_psites_/ribo_rpkm_<run> columns)
  results/figures/figureS2/data/start_codons.tsv                   (start_codon, start_class columns)
  results/localization/deeploc_smorfs.csv, reviewed/reviewed_uniprot_sl.csv   localization.parquet
  results/figures/figure2/data/tau_scores.tsv                      expression.parquet, (tau, bulk_cpm_<tissue> columns)
  results/figures/figure2/data/figure2_tau_clusters.tsv            (tau_cluster column)
  results/figures/figure2/data/ribo_density.tsv                    (ribo_own_<run> columns; cross-checks profiles.npz)
  results/bulk_rnaseq/deseq_*/results.tsv.gz                deseq.parquet
  code/atlas/build/seer/plasma_{peptides,products}.tsv          plasma.parquet, (plasma_* columns); no quantification shown
  results/catalog/pan_id_keys.tsv, cartoons_plasma/, GRCm39 genome   the plasma extras (plasma_extras.py), only
                                                           with PLASMA_EXTRAS: smORFs excluded in every run that hold
                                                           a plasma peptide
"""
import argparse
import glob
import gzip
import hashlib
import json
import os
import re
import shutil
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ATLAS = str(rp.ATLAS)
ROOT = str(rp.ROOT)
COMB = str(rp.CATALOG)
DATA = f"{ATLAS}/data"
ASSETS = f"{ATLAS}/assets/atlas/cartoons"
CART_PLASMA = f"{COMB}/cartoons_plasma"     # code/analysis/smorf_cartoons.py --pan: the plasma extras' cartoons
GENOME = str(rp.GENOME)   # extras' nt only (RIBOSEQ_REFS env var)
sys.path.insert(0, HERE)
from plasma_extras import plasma_extra_pans  # noqa: E402
sys.path.insert(0, str(rp.SCRIPTS))
from catalog_to_bed import GTF_SOURCE, write_atlas_bed  # noqa: E402

RUN_ORDER = ["heart", "liver", "muscle", "brain", "kidney", "lung", "beige", "wat", "bat"]   # combine_results.py order
RUNS = list(RUN_ORDER)      # narrowed to the runs present in orfs.csv at build time
RUN_LABEL = {"heart": "Heart", "liver": "Liver", "muscle": "Skeletal muscle", "brain": "Brain",
             "kidney": "Kidney", "lung": "Lung",
             "beige": "Beige adipocytes", "wat": "White adipocytes", "bat": "Brown adipocytes"}
BULK_LABEL = {"Cortex": "Cortex", "Cerebel": "Cerebellum", "Hypothal": "Hypothalamus", "Pituitary": "Pituitary",
              "Adrenal": "Adrenal", "Heart": "Heart", "Lung": "Lung", "Liver": "Liver", "Kidney": "Kidney",
              "BrownAdip": "Brown adipose", "epididWAT": "Epididymal WAT", "inguinWAT": "Inguinal WAT",
              "Muscle": "Skeletal muscle", "Tendon": "Tendon"}
TAU_TISSUES = list(BULK_LABEL)   # code/analysis/tau.py's 14 tissues: tau, tau_driver, low_expr and Figure 2's clusters
TAU_SCORES = f"{rp.fig_data('figure2')}/tau_scores.tsv"
TAU_CLUSTERS = f"{rp.fig_data('figure2')}/figure2_tau_clusters.tsv"   # figure2.py panel B, tau > 0.9 rows
RIBO_DENSITY = f"{rp.fig_data('figure2')}/ribo_density.tsv"          # code/analysis/ribo_density.py
ORBL_SCORES = f"{rp.CONSERVATION}/orbl/orbl_scores.tsv"            # code/conservation/orbl/summarize.py
ORBLQ_CONSTRAINED = 0.9      # Deutsch et al. 2026: ORBLq > 0.9 (10% of untranslated ORFs by chance)
ORBL_CLASSES = ["Constrained in mammals", "Intact in human, not constrained", "Intact in human, no ORBLq",
                "No intact ORF in human", "Not lifted to human", "Not tested (non-AUG start)"]
PLASMA = f"{HERE}/seer"            # SEER plasma proteomics TSVs (seer_extract.py, run where the xlsx files are; committed)
PLASMA_EXPECTED = ["WSEPPTCLHACVIPEDIMER", "VYSQSGDVIEFVCK", "YPEALFQPSFLGMESCGIHETTFNSIMK"]   # 2026-11-30 matches
# Add the smORFs excluded in every run that hold a plasma peptide (24 on 2026-11-30) as atlas rows? They are
# outside the catalog: atlas_config.HIDDEN_ROWS keeps them out of every count and the default table, and the
# GTF/BED/FASTA downloads hold the Comprehensive smORFs only. Needs code/analysis/smorf_cartoons.py --pan.
PLASMA_EXTRAS = True
HUB = "https://huggingface.co/datasets/brmiller/mouse-exercise-smorf-atlas/resolve/main/ribo_tracks/hub.txt"
UCSC = "https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&hubUrl=" + HUB + "&position={chrom}:{s}-{e}"
UCSC_PAD = 50
DESEQ_SETS = {   # same folders as results/figures/figure3 (adipose depots + hypothalamus carryover-adjusted, *_adj)
    "quad": "Quadriceps", "Heart": "Heart", "Liver": "Liver", "Kid": "Kidney", "Lung": "Lung",
    "Cortex": "Cortex", "Cerebel": "Cerebellum", "Hypothal_adj": "Hypothalamus",
    "BrownAdip_adj": "Brown adipose", "inguinWAT_adj": "Inguinal WAT", "epididWAT_adj": "Epididymal WAT"}
DESEQ_CONTRASTS = ["Exercise_main", "Sex_main", "Time_main",
                   "Exercise_Female_ZT4", "Exercise_Female_ZT16", "Exercise_Male_ZT4", "Exercise_Male_ZT16"]
TISSUE_VS_REST = [   # the paper's tissue-specific test: each group vs the mean of the other groups (deseq_tissues.R)
    "Heart_vs_restgroups", "Quad_vs_restgroups", "Liver_vs_restgroups", "Kidney_vs_restgroups",
    "Lung_vs_restgroups", "Brain_vs_restgroups", "Adipose_vs_restgroups"]
DEEPLOC_MIN_AA = 40          # DeepLoc 2.1 training minimum (results/localization/README.md)
UNIPROT_MIN_SCORE = 5        # UniProt annotation score needed to use its curated location
COMPARTMENTS = ["cytoplasm", "nucleus", "extracellular", "cell_membrane", "mitochondrion", "plastid",
                "endoplasmic_reticulum", "lysosome_vacuole", "golgi_apparatus", "peroxisome"]
PER_RUN_SCORE_COLS = ["orf_set", "callers", "price_p", "ppm", "pif", "uniformity", "dropoff", "failed",
                      "above_cds_median", "cds_median_density_ratio", "cds_median_fdr",
                      "psites_unique", "ppm_unique", "unshared_inframe_psites_unique",
                      "unshared_inframe_positions_unique", "unique_reads", "unique_rpkm"]
CONSTANT_COLS = ["chrom", "start", "end", "strand", "isoform_group", "aa_length", "aa_seq", "smorf_type",
                 "general_smorf_type", "blastoff_class", "blastoff_acc", "blastoff_gene"]
SOFT_CONSTANT_COLS = ["host_gene_name", "gene_id", "shortstop_class", "shortstop_probability",
                      "diamond_n_species", "diamond_species", "diamond_n_untestable"]


def log(msg):
    print(msg, flush=True)


def die(msg):
    sys.exit(f"ERROR: {msg}")


def base_id(g):
    return str(g).split(".")[0]


def slug(label):
    """'Epididymal WAT' -> 'epididymal_wat' (column-name part)."""
    return re.sub(r"[^a-z0-9]+", "_", str(label).lower()).strip("_")


# ── 1. catalogue rows ─────────────────────────────────────────────────────────

def read_catalogue(extras=()):
    """Comprehensive smORF rows of orfs.csv (one per ORF per run), read in chunks, plus every row of the plasma
    extras (smORFs excluded in every run that hold a plasma peptide; plasma_extras.py)."""
    path = f"{COMB}/orfs.csv"
    extras = set(extras)
    keep = []
    for chunk in pd.read_csv(path, dtype=str, keep_default_na=False, chunksize=100_000):
        m = ((chunk["comprehensive_in"] != "") | chunk["pan_id"].isin(extras)) & (chunk["is_smorf"] == "True")
        keep.append(chunk[m])
    df = pd.concat(keep, ignore_index=True)
    bad = set(df["tissue"]) - set(RUN_ORDER)
    if bad:
        die(f"unknown run labels in orfs.csv: {bad}")
    global RUNS
    RUNS = [r for r in RUN_ORDER if r in set(df["tissue"])]
    log(f"  runs present: {RUNS}")
    return df


def representative(df, extras=()):
    """One row per pan_id: Primary first, else Comprehensive, in RUNS order (smorf_cartoons.py); a plasma extra
    (excluded everywhere) takes its first run's excluded row, as smorf_cartoons.py --any-set does."""
    o = df["tissue"].map({t: i for i, t in enumerate(RUNS)})
    p = df["orf_set"].map({"primary": 0, "comprehensive": 1}).fillna(2)
    rep = df.assign(_o=o, _p=p)[lambda d: d["orf_set"].isin(["primary", "comprehensive"]) | d["pan_id"].isin(set(extras))]
    rep = rep.sort_values(["pan_id", "_p", "_o"]).drop_duplicates("pan_id").drop(columns=["_o", "_p"])
    return rep.set_index("pan_id", drop=False)


def check_constants(df):
    g = df.groupby("pan_id")
    for c in CONSTANT_COLS:
        n = g[c].nunique(dropna=False)
        if (n > 1).any():
            ex = n[n > 1].index[:5].tolist()
            die(f"{c} differs between runs for {int((n > 1).sum())} pan_ids, e.g. {ex}")
    soft = {}
    for c in SOFT_CONSTANT_COLS:
        n = g[c].nunique(dropna=False)
        soft[c] = int((n > 1).sum())
    if any(soft.values()):
        log(f"  note: per-run disagreement (representative row used): {soft}")


# ── 2. structure from the GTFs ────────────────────────────────────────────────

def read_structures():
    """pan_id -> (set, chrom, strand, [(start1, end1), ...] exons 1-based inclusive, sorted)."""
    out = {}
    for which, fn in (("Reviewed", "reviewed_smorfs.gtf"), ("Unreviewed", "unreviewed_smorfs.gtf")):
        with open(f"{COMB}/{fn}") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if f[2] != "exon":
                    continue
                pan = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
                rec = out.setdefault(pan, [which, f[0], f[6], []])
                rec[3].append((int(f[3]), int(f[4])))
    for rec in out.values():
        rec[3].sort()
    return out


def pep_ids(fn):
    with open(f"{COMB}/{fn}") as fh:
        return {line[1:].split()[0] for line in fh if line.startswith(">")}


def read_fasta(fn):
    """pan_id -> sequence (one record per pan_id)."""
    out, pan, buf = {}, None, []
    with open(f"{COMB}/{fn}") as fh:
        for line in fh:
            if line.startswith(">"):
                if pan:
                    out[pan] = "".join(buf)
                pan, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if pan:
        out[pan] = "".join(buf)
    return out


def extra_structures(extras, df):
    """Structures of the plasma extras, which no per-run GTF has (those hold Comprehensive smORFs only), from
    pan_id_keys.tsv (combine_results.py: BED exon blocks from each run's orf_candidates.bed12). Same shape as
    read_structures; set by blastoff_class, as the GTFs are split."""
    keys = pd.read_csv(f"{COMB}/pan_id_keys.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("pan_id")
    missing = set(extras) - set(keys.index)
    if missing:
        die(f"plasma extras missing from pan_id_keys.tsv: {sorted(missing)[:5]}")
    bc = df.drop_duplicates("pan_id").set_index("pan_id")["blastoff_class"]
    out = {}
    for p in extras:
        k = keys.loc[p]
        ex = sorted((int(a) + 1, int(b)) for a, b in (x.split("-") for x in k["exons"].split(",")))
        out[p] = ["Reviewed" if bc[p] == "sp_identical" else "Unreviewed", k["chrom"], k["strand"], ex]
    return out


CODONS = {a + b + c: aa for (a, b, c), aa in zip(
    ((x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


def genome_nt(structures, pans):
    """pan_id -> ORF nucleotides (stop included), spliced from the genome through its .fai (no pyfaidx in the atlas
    env). Only for the plasma extras, whose sequences are in no .nuc file."""
    fai = {}
    with open(GENOME + ".fai") as fh:
        for line in fh:
            name, length, offset, nbases, nbytes = line.split("\t")[:5]
            fai[name] = (int(length), int(offset), int(nbases), int(nbytes))
    comp = str.maketrans("ACGTN", "TGCAN")
    out = {}
    with open(GENOME, "rb") as g:
        def fetch(chrom, a, b):          # 1-based inclusive
            length, off, nb, nby = fai[chrom]
            s0, e0 = a - 1, b
            pos = off + (s0 // nb) * nby + s0 % nb
            g.seek(pos)
            raw = g.read((e0 - s0) + (e0 - s0) // nb * (nby - nb) + nby)
            return raw.replace(b"\n", b"").replace(b"\r", b"")[:e0 - s0].decode().upper()
        for p in pans:
            _, chrom, strand, ex = structures[p]
            s = "".join(fetch(chrom, a, b) for a, b in ex)
            out[p] = s if strand == "+" else s.translate(comp)[::-1]
    return out


def translate(nt):
    return "".join(CODONS.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))


def score_passes(df):
    """Per pan_id: passes PIF / uniformity / drop-off in at least one run where it is Comprehensive.
    `failed` lists the failing scores ("pif, uniformity, dropoff n/a"); empty = all three pass."""
    d = df[df["orf_set"].isin(["primary", "comprehensive"])]
    toks = d["failed"].fillna("").map(lambda s: {t.strip() for t in s.split(",") if t.strip()})
    out = pd.DataFrame({"pan_id": d["pan_id"],
                        "pif_pass": ~toks.map(lambda t: "pif" in t),
                        "uniformity_pass": ~toks.map(lambda t: "uniformity" in t),
                        "dropoff_pass": ~toks.map(lambda t: "dropoff" in t or "dropoff n/a" in t)})
    return out.groupby("pan_id")[["pif_pass", "uniformity_pass", "dropoff_pass"]].any()


# ── 3. derived tables ─────────────────────────────────────────────────────────

def start_codons(pans):
    sc = pd.read_csv(f"{rp.fig_data('figureS2')}/start_codons.tsv", sep="\t", dtype=str,
                     keep_default_na=False).set_index("pan_id")
    missing = pans - set(sc.index)
    if missing:
        die(f"{len(missing)} pan_ids missing from start_codons.tsv, e.g. {sorted(missing)[:5]}")
    return sc.loc[sorted(pans), ["start_codon", "start_class"]]


def localization(rep):
    dl = pd.read_csv(f"{rp.LOCALIZATION}/deeploc_smorfs.csv", dtype=str, keep_default_na=False)
    dl = dl.set_index("pan_id")
    pans = set(rep.index)
    want = set(rep.index[~rep["plasma_extra"]])      # the plasma extras were never sent to DeepLoc
    if set(dl.index) != want:
        die(f"deeploc_smorfs.csv pan_ids differ from the catalogue "
            f"(+{len(set(dl.index) - want)} / -{len(want - set(dl.index))})")
    dl = dl.reindex(rep.index)
    up = pd.read_csv(f"{rp.LOCALIZATION}/reviewed/reviewed_uniprot_sl.csv", dtype=str,
                     keep_default_na=False).set_index("pan_id")
    up = up[up.index.isin(pans)]
    aa = rep["aa_length"].astype(int)
    p_cols = [f"accurate_p_{c}" for c in COMPARTMENTS]
    loc = pd.DataFrame(index=rep.index)
    loc["deeploc_scored"] = (aa >= DEEPLOC_MIN_AA) & ~rep["plasma_extra"]
    loc["deeploc_localizations"] = dl["accurate_localizations"].where(loc["deeploc_scored"], "").fillna("")
    loc["deeploc_signals"] = dl["accurate_signals"].where(loc["deeploc_scored"], "").fillna("")
    loc["deeploc_membrane"] = dl["accurate_membrane_types"].where(loc["deeploc_scored"], "").fillna("")
    loc["in_deeploc_training"] = dl["in_deeploc_training"].fillna("") == "True"
    for c in p_cols:
        loc[c] = pd.to_numeric(dl[c], errors="coerce").where(loc["deeploc_scored"])
    loc["uniprot_acc"] = up["uniprot_acc"].reindex(loc.index).fillna("")
    loc["uniprot_annotation_score"] = pd.to_numeric(up["annotation_score"], errors="coerce").reindex(loc.index)
    loc["uniprot_sl"] = up["uniprot_subcellular_location"].reindex(loc.index).fillna("")
    use_up = (loc["uniprot_annotation_score"] >= UNIPROT_MIN_SCORE) & (loc["uniprot_sl"] != "")
    up_flags = []
    for pan in loc.index:
        if use_up[pan]:
            r = up.loc[pan]
            up_flags.append(";".join(n for n, c in (("Nucleus", "nucleus"), ("Secreted", "secreted"),
                                                  ("Mitochondrion", "mitochondrion"),
                                                  ("Endoplasmic reticulum", "endoplasmic_reticulum"))
                                     if r[c] == "True"))
        else:
            up_flags.append("")
    loc["uniprot_compartments"] = up_flags
    # summary columns for the main table
    src = np.where(use_up, "UniProt", np.where(loc["deeploc_scored"], "DeepLoc 2.1",
                   np.where(rep["plasma_extra"], "not scored (plasma extra)", "not scored (<40 aa)")))
    loc["localization_source"] = src
    dl_nice = loc["deeploc_localizations"].fillna("").str.replace("|", ";", regex=False).str.replace("_", " ")
    loc["compartments"] = np.where(use_up, loc["uniprot_compartments"], np.where(loc["deeploc_scored"], dl_nice, ""))
    loc["localization"] = np.where(use_up, loc["uniprot_sl"].str.replace(r" \(.*?\)", "", regex=True),
                                   np.where(loc["deeploc_scored"], dl_nice, ""))
    loc["deeploc_prediction"] = dl_nice
    return loc


def bulk_cpm(t, cpm):
    """Main-table bulk columns from tau_scores rows `t` (one per smORF, NaN without expression):
    bulk_cpm_<tissue> = mean CPM per tissue (the 14 tau tissues, then the 9 skeletal muscles that pool to
    'Skeletal muscle'), and bulk_max_cpm = the highest of the 14 (tau.py's floor and tau_driver use those)."""
    names = {}
    for c in cpm:
        raw = c[len("log2CPM_"):]
        names[c] = "bulk_cpm_" + slug(raw[len("muscle_"):] if raw.startswith("muscle_") else BULK_LABEL.get(raw, raw))
    if len(set(names.values())) != len(names):
        die(f"bulk tissue column names collide: {sorted(names.values())}")
    main14 = [f"log2CPM_{x}" for x in TAU_TISSUES]
    if not set(main14) <= set(cpm):
        die(f"tau_scores.tsv lacks {sorted(set(main14) - set(cpm))}")
    lin = (np.power(2.0, t[cpm].astype(float)) - 1).clip(lower=0)   # log2CPM_ = log2(mean CPM + 1) (tau.py)
    out = pd.DataFrame({"bulk_max_cpm": lin[main14].max(axis=1).to_numpy()})
    for c in cpm:
        out[names[c]] = lin[c].to_numpy()
    return out.round(3)


def tau_clusters(tau):
    """Figure 2 panel B clusters (k-means of the tau > 0.9 rows; figure2.py): expr_key -> '3 (Heart)', named by
    the cluster's highest mean log2RPKM over the 14 tissues as in figure2_statistics.md. Returns that map and the
    labels in cluster order (BUILD_INFO.json, for the facet)."""
    cl = pd.read_csv(TAU_CLUSTERS, sep="\t", usecols=["gene_id", "tau_cluster"], dtype={"gene_id": str})
    if cl["gene_id"].duplicated().any():
        die("duplicate gene_ids in figure2_tau_clusters.tsv")
    cl = cl.set_index("gene_id")["tau_cluster"].astype(int)
    missing = cl.index.difference(tau.index)
    if len(missing):
        die(f"{len(missing)} figure2_tau_clusters.tsv rows missing from tau_scores.tsv, e.g. {list(missing[:3])}; "
            "rerun code/figures/figure2.py")
    means = tau.loc[cl.index, [f"log2RPKM_{x}" for x in TAU_TISSUES]].groupby(cl).mean()
    peak = means.idxmax(axis=1).str.replace("log2RPKM_", "", regex=False).map(BULK_LABEL)
    label = {c: f"{c} ({peak[c]})" for c in sorted(peak.index)}
    return cl.map(label), list(label.values())


def expression(rep):
    """Bulk RNA-seq: expression.parquet keyed by expr_key, DESeq long table, main-table columns, and the
    Figure 2 cluster labels."""
    tau = pd.read_csv(TAU_SCORES, sep="\t", index_col="gene_id",
                      dtype={"gene_id": str, "gene_name": str, "host_gene": str, "smorf_type": str,
                             "blastoff_class": str, "comprehensive_in": str, "primary_in": str})
    gen = tau[tau["gene_type"] != "smORF"]
    by_base = dict(zip(gen.index.str.split(".").str[0], gen.index))
    by_name = gen.reset_index().drop_duplicates("gene_name").set_index("gene_name")["gene_id"]
    key = {}
    for pan, r in rep.iterrows():
        if r["set"] == "Unreviewed":
            key[pan] = pan if pan in tau.index else ""
        else:
            k = by_base.get(base_id(r["gene_id"]), "")
            if not k:
                for n in (r["host_gene_name"], r["blastoff_gene"]):
                    if n and n in by_name.index:
                        k = by_name[n]
                        break
            key[pan] = k
    ek = pd.Series(key, name="expr_key")
    log(f"  expression keys: {int((ek != '').sum()):,} of {len(ek):,} smORFs "
        f"({int(((ek != '') & (rep['set'] == 'Reviewed')).sum()):,} Reviewed via their gene)")
    used = sorted(set(ek[ek != ""]))
    cpm = [c for c in tau.columns if c.startswith("log2CPM_")]
    rpkm = [c for c in tau.columns if c.startswith("log2RPKM_")]
    ex = tau.loc[used, ["gene_name", "Tau", "tau_driver", "low_expr"] + cpm + rpkm].reset_index()
    ex = ex.rename(columns={"gene_id": "expr_key"})
    # DESeq2 long table
    frames = []
    for d, label in DESEQ_SETS.items():
        f = pd.read_csv(f"{rp.BULK}/deseq_{d}/results.tsv.gz", sep="\t", dtype={"gene_id": str})
        f = f[f["contrast"].isin(DESEQ_CONTRASTS) & f["gene_id"].isin(used)]
        frames.append(f.assign(dataset=label))
    f = pd.read_csv(f"{rp.BULK}/deseq_tissues/results.tsv.gz", sep="\t", dtype={"gene_id": str})
    frames.append(f[f["contrast"].isin(TISSUE_VS_REST) & f["gene_id"].isin(used)].assign(dataset="Tissue vs other groups"))
    de = pd.concat(frames, ignore_index=True).rename(columns={"gene_id": "expr_key"})
    # the app shows log2FC and padj only; categories keep the parquet small (~2M rows with 11 datasets)
    de = de[["expr_key", "dataset", "contrast", "log2FoldChange", "padj"]]
    de = de.astype({"dataset": "category", "contrast": "category", "log2FoldChange": "float32", "padj": "float32"})
    def sig_in(contrast, thr):
        sig = de[(de["contrast"] == contrast) & (de["padj"] < thr)]
        return sig.groupby("expr_key")["dataset"].agg(lambda s: ";".join(sorted(s)))
    tiers = {"exercise_sig_in": ("Exercise_main", 0.05), "exercise_sig02_in": ("Exercise_main", 0.2),
             "time_sig_in": ("Time_main", 0.05), "sex_sig_in": ("Sex_main", 0.05)}
    # main-table columns
    main = pd.DataFrame(index=rep.index)
    main["_expr_key"] = ek
    main["has_expression"] = ek != ""
    t = tau.reindex(ek.replace("", np.nan))
    main["tau"] = t["Tau"].to_numpy()
    main["tau_driver"] = t["tau_driver"].fillna("").map(lambda v: BULK_LABEL.get(v, v)).to_numpy()
    main["low_expr"] = (t["low_expr"] == True).to_numpy()
    clusters, cluster_labels = tau_clusters(tau)
    main["tau_cluster"] = ek.map(clusters).fillna("")
    log(f"  Figure 2 clusters: {int((main['tau_cluster'] != '').sum()):,} smORFs in {len(cluster_labels)} "
        f"({', '.join(cluster_labels)})")
    for c, v in bulk_cpm(t, cpm).items():
        main[c] = v.to_numpy()
    for col, (contrast, thr) in tiers.items():
        main[col] = ek.map(sig_in(contrast, thr)).fillna("")
    return ex, de, main, cluster_labels


def per_tissue(df):
    t = df[["pan_id", "tissue"] + PER_RUN_SCORE_COLS].copy()
    for c in ["price_p", "ppm", "pif", "uniformity", "dropoff", "cds_median_density_ratio", "cds_median_fdr",
              "psites_unique", "ppm_unique", "unshared_inframe_psites_unique", "unshared_inframe_positions_unique",
              "unique_reads", "unique_rpkm"]:
        t[c] = pd.to_numeric(t[c], errors="coerce")
    t["above_cds_median"] = t["above_cds_median"].map({"True": True, "False": False})
    t["tissue_label"] = t["tissue"].map(RUN_LABEL)
    return t.sort_values(["pan_id", "tissue"], key=lambda s: s.map({r: i for i, r in enumerate(RUNS)})
                         if s.name == "tissue" else s).reset_index(drop=True)


# ── 4. cartoons and profiles ──────────────────────────────────────────────────

def cartoons(rep, structures):
    """Cartoon file per pan_id (bucketed path the app fetches) and its source directory: cartoons/ for the
    Comprehensive smORFs, cartoons_plasma/ for the plasma extras (code/analysis/smorf_cartoons.py --pan)."""
    parts = []
    for d in (f"{COMB}/cartoons", CART_PLASMA):
        if d == CART_PLASMA and not rep["plasma_extra"].any():
            continue
        if not os.path.exists(f"{d}/index.tsv"):
            die(f"{d}/index.tsv missing; run code/analysis/smorf_cartoons.py --pan" if d == CART_PLASMA
                else f"{d}/index.tsv missing")
        parts.append(pd.read_csv(f"{d}/index.tsv", sep="\t", dtype=str, keep_default_na=False).assign(_dir=d))
    idx = pd.concat(parts, ignore_index=True)
    if idx["pan_id"].duplicated().any():
        die("duplicate pan_ids across cartoons/ and cartoons_plasma/ index.tsv")
    idx = idx.set_index("pan_id")
    pans = set(rep.index)
    if set(idx.index) != pans:
        die(f"cartoons/index.tsv pan_ids differ from the catalogue (+{len(set(idx.index) - pans)} / "
            f"-{len(pans - set(idx.index))}); rerun code/analysis/smorf_cartoons.py --comprehensive")
    bad = idx.index[(idx["aa_length"] != rep.loc[idx.index, "aa_length"].astype(str)) |
                    (idx["smorf_type"] != rep.loc[idx.index, "smorf_type"])]
    if len(bad):
        die(f"cartoon index disagrees with the catalogue for {len(bad)} pan_ids, e.g. {bad[:5].tolist()}")
    files = idx["file"].str.replace(r"\.pdf$", ".png", regex=True)
    missing = [f for f, d in zip(files, idx["_dir"]) if not os.path.isfile(f"{d}/{f}")]
    if missing:
        die(f"{len(missing)} cartoon PNGs missing, e.g. {missing[:3]}")
    src = pd.Series([f"{d}/{f}" for f, d in zip(files, idx["_dir"])], index=files.index)
    # The Hub allows 10,000 files per directory: bucket by pan_id prefix (pan_000/ holds pan_000xxx).
    files = pd.Series([f"{p[:7]}/{f}" for p, f in zip(files.index, files)], index=files.index)
    return files.reindex(rep.index), src.reindex(rep.index)


def load_profiles(rep):
    """profiles.npz of the full run, with the plasma extras' npz (cartoons_plasma/) appended: same tissues, flank,
    read set and normalisers, or die."""
    z = dict(np.load(f"{COMB}/cartoons/profiles.npz", allow_pickle=False))
    if not rep["plasma_extra"].any():
        return z
    x = dict(np.load(f"{CART_PLASMA}/profiles.npz", allow_pickle=False))
    for k in ("tissues", "flank", "unique", "n_libraries"):
        if not np.array_equal(z[k], x[k]):
            die(f"cartoons_plasma/profiles.npz {k} differs from cartoons/profiles.npz; rerun both sbatches")
    if not np.allclose(z["cds_tot"], x["cds_tot"]):
        die("cartoons_plasma/profiles.npz CDS P-site totals differ from cartoons/profiles.npz")
    out = dict(z)
    for k in ("pan_id", "chrom", "strand", "n_orf_nt"):
        out[k] = np.concatenate([z[k], x[k]])
    out["counts"] = np.concatenate([z["counts"], x["counts"]], axis=1)
    out["offsets"] = np.concatenate([z["offsets"], z["offsets"][-1] + x["offsets"][1:]])
    return out


def profiles(rep, z):
    """z: profiles.npz loaded once (dict), shared with ribo_signal."""
    pans, tissues = z["pan_id"].astype(str), z["tissues"].astype(str).tolist()
    if tissues != [t for t in ["heart", "muscle", "liver", "brain", "bat", "beige", "wat"]] and set(tissues) != set(RUNS):
        die(f"profiles.npz tissues {tissues} != {RUNS}")
    if set(pans) != set(rep.index):
        die(f"profiles.npz pan_ids differ from the catalogue (+{len(set(pans) - set(rep.index))} / "
            f"-{len(set(rep.index) - set(pans))})")
    counts, off, flank = z["counts"], z["offsets"], int(z["flank"])
    n_orf = z["n_orf_nt"].astype(int)
    assert ((n_orf % 3) == 0).all(), "ORF lengths not multiples of 3"
    for pan, n in zip(pans, n_orf):
        if n != 3 * int(rep.at[pan, "aa_length"]) + 3:
            die(f"{pan}: profile ORF length {n} != 3*aa+3 of the catalogue")
    order = np.argsort(pans)
    cols = {"pan_id": pa.array(pans[order]), "chrom": pa.array(z["chrom"].astype(str)[order]),
            "strand": pa.array(z["strand"].astype(str)[order]),
            "flank": pa.array(np.full(len(pans), flank, np.int32)), "n_orf_nt": pa.array(n_orf[order].astype(np.int32))}
    for ti, t in enumerate(tissues):
        row = counts[ti]
        offs = off[order]
        lens = (off[1:] - off[:-1])[order]
        values = np.concatenate([row[o:o + n] for o, n in zip(offs, lens)]) if len(pans) else np.zeros(0, np.int32)
        new_off = np.concatenate([[0], np.cumsum(lens)]).astype(np.int32)
        cols[f"counts_{t}"] = pa.ListArray.from_arrays(pa.array(new_off), pa.array(values.astype(np.int32)))
    table = pa.table(cols)
    pq.write_table(table, f"{DATA}/profiles.parquet", compression="zstd", row_group_size=256)
    norm = pd.DataFrame({"tissue": tissues, "tissue_label": [RUN_LABEL[t] for t in tissues],
                         "n_libraries": z["n_libraries"].astype(int), "cds_psites": z["cds_tot"].astype(float),
                         "unique_reads_only": bool(z["unique"]), "flank": flank})
    norm.to_csv(f"{DATA}/profile_norm.tsv", sep="\t", index=False)
    return pd.Series(True, index=pans)


def ribo_signal(rep, z, df):
    """Ribo-seq per run, main-table columns (every run, whether or not it called the smORF):

    ribo_psites_<run>  P-sites on the whole ORF (stop included), every read (multimappers too) and frame,
                       libraries pooled: profiles.npz summed over the ORF.
    ribo_rpkm_<run>    those P-sites per kb of ORF per million annotated-CDS P-sites in the run (profiles.npz
                       cds_tot), so runs compare; equals ribo_density.tsv density_all_<run> (checked here).
    ribo_own_psites_<run>, ribo_own_rpkm_<run>
                       the smORF's own signal, ribo_density.tsv psites_own_/density_ (Figure 2 D-J): unique-read
                       in-frame P-sites on nt no annotated CDS reads in its frame, per kb of that sequence per
                       million unique CDS P-sites. A smORF with no own sequence (Reviewed: an annotated CDS; exact
                       TrEMBL matches lie inside one) repeats its whole-ORF values instead of a blank
                       (Figure 2 counts those as 0).
    ribo_max_rpkm, ribo_top_run   highest ribo_rpkm and its run (blank when no P-site anywhere).

    z is None with --no-cartoons: the whole-ORF columns stay blank.
    """
    dens = pd.read_csv(RIBO_DENSITY, sep="\t", index_col="pan_id")
    unrev = set(rep.index[(rep["set"] == "Unreviewed") & ~rep["plasma_extra"]])   # ribo_density.py: Comprehensive
    if set(dens.index) != unrev:
        die(f"ribo_density.tsv pan_ids differ from the Unreviewed smORFs (+{len(set(dens.index) - unrev)} / "
            f"-{len(unrev - set(dens.index))}); rerun code/analysis/ribo_density.py")
    need = [f"{p}{t}" for t in RUNS for p in ("psites_all_", "psites_own_", "density_")]
    if set(need) - set(dens.columns):
        die(f"ribo_density.tsv lacks {sorted(set(need) - set(dens.columns))[:5]}")
    cols = {}
    if z is not None:
        pans, tissues = z["pan_id"].astype(str), z["tissues"].astype(str).tolist()
        off, flank = z["offsets"].astype(np.int64), int(z["flank"])
        n_orf = z["n_orf_nt"].astype(np.int64)
        lens = off[1:] - off[:-1]
        # 5'->3', `flank` nt each side, except that smorf_cartoons.profile_counts clips the low-coordinate flank
        # at 0 (upstream on +, downstream on -): pan_000111 starts 90 nt into scaffold MU069435.1
        up = np.where(z["strand"].astype(str) == "+", lens - flank - n_orf, flank)
        dn = lens - up - n_orf
        if ((up < 0) | (up > flank) | (dn < 0) | (dn > flank)).any():
            die("profiles.npz: a profile is not flank + ORF + flank")
        a = off[:-1] + up
        kb = n_orf / 1000
        for ti, t in enumerate(tissues):
            cs = np.concatenate([[0], np.cumsum(z["counts"][ti], dtype=np.int64)])
            ps = pd.Series(cs[a + n_orf] - cs[a], index=pans)
            bad = ~np.isclose(ps.reindex(dens.index).to_numpy(dtype=float), dens[f"psites_all_{t}"].to_numpy(dtype=float))
            if bad.any():
                die(f"{t}: ribo_density.tsv psites_all disagrees with profiles.npz for {int(bad.sum())} smORFs, e.g. "
                    f"{dens.index[bad][:3].tolist()}; rerun code/analysis/ribo_density.py")
            cols[f"ribo_psites_{t}"] = ps
            cols[f"ribo_rpkm_{t}"] = pd.Series(ps.to_numpy() / (float(z["cds_tot"][ti]) / 1e6) / kb, index=pans)
        log(f"  whole-ORF P-sites agree with ribo_density.tsv for all {len(dens):,} Unreviewed smORFs")
        if any(f"ribo_psites_{t}" not in cols for t in RUNS):
            die(f"profiles.npz tissues {tissues} lack some of {RUNS}")
    no_own = dens["own_nt"] == 0
    has_own = rep.index.isin(dens.index[~no_own])
    # Plasma extras are not in ribo_density.tsv. Their own P-sites are the run's orfs.csv
    # unshared_inframe_psites_unique (equal to psites_own_ for every Comprehensive smORF, checked 2026-11-30) and
    # own_nt = unshared_nt; the density uses ribo_density's per-run unique CDS P-site total, recovered from its rows.
    # Only runs whose catalogue has the ORF have these; elsewhere they stay blank.
    ext = rep.index[rep["plasma_extra"]]
    ext_own = {}
    if len(ext):
        x = df[df["pan_id"].isin(ext)].set_index(["pan_id", "tissue"])
        for t in RUNS:
            m = dens[(dens[f"density_{t}"] > 0) & (dens["own_nt"] > 0)]
            cds_u = float((m[f"psites_own_{t}"] / (m["own_nt"] / 1e3) / m[f"density_{t}"] * 1e6).median())
            ps = pd.Series({p: pd.to_numeric(x.at[(p, t), "unshared_inframe_psites_unique"], errors="coerce")
                            if (p, t) in x.index else np.nan for p in ext}, dtype=float)
            nt = pd.Series({p: pd.to_numeric(x.at[(p, t), "unshared_nt"], errors="coerce")
                            if (p, t) in x.index else np.nan for p in ext}, dtype=float)
            ext_own[t] = (ps, (ps * (1e6 / cds_u) / (nt / 1e3)).where(nt > 0).round(3))
    out = pd.DataFrame(index=rep.index)
    for t in RUNS:
        if cols:
            out[f"ribo_psites_{t}"] = cols[f"ribo_psites_{t}"].reindex(rep.index).astype("Int64")
            out[f"ribo_rpkm_{t}"] = cols[f"ribo_rpkm_{t}"].reindex(rep.index).round(3)
        else:
            out[f"ribo_psites_{t}"] = out[f"ribo_rpkm_{t}"] = np.nan
    for t in RUNS:
        own_ps = dens[f"psites_own_{t}"].reindex(rep.index).astype(float)
        own_rpkm = dens[f"density_{t}"].reindex(rep.index).round(3)
        own_ps = own_ps.where(has_own, out[f"ribo_psites_{t}"].astype(float))
        own_rpkm = own_rpkm.where(has_own, out[f"ribo_rpkm_{t}"].astype(float))
        if len(ext):
            own_ps.loc[ext], own_rpkm.loc[ext] = ext_own[t][0].reindex(ext), ext_own[t][1].reindex(ext)
        out[f"ribo_own_psites_{t}"] = own_ps.astype("Int64")
        out[f"ribo_own_rpkm_{t}"] = own_rpkm
    r = out[[f"ribo_rpkm_{t}" for t in RUNS]].astype(float)
    best = r.fillna(-1).to_numpy().argmax(axis=1)
    out["ribo_max_rpkm"] = r.max(axis=1)
    out["ribo_top_run"] = np.where(out["ribo_max_rpkm"] > 0, [RUN_LABEL[RUNS[i]] for i in best], "")
    log(f"  own sequence: {int(has_own.sum()):,} of {len(dens):,} Unreviewed smORFs; the other "
        f"{int((~has_own).sum()):,} ({int((rep['set'] != 'Unreviewed').sum()):,} Reviewed) repeat the whole-ORF values; "
        f"top run: {out['ribo_top_run'].replace('', 'none').value_counts().to_dict()}")
    return out


def plasma(rep):
    """SEER plasma proteomics (code/atlas/build/seer/, from seer_extract.py): every reported (tier A/B) non-UniProt
    peptide that lies inside a smORF's protein sequence, I and L treated as one residue (MS can't tell them apart).
    Only peptide-inside-smORF links count. One product equals a smORF (SP059 = pan_059419, Gm15725); at Cfhr3 and Gm16332 the peptide also lies in longer ORFs of the same gene (the products are those longer forms). Detection only: no
    abundance or differential abundance is shown (plasma_de.tsv stays in seer/, unused)."""
    pep = pd.read_csv(f"{PLASMA}/plasma_peptides.tsv", sep="\t")
    prod = pd.read_csv(f"{PLASMA}/plasma_products.tsv", sep="\t")
    seqs = rep["aa_seq"].str.replace("I", "L", regex=False)
    hay = "\n".join(seqs)
    recs = []
    for p in pep.itertuples(index=False):
        q = p.peptide.replace("I", "L")
        if q not in hay:
            continue
        for pan, s in seqs[seqs.str.contains(q, regex=False)].items():
            i = s.find(q)
            while i >= 0:
                recs.append({"pan_id": pan, "peptide": p.peptide, "start": i + 1, "end": i + len(q)})
                i = s.find(q, i + 1)
    hits = pd.DataFrame(recs, columns=["pan_id", "peptide", "start", "end"])
    missing = sorted(set(PLASMA_EXPECTED) - set(hits["peptide"]))
    if missing:
        die(f"plasma: peptides known to lie in catalogue smORFs (2026-11-30) no longer match: {missing}")
    hits = hits.merge(pep, on="peptide", how="left").merge(prod.drop(columns="quantified"), on="product_id", how="left")
    hits["n_in_smorf"] = hits.groupby(["pan_id", "product_id"])["peptide"].transform("nunique")
    hits = hits.sort_values(["pan_id", "start"]).reset_index(drop=True)
    g = hits.groupby("pan_id")
    out = pd.DataFrame({"plasma_n_peptides": g["peptide"].nunique(),
                        "plasma_best_tier": g["tier"].min(),     # "A" < "B"
                        "plasma_products": g["product_id"].agg(lambda s: ", ".join(sorted(set(s))))})
    out = out.reindex(rep.index)
    out["plasma_n_peptides"] = out["plasma_n_peptides"].fillna(0).astype(int)
    out[["plasma_best_tier", "plasma_products"]] = out[["plasma_best_tier", "plasma_products"]].fillna("")
    log(f"  {hits['peptide'].nunique()} of {len(pep)} reported peptides lie in {hits['pan_id'].nunique()} smORFs "
        f"(tier A {int((out['plasma_best_tier'] == 'A').sum())}); products {sorted(set(hits['product_id']))}")
    return out, hits


def orbl(rep):
    """Human ORBL (hg38, 116 placental mammals) per smORF: one class and the ORBLv/ORBLq numbers.
    Plasma extras are outside the catalog ORBL scored and stay blank."""
    o = pd.read_csv(ORBL_SCORES, sep="\t", usecols=["pan_id", "scored_mm39", "lifted_hg38", "orblv_hg38", "orblq_hg38"],
                    index_col="pan_id")
    comp = rep.index[~rep["plasma_extra"]]
    if set(o.index) != set(comp):
        die(f"orbl_scores.tsv differs from the catalogue (+{len(set(o.index) - set(comp))} / "
            f"-{len(set(comp) - set(o.index))}); rerun code/conservation/orbl/summarize.py")
    o = o.reindex(rep.index)
    v, q = o["orblv_hg38"], o["orblq_hg38"]
    rules = [(o["scored_mm39"].ne(True), "Not tested (non-AUG start)"), (o["lifted_hg38"].ne(True), "Not lifted to human"),
             (v.isna(), "No intact ORF in human"), (q.isna(), "Intact in human, no ORBLq"),
             (q > ORBLQ_CONSTRAINED, "Constrained in mammals")]
    cls = np.select([m for m, _ in rules], [c for _, c in rules], default="Intact in human, not constrained")
    cls = pd.Series(cls, index=rep.index).where(~rep["plasma_extra"], "")
    for c, n in cls[cls != ""].value_counts().reindex(ORBL_CLASSES).fillna(0).astype(int).items():
        log(f"  {c}: {n:,}")
    return cls, v, q


def table_columns(bulk_cols):
    """smorfs.csv.gz column order: scalar summaries first, then the per-run Ribo-seq and per-tissue bulk blocks."""
    ribo = ([f"ribo_rpkm_{t}" for t in RUNS] + [f"ribo_own_rpkm_{t}" for t in RUNS]
            + [f"ribo_psites_{t}" for t in RUNS] + [f"ribo_own_psites_{t}" for t in RUNS])
    return (["status", "ucsc_url", "host_gene_name", "general_smorf_type", "smorf_type", "aa_length", "start_codon",
             "start_class", "nt_seq", "aa_seq", "set_level", "tau_driver", "set", "gene_id",
             "callers_any", "tissues", "comprehensive_in", "primary_in", "above_cds_median_in",
             "n_tissues", "n_comprehensive", "n_primary", "n_above_cds_median",
             "pif_pass", "uniformity_pass", "dropoff_pass", "ribo_top_run", "ribo_max_rpkm",
             "blastoff_class", "blastoff_acc", "blastoff_gene", "uniprot_url", "diamond_n_species", "diamond_species",
             "diamond_n_untestable", "orbl_human", "orblq_hg38", "orblv_hg38", "shortstop_class", "shortstop_probability", "shortstop_consensus",
             "shortstop_sam_consensus_percentage", "deeploc_prediction", "deeploc_signals", "deeploc_membrane",
             "localization", "localization_source", "compartments", "uniprot_sl", "uniprot_annotation_score",
             "tau", "tau_cluster", "low_expr", "bulk_max_cpm", "exercise_sig_in", "exercise_sig02_in", "time_sig_in",
             "sex_sig_in", "has_expression", "has_cartoon", "has_profile",
             "plasma_n_peptides", "plasma_best_tier", "plasma_products"]
            + ribo + list(bulk_cols)
            + ["chrom", "start", "end", "strand", "locus", "n_exons", "exon_chain", "isoform_group", "is_scaffold",
               "structure_key", "_expr_key", "_cartoon_file", "pan_id"])


def stage_assets(files, sources):
    if os.path.isdir(ASSETS):
        shutil.rmtree(ASSETS)
    os.makedirs(ASSETS)
    for f, src in zip(files, sources):
        os.makedirs(os.path.dirname(f"{ASSETS}/{f}"), exist_ok=True)
        try:
            os.link(src, f"{ASSETS}/{f}")
        except OSError:
            shutil.copyfile(src, f"{ASSETS}/{f}")


# ── display labels ────────────────────────────────────────────────────────────

GENERAL_LABEL = {"Reviewed": "Annotated CDS"}
# UA = no Ensembl exon/UTR/CDS overlap, inside a gene: all 416 lie in introns (414 protein-coding); "Intronic" as in the
# figures
SUBTYPE_LABEL = {"annotated_CDS": "Swiss-Prot", "not_annotated_scaffold": "Scaffold", "UA": "Intronic"}
SHORTSTOP_LABEL = {"sam_secreted": "SAM secreted", "sam_intracellular": "SAM intracellular", "prisms": "PRISMS",
                   "not_scored_non_AUG": "Not scored (near-cognate start)", "not_scored_length": "Not scored (length)"}


def blastoff_label(v):
    """sp_identical -> Swiss-Prot, identical; tr_N_extended -> TrEMBL, N-extended; novel -> No UniProt match."""
    if not v or v == "novel":
        return "No UniProt match"
    db, _, kind = v.partition("_")
    db = {"sp": "Swiss-Prot", "tr": "TrEMBL"}.get(db, db)
    kind = kind.replace("N_", "N-").replace("C_", "C-").replace("_", " ")
    return f"{db}, {kind}"


def readable(d):
    """Internal codes -> the words a reader sees. Raw values stay in orfs.csv and the downloads."""
    d = d.copy()
    d["general_smorf_type"] = d["general_smorf_type"].replace(GENERAL_LABEL)
    d["smorf_type"] = d["smorf_type"].replace(SUBTYPE_LABEL)
    d["shortstop_class"] = d["shortstop_class"].replace(SHORTSTOP_LABEL)
    d["blastoff_class"] = d["blastoff_class"].fillna("").map(blastoff_label)
    d["diamond_species"] = d["diamond_species"].fillna("").str.replace(",", ", ", regex=False)
    for c in ["tissues", "comprehensive_in", "primary_in", "above_cds_median_in"]:
        d[c] = d[c].fillna("").map(lambda s: ", ".join(RUN_LABEL.get(t, t) for t in s.split(",") if t))
    d["callers_any"] = d["callers_any"].fillna("").str.replace(";", ", ", regex=False)
    d["deeploc_prediction"] = d["deeploc_prediction"].fillna("").str.replace(";", ", ", regex=False)
    return d


# ── main ──────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-cartoons", action="store_true", help="skip cartoons/profiles (dev, before the sbatch)")
    ap.add_argument("--strict-mtime", action="store_true")
    a = ap.parse_args()
    os.makedirs(f"{DATA}/downloads", exist_ok=True)
    t0 = time.time()

    log("catalogue")
    extras = plasma_extra_pans(f"{COMB}/orfs.csv", f"{PLASMA}/plasma_peptides.tsv") if PLASMA_EXTRAS else []
    df = read_catalogue(extras)
    check_constants(df)
    rep = representative(df, extras)
    rep["plasma_extra"] = rep.index.isin(extras)
    comp = set(rep.index[~rep["plasma_extra"]])
    log(f"  {len(df):,} ORF x run rows, {len(comp):,} Comprehensive smORFs + {len(extras)} plasma extras "
        f"(excluded in every run, hold a plasma peptide)")
    if set(extras) - set(rep.index):
        die(f"plasma extras without catalogue rows: {sorted(set(extras) - set(rep.index))}")

    structures = read_structures()
    pans = set(rep.index)
    if set(structures) != comp:
        die(f"GTF transcripts differ from the catalogue (+{len(set(structures) - comp)} / -{len(comp - set(structures))})")
    structures.update(extra_structures(extras, df))
    pep = pep_ids("reviewed_smorfs.pep") | pep_ids("unreviewed_smorfs.pep")
    if pep != comp:
        die("pep headers differ from the catalogue")
    rep["set"] = [structures[p][0] for p in rep.index]
    claimed = np.where(rep["blastoff_class"] == "sp_identical", "Reviewed", "Unreviewed")
    if (rep["set"] != claimed).any():
        die("Reviewed/Unreviewed by GTF disagrees with blastoff_class == sp_identical")
    n_rev = int((rep["set"] == "Reviewed").sum())
    log(f"  Reviewed {n_rev:,}, Unreviewed {len(rep) - n_rev:,}")
    ens = (df[df["gene_id"].str.startswith("ENSMUSG", na=False)].groupby("pan_id")["gene_id"].first())
    rep["catalogue_gene_id"] = rep["gene_id"]
    rep["gene_id"] = rep.index.map(ens).fillna("")
    log(f"  Ensembl gene id for {int((rep['gene_id'] != '').sum()):,} smORFs (rest are novel loci)")

    # scalar columns
    for c in ["start", "end", "aa_length"]:
        rep[c] = rep[c].astype(int)
    rep["locus"] = ("mm39 " + rep["chrom"] + ":" + (rep["start"] + 1).map("{:,}".format) + "-"
                    + rep["end"].map("{:,}".format) + " (" + rep["strand"] + ")")
    chains = {p: ",".join(f"{s}-{e}" for s, e in structures[p][3]) for p in rep.index}
    rep["exon_chain"] = rep.index.map(chains)
    rep["n_exons"] = [len(structures[p][3]) for p in rep.index]
    rep["structure_key"] = [hashlib.sha1(f"{structures[p][1]}:{structures[p][2]}:{chains[p]}".encode()).hexdigest()[:12]
                            for p in rep.index]
    rep["is_scaffold"] = ~rep["chrom"].str.startswith("chr")
    for c in ["tissues", "comprehensive_in", "primary_in", "above_cds_median_in"]:
        rep["n_" + c.replace("_in", "")] = rep[c].map(lambda s: len([x for x in s.split(",") if x]))
    rep["ucsc_url"] = [UCSC.format(chrom=r.chrom, s=max(1, r.start + 1 - UCSC_PAD), e=r.end + UCSC_PAD)
                       for r in rep.itertuples()]
    rep["uniprot_url"] = np.where(rep["blastoff_acc"] != "", "https://www.uniprot.org/uniprotkb/" + rep["blastoff_acc"] + "/entry", "")
    callers = df.groupby("pan_id")["callers"].agg(lambda s: ";".join(sorted({c for v in s for c in v.split("+") if c})))
    rep["callers_any"] = rep.index.map(callers)
    for c in ["shortstop_probability", "diamond_n_species", "diamond_n_untestable", "shortstop_sam_consensus_percentage"]:
        rep[c] = pd.to_numeric(rep[c], errors="coerce")
    rep["shortstop_consensus"] = rep["shortstop_sam_consensus"].map(
        lambda v: {"SAM-Consensus-100": "SAM consensus 100%", "SAM-Consensus-90": "SAM consensus 90-99%",
                   "none": "No SAM consensus"}.get(v, ""))
    rep["set_level"] = np.where(rep["plasma_extra"], "Excluded",
                                np.where(rep["n_primary"] > 0, "Primary", "Comprehensive"))
    rep["status"] = np.where(rep["plasma_extra"], "Excluded, plasma peptide",
                             np.where(rep["set"] == "Reviewed", "Reviewed",
                                      np.where(rep["n_primary"] > 0, "Unreviewed, Primary", "Unreviewed, Comprehensive")))
    nuc = read_fasta("reviewed_smorfs.nuc") | read_fasta("unreviewed_smorfs.nuc")
    if extras:
        gnt = genome_nt(structures, extras)
        bad = [p for p in extras if translate(gnt[p]) != rep.at[p, "aa_seq"].rstrip("*") + "*"]
        if bad:
            die(f"genome sequence of plasma extras does not translate to aa_seq (+ stop): {bad[:5]}")
        nuc.update(gnt)
    rep["nt_seq"] = rep.index.map(nuc)
    if rep["nt_seq"].isna().any():
        die("pan_ids missing from the .nuc files")
    sp = score_passes(df).reindex(rep.index).fillna(False)
    for c in sp.columns:
        rep[c] = sp[c].astype(bool)

    log("start codons")
    sc = start_codons(comp)
    rep["start_codon"], rep["start_class"] = sc["start_codon"].reindex(rep.index), sc["start_class"].reindex(rep.index)
    near = {"CTG", "GTG", "TTG", "AAG", "ACG", "AGG", "ATA", "ATC", "ATT"}     # figureS2.py NEAR_SET
    for p in extras:
        c = rep.at[p, "nt_seq"][:3]
        rep.at[p, "start_codon"] = c.replace("T", "U")
        rep.at[p, "start_class"] = "AUG" if c == "ATG" else "near-cognate" if c in near else "other"

    log("ORBL, human (116 mammals)")
    rep["orbl_human"], rep["orblv_hg38"], rep["orblq_hg38"] = orbl(rep)

    log("localization")
    loc = localization(rep)
    for c in ["localization", "localization_source", "compartments", "deeploc_prediction", "deeploc_signals",
              "deeploc_membrane", "uniprot_sl", "uniprot_annotation_score"]:
        rep[c] = loc[c]
    loc.reset_index().to_parquet(f"{DATA}/localization.parquet", index=False, compression="zstd")

    log("bulk RNA-seq")
    ex, de, main, cluster_labels = expression(rep)
    for c in main.columns:
        rep[c] = main[c]
    bulk_cols = [c for c in main.columns if c.startswith("bulk_cpm_")]
    ex.to_parquet(f"{DATA}/expression.parquet", index=False, compression="zstd")
    de.to_parquet(f"{DATA}/deseq.parquet", index=False, compression="zstd")
    log(f"  expression {len(ex):,} keys, deseq {len(de):,} rows")

    log("per-tissue scores")
    pt = per_tissue(df)
    pt.to_parquet(f"{DATA}/per_tissue_scores.parquet", index=False, compression="zstd")   # the app reads this
    pt.to_csv(f"{DATA}/per_tissue_scores.csv.gz", index=False, compression="gzip")       # the download

    z = None
    if a.no_cartoons:
        log("cartoons/profiles skipped (--no-cartoons)")
        rep["_cartoon_file"], rep["has_cartoon"], rep["has_profile"] = "", False, False
        for f in ("profiles.parquet", "profile_norm.tsv"):
            if os.path.exists(f"{DATA}/{f}"):
                os.remove(f"{DATA}/{f}")
    else:
        log("cartoons")
        files, sources = cartoons(rep, structures)
        rep["_cartoon_file"] = files
        rep["has_cartoon"] = True
        stage_assets(files, sources)
        log(f"  staged {len(files):,} PNGs in {ASSETS}")
        log("profiles")
        z = load_profiles(rep)          # read once: profiles + ribo_signal
        has = profiles(rep, z)
        rep["has_profile"] = has.reindex(rep.index).fillna(False).astype(bool)
        sz = os.path.getsize(f"{DATA}/profiles.parquet") / 1e6
        log(f"  profiles.parquet {sz:.1f} MB")
        if sz > 120:
            die("profiles.parquet > 120 MB: upload it to the dataset (atlas/profiles.parquet) instead of shipping it")

    log("Ribo-seq per run")
    ribo = ribo_signal(rep, z, df)
    for c in ribo.columns:
        rep[c] = ribo[c]
    del z

    log("plasma proteomics (SEER)")
    pl, pl_hits = plasma(rep)
    for c in pl.columns:
        rep[c] = pl[c]
    pl_hits.to_parquet(f"{DATA}/plasma.parquet", index=False, compression="zstd")
    if os.path.exists(f"{DATA}/plasma_de.parquet"):     # SEER quantification no longer shown (2026-12-08)
        os.remove(f"{DATA}/plasma_de.parquet")

    log("downloads")
    for ext in ("gtf", "pep", "nuc"):
        with gzip.open(f"{DATA}/downloads/smorfs.{ext}.gz", "wb") as out:
            for which in ("reviewed", "unreviewed"):
                with open(f"{COMB}/{which}_smorfs.{ext}", "rb") as fh:
                    if ext == "gtf":      # column 2 (source) = the generic catalogue name, whatever the per-run files say
                        for line in fh:
                            f = line.split(b"\t", 2)
                            out.write(f[0] + b"\t" + GTF_SOURCE.encode() + b"\t" + f[2] if len(f) == 3 else line)
                    else:
                        shutil.copyfileobj(fh, out)
    # The downloads are the catalog (Comprehensive smORFs only); the plasma extras are atlas rows, not catalog.

    write_atlas_bed(f"{DATA}/downloads/smorfs.bed.gz", f"{DATA}/downloads/smorfs.gtf.gz", f"{COMB}/pan_id_keys.tsv")

    # main table: scalar cells only, in a readable order
    cols = table_columns(bulk_cols)
    out = rep[cols].reset_index(drop=True).sort_values("pan_id")
    out = readable(out)
    out.to_csv(f"{DATA}/smorfs.csv.gz", index=False, compression="gzip")

    # provenance and staleness
    src = {"orfs.csv": f"{COMB}/orfs.csv", "start_codons.tsv": f"{rp.fig_data('figureS2')}/start_codons.tsv",
           "deeploc_smorfs.csv": f"{rp.LOCALIZATION}/deeploc_smorfs.csv",
           "reviewed_uniprot_sl.csv": f"{rp.LOCALIZATION}/reviewed/reviewed_uniprot_sl.csv",
           "tau_scores.tsv": TAU_SCORES, "figure2_tau_clusters.tsv": TAU_CLUSTERS, "ribo_density.tsv": RIBO_DENSITY,
           "cartoons/index.tsv": f"{COMB}/cartoons/index.tsv", "cartoons/profiles.npz": f"{COMB}/cartoons/profiles.npz",
           "plasma_peptides.tsv": f"{PLASMA}/plasma_peptides.tsv", "orbl_scores.tsv": ORBL_SCORES,
           "cartoons_plasma/index.tsv": f"{CART_PLASMA}/index.tsv"}
    mt = {k: (time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(p))) if os.path.exists(p) else None)
          for k, p in src.items()}
    ref = os.path.getmtime(src["orfs.csv"])
    stale = [k for k, p in src.items() if k not in ("orfs.csv", "plasma_peptides.tsv") and os.path.exists(p)
             and os.path.getmtime(p) < ref
             and not (a.no_cartoons and k.startswith("cartoons/"))]
    if stale:
        msg = f"derived inputs older than orfs.csv ({mt['orfs.csv']}): {stale} (pan_id sets agree, values may be stale)"
        if a.strict_mtime:
            die(msg)
        log("  WARNING " + msg)
    info = {"built": time.strftime("%Y-%m-%d %H:%M"), "n_smorfs": len(out), "n_reviewed": n_rev,
            "n_plasma_extras": len(extras), "plasma_extras": extras,
            "n_primary_any": int((out["n_primary"] > 0).sum()), "runs": RUNS,
            "tau_clusters": cluster_labels,   # atlas_config.py orders the Figure 2 cluster facet by this
            "source_mtimes": mt, "no_cartoons": a.no_cartoons, "stale_inputs": stale}
    with open(f"{DATA}/BUILD_INFO.json", "w") as fh:
        json.dump(info, fh, indent=1)
    for f in sorted(glob.glob(f"{DATA}/*") + glob.glob(f"{DATA}/downloads/*")):
        if os.path.isfile(f):
            log(f"  {os.path.getsize(f) / 1e6:8.1f} MB  {os.path.relpath(f, ATLAS)}")
    log(f"done in {time.time() - t0:.0f} s: {len(out):,} smORFs")


if __name__ == "__main__":
    main()
