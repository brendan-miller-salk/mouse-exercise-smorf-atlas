"""Mouse Exercise smORF Atlas: everything dataset-specific lives here.

app.py (the generic engine from atlas_template/) reads these names. Data files are
built by build/build_atlas_data.py from ../all_tissues_combined/ and friends; never
edit data/ by hand. Do not import streamlit at module level.
"""
import functools
import html
import json
import os
import re
from urllib.parse import quote

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = ["heart", "liver", "muscle", "brain", "kidney", "lung", "beige", "wat", "bat"]
RUN_LABEL = {"heart": "Heart", "liver": "Liver", "muscle": "Skeletal muscle", "brain": "Brain",
             "kidney": "Kidney", "lung": "Lung", "beige": "Beige adipocytes", "wat": "White adipocytes",
             "bat": "Brown adipocytes"}
LIST_COLS = ["tissues", "comprehensive_in", "primary_in", "above_cds_median_in", "compartments",
             "exercise_sig_in", "exercise_sig02_in", "time_sig_in", "sex_sig_in", "callers_any",
             "diamond_species", "deeploc_prediction"]

# Bulk RNA-seq tissue names, one spelling everywhere (tau table columns, DESeq2 datasets and contrasts).
BULK_NAME = {"Cortex": "Cortex", "Cerebel": "Cerebellum", "Hypothal": "Hypothalamus", "Pituitary": "Pituitary",
             "Adrenal": "Adrenal", "Heart": "Heart", "Lung": "Lung", "Liver": "Liver", "Kidney": "Kidney",
             "BrownAdip": "Brown adipose", "epididWAT": "Epididymal WAT", "inguinWAT": "Inguinal WAT",
             "Muscle": "Skeletal muscle", "Tendon": "Tendon", "Quad": "Quadriceps", "Kid": "Kidney",
             "Brain": "Brain", "Adipose": "Adipose"}


def bulk_name(raw):
    raw = str(raw)
    if raw.startswith("muscle_"):
        return raw[len("muscle_"):]
    return BULK_NAME.get(raw, raw)


def slug(label):
    """'Epididymal WAT' -> 'epididymal_wat', as build_atlas_data.slug names the bulk_cpm_ columns."""
    return re.sub(r"[^a-z0-9]+", "_", str(label).lower()).strip("_")


def _build_info():
    try:
        with open(os.path.join(HERE, "data", "BUILD_INFO.json")) as fh:
            return json.load(fh)
    except Exception:
        return {}


# ─────────────────────────────────────────────────────────────────────────────
# 1. Identity
# ─────────────────────────────────────────────────────────────────────────────
APP_TITLE = "Mouse Exercise smORF Atlas"
PAGE_ICON = "🐭"
SUBTITLE_LINES = ["Small ORFs translated in mouse heart, liver, skeletal muscle, brain, kidney and lung, and in "
                  "cultured beige, white and brown adipocytes. Ribo-seq, GRCm39 (mm39), Ensembl 110."]
ITEM_NOUN = ("smORF", "smORFs")
REPO_URL = None

# Flat, high-contrast theme: neutral gray page, white surfaces, one navy
# accent (Reviewed, links) and one slate gray (Unreviewed). Keep .streamlit/config.toml in step.
COLORS = {"a": "#1f3a5f", "b": "#6b7280", "bg": "#f3f4f6", "bg_alt": "#e5e7eb", "input": "#ffffff",
          "card": "#ffffff", "text": "#111827", "muted": "#4b5563", "line": "#d1d5db", "line_dark": "#9ca3af"}

# ─────────────────────────────────────────────────────────────────────────────
# 2. Data
# ─────────────────────────────────────────────────────────────────────────────
DATA_FILE = "data/smorfs.csv.gz"
EXTRA_DATA_FILES = ["data/per_tissue_scores.parquet", "data/expression.parquet", "data/deseq.parquet",
                    "data/localization.parquet", "data/plasma.parquet"]
ID_COLUMN = "pan_id"
TITLE_COLUMN = "host_gene_name"
SUBTITLE_COLUMN = "locus"
SEQUENCE_COLUMN = "aa_seq"
HASH_ENTRY_IDS = False
HF_SPACE_REPO = "brmiller/mouse-exercise-smorf-atlas"
# Entry links go through the Space page, so a signed-in visitor of a private Space gets in too.
ENTRY_URL = f"https://huggingface.co/spaces/{HF_SPACE_REPO}"


def prepare(df: pd.DataFrame) -> pd.DataFrame:
    """Only dtypes and the entry link: every derived column is made by build/build_atlas_data.py."""
    # pandas >= 3 reads text as the "str" dtype and keeps NaN through astype(str): fill first.
    for c in df.columns:
        if df[c].dtype == object or pd.api.types.is_string_dtype(df[c]):
            df[c] = df[c].fillna("").astype(str)
    for c in LIST_COLS + ["_cartoon_file"]:
        if c in df.columns:
            df[c] = df[c].fillna("").astype(str).replace({"nan": "", "None": ""})
    for c in ["has_expression", "has_cartoon", "has_profile", "is_scaffold", "low_expr",
              "pif_pass", "uniformity_pass", "dropoff_pass"]:
        df[c] = df[c].astype(bool)
    gene = df["host_gene_name"].fillna("").astype(str).replace({"nan": "", "None": ""})
    df["host_gene_name"] = gene
    shown = gene.where(gene != "", df["pan_id"].astype(str))
    df["entry_link"] = [f"{ENTRY_URL}?id={p}&g={quote(g, safe='.-_')}" for p, g in zip(df["pan_id"], shown)]
    # Status marker as in the brain atlas: 🔵 Reviewed, 🟠 Unreviewed (display only; facets use `set`)
    df["status"] = np.where(df["set"] == "Reviewed", "🔵 ", "🟠 ") + df["status"].astype(str)
    # Score as text so smORFs without one show a blank cell (a missing number would print "None")
    sc = pd.to_numeric(df["uniprot_annotation_score"], errors="coerce")
    df["uniprot_score_shown"] = [("" if pd.isna(v) else str(int(v))) for v in sc]
    return df


SPLIT = {
    "column": "set", "a_value": "Reviewed", "a_label": "Reviewed", "b_label": "Unreviewed",
    "a_dot": "", "b_dot": "", "column_label": "Set",
    "table_column": False,     # the Status column says it
}

# ─────────────────────────────────────────────────────────────────────────────
# 3. Header counts (one line under the title, recomputed on the filtered view)
# ─────────────────────────────────────────────────────────────────────────────
METRICS = [
    {"label": "smORFs", "value": lambda d: len(d)},
    {"label": "Reviewed", "value": lambda d: int((d["set"] == "Reviewed").sum())},
    {"label": "Unreviewed", "value": lambda d: int((d["set"] == "Unreviewed").sum())},
    {"label": "in the Primary set", "value": lambda d: int((d["n_primary"] > 0).sum())},
    {"label": "above the CDS median", "value": lambda d: int((d["n_above_cds_median"] > 0).sum())},
]

# The 24 smORFs excluded in every tissue that hold a plasma peptide (build PLASMA_EXTRAS) are rows of the
# atlas but outside the catalog: no count includes them, and the table shows them only while the Plasma
# peptide filter or the Reviewed status option "Excluded, plasma peptide" is ticked, or a search finds them.
HIDDEN_ROWS = lambda d: d["set_level"] == "Excluded"
HIDDEN_REVEALED_BY = ("plasma", "status")

# ─────────────────────────────────────────────────────────────────────────────
# 4. Search and example views
# ─────────────────────────────────────────────────────────────────────────────
SEARCH_COLUMNS = ["pan_id", "host_gene_name", "gene_id", "blastoff_acc", "blastoff_gene", "aa_seq", "nt_seq",
                  "structure_key", "locus"]
SEARCH_PLACEHOLDER = "Gene (Eloc), Entry (pan_000650), UniProt accession, or a peptide or nucleotide sequence"
PRESETS = [
    ("Primary in every tissue", lambda d: d["n_primary"] == d["n_primary"].max()),
    ("Above CDS median", lambda d: d["n_above_cds_median"] > 0),
    ("lncRNA smORFs", lambda d: d["smorf_type"] == "lncRNA"),
    ("Exercise-responsive", lambda d: d["exercise_sig_in"] != ""),
    ("Secreted (ShortStop)", lambda d: d["shortstop_class"] == "SAM secreted"),
]
BASELINE_CAPTION = None

# ─────────────────────────────────────────────────────────────────────────────
# 5. Sidebar facets
# ─────────────────────────────────────────────────────────────────────────────
# smORF types grouped as in the paper (the workflow's docs/methods.md).
SMORF_GROUPS = {
    "Upstream": ["uORF", "uoORF", "uaORF", "uaoORF", "udORF"],
    "Downstream": ["dORF", "doORF", "daORF", "daoORF"],
    "Internal": ["iORF", "riORF"],
    "Isoform": ["N-Iso", "C-Iso", "NC-Iso", "Ins-Iso", "Del-Iso", "Trunc-Iso"],
    "Non-coding": ["lncRNA", "intergenic", "psORF", "aORF", "eORF", "Intronic", "Scaffold"],
    "TrEMBL": ["TrEMBL"],
    "Annotated CDS": ["Swiss-Prot"],
}
SMORF_SUBTYPE_LABEL = {
    "uORF": "uORF (5′ UTR)", "uoORF": "uoORF (overlaps CDS start)", "dORF": "dORF (3′ UTR)",
    "doORF": "doORF (overlaps CDS end)", "iORF": "iORF (in CDS, other frame)", "riORF": "riORF (retained intron)",
    "N-Iso": "N-Iso (N-terminal isoform)", "C-Iso": "C-Iso (C-terminal isoform)", "NC-Iso": "NC-Iso (both ends differ)",
    "Ins-Iso": "Ins-Iso (insertion)", "Del-Iso": "Del-Iso (deletion)", "Trunc-Iso": "Trunc-Iso (truncation)",
    "psORF": "psORF (pseudogene)", "aORF": "aORF (antisense)", "TrEMBL": "TrEMBL (exact match)",
    "Swiss-Prot": "Swiss-Prot (exact match)",
}
SMORF_GROUP_ORDER = list(SMORF_GROUPS)
SMORF_SUBTYPE_ORDER = [t for g in SMORF_GROUP_ORDER for t in SMORF_GROUPS[g]]
BULK_TISSUES = ["Cortex", "Cerebellum", "Hypothalamus", "Pituitary", "Heart", "Skeletal muscle", "Tendon",
                "Liver", "Kidney", "Lung", "Adrenal", "Brown adipose", "Inguinal WAT", "Epididymal WAT"]
DE_DATASETS = ["Quadriceps", "Heart", "Liver", "Kidney", "Lung", "Cortex", "Cerebellum", "Hypothalamus",
               "Brown adipose", "Inguinal WAT", "Epididymal WAT"]
MUSCLES = ["Biceps femoris", "Diaphragm", "EDL", "Gastrocnemius", "Quadriceps", "Semimembranosus", "Semitendinosus",
           "Soleus", "Tibialis anterior"]     # pooled into "Skeletal muscle" for tau
BULK_CPM_COLS = {f"bulk_cpm_{slug(t)}": t for t in BULK_TISSUES + MUSCLES}
# Per-run Ribo-seq blocks (build_atlas_data.ribo_signal): column prefix, label after the tissue, format, description.
# One description per block, so "Explain the columns" lists each block once.
RIBO_BLOCKS = [
    ("ribo_rpkm_", "RPKM", "%.2f",
     "Ribo-seq RPKM: P-sites on the whole ORF per kb per million annotated-CDS P-sites in that tissue (every read "
     "and frame, libraries pooled), so tissues compare. For smORFs that overlap an annotated CDS, mostly the host's signal."),
    ("ribo_own_rpkm_", "own RPKM", "%.2f",
     "Own-sequence Ribo-seq density, the Figure 2 measure: in-frame P-sites from uniquely mapped reads on the "
     "nucleotides no annotated CDS reads in the smORF's frame, per kb of that sequence per million unique "
     "annotated-CDS P-sites. Reviewed smORFs (annotated CDSs) and exact TrEMBL matches have no such sequence: "
     "theirs repeats the whole-ORF RPKM."),
    ("ribo_psites_", "P-sites", "%d",
     "Ribo-seq P-sites on the whole ORF in that tissue, stop codon included (every read and frame, libraries pooled)."),
    ("ribo_own_psites_", "own P-sites", "%d",
     "In-frame P-sites from uniquely mapped reads on the smORF's own sequence (see own RPKM); Reviewed smORFs and "
     "exact TrEMBL matches repeat the whole-ORF P-sites."),
]
RIBO_COLS = {p: [f"{p}{r}" for r in RUNS] for p, _, _, _ in RIBO_BLOCKS}
TAU_CLUSTERS = _build_info().get("tau_clusters") or None    # "1 (Cortex)", ... in cluster order

def _plasma_tier(d, tiers):
    """smORFs holding a SEER plasma peptide of these tiers; all False on a build from before plasma.parquet."""
    if "plasma_best_tier" not in d.columns:
        return pd.Series(False, index=d.index)
    return d["plasma_best_tier"].isin(tiers)


FACETS = [
    {"key": "status", "kind": "flags", "label": "Reviewed status",
     "help": "Reviewed: identical to a Swiss-Prot entry. Unreviewed Comprehensive: called by RiboCode, or PRICE "
             "at FDR 0.1, and passes the evidence filters in at least one tissue; TrEMBL matches included. "
             "Unreviewed Primary: "
             "the subset that also passes the PIF, uniformity and drop-off thresholds fitted on that tissue's "
             "annotated CDSs. Excluded, plasma peptide: called, but without enough Ribo-seq signal on its own sequence in "
             "any tissue (mostly pseudogene ORFs); outside the catalog and its counts, shown only because a "
             "plasma peptide lies in it.",
     "options": [("Reviewed (Swiss-Prot)", lambda d: d["set"] == "Reviewed"),
                 ("Unreviewed, Comprehensive set", lambda d: (d["set"] == "Unreviewed") & (d["set_level"] != "Excluded")),
                 ("Unreviewed, Primary set", lambda d: (d["set"] == "Unreviewed") & (d["n_primary"] > 0)),
                 ("Excluded, plasma peptide", lambda d: d["set_level"] == "Excluded")]},
    {"key": "gtype", "kind": "checkbox", "label": "Type", "column": "general_smorf_type",
     "section": "smORF Type", "order": SMORF_GROUP_ORDER,
     "help": "Position relative to the host transcript. Tick a subtype below to refine."},
    {"key": "stype", "kind": "checkbox", "label": "Subtype", "column": "smorf_type", "section": "smORF Type",
     "order": SMORF_SUBTYPE_ORDER, "labels": SMORF_SUBTYPE_LABEL,
     "help": "Listed under their type, in the same order. Isoforms are relabelled from the UniProt match."},
    {"key": "tau", "kind": "range", "label": "Tissue specificity (tau)", "column": "tau", "step": 0.01,
     "keep_missing": True, "section": "Tissue Enrichment",
     "help": "Tau over the bulk RNA-seq tissues: 0 = expressed everywhere, 1 = one tissue only. Reviewed smORFs use "
             "their gene. smORFs without a value are kept."},
    {"key": "taud", "kind": "checkbox", "label": "Highest tissue", "column": "tau_driver",
     "section": "Tissue Enrichment", "order": BULK_TISSUES},
    {"key": "tclu", "kind": "checkbox", "label": "Figure 2 cluster", "column": "tau_cluster",
     "section": "Tissue Enrichment", "order": TAU_CLUSTERS,
     "help": "k-means clusters of the tissue-specific (tau > 0.9) bulk RNA-seq rows in Figure 2B, named by the "
             "cluster's highest tissue. Reviewed smORFs use their gene."},
    {"key": "quality", "kind": "flags", "label": "Translation scores", "section": "Ribo-seq Quality",
     "help": "Passed in at least one tissue where the smORF is Comprehensive. Thresholds are fitted per tissue "
             "on annotated CDSs (Figure 1A).",
     "options": [("PIF (in-frame P-sites)", lambda d: d["pif_pass"]),
                 ("Uniformity (codons in frame)", lambda d: d["uniformity_pass"]),
                 ("Drop-off after the stop", lambda d: d["dropoff_pass"])]},
    {"key": "above", "kind": "flags", "label": "Density", "section": "Ribo-seq Quality",
     "options": [("Above the CDS median", lambda d: d["n_above_cds_median"] > 0)],
     "help": "In-frame unique-read P-site density significantly above the tissue's median annotated CDS (BH FDR 0.05)."},
    {"key": "rtop", "kind": "checkbox", "label": "Top Ribo-seq tissue", "column": "ribo_top_run",
     "section": "Ribo-seq Signal", "order": [RUN_LABEL[r] for r in RUNS],
     "help": "Tissue with the highest Ribo-seq RPKM over the whole ORF; every tissue is counted, whether or not it "
             "called the smORF. Per-tissue values: the Ribo-seq column views."},
    {"key": "ss", "kind": "checkbox", "label": "ShortStop class", "column": "shortstop_class", "section": "ShortStop Label",
     "order": ["SAM secreted", "SAM intracellular", "PRISMS", "Not scored (near-cognate start)", "Not scored (length)"],
     "help": "ShortStop (human-trained): SAM = Swiss-Prot-like microprotein, secreted or intracellular; PRISMS = "
             "below the SAM call. Near-cognate starts and out-of-range lengths are not scored."},
    {"key": "ssc", "kind": "checkbox", "label": "SAM consensus", "column": "shortstop_consensus", "section": "ShortStop Label",
     "order": ["SAM consensus 100%", "SAM consensus 90-99%", "No SAM consensus"],
     "help": "Share of ShortStop models that agree on the SAM call."},
    {"key": "ssp", "kind": "range", "label": "ShortStop probability", "column": "shortstop_probability", "step": 0.01,
     "section": "ShortStop Label", "keep_missing": True},
    {"key": "sclass", "kind": "checkbox", "label": "Start codon class", "column": "start_class", "section": "Start Codon",
     "order": ["AUG", "near-cognate"],
     "help": "AUG, or a near-cognate start (CUG, GUG, ACG, ...). The sequence keeps the literal first residue."},
    {"key": "scodon", "kind": "checkbox", "label": "Start codon", "column": "start_codon", "section": "Start Codon"},
    {"key": "de", "kind": "flags", "label": "Bulk RNA-seq (DESeq2)", "section": "Differential Expression",
     "help": "Main effects per bulk dataset (11 tissues: quadriceps, heart, liver, kidney, lung, three brain regions, three adipose depots). "
             "Exercise: running wheel vs sedentary; Time: ZT16 vs ZT4; Sex: male vs female. Reviewed smORFs use their gene.",
     "options": [("Exercise, FDR < 0.05", lambda d: d["exercise_sig_in"] != ""),
                 ("Exercise, FDR < 0.2", lambda d: d["exercise_sig02_in"] != ""),
                 ("Time of day, FDR < 0.05", lambda d: d["time_sig_in"] != ""),
                 ("Sex, FDR < 0.05", lambda d: d["sex_sig_in"] != "")]},
    {"key": "dedata", "kind": "checkbox", "label": "Exercise DE dataset", "column": "exercise_sig_in", "sep": ";",
     "section": "Differential Expression", "order": DE_DATASETS},
    {"key": "plasma", "kind": "flags", "label": "Plasma peptide", "section": "Plasma Proteomics",
     "help": "A peptide found in mouse plasma (Seer nanoparticle enrichment, DIA mass spectrometry; not in UniProt) "
             "lies inside the smORF's protein sequence, I and L treated as equal. Tier A is the stronger evidence.",
     "options": [("Tier A peptide", lambda d: _plasma_tier(d, ["A"])),
                 ("Tier A or B peptide", lambda d: _plasma_tier(d, ["A", "B"]))]},
    {"key": "deeploc", "kind": "checkbox", "label": "Predicted compartment", "column": "deeploc_prediction", "sep": ",",
     "section": "smORF-Microprotein DeepLoc Prediction",
     "help": "DeepLoc 2.1 Accurate (ProtT5), smORFs of 40 aa or more only (its training minimum)."},
    {"key": "orbl", "kind": "checkbox", "label": "ORF conservation (ORBL, human)", "column": "orbl_human",
     "section": "Homology",
     "order": ["Constrained in mammals", "Intact in human, not constrained", "Intact in human, no ORBLq",
               "No intact ORF in human", "Not lifted to human", "Not tested (non-AUG start)"],
     "help": "ORBL (Deutsch et al. 2026) on the human ORF, over 116 placental mammals. Constrained: ORBLq above 0.9, "
             "a level 10% of untranslated ORFs of the same type and length reach by chance. ORBLq exists only for "
             "ORF types ORBL calibrates (uORF, uoORF, intORF, dORF, lncRNA-ORF). Only AUG-start smORFs are tested."},
    {"key": "species", "kind": "checkbox", "label": "Conserved in", "column": "diamond_species", "sep": ",",
     "section": "Homology", "help": "Species whose transcripts encode the protein (DIAMOND)."},
    {"key": "len", "kind": "range", "label": "Length", "column": "aa_length", "unit": " aa", "section": "Length"},
    {"key": "lenmin", "kind": "flags", "label": "Minimum length", "section": "Length",
     "help": "The catalog sets no minimum length, as in Chothani et al. 2026, and holds ORFs as short as 2 aa "
             "(mostly uORFs). Tick to keep smORFs of at least 9 aa, the shortest length ShortStop scores.",
     "options": [("At least 9 aa", lambda d: d["aa_length"] >= 9)]},
]

GROUP_BY = {"Reviewed status": "status", "Type": "general_smorf_type", "Start codon class": "start_class",
            "Highest tissue": "tau_driver", "Figure 2 cluster": "tau_cluster", "Top Ribo-seq tissue": "ribo_top_run"}

# ─────────────────────────────────────────────────────────────────────────────
# 6. Table columns
# ─────────────────────────────────────────────────────────────────────────────
COLUMNS = {
    "status": {"label": "Status", "max_chars": 28,
               "description": "Reviewed (exact Swiss-Prot match), or Unreviewed in the Primary set (passes all three "
                              "translation scores in at least one tissue) or only the Comprehensive set (called and passes the evidence filters), or Excluded in every tissue but "
                              "shown for a plasma peptide."},
    "ucsc_url": {"label": "UCSC", "kind": "link", "display_text": "View",
                 "description": "UCSC Genome Browser on mm39 with the per-tissue frame tracks."},
    "entry_link": {"label": "Open in new tab", "kind": "link", "display_text": r"[?&]id=([^&]+)",
                   "description": "Opens the smORF's entry page in a new browser tab."},
    "host_gene_name": {"label": "Gene", "max_chars": 16, "description": "Gene the smORF sits in (blank: intergenic)."},
    "general_smorf_type": {"label": "smORF type", "description": "Position relative to the host transcript: Upstream, Downstream, Internal, Isoform, Non-coding, TrEMBL, or Annotated CDS."},
    "smorf_type": {"label": "Subtype", "description": "uORF, uoORF, dORF, lncRNA, ...; Swiss-Prot for annotated CDSs."},
    "aa_length": {"label": "Length (aa)", "kind": "number", "format": "%d", "unit": "aa"},
    "start_codon": {"label": "Start", "mono": True},
    "start_class": {"label": "Start class", "description": "AUG or near-cognate."},
    "nt_seq": {"label": "Nucleotide sequence", "mono": True, "max_chars": 40, "description": "ORF nucleotide sequence, stop codon included."},
    "aa_seq": {"label": "Amino acid sequence", "mono": True, "max_chars": 40, "description": "Protein sequence; literal first residue for near-cognate starts."},
    "set_level": {"label": "Set", "description": "Primary (passes all three scores in at least one tissue), Comprehensive "
                                               "only, or Excluded in every tissue (shown for a plasma peptide)."},
    "tau_driver": {"label": "Highest tissue", "description": "Bulk RNA-seq tissue with the highest expression."},
    "set": {"label": "Reviewed", "description": "Reviewed (Swiss-Prot) or Unreviewed."},
    "gene_id": {"label": "Ensembl gene", "mono": True, "max_chars": 20},
    "callers_any": {"label": "Callers", "description": "ORF callers supporting it in any tissue."},
    "tissues": {"label": "In catalog", "max_chars": 40, "description": "Tissues whose catalog contains this exon chain."},
    "comprehensive_in": {"label": "Comprehensive in", "max_chars": 40, "description": "Tissues where it is called and passes the evidence filters."},
    "primary_in": {"label": "Primary in", "max_chars": 40, "description": "Tissues where it passes PIF, uniformity and drop-off."},
    "above_cds_median_in": {"label": "Above CDS median in", "max_chars": 40,
                            "description": "Tissues where in-frame unique P-site density is significantly above the median annotated CDS."},
    "n_tissues": {"label": "Tissues", "kind": "number", "format": "%d"},
    "n_comprehensive": {"label": "Comprehensive tissues", "kind": "number", "format": "%d"},
    "n_primary": {"label": "Primary tissues", "kind": "number", "format": "%d"},
    "n_above_cds_median": {"label": "Above-median tissues", "kind": "number", "format": "%d"},
    "pif_pass": {"label": "PIF pass", "kind": "check", "description": "Passes the in-frame P-site fraction threshold in at least one tissue."},
    "uniformity_pass": {"label": "Uniformity pass", "kind": "check", "description": "Passes the uniformity threshold in at least one tissue."},
    "dropoff_pass": {"label": "Drop-off pass", "kind": "check", "description": "Passes the drop-off threshold in at least one tissue."},
    "ribo_top_run": {"label": "Top Ribo-seq tissue", "max_chars": 18,
                     "description": "Tissue with the highest Ribo-seq RPKM over the whole ORF (all nine counted, called or not)."},
    "ribo_max_rpkm": {"label": "Max Ribo RPKM", "kind": "number", "format": "%.2f",
                      "description": "Highest whole-ORF Ribo-seq RPKM over the nine tissues."},
    "blastoff_class": {"label": "UniProt match", "description": "Best UniProt match: database and kind (identical, partial, homolog, internal, N-extended, N-truncated), or no match."},
    "blastoff_acc": {"label": "UniProt accession", "mono": True},
    "blastoff_gene": {"label": "UniProt gene"},
    "uniprot_url": {"label": "UniProt", "kind": "link", "display_text": r"uniprotkb/([^/]+)/"},
    "diamond_n_species": {"label": "Species", "kind": "number", "format": "%d", "description": "Species whose transcripts encode the protein (DIAMOND)."},
    "diamond_species": {"label": "Conserved in", "max_chars": 40},
    "diamond_n_untestable": {"label": "Species too short to test", "kind": "number", "format": "%d",
                             "description": "Species where even a perfect match was too short to test."},
    "orbl_human": {"label": "ORBL (human)", "max_chars": 32,
                   "description": "ORF conservation in 116 placental mammals (ORBL, Deutsch et al. 2026), from the "
                                  "smORF lifted to the human genome (hg38). Constrained: ORBLq above 0.9."},
    "orblq_hg38": {"label": "ORBLq", "kind": "number", "format": "%.3f",
                   "description": "Quantile of the human ORF's ORBLv among untranslated human ORFs of the same type "
                                  "and length. Above 0.9 = constrained."},
    "orblv_hg38": {"label": "ORBLv", "kind": "number", "format": "%.3f",
                   "description": "Fraction of the 116-mammal tree's branch length covered by species with an intact "
                                  "ORF (aligned AUG, no in-frame stop or frameshift)."},
    "shortstop_class": {"label": "ShortStop", "description": "SAM secreted, SAM intracellular, PRISMS, or not scored."},
    "shortstop_probability": {"label": "ShortStop probability", "kind": "number", "format": "%.3f"},
    "shortstop_consensus": {"label": "SAM consensus"},
    "shortstop_sam_consensus_percentage": {"label": "SAM consensus (%)", "kind": "number", "format": "%.0f"},
    "deeploc_prediction": {"label": "DeepLoc", "max_chars": 30, "description": "DeepLoc 2.1 Accurate compartments (40 aa or more)."},
    "deeploc_signals": {"label": "DeepLoc signals"},
    "deeploc_membrane": {"label": "DeepLoc membrane"},
    "localization": {"label": "Localization", "max_chars": 30, "description": "UniProt curated location (Reviewed, annotation score 5) or the DeepLoc prediction."},
    "localization_source": {"label": "Localization source"},
    "compartments": {"label": "Compartments", "max_chars": 30},
    "uniprot_sl": {"label": "UniProt location", "max_chars": 40},
    "uniprot_annotation_score": {"label": "UniProt score", "kind": "number", "format": "%d", "description": "UniProt annotation score, 1-5."},
    "uniprot_score_shown": {"label": "UniProt Annotation Score", "max_chars": 4,
                            "description": "UniProt annotation score (1-5) of the matching Swiss-Prot entry; blank when there is none."},
    "tau": {"label": "Tau", "kind": "number", "format": "%.2f",
            "description": "Tissue specificity over the 14 bulk RNA-seq tissues (0 broad, 1 one tissue); blank when no "
                           "tissue reaches 1 CPM. Reviewed smORFs use their gene."},
    "tau_cluster": {"label": "Figure 2 cluster", "max_chars": 24,
                    "description": "k-means cluster of the tissue-specific (tau > 0.9) bulk RNA-seq rows in Figure 2B, "
                                   "named by the cluster's highest tissue. Blank: tau ≤ 0.9 or none, or set aside as "
                                   "inguinal WAT carryover (lymph node, mammary)."},
    "low_expr": {"label": "Low bulk expression", "kind": "check"},
    "bulk_max_cpm": {"label": "Max CPM", "kind": "number", "format": "%.2f",
                     "description": "Highest mean bulk RNA-seq CPM over the 14 tissues."},
    "exercise_sig_in": {"label": "Exercise DE (FDR 0.05)", "max_chars": 30},
    "exercise_sig02_in": {"label": "Exercise DE (FDR 0.2)", "max_chars": 30},
    "time_sig_in": {"label": "Time DE (FDR 0.05)", "max_chars": 30},
    "sex_sig_in": {"label": "Sex DE (FDR 0.05)", "max_chars": 30},
    "has_expression": {"label": "Bulk expression", "kind": "check"},
    "has_cartoon": {"label": "Cartoon", "kind": "check"},
    "has_profile": {"label": "Profile", "kind": "check"},
    "plasma_n_peptides": {"label": "Plasma peptides", "kind": "number", "format": "%d",
                          "description": "Reported plasma proteomics peptides (tier A or B) inside the smORF."},
    "plasma_best_tier": {"label": "Plasma tier", "description": "Best tier of those peptides (A stronger than B)."},
    "plasma_products": {"label": "Plasma product", "description": "Plasma proteomics product(s) the peptides belong to."},
    "chrom": {"label": "Chromosome", "mono": True},
    "start": {"label": "Start (0-based)", "kind": "number", "format": "%d"},
    "end": {"label": "End", "kind": "number", "format": "%d"},
    "strand": {"label": "Strand", "mono": True},
    "locus": {"label": "Locus", "mono": True, "max_chars": 40, "description": "GRCm39 (mm39), 1-based, stop codon included."},
    "n_exons": {"label": "Exons", "kind": "number", "format": "%d"},
    "exon_chain": {"label": "Exon coordinates", "mono": True, "max_chars": 40},
    "isoform_group": {"label": "Isoform group", "mono": True},
    "is_scaffold": {"label": "Scaffold", "kind": "check"},
    "structure_key": {"label": "Structure key", "mono": True},
    "pan_id": {"label": "Entry", "max_chars": 10, "mono": True,
               "description": "Cross-tissue id: one per exact exon chain."},
}
for _p, _suffix, _f, _d in RIBO_BLOCKS:
    for _r in RUNS:
        COLUMNS[f"{_p}{_r}"] = {"label": f"{RUN_LABEL[_r]} {_suffix}", "kind": "number", "format": _f, "description": _d}
for _c, _t in BULK_CPM_COLS.items():
    COLUMNS[_c] = {"label": f"{_t} CPM", "kind": "number", "format": "%.2f",
                   "description": ("Bulk RNA-seq CPM in each skeletal muscle (they pool to Skeletal muscle)."
                                   if _t in MUSCLES else
                                   "Bulk RNA-seq: mean CPM over the tissue's libraries (exercise, time of day and sex "
                                   "pooled). Reviewed smORFs use their gene.")}

PINNED_COLUMNS = ["pan_id", "status", "uniprot_score_shown", "host_gene_name", "general_smorf_type", "smorf_type"]
TABLE_TRIM = {"nt_seq": 40, "aa_seq": 40}   # characters sent to the table; entries and downloads keep the full sequence
# Never sent to the results table, in any view (incl. "All summary columns"); entry pages and downloads keep them.
# ucsc_url was half of the ~10 MB of table data the Space re-sent on every click (2026-11-23).
TABLE_HIDE = ["ucsc_url"]
TABLE_HINT = "Tick the box at the start of a row to open its entry page, which links to the UCSC Genome Browser."
COLUMN_VIEWS = {
    "Overview": ["aa_length", "start_codon", "nt_seq", "aa_seq", "set_level",
                 "tau_driver", "tau", "tau_cluster", "ribo_top_run"],
    "Translation": ["aa_length", "start_codon", "set_level", "callers_any",
                    "comprehensive_in", "primary_in", "above_cds_median_in", "n_comprehensive", "n_primary",
                    "pif_pass", "uniformity_pass", "dropoff_pass", "ribo_top_run", "ribo_max_rpkm", "nt_seq", "aa_seq"],
    "Ribo-seq per tissue": ["ribo_top_run", "ribo_max_rpkm"] + [c for p, _, _, _ in RIBO_BLOCKS for c in RIBO_COLS[p]],
    "Bulk RNA-seq": (["tau", "tau_cluster", "tau_driver", "bulk_max_cpm", "low_expr"] + list(BULK_CPM_COLS)
                     + ["exercise_sig_in", "exercise_sig02_in", "time_sig_in", "sex_sig_in"]),
    "Homology": ["blastoff_class", "uniprot_url", "blastoff_gene", "orbl_human", "orblq_hg38", "orblv_hg38",
                 "diamond_n_species", "diamond_species", "diamond_n_untestable"],
    "Functional Prediction/Annotation": ["deeploc_prediction", "deeploc_signals", "deeploc_membrane", "uniprot_sl",
                                         "uniprot_annotation_score", "shortstop_class", "shortstop_probability",
                                         "shortstop_consensus", "tau", "tau_driver", "exercise_sig_in"],
    "All summary columns": None,
}
# Left out of the catch-all view only: the per-tissue blocks have their own views, and with them the catch-all
# re-sent 36 MB instead of 23 MB per rerun (2026-11-24). The downloads and entry pages keep them.
TABLE_ALL_EXCLUDE = [c for cols in RIBO_COLS.values() for c in cols] + list(BULK_CPM_COLS)
DEFAULT_SORT = [("n_primary", False), ("pan_id", True)]

# ─────────────────────────────────────────────────────────────────────────────
# 7. Entry page
# ─────────────────────────────────────────────────────────────────────────────
def _mtime(rel):
    p = os.path.join(HERE, rel)
    return os.path.getmtime(p) if os.path.exists(p) else None


@functools.lru_cache(maxsize=8)
def _table(rel, _mt):
    p = os.path.join(HERE, rel)
    if _mt is None:
        return None
    return pd.read_csv(p, sep="\t") if rel.endswith(".tsv") else pd.read_parquet(p)


def table(rel):
    return _table(rel, _mtime(rel))


@functools.lru_cache(maxsize=8)
def _row_groups(rel, col, _mt):
    t = _table(rel, _mt)
    return None if t is None else t.groupby(col, sort=False).indices


def rows_for(rel, col, key):
    """Rows of a data table whose `col` equals `key`, through an index built once per file version
    (scanning deseq's 2M rows was ~90 ms per entry page, 2026-11-24). None if the file is absent."""
    mt = _mtime(rel)
    t = _table(rel, mt)
    if t is None:
        return None
    return t.iloc[_row_groups(rel, col, mt).get(key, [])]


def _fmt(v, f="%.2f"):
    return "—" if v is None or (isinstance(v, float) and np.isnan(v)) else (f % v)


def _show(ui, df, fmt, height=None):
    """st.dataframe with numbers pre-formatted as text, "—" where missing (the grid prints a
    missing number as "None" whatever the Styler says), right-aligned."""
    df = df.copy()
    for c, f in fmt.items():
        if c in df.columns:
            df[c] = [("—" if pd.isna(v) else f.format(v)) for v in pd.to_numeric(df[c], errors="coerce")]
    sty = df.style.set_properties(subset=[c for c in fmt if c in df.columns], **{"text-align": "right"})
    kw = {"height": height} if height else {}
    ui.st.dataframe(sty, hide_index=True, use_container_width=True, **kw)


SET_LABEL = {"primary": "Primary", "comprehensive": "Comprehensive", "excluded": "Excluded"}


def render_per_tissue(row, ui):
    """All nine runs: the Ribo-seq signal is counted in every run; set, callers and scores exist only where the
    run's catalog has this exon chain."""
    t = rows_for("data/per_tissue_scores.parquet", "pan_id", row["pan_id"])
    t = t if t is not None else pd.DataFrame(columns=["tissue"])
    t = t.drop_duplicates("tissue").set_index("tissue")
    ui.header("Translation per tissue")
    ui.st.caption("P-sites and RPKM: every read on the whole ORF (all frames, libraries pooled); RPKM = P-sites per "
                  "kb per million annotated-CDS P-sites, so tissues compare. Own: in-frame unique-read P-sites on "
                  "the sequence no annotated CDS reads in this frame (Figure 2); Reviewed smORFs and exact TrEMBL "
                  "matches have none, so theirs repeat the whole-ORF values. The other columns are per tissue, "
                  "only where its catalog has this smORF: thresholds are fitted per tissue and ppm is scaled within "
                  "each, so compare those for set membership, not for the numbers.")

    def num(r, c):
        v = t.at[r, c] if (r in t.index and c in t.columns) else np.nan
        return pd.to_numeric(v, errors="coerce")

    recs = []
    for r in RUNS:
        s = t.loc[r] if r in t.index else None
        above = None if s is None else s.get("above_cds_median")
        recs.append({
            "Tissue": RUN_LABEL[r],
            "Set": "Not in catalog" if s is None else SET_LABEL.get(s["orf_set"], s["orf_set"]),
            "P-sites": row.get(f"ribo_psites_{r}"), "RPKM": row.get(f"ribo_rpkm_{r}"),
            "Own P-sites": row.get(f"ribo_own_psites_{r}"), "Own RPKM": row.get(f"ribo_own_rpkm_{r}"),
            "Callers": "" if s is None else str(s.get("callers") or "").replace("+", ", "),
            "PIF": num(r, "pif"), "Uniformity": num(r, "uniformity"), "Drop-off": num(r, "dropoff"),
            "ppm": num(r, "ppm"),
            "Above CDS median": {True: "Yes", False: "No"}.get(above, "") if isinstance(above, (bool, np.bool_)) else "",
            "Density vs CDS median": num(r, "cds_median_density_ratio"),
            "Failed": "" if s is None else str(s.get("failed") or ""),
        })
    _show(ui, pd.DataFrame(recs),
          {"P-sites": "{:,.0f}", "RPKM": "{:,.2f}", "Own P-sites": "{:,.0f}", "Own RPKM": "{:,.2f}", "PIF": "{:.3f}",
           "Uniformity": "{:.3f}", "Drop-off": "{:.3f}", "ppm": "{:.2f}", "Density vs CDS median": "{:.2f}x"})


def render_expression(row, ui):
    import plotly.graph_objects as go
    ex, de = table("data/expression.parquet"), table("data/deseq.parquet")
    key = row.get("_expr_key", "")
    if ex is None or not key:
        return
    r = rows_for("data/expression.parquet", "expr_key", key)
    if r.empty:
        return
    r = r.iloc[0]
    cols = [c for c in ex.columns if c.startswith("log2CPM_")]
    names = [bulk_name(c[len("log2CPM_"):]) for c in cols]
    vals = np.array([r[c] for c in cols], float)
    order = np.argsort(-np.nan_to_num(vals, nan=-np.inf))
    names, vals = [names[i] for i in order], vals[order]
    # 24 sampled tissues; the three tendons are pooled as in tau (scripts/tau.py), so the chart has one Tendon bar.
    ui.header("Bulk RNA-seq: 12 organs, 9 skeletal muscle groups, 3 tendons (pooled)")
    note = "Reviewed smORFs are annotated CDSs, so these are their gene's values. " if row["set"] == "Reviewed" else ""
    cl = str(row.get("tau_cluster") or "").strip()
    cl = f" Figure 2 cluster {cl}." if cl else " Not in a Figure 2 cluster."
    ui.st.caption(note + f"Mean CPM per tissue on a log2(CPM + 1) axis, highest first; hover for the CPM. "
                  f"Tau {_fmt(r['Tau'])}." + cl
                  + (" Low expression in every tissue." if bool(r["low_expr"]) else ""))
    colors = [ui.colors["a"] if i == 0 else ui.colors["b"] for i in range(len(names))]
    cpm = np.power(2.0, vals) - 1      # log2CPM_ = log2(mean CPM + 1) (scripts/tau.py)
    fig = go.Figure(go.Bar(x=names, y=vals, marker_color=colors, customdata=cpm,
                           hovertemplate="%{x}: %{customdata:,.2f} CPM<extra></extra>"))
    fig.update_layout(height=320, yaxis_title="log2(CPM + 1)", showlegend=False, xaxis_tickangle=-40)
    ui.plot(fig)
    if de is None:
        return
    d = rows_for("data/deseq.parquet", "expr_key", key)
    if d.empty:
        return
    main = d[d["dataset"] != "Tissue vs other groups"]
    if not main.empty:
        ui.st.markdown("**Differential expression (DESeq2)**")
        ui.st.caption("log2 fold change, then BH-adjusted p. Exercise: running wheel vs sedentary. Sex: male vs "
                      "female. Time: ZT16 vs ZT4. Bold when padj < 0.05.")
        contrasts = [("Exercise_main", "Exercise"), ("Sex_main", "Sex"), ("Time_main", "Time"),
                     ("Exercise_Female_ZT4", "Exercise F ZT4"), ("Exercise_Female_ZT16", "Exercise F ZT16"),
                     ("Exercise_Male_ZT4", "Exercise M ZT4"), ("Exercise_Male_ZT16", "Exercise M ZT16")]
        # unstack keeps all-NaN contrasts (pivot_table drops them, and padj is often all NaN)
        g = main.drop_duplicates(["dataset", "contrast"]).set_index(["dataset", "contrast"])
        lfc, padj = g["log2FoldChange"].unstack(), g["padj"].unstack()
        keep = [(c, lab) for c, lab in contrasts if c in lfc.columns and c in padj.columns]
        rows = [ds for ds in DE_DATASETS if ds in lfc.index]
        tab = pd.DataFrame(index=rows)
        for c, lab in keep:
            tab[f"{lab} log2FC"] = lfc.loc[rows, c]
            tab[f"{lab} padj"] = padj.loc[rows, c]
        tab.index.name = "Dataset"
        tab = tab.reset_index()
        sig = {f"{lab} log2FC": (padj.loc[rows, c] < 0.05).to_numpy() for c, lab in keep}
        fmt = {k: ("{:+.2f}" if k.endswith("log2FC") else "{:.2g}") for k in tab.columns if k != "Dataset"}
        for k, f in fmt.items():
            tab[k] = [("—" if pd.isna(v) else f.format(v)) for v in pd.to_numeric(tab[k], errors="coerce")]
        sty = tab.style.set_properties(subset=list(fmt), **{"text-align": "right"})
        for col, mask in sig.items():
            sty = sty.apply(lambda s, m=mask: ["font-weight: 700" if x else "" for x in m], subset=[col])
        ui.st.dataframe(sty, hide_index=True, use_container_width=True)
    tvr = d[d["dataset"] == "Tissue vs other groups"].copy()
    if not tvr.empty:
        ui.st.markdown("**Each tissue group against the mean of the other groups**")
        tvr["Tissue"] = tvr["contrast"].str.replace("_vs_restgroups", "", regex=False).map(bulk_name)
        tvr = tvr.sort_values("padj")[["Tissue", "log2FoldChange", "padj"]].rename(
            columns={"log2FoldChange": "log2FC"})
        _show(ui, tvr, {"log2FC": "{:+.2f}", "padj": "{:.2g}"})


def _plasma_seq_html(seq, spans, color):
    """The smORF sequence, 60 residues per line with positions, peptide residues highlighted."""
    hit = np.zeros(len(seq), bool)
    for s, e in spans:
        hit[s - 1:e] = True
    lines = []
    for i in range(0, len(seq), 60):
        out, j = [], i
        while j < min(i + 60, len(seq)):
            k = j
            while k < min(i + 60, len(seq)) and hit[k] == hit[j]:
                k += 1
            chunk = html.escape(seq[j:k])
            out.append(f'<span style="background:{color}33;font-weight:700;border-radius:2px">{chunk}</span>'
                       if hit[j] else chunk)
            j = k
        lines.append(f"{i + 1:>5}  " + "".join(out))
    return ('<pre style="font-family:ui-monospace,Menlo,Consolas,monospace;font-size:0.85rem;line-height:1.5;'
            'white-space:pre;overflow-x:auto;margin:0.25rem 0 0.75rem">' + "\n".join(lines) + "</pre>")


def render_plasma(row, ui):
    """SEER plasma proteomics: reported peptides inside this smORF, SEER's own labels for the product they
    belong to. Detection only: no abundance or differential abundance."""
    h = rows_for("data/plasma.parquet", "pan_id", row["pan_id"])
    if h is None or h.empty:
        return
    ui.header("Plasma proteomics")
    ui.st.caption("Peptides from mouse plasma (Seer nanoparticles A and B, DIA mass spectrometry, 32 mice) that are "
                  "absent from UniProt and lie inside this smORF's protein sequence, I and L treated as equal. They "
                  "were found by a proteogenomic search of translated transcripts, independently of Ribo-seq. "
                  "Tier A is the stronger evidence. q: class-specific peptide q-value; PSMs, runs and mice at "
                  "PSM q ≤ 0.01.")
    if row.get("set_level") == "Excluded":
        ui.st.caption("This smORF is not in the Comprehensive set: a caller found it, but no tissue had enough Ribo-seq "
                      "signal on its own sequence (Translation per tissue, Failed). It is shown for this peptide. "
                      "The peptide shows that a protein with this sequence is in plasma, not that this locus made it; "
                      "related copies (a parent gene or other pseudogenes) may share the sequence.")
    pep = h.drop_duplicates(["peptide", "start"]).sort_values("start")
    tab = pd.DataFrame({"Peptide": pep["peptide"], "Residues": pep["start"].astype(str) + "–" + pep["end"].astype(str),
                        "Tier": pep["tier"], "q": pep["q"], "PSMs": pep["psms"], "Runs": pep["runs"],
                        "Mice": pep["mice"], "Nanoparticles": pep["nanoparticles"].fillna("").str.replace(",", ", "),
                        "Product": pep["product_id"]})
    _show(ui, tab, {"q": "{:.2g}", "PSMs": "{:,.0f}", "Runs": "{:,.0f}", "Mice": "{:,.0f}"})
    seq = str(row.get("aa_seq") or "")
    if seq:
        ui.st.markdown(_plasma_seq_html(seq, list(zip(pep["start"], pep["end"])), ui.colors["a"]),
                       unsafe_allow_html=True)
    for pid, g in h.groupby("product_id", sort=True):
        p = g.iloc[0]
        e = html.escape
        ui.kv_section(f"Plasma product {e(pid)} (labels from the proteomics analysis)", [
            ("Name", e(str(p["product_name"]))),
            ("Tier", e(str(p["product_tier"]))),
            ("Length", f"{int(p['product_length']):,} aa"),
            ("Peptides in this smORF", f"{int(p['n_in_smorf'])} of {int(p['n_product_peptides'])}"),
            ("Source transcript", e(str(p["source_transcript"]))),
            ("Coordinates", e(f"{p['product_coords']} ({p['product_strand']})")),
            ("Closest UniProt", e(str(p["closest_uniprot"]))),
            ("Closest gene", e(str(p["closest_gene"]))),
            ("Global identity", "—" if pd.isna(p["global_identity"]) else f"{p['global_identity']:.1f}%"),
            ("Secretion class", "—" if pd.isna(p["secretion_class"]) else e(str(p["secretion_class"]))),
        ], ncols=2)


DEEPLOC = ["cytoplasm", "nucleus", "extracellular", "cell_membrane", "mitochondrion",
           "endoplasmic_reticulum", "lysosome_vacuole", "golgi_apparatus", "peroxisome"]   # no plastid in mouse


def render_functional(row, ui):
    """ShortStop, UniProt and DeepLoc in one section."""
    import plotly.graph_objects as go
    ui.header("Functional prediction")
    ui.kv_section("ShortStop", [
        ("Class", ui.fmt("shortstop_class", row.get("shortstop_class"))),
        ("Probability", ui.fmt("shortstop_probability", row.get("shortstop_probability"))),
        ("SAM consensus", ui.fmt("shortstop_consensus", row.get("shortstop_consensus"))),
        ("Consensus (%)", ui.fmt("shortstop_sam_consensus_percentage", row.get("shortstop_sam_consensus_percentage"))),
    ], ncols=2)
    ui.kv_section("UniProt", [
        ("Match", ui.fmt("blastoff_class", row.get("blastoff_class"))),
        ("Entry", ui.fmt("uniprot_url", row.get("uniprot_url"))),
        ("Annotation score", ui.fmt("uniprot_annotation_score", row.get("uniprot_annotation_score"))),
        ("Subcellular location", ui.fmt("uniprot_sl", row.get("uniprot_sl"))),
    ], ncols=2)
    r = rows_for("data/localization.parquet", "pan_id", row["pan_id"])
    if r is None or r.empty:
        return
    r = r.iloc[0]
    ui.st.markdown("**DeepLoc 2.1 (Accurate, ProtT5)**")
    if not bool(r["deeploc_scored"]):
        ui.st.caption(f"Not scored: {row['aa_length']} aa is below DeepLoc's 40 aa training minimum.")
        return
    note = " This protein was in DeepLoc's training set." if bool(r["in_deeploc_training"]) else ""
    ui.st.caption(f"Predicted: {row.get('deeploc_prediction') or 'none'}. Signals: {row.get('deeploc_signals') or 'none'}. "
                  f"Membrane: {row.get('deeploc_membrane') or 'none'}. Each compartment has its own threshold, so "
                  "more than one can be predicted." + note)
    vals = [float(r[f"accurate_p_{c}"]) for c in DEEPLOC]
    called = {x.strip().lower() for x in str(row.get("deeploc_prediction", "")).split(",")}
    labels = [c.replace("_", " ").capitalize() for c in DEEPLOC]
    colors = [ui.colors["a"] if c.replace("_", " ") in called else ui.colors["b"] for c in DEEPLOC]
    fig = go.Figure(go.Bar(x=vals, y=labels, orientation="h", marker_color=colors,
                           hovertemplate="%{y}: %{x:.3f}<extra></extra>"))
    fig.update_layout(height=300, xaxis=dict(range=[0, 1], title="probability"), showlegend=False,
                      yaxis=dict(autorange="reversed"))
    ui.plot(fig)


def render_nt_seq(row, ui):
    seq = str(row.get("nt_seq") or "")
    if not seq:
        return
    ui.header("Nucleotide sequence")
    wrapped = "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60))
    ui.st.caption(f"{len(seq):,} nt, stop codon included.")
    ui.st.code(wrapped, language=None)
    ui.st.download_button("Download FASTA", data=f">{fasta_header(row)}\n{wrapped}\n",
                          file_name=f"{row['pan_id']}.nt.fasta", mime="text/plain",
                          key=f"dl_nt_{row['pan_id']}")


ENTRY_SECTIONS = [
    {"key": "overview", "title": "Overview", "kind": "hero",
     "facts": ["general_smorf_type", "smorf_type", "aa_length", "start_codon", "set_level", "ribo_top_run",
               "tau_driver", "tau", "tau_cluster", "ucsc_url"]},
    {"key": "identity", "title": "Identity and genome", "kind": "fields", "always": True, "ncols": 2,
     "fields": ["gene_id", "locus", "n_exons", "exon_chain", "ucsc_url", "pan_id"]},
    {"key": "runs", "title": "Translation per tissue", "kind": "custom", "render": render_per_tissue},
    {"key": "cartoon", "title": "Gene cartoon", "kind": "figure",
     "figures": [{"path": "atlas/cartoons/{_cartoon_file}",
                  "caption": "Host transcript, the smORF, and one Ribo-seq track per tissue stacked by frame "
                             "(P-sites per nt per million CDS P-sites, one scale for all tissues)."}]},
    {"key": "expression", "title": "Bulk RNA-seq", "kind": "custom", "render": render_expression,
     "available": lambda r: bool(r.get("has_expression"))},
    {"key": "functional", "title": "Functional prediction", "kind": "custom", "render": render_functional},
    {"key": "plasma", "title": "Plasma proteomics", "kind": "custom", "render": render_plasma,
     "available": lambda r: int(r.get("plasma_n_peptides") or 0) > 0},
    {"key": "homology", "title": "Homology", "kind": "fields", "ncols": 2,
     "fields": ["orbl_human", "orblq_hg38", "orblv_hg38", "diamond_n_species", "diamond_species",
                "diamond_n_untestable", "blastoff_class", "uniprot_url", "blastoff_gene"]},
    {"key": "sequence", "title": "Amino acid sequence", "kind": "sequence", "unit": "aa"},
    {"key": "ntseq", "title": "Nucleotide sequence", "kind": "custom", "render": render_nt_seq},
]

# ─────────────────────────────────────────────────────────────────────────────
# 8. Downloads and About
# ─────────────────────────────────────────────────────────────────────────────
STATIC_DOWNLOADS = [
    {"path": "data/smorfs.csv.gz", "tag": "CSV", "mime": "application/gzip",
     "description": "Full atlas table: every Comprehensive smORF, plus the 24 excluded smORFs that hold a plasma "
                    "peptide (Status says so), one row per Entry (pan_id), with Ribo-seq P-sites "
                    "and RPKM in each of the nine tissues, bulk RNA-seq CPM in each tissue, tau and Figure 2 cluster"},
    {"path": "data/downloads/smorfs.gtf.gz", "tag": "GTF", "mime": "application/gzip",
     "description": "Comprehensive smORF exon models on GRCm39 (gene_id = transcript_id = pan_id)"},
    {"path": "data/downloads/smorfs.bed.gz", "tag": "BED", "mime": "application/gzip",
     "description": "The same models as BED12 (0-based half-open, stop codon included; name = pan_id)"},
    {"path": "data/downloads/smorfs.pep.gz", "tag": "FASTA", "mime": "application/gzip",
     "description": "Protein sequences (literal first residue for near-cognate starts)"},
    {"path": "data/downloads/smorfs.nuc.gz", "tag": "FASTA", "mime": "application/gzip",
     "description": "Nucleotide sequences, stop codon included"},
    {"path": "data/per_tissue_scores.csv.gz", "tag": "CSV", "mime": "application/gzip",
     "description": "Per-tissue calls and translation scores (set, callers, PIF, uniformity, drop-off, ppm, unique-read "
                    "P-sites and RPKM), one row per smORF and tissue whose catalog has it"},
]


def _release():
    return str(_build_info().get("built", ""))[:10]


def about_markdown():
    """Shown in the About expander at the foot of the main page. Authors, DOI and licence are added on
    publication."""
    return f"""
**Data release:** {_release() or "unknown"}. Genome GRCm39 (UCSC mm39); annotation Ensembl 110, which is
GENCODE vM33.

**What is in it.** smORFs (up to 150 codons) found by ribosome profiling of mouse heart, liver, skeletal muscle,
brain, kidney and lung, and of cultured beige, white and brown adipocytes. A smORF found in several tissues is
listed once, under one Entry ID (pan_…).

**Comprehensive** smORFs were called by RiboCode, or by PRICE at FDR ≤ 0.1, in at least one tissue, and passed
the evidence filters in that tissue. A smORF needs at least 5 in-frame P-sites on sequence of its own, meaning
nucleotides that no annotated CDS reads in the smORF's frame. Pseudogene smORFs need these P-sites from uniquely
mapped reads, on at least 3 codons. Unreviewed smORFs also need an RPKM above 5 outside annotated CDSs. smORFs
identical to a Swiss-Prot or TrEMBL entry are exempt from both read rules. ORFs on the mitochondrial genome, and
ORFs that are an extension or a truncated form of an annotated protein, are left out. The Methods give the full
rules.

**Primary** smORFs are the Comprehensive smORFs whose reads look like those of annotated coding sequences in at
least one tissue: their in-frame P-site fraction (PIF), uniformity and drop-off all pass thresholds set from
that tissue's own annotated CDSs.

**Reviewed** smORFs are identical to a Swiss-Prot entry. All others, TrEMBL matches included, are Unreviewed.

**Excluded smORFs with a plasma peptide.** 24 smORFs outside the Comprehensive set are kept because a plasma
peptide lies in them. A caller found them, but in no tissue did they have enough Ribo-seq signal on sequence of
their own; most are pseudogene ORFs whose reads also map to the parent gene. They are not counted anywhere on
this site and are not in the GTF, BED or FASTA downloads. The table shows them when you filter on plasma
peptides or search for them. They have no bulk RNA-seq counts or DeepLoc prediction.

**Ribo-seq values.** Every smORF has values in every tissue, including tissues that did not call it. P-sites
count all reads on the whole ORF, with a tissue's libraries pooled. RPKM is P-sites per kb per million P-sites on
annotated CDSs, which puts tissues on the same scale. The own-sequence values, used in Figure 2, are stricter:
in-frame P-sites from uniquely mapped reads, counted only on nucleotides that no annotated CDS reads in the
smORF's frame. Reviewed smORFs and exact TrEMBL matches have no such nucleotides, and for them the own-sequence
columns repeat the whole-ORF values.

**Bulk RNA-seq.** 24 tissues from sedentary and wheel-running mice of both sexes, collected at ZT4 and ZT16.
DESeq2 compared running with sedentary mice in 11 of these tissues; the adipose depots and the hypothalamus were
adjusted for dissection carryover. Unreviewed smORFs were counted as features of their own, and Reviewed smORFs
as their gene. CPM is the mean over a tissue's libraries. Tau (Yanai et al. 2005) uses 14 tissues and is left
blank when no tissue reaches 1 CPM. The Figure 2 clusters are k-means clusters of the genes and smORFs with tau
above 0.9.

**Predictions.** Localization is UniProt's curated location for Reviewed smORFs with an annotation score of 5,
and otherwise DeepLoc 2.1 (Accurate model) for smORFs of 40 aa or more. ShortStop, which was trained on human
data, scores AUG-initiated smORFs.

**Conservation.** ORBL (Jungreis and Kellis, as used by Deutsch et al. 2026) scores whether the ORF itself is
conserved. AUG-start smORFs were lifted from mm39 to the human genome (hg38) and scored on the 116 placental
mammals of the UCSC 120-mammal alignment. ORBLv is the share of the tree's branch length whose species keep an
intact ORF; ORBLq ranks ORBLv against untranslated human ORFs of the same type and length, and above 0.9 counts
as constrained. Separately, DIAMOND searches list the species whose transcripts encode the protein.

**How to cite.** The manuscript is in revision. We will add the citation here when it is published.
"""


ABOUT_MARKDOWN = about_markdown


def fasta_header(row):
    return f"{row['pan_id']}|{row['host_gene_name'] or 'intergenic'}|{row['set']}|{row['smorf_type']}|{row['aa_length']}aa"


# ─────────────────────────────────────────────────────────────────────────────
# 9. Assets and Hugging Face deployment
# ─────────────────────────────────────────────────────────────────────────────
ASSETS_DIR = "assets"
HF_ASSETS_REPO = "brmiller/mouse-exercise-smorf-atlas"     # dataset; cartoons under atlas/cartoons/<pan_000>/
HF_SPACE_TITLE = "Mouse Exercise smORF Atlas"
HF_SPACE_PRIVATE = True
HF_SPACE_LICENSE = "mit"
