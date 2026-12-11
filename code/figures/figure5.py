#!/usr/bin/env python3
"""Figure 5: where smORF proteins go, and the 21 expression constructs tested by immunofluorescence;
Figure S7 (related to Figure 5): the quadriceps exercise response of each compartment.

  A  how a compartment is assigned. Reviewed smORFs (protein = a Swiss-Prot entry): UniProt's
     curated subcellular location if its UniProt annotation score is 5/5
     (results/localization/reviewed/reviewed_uniprot_sl.csv); score 1-4/5, like Unreviewed:
     DeepLoc 2.1's Accurate (ProtT5) call, kept for >= 40 aa, the shortest protein in its
     training set (results/localization/deeploc_smorfs.csv). Nuclear, mitochondrial and ER (no
     secreted: its Unreviewed candidates were all TrEMBL; ER = UniProt's ER plus sarcoplasmic reticulum,
     which its vocabulary keeps apart). Second row: the
     smORFs Comprehensive in quadriceps Ribo-seq (the muscle run) and quadriceps bulk RNA-seq (Figure S7).
  B, C, D  the constructs (CONSTRUCTS below; grouped by compartment, nuclear, ER / SR,
     mitochondrial, controls last; Mpc1 dropped), seven per row with one empty slot between compartments (one page,
     <= 200 mm; 21 constructs, one compartment per row of seven). One unit per construct, bordered by its annotation class (Unreviewed solid blue, Reviewed < 5/5
     dashed black, Reviewed 5/5 solid black; ordered by class): gene + type + length; the quadriceps Ribo-seq track
     (smorf_cartoons.draw_panel, as the Figure 4 J-L examples); three square image boxes side by side (Marker,
     ALFA, Merge), placeholders until the IF photos arrive (IMAGES); the quadriceps bulk RNA-seq DESeq2
     normalized counts per library, Sed vs RW in each sex x time group (figure4.py's box plot), with the RW vs
     Sed padj of the best cell. Reviewed constructs are counted as their GENCODE gene (the bulk counts carry
     Unreviewed smORFs as their own rows only).
  Figure S7 A-C  nuclear / ER-SR / mitochondrial: Figure 4's exercise volcanoes (RW vs Sed within each sex x time
     cell, smORFs Comprehensive in muscle), one grid per compartment. UniProt
     5/5 Reviewed smORFs are diamonds, plotted as their GENCODE gene; DeepLoc calls are dots (Unreviewed smORFs
     as themselves, Reviewed < 5/5 as their gene).
  The old C, E, G (top-ranked candidates per compartment) were dropped; their tables
  (data/figure5_{candidates,picks,shortlist}.tsv, figure5_tracks.pkl) stay on disk, no longer written.

Inputs (batch jobs; rerun them first after a recount or a combine_results.py):
  results/bulk_rnaseq/deseq_quad/       code/analysis/deseq_quad.R
  results/localization/                        DeepLoc 2.1, code/analysis/reviewed_uniprot_sl.py
  results/figures/figure5/data/figure5_construct_tracks.pkl
                                       code/analysis/smorf_cartoons.py --save-job, for the
                                       pan_ids this script writes to data/figure5_construct_pan_ids.txt (CONSTRUCTS order)

    python code/figures/figure5.py        (from the project root)

Writes results/figures/figure5/figure5.{pdf,tif,png}, results/figures/figureS7/figureS7.{pdf,tif,png},
results/figures/figure5/figure5_statistics.md, results/figures/figureS7/figureS7_statistics.md and
results/figures/figure5/data/figure5_construct_pan_ids.txt. Drawn at print size for Cell (17.4 cm wide), Arial
embedded, text 6-8 pt (checked).
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Arc, Ellipse, FancyArrowPatch, FancyBboxPatch, Patch, Rectangle
from matplotlib.ticker import MaxNLocator

ROOT = rp.ROOT
FIGDIR = rp.fig_dir("figure5")
S7DIR = rp.fig_dir("figureS7")
DESEQ = rp.BULK / "deseq_quad"
LOC = rp.LOCALIZATION
DATA = rp.fig_data("figure5")
OUT = FIGDIR / "figure5"
DATA.mkdir(exist_ok=True)
S7DIR.mkdir(exist_ok=True)

for ttf in (rp.SCRIPTS / "fonts").glob("Arial*.ttf"):
    fm.fontManager.addfont(str(ttf))
sys.path.insert(0, str(rp.TYPOGRAPHY))
import cell_typography as ct  # noqa: E402
sys.path.insert(0, str(rp.SCRIPTS))
import smorf_cartoons as sc  # noqa: E402  (construct track panels)

# compartment: UniProt flag, row word, DeepLoc class, band (very light), chip outline (strong)
# Neutral (too many competing colours otherwise; the Unreviewed border blue is the only non-track
# colour): A's chips and cell are white with black outlines, Figure S7's grids white.
COMPS = [("nucleus", "Nuclear", "Nucleus", "#ffffff", "#000000"),
         ("mitochondrion", "Mitochondrial", "Mitochondrion", "#ffffff", "#000000"),
         ("endoplasmic_reticulum", "Endoplasmic / sarcoplasmic reticulum", "Endoplasmic reticulum", "#ffffff",
          "#000000")]
BAR_FILL = "#e6e6e6"                                    # compartment bars over the cards (A's card grey)
COMP = {k: (word, band, st) for k, word, _, band, st in COMPS}
SHORT = {"nucleus": "Nuclear", "endoplasmic_reticulum": "ER / SR", "mitochondrion": "Mitochondrial"}
BLOCK_ORDER = ["nucleus", "endoplasmic_reticulum", "mitochondrion"]   # B, C, D and Figure S7 A, B, C

# The 21 constructs: the 26 minus Mpc1 pan_062121, Egfl7 pan_081133 (never ordered), Mic10
# pan_109560 (Mtlbn is the mitochondrial control), and the isoform
# ORFs Tmem258 pan_075679 (N-Iso) and Ank1 pan_143004 (C-Iso): both rest on an assembled splice junction that no
# Ribo-seq read uses (Ank1: every junction read uses skAnk1's annotated donor 10 nt upstream, and its "unique"
# P-sites are the parent's off-frame P-sites from one library; Tmem258 removed on the same grounds).
# Their tracks stay in the pickle unused. if_result = the immunofluorescence result, labelled exactly as under the images (source: the
# IF results in the printed figure: Mir22hg expressed / not localized, Mtlbn not weak).
# (compartment, gene as titled, pan_id, role). Controls: H2B, Krtcap2 and Mtlbn (Mic10 removed; Mtlbn as in the Results and legend). Order = the chosen list order (data/figure5_construct_pan_ids.txt;
# the cluster tracks job reads that file); the figure draws controls last in their compartment.
# Titles use our names where the catalogue's differ: Mtlbn = Stmp1, Mic10 = Micos10; the H2B control
# (mouse Swiss-Prot entry H2bc4, Q6ZWY9) is the smORF at the H2bc8 locus (identical protein), titled H2bc4.
CONSTRUCTS = pd.DataFrame([
    ("nucleus", "Ypel2", "pan_026112", "candidate", "Expressed / localized"),
    ("nucleus", "Gaa", "pan_030450", "candidate", "Not expressed"),
    ("nucleus", "Aldh1a1", "pan_076364", "candidate", "Expressed / not localized"),
    ("nucleus", "B230312C02Rik", "pan_092642", "candidate", "Expressed / localized"),
    ("nucleus", "Gm5532", "pan_007675", "candidate", "Expressed / not localized"),
    ("nucleus", "Cdkn2aipnl", "pan_021281", "candidate", "Expressed / localized"),
    ("nucleus", "H2bc4", "pan_038267", "control", "Expressed / localized"),
    ("endoplasmic_reticulum", "Smim19", "pan_142868", "candidate", "Expressed / localized"),
    ("endoplasmic_reticulum", "Dpm3", "pan_096573", "candidate", "Expressed / localized"),
    ("endoplasmic_reticulum", "Vma21", "pan_161838", "candidate", "Expressed / not localized"),
    ("endoplasmic_reticulum", "Dexi", "pan_056603", "candidate", "Expressed / localized"),
    ("endoplasmic_reticulum", "Sec61g", "pan_019390", "candidate", "Expressed / localized"),
    ("endoplasmic_reticulum", "Atp2c1", "pan_157545", "candidate", "Expressed / not localized"),
    ("endoplasmic_reticulum", "Krtcap2", "pan_096565", "control", "Expressed / localized"),
    ("mitochondrion", "Gm44386", "pan_125999", "candidate", "Expressed / localized"),
    ("mitochondrion", "Mir22hg", "pan_024469", "candidate", "Expressed / not localized"),   # as in the print PDF
    ("mitochondrion", "Myot", "pan_071574", "candidate", "Not expressed"),
    ("mitochondrion", "Mtlbn", "pan_123179", "control", "Expressed / localized"),   # control per the Results
    ("mitochondrion", "Gm10039", "pan_027741", "candidate", "Expressed / localized"),
    ("mitochondrion", "Sdhaf4", "pan_000891", "candidate", "Expressed / localized"),
    ("mitochondrion", "Fam162a", "pan_059191", "candidate", "Expressed / localized"),
], columns=["comp", "gene", "pan_id", "role", "if_result"])
assert CONSTRUCTS["pan_id"].is_unique and len(CONSTRUCTS) == 21
IF_LABELS = ["Expressed / localized", "Expressed / localized (weak)", "Expressed / not localized", "Not expressed"]
assert CONSTRUCTS["if_result"].isin(IF_LABELS).all()
CONSTRUCT_IDS = DATA / "figure5_construct_pan_ids.txt"
CONSTRUCT_TRACKS = DATA / "figure5_construct_tracks.pkl"
CHANNELS = ["Marker", "ALFA", "Merge"]
# IF photos per construct: {pan_id: {channel: path to a square image}}. Empty: the micrographs are placed in
# Illustrator; every box here is a grey placeholder with its channel name.
IMAGES = {}
PER_ROW = 5

# layout (inches, top-left origin): A, then the construct blocks, keys
A_LO = -0.20                                            # A's second row (quadriceps subset) sits below y = 0
A_H, TOP = 0.74 - A_LO, 0.13                            # TOP: room for tag A above the schematic card
W = ct.PRINT_MM["full"] / 25.4
SZ = ct.cell_sizes(canvas_width=W, print_layout="full")
T_TAG, T_TTL, T_TXT = SZ.tag, 7.0, 6.0
LW = 0.6
TXT = "#000000"

PADJ = 0.05
UP, DOWN, NS = "#c44e52", "#3b7ddd", "#c8c8c8"          # Figure 4's volcano colours
GROUP_FILL = {"Sed": "#d4d4d4", "RW": "#3d3d3d"}       # figure4.py's box fills
SEX_MARK = {"M": "o", "F": "^"}
TIMES, SEXES, GROUPS = ["ZT4", "ZT16"], ["M", "F"], ["Sed", "RW"]
SEX_WORD = {"M": "Male", "F": "Female"}
CELLS = [(s, t) for s in SEXES for t in TIMES]          # M/ZT4, M/ZT16, F/ZT4, F/ZT16
MIN_AA = 40                                             # DeepLoc training set minimum length
PH_FILL, PH_EDGE, PH_TEXT = "#ececec", "#8c8c8c", "#595959"   # image placeholders


# ── load ─────────────────────────────────────────────────────────────────────
annot = pd.read_csv(rp.BULK / "gene_annotation.tsv", sep="\t", index_col="gene_id",
                    dtype=str)
res = pd.read_csv(DESEQ / "results.tsv.gz", sep="\t")
samples = pd.read_csv(DESEQ / "samples.tsv", sep="\t", index_col="sample")
norm = pd.read_csv(DESEQ / "normalized_counts.tsv.gz", sep="\t", index_col="gene_id")


def contrast(name):
    r = res[res["contrast"] == name].set_index("gene_id")
    assert len(r), name
    return r


cell_res = {(s, t): contrast(f"Exercise_{SEX_WORD[s]}_{t}") for s, t in CELLS}
musc = annot[(annot["gene_type"] == "smORF") & annot["comprehensive_in"].fillna("").str.contains("muscle")].copy()
allorfs = pd.read_csv(rp.CATALOG / "orfs.csv",
                      usecols=["pan_id", "tissue", "orf_set", "is_smorf", "chrom", "start", "end", "strand",
                               "aa_length", "general_smorf_type", "smorf_type", "comprehensive_in", "primary_in",
                               "gene_id", "host_gene_name", "blastoff_gene"],
                      dtype={"is_smorf": str, "gene_id": str})
dl = pd.read_csv(LOC / "deeploc_smorfs.csv", index_col="pan_id",
                 usecols=["pan_id", "set", "aa_length", "accurate_localizations", "accurate_p_nucleus",
                          "accurate_p_mitochondrion", "accurate_p_endoplasmic_reticulum",
                          "accurate_p_extracellular"])
sl = pd.read_csv(LOC / "reviewed" / "reviewed_uniprot_sl.csv", index_col="pan_id")
# only Reviewed smORFs still in the catalogue (the table is rebuilt for the current 1,190 after every combine)
sl = sl[sl.index.isin(dl.index[dl["set"] == "reviewed"])]
P_COL = {"nucleus": "accurate_p_nucleus", "mitochondrion": "accurate_p_mitochondrion",
         "endoplasmic_reticulum": "accurate_p_endoplasmic_reticulum"}

# Reviewed (sp_identical) smORFs Comprehensive in muscle -> their GENCODE gene's row, matched on
# any of the smORF's Ensembl gene_ids across tissues, else on host/UniProt gene name (figure4.py)
rv = allorfs[(allorfs["general_smorf_type"] == "Reviewed") & (allorfs["is_smorf"] == "True")
             & (allorfs["orf_set"] != "excluded") & allorfs["comprehensive_in"].fillna("").str.contains("muscle")]
gen = annot[annot["gene_type"] != "smORF"]
by_base = dict(zip(gen.index.str.split(".").str[0], gen.index))
by_name = gen.reset_index().drop_duplicates("gene_name").set_index("gene_name")["gene_id"]


def gencode_genes(d):
    """GENCODE gene rows of one smORF's orfs.csv rows: its Ensembl gene_ids, else its host / UniProt names."""
    hit = sorted({by_base[g] for g in d["gene_id"].dropna() if g in by_base})
    if not hit:
        hit = sorted({by_name[n] for n in set(d["host_gene_name"].dropna()) | set(d["blastoff_gene"].dropna())
                      if n in by_name.index})
    return hit


rev_gene, pan_genes = {}, {}
for pan, d in rv.groupby("pan_id"):
    pan_genes[pan] = gencode_genes(d)
    for g in pan_genes[pan]:
        rev_gene.setdefault(g, []).append(pan)
rv_pans = sorted(pan_genes)
missing_sl = [p for p in rv_pans if p not in sl.index]
assert not missing_sl, f"Reviewed pan_ids missing from reviewed_uniprot_sl.csv: {missing_sl[:5]}"
print(f"universe: Unreviewed {len(musc):,}, Reviewed {len(rv_pans):,} pan_ids -> {len(rev_gene):,} genes")

# ── sets (A and Figure S7) ───────────────────────────────────────────────────
dl_unrev = dl[dl["set"] == "unreviewed"]
dl_ok = dl_unrev[dl_unrev["aa_length"] >= MIN_AA]
# Reviewed: UniProt's location only for fully characterised entries (annotation score 5/5); the
# rest, like Unreviewed smORFs, take DeepLoc's call (>= 40 aa)
ann_score = sl["annotation_score"].astype(int)
low_rev = set(sl.index[ann_score < 5])
dl_any = dl[(dl["aa_length"] >= MIN_AA) & ((dl["set"] == "unreviewed") | dl.index.isin(low_rev))]
calls = dl_any["accurate_localizations"].str.split("|")
SETS, STEPS, CONFLICTS = {}, {}, {}
for k, word, cls, _, _ in COMPS:
    in_cls = calls.apply(lambda s, c=cls: c in s)
    hit = set(dl_any.index[in_cls])
    unrev = sorted(hit & set(musc.index))
    flag = sl[k].astype(bool) & (ann_score == 5)
    rev_p = [p for p in rv_pans if flag[p]]
    genes = sorted({g for p in rev_p for g in pan_genes[p]})
    rev_dl = [p for p in rv_pans if p in hit]
    dl_genes = sorted({g for p in rev_dl for g in pan_genes[p]})
    CONFLICTS[k] = sorted(annot.at[g, "gene_name"] for g in genes
                          if len({bool(flag[p]) for p in rev_gene[g]}) > 1)
    SETS[k] = {"unrev": unrev, "rev_pans": rev_p, "rev_genes": genes, "rev_dl_pans": rev_dl,
               "rev_dl_genes": dl_genes}
    all_cls = dl_unrev["accurate_localizations"].str.split("|").apply(lambda s, c=cls: c in s)
    STEPS[k] = {"deeploc_all": int(all_cls.sum()), "deeploc_40": int(len(hit & set(dl_unrev.index))),
                "deeploc_rev": int(len(hit & low_rev)), "unrev_muscle": len(unrev),
                "uniprot_all": int(flag.sum()), "uniprot_muscle": len(rev_p), "genes": len(genes),
                "rev_dl_muscle": len(rev_dl), "rev_dl_genes": len(dl_genes)}
    print(f"{word}: UniProt 5/5 {len(rev_p):,} pan_ids -> {len(genes):,} genes; DeepLoc {len(unrev):,} Unreviewed + "
          f"{len(rev_dl):,} Reviewed < 5/5 -> {len(dl_genes):,} genes (muscle)")


def grid_data(ids):
    return {c: r.reindex(ids).dropna(subset=["padj"]) for c, r in cell_res.items()}


def limits(*grids):
    fc = np.concatenate([v["log2FoldChange"].to_numpy() for g in grids for v in g.values()])
    y = np.concatenate([-np.log10(v["padj"].to_numpy()) for g in grids for v in g.values()])
    y = y[np.isfinite(y)]
    xl = max(1.0, np.ceil(np.nanpercentile(np.abs(fc), 99.5))) if fc.size else 1.0
    yl = max(2.0, np.ceil(np.nanpercentile(y, 99.5) * 1.05)) if y.size else 2.0
    return xl, yl


S7_SETS = {}                                            # compartment -> (UniProt 5/5 genes, DeepLoc ids, grids)
for k in BLOCK_ORDER:
    rev_ids = pd.Index(SETS[k]["rev_genes"])
    unrev_ids = pd.Index(SETS[k]["unrev"] + [g for g in SETS[k]["rev_dl_genes"] if g not in set(SETS[k]["unrev"])])
    S7_SETS[k] = (rev_ids, unrev_ids, {"rev": grid_data(rev_ids), "unrev": grid_data(unrev_ids)})

# ── constructs: counts row, best RW vs Sed cell, tracks ─────────────────────
con = CONSTRUCTS.copy()
first = allorfs[allorfs["pan_id"].isin(con["pan_id"])]
missing = sorted(set(con["pan_id"]) - set(first["pan_id"]))
assert not missing, f"constructs not in results/catalog/orfs.csv: {missing}"
info = first.groupby("pan_id").agg(gst=("general_smorf_type", "first"), smorf_type=("smorf_type", "first"),
                                   aa=("aa_length", "first"), comprehensive_in=("comprehensive_in", "first"),
                                   primary_in=("primary_in", "first"), host=("host_gene_name", "first"))
con = con.join(info, on="pan_id")
con["reviewed"] = con["gst"] == "Reviewed"
con["aa"] = con["aa"].astype(int)
con["muscle_comprehensive"] = con["comprehensive_in"].fillna("").str.split(",").map(lambda s: "muscle" in s)
count_row = {}
for p, d in first.groupby("pan_id"):
    if p in norm.index:
        count_row[p] = p                                # Unreviewed: the smORF's own row (-O counts)
    else:
        g = [x for x in gencode_genes(d) if x in norm.index]
        assert len(g) == 1, (p, g)
        count_row[p] = g[0]                             # Reviewed: its GENCODE gene
con["count_row"] = con["pan_id"].map(count_row)
con["count_name"] = [annot.at[g, "gene_name"] if g in annot.index and g != p else p
                     for p, g in zip(con["pan_id"], con["count_row"])]
for s, t in CELLS:
    r = cell_res[(s, t)]
    con[f"lfc_{s}_{t}"] = con["count_row"].map(r["log2FoldChange"])
    con[f"padj_{s}_{t}"] = con["count_row"].map(r["padj"])
pcols = [f"padj_{s}_{t}" for s, t in CELLS]
con["best_cell"] = con[pcols].idxmin(axis=1).where(con[pcols].notna().any(axis=1)).str.replace("padj_", "")
con["best_padj"] = con[pcols].min(axis=1)
con["best_lfc"] = [r[f"lfc_{c}"] if isinstance(c, str) else np.nan for c, (_, r) in zip(con["best_cell"],
                                                                                       con.iterrows())]
# drawing order: compartment blocks, controls last in each, otherwise the chosen order
con["_o"] = range(len(con))
con["_b"] = con["comp"].map({k: i for i, k in enumerate(BLOCK_ORDER)})
con["_r"] = con["role"].eq("control").astype(int)
con = con.sort_values(["_b", "_r", "_o"]).drop(columns=["_b", "_r"]).set_index("pan_id", drop=False)
# annotation class (unit border): Unreviewed (incl. TrEMBL-identical), Reviewed with UniProt
# annotation score < 5/5, Reviewed 5/5; scores from results/localization/reviewed/reviewed_uniprot_sl.csv (as A)
# The border class uses the MOUSE entry's score (as A); an "H" badge marks a mouse entry < 5/5 whose HUMAN ortholog
# is 5/5. Source: UniProt REST, 2026-11-23: construct gene ->
# (UniProt gene, mouse accession, mouse score, human ortholog accession, human score). Checked against
# results/localization/reviewed/reviewed_uniprot_sl.csv (the release A uses) below.
UNIPROT_SCORES = {
    "Ypel2": ("Ypel2", "Q65Z95", 2, "Q96QA6", 3),
    "Cdkn2aipnl": ("Xtbd1", "Q9D211", 2, "Q96HQ2", 4),
    "Smim19": ("Smim19", "Q80ZU4", 2, "Q96E16", 3),
    "Dpm3": ("Dpm3", "Q9D1Q4", 3, "Q9P2X0", 5),
    "Vma21": ("Vma21", "Q78T54", 3, "Q3ZAQ7", 5),
    "Dexi": ("Dexi", "Q9WUQ7", 1, "O95424", 3),
    "Sec61g": ("Sec61g", "P60060", 3, "P60059", 5),
    "Mtlbn": ("Stmp1", "P0DP99", 5, "E0CX11", 5),
    "Sdhaf4": ("Sdhaf4", "Q8BTE0", 4, "Q5VUM1", 4),
    "H2bc4": ("H2bc4", "Q6ZWY9", 5, "P62807", 5),
    "Krtcap2": ("Krtcap2", "Q5RL79", 3, "Q8N6L1", 5),
}
assert set(UNIPROT_SCORES) == set(con.loc[con["reviewed"], "gene"]), "UNIPROT_SCORES must cover every Reviewed construct"
con["ann_score"] = con["gene"].map(lambda g: UNIPROT_SCORES[g][2] if g in UNIPROT_SCORES else np.nan)
con["human_score"] = con["gene"].map(lambda g: UNIPROT_SCORES[g][4] if g in UNIPROT_SCORES else np.nan)
con["ann_class"] = np.where(~con["reviewed"], "unrev", np.where(con["ann_score"] == 5, "rev5", "revlow"))
con["human_mark"] = con["reviewed"] & (con["ann_score"] < 5) & (con["human_score"] == 5)
# figure order: per compartment, Reviewed 5/5, then Reviewed < 5/5, then Unreviewed; in a compartment
# with no Reviewed 5/5 card, the H-badged cards (human ortholog 5/5) lead, then the other Reviewed < 5/5, then
# Unreviewed. The chosen order within a group, a control last in its group. data/figure5_construct_pan_ids.txt follows
# the figure order.
con["_b"] = con["comp"].map({k: i for i, k in enumerate(BLOCK_ORDER)})
_has5 = con.groupby("comp")["ann_class"].transform(lambda c: (c == "rev5").any())
con["_c"] = np.where(con["ann_class"] == "rev5", 0, np.where(con["ann_class"] == "unrev", 3,
                     np.where(~_has5 & con["human_mark"], 1, 2)))
con["_r"] = con["role"].eq("control").astype(int)
con = con.sort_values(["_b", "_c", "_r", "_o"]).drop(columns=["_b", "_c", "_r"])
CONSTRUCT_IDS.write_text("\n".join(con["pan_id"]) + "\n")
_sl_all = pd.read_csv(LOC / "reviewed" / "reviewed_uniprot_sl.csv", index_col="pan_id")
for p_, r_ in con[con["reviewed"]].iterrows():
    if p_ in _sl_all.index and int(_sl_all.at[p_, "annotation_score"]) != r_["ann_score"]:
        print(f"  NOTE: {r_['gene']} mouse score {r_['ann_score']}/5 (REST 2026-11-23) vs "
              f"{int(_sl_all.at[p_, 'annotation_score'])}/5 in reviewed_uniprot_sl.csv")

jobs = sc.load_tracks(CONSTRUCT_TRACKS) if CONSTRUCT_TRACKS.exists() else {}
no_track = [p for p in con.index if p not in jobs]
if no_track:
    print(f"  WARNING: {len(no_track)} constructs have no track in {CONSTRUCT_TRACKS.name}: {no_track}")
RIBO_RUN = {}                                           # the dataset drawn: quadriceps (muscle) where it has P-sites
for p, j in jobs.items():
    ax_ = sc.Axis(j["segs"], j["r"]["strand"], j["blocks"])
    fr = ax_.frame[ax_.inside]
    v = j["counts"]["muscle"][ax_.inside]
    if v.sum() > 0:
        RIBO_RUN[p] = ("muscle", float((v[fr == 0] > 0).mean()), float(v[fr == 0].sum() / v.sum()))
    else:                                               # no quadriceps P-sites: the best-covered dataset
        best = max(((t, float((j["counts"][t][ax_.inside][fr == 0] > 0).mean())) for t, _, _ in sc.TISSUES),
                   key=lambda q: q[1])
        vv = j["counts"][best[0]][ax_.inside]
        RIBO_RUN[p] = (best[0], best[1], float(vv[fr == 0].sum() / vv.sum()) if vv.sum() else 0.0)
print("constructs:", ", ".join(f"{r.gene} {r.best_cell} {r.best_padj:.1e}" for r in con.itertuples()))


# ── shared drawing helpers ─────────────────────────────────────────────────────
def sci(v):
    return f"{v:.1e}".replace("e-0", "e-").replace("-", "−")


BOX_EDGE = {"Sed": "#7f7f7f", "RW": "#3d3d3d"}           # Sed: light fill, grey outline; RW: solid dark (key fills)
BOX_LW = 0.5                                           # thin box lines, Cell's 0.5 pt minimum
DOT_COL = "#7f7f7f"                                    # libraries: small mid-grey dots, readable on both fills
RW_BAND = "#e9e9e9"                                    # light band behind each RW box; Sed unshaded


def group_key_handles(lw):
    """Key handles: Sed = white column + light box, RW = shaded column + dark box (pass sc.KEY_HANDLER)."""
    return [(Patch(fc="white", ec="#bdbdbd", lw=lw), Patch(fc=GROUP_FILL["Sed"], ec=BOX_EDGE["Sed"], lw=lw)),
            (Patch(fc=RW_BAND, ec="none"), Patch(fc=GROUP_FILL["RW"], ec=BOX_EDGE["RW"], lw=lw))]


def box_panel(a, row, z):
    """figure4.py's box plot, thinned for the cards: normalized counts per library, Sed / RW in
    each sex within ZT4 | ZT16; narrow boxes with a gap between Sed and RW, libraries as small dots.
    z: sizes (txt pt, lw, point area, label)."""
    v = norm.loc[row]
    pos, ticks, labs = 0.0, [], []
    for ti, t in enumerate(TIMES):
        for s in SEXES:
            for g in GROUPS:
                y = v[samples.index[(samples["Time"] == t) & (samples["Sex"] == s) & (samples["Group"] == g)]]
                blw = z.get("box_lw", BOX_LW)
                if g == "RW":
                    a.axvspan(pos - 0.5, pos + 0.5, fc=RW_BAND, ec="none", lw=0, zorder=0)
                a.boxplot([y.to_numpy()], positions=[pos], widths=0.5, patch_artist=True, showfliers=False,
                          boxprops=dict(facecolor=GROUP_FILL[g], edgecolor=BOX_EDGE[g], lw=blw),
                          medianprops=dict(color="white" if g == "RW" else TXT, lw=blw),
                          whiskerprops=dict(color=BOX_EDGE[g], lw=blw), capprops=dict(color=BOX_EDGE[g], lw=blw),
                          capwidths=0.3)
                jit = np.linspace(-0.12, 0.12, len(y))
                a.scatter(pos + jit, y, s=z["pt"], marker="o", facecolors=DOT_COL, edgecolors="none", zorder=4)
                pos += 1
            ticks.append(pos - 1.5)
            labs.append(s)
            pos += 0.3
        if ti == 0:
            a.axvline(pos - 0.15, color="#7f7f7f", lw=z["lw"])
        pos += 0.3
    a.set_xticks(ticks)
    a.set_xticklabels(labs, fontsize=z["txt"])
    a.set_xlim(-0.7, pos - 0.6 - 1 + 0.7)                # last box + 0.7
    a.set_ylim(0, None)
    a.yaxis.set_major_locator(MaxNLocator(nbins=z.get("nbins", 3), integer=True, min_n_ticks=2))
    a.tick_params(labelsize=z["txt"], length=z["tick"], width=z["lw"], pad=1.2)
    for sp in ("top", "right"):
        a.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        a.spines[sp].set_linewidth(z["lw"])
    if z.get("ylabel"):
        a.set_ylabel(z["ylabel"], fontsize=z["txt"], labelpad=1)
    for ti, t in enumerate(TIMES):
        a.text((ti + 0.5) / 2, 1.0, t, transform=a.transAxes, fontsize=z["txt"], ha="center", va="bottom")


def image_box(fig, x, y, s, channel, z, img=None):
    """One square IF image at (x, y) (inches, top-left) of side s; a grey placeholder until IMAGES has it."""
    fw, fh = fig.get_size_inches()
    a = fig.add_axes([x / fw, 1 - (y + s) / fh, s / fw, s / fh])
    a.set_xticks([])
    a.set_yticks([])
    if img is None:
        a.set_facecolor(PH_FILL)
        a.text(0.5, 0.5, channel, transform=a.transAxes, fontsize=z["txt"], ha="center", va="center",
               color=PH_TEXT)
        for sp in a.spines.values():
            sp.set_linewidth(z["lw_ph"])
            sp.set_edgecolor(PH_EDGE)
    else:
        a.imshow(plt.imread(img), aspect="equal")
        a.text(0.04, 0.96, channel, transform=a.transAxes, fontsize=z["txt"], ha="left", va="top", color="white")
        for sp in a.spines.values():
            sp.set_visible(False)
    return a


# unit border per annotation class: solid black = Reviewed 5/5, dashed black = Reviewed < 5/5, solid
# blue = Unreviewed. The blue is a saturated ultramarine, clear of the smORF azure (#2a78d6) and the nuclear navy
# (#1f3b73); dashed vs solid keeps the two black classes apart without colour. Key order = this order.
BORDER = {"rev5": dict(ec="#000000", ls="solid", lw=0.9, label="Reviewed, score 5/5"),
          "revlow": dict(ec="#000000", ls=(0, (3.0, 1.6)), lw=0.9, label="Reviewed, score < 5/5"),
          "unrev": dict(ec="#1f1fd1", fc="#f2f6fc", ls="solid", lw=0.9, label="Unreviewed")}   # barely tinted fill


def hbadge(fig, x, y, z, ha="right"):
    """The "H" badge (human ortholog 5/5) with its baseline at (x, y) inches from the top-left."""
    fw, fh = fig.get_size_inches()
    return fig.text(x / fw, 1 - y / fh, "H", fontsize=z["txt"], fontweight="bold", ha=ha, va="baseline", color=TXT,
                    bbox=dict(boxstyle="round,pad=0.15", fc="none", ec=TXT, lw=z["lw"]))


# Gm10039: a processed pseudogene of Atp5mc1, one nucleotide / one amino acid different; reads specific
# to Gm10039 (covering that nucleotide) give 8 in-frame P-sites near codons 124-133, ~0.5% of the Atp5mc1 signal at that
# base, so its scores are dominated by reads shared with Atp5mc1. Marked with a dagger; numbers in the legend / stats.
DAGGER = {"Gm10039": "Gm10039 is a processed pseudogene of Atp5mc1 (one nucleotide and one amino acid different); "
                     "reads specific to Gm10039 (covering that nucleotide) give 8 in-frame P-sites near codons 124-133, "
                     "about 0.5% of the Atp5mc1 signal at that base, so its scores are dominated by reads it shares "
                     "with Atp5mc1."}


def unit_title(r):
    """(gene, second line): smORF type for Unreviewed, nothing for Reviewed (the border says it), control."""
    typ = "control" if r["role"] == "control" else "" if r["reviewed"] else r["smorf_type"]
    if r["gene"] == "H2bc4":
        typ = "H2B control"
    dag = "\u2020" if r["gene"] in DAGGER else ""
    return r["gene"], (f"{typ}, {r['aa']} aa" if typ else f"{r['aa']} aa") + dag


def padj_line(r):
    if not isinstance(r["best_cell"], str):
        return "RW vs Sed: not tested"
    s, t = r["best_cell"].split("_")
    return f"padj {sci(r['best_padj'])}, {s} {t}"


def unit_geom(w, z):
    """Unit layout (inches from the unit's top) for width w: title (2 lines), Ribo-seq track, the images (Marker over
    ALFA on the left, Merge twice their size on the right), the IF result (two lines), the padj
    line, the box plot."""
    k, pad = z["k"], z["pad"]
    sq = (w - 2 * pad - 2 * z["sq_gap"]) / 3                # small squares; Merge = 2 sq + gap
    g = {"sq": sq, "big": 2 * sq + z["sq_gap"], "track_top": pad + z["title_h"], "track_h": z["track_h"]}
    g["sq_top"] = g["track_top"] + g["track_h"] + 0.01 * k
    g["if_top"] = g["sq_top"] + g["big"] + 0.01 * k        # IF result, two lines ("Expressed /" + the rest)
    g["padj_top"] = g["if_top"] + 2 * z["line_h"] + 0.005 * k
    g["box_top"] = g["padj_top"] + z["box_gap"]
    g["h"] = g["box_top"] + z["box_h"] + z["tick_h"] + pad
    return g


def draw_unit(fig, r, x, y, w, z):
    """One construct in a box (x, y) (inches, top-left) of width w, bordered by its annotation class. -> track
    y max."""
    fw, fh = fig.get_size_inches()
    rend = fig.canvas.get_renderer()
    k, pad = z["k"], z["pad"]
    g = unit_geom(w, z)
    b = BORDER[r["ann_class"]]
    fig.add_artist(FancyBboxPatch((x / fw, 1 - (y + g["h"]) / fh), w / fw, g["h"] / fh,
                                  boxstyle=f"round,pad=0,rounding_size={0.03 * k / fw}", transform=fig.transFigure,
                                  fc=b.get("fc", "none"), ec=b["ec"], ls=b["ls"], lw=b["lw"] * z["border_k"],
                                  zorder=0))
    xi, wi = x + pad, w - 2 * pad
    gene, typ = unit_title(r)
    fig.text(xi / fw, 1 - (y + pad + 0.08 * k) / fh, gene, fontsize=z["ttl"], style="italic", va="baseline",
             ha="left")
    t2 = fig.text(xi / fw, 1 - (y + pad + 0.165 * k) / fh, typ, fontsize=z["txt"], va="baseline", ha="left")
    if r["human_mark"]:                                 # human ortholog 5/5, mouse entry < 5/5
        hbadge(fig, x + w - pad - 0.025 * k, y + pad + 0.085 * k, z)
    for t in fig.texts[-2:]:
        if t.get_window_extent(rend).x1 / fig.dpi > x + w - pad * 0.5:
            print(f"  WARNING: title runs past the unit: {t.get_text()}")
    # track
    ymax = np.nan
    ty, th = y + g["track_top"], g["track_h"]
    if r["pan_id"] in jobs:
        job = jobs[r["pan_id"]]
        run = RIBO_RUN[r["pan_id"]][0]
        n0 = len(fig.axes)
        rib = sc.draw_panel(fig, (xi, fh - ty - th, wi, th), job["r"], job["host"], job["blocks"], job["segs"],
                            job["counts"], labels={run: ""}, ink=TXT, muted=TXT, fs=z["fs"], fonts=z["fonts"],
                            gutter=z["gut"], t_row="fill", true_row=False, header=False, tissues=[run],
                            legend=False, caption=False, min_share=0.5, scale_smorf=True, zero_tick=False)
        for a in fig.axes[n0:]:
            a.set_facecolor("white" if a.axison else "none")   # track plot areas white on a tinted card
            for pa in [pa for pa in a.patches if not pa.get_clip_on()
                       and tuple(pa.get_facecolor()) in TIS_RGBA]:
                pa.remove()                             # tissue swatch: the key carries the colour
            for sp in a.spines.values():
                sp.set_linewidth(z["lw"])
            a.tick_params(axis="y", length=z["tick"], width=z["lw"], pad=1.2)
            for t in a.texts:                           # "smORF drawn xN" -> "xN" (legend)
                if t.get_text().startswith("smORF drawn"):
                    t.set_text(t.get_text().replace("smORF drawn ", ""))
        ymax = rib[0].get_ylim()[1]
        if run != "muscle":
            fig.text((xi + wi) / fw, 1 - (ty + th) / fh, sc.SHORT.get(run, run), fontsize=z["txt"], ha="right",
                     va="top")
    else:                                               # only if a construct is missing from the pickle
        a = fig.add_axes([xi / fw, 1 - (ty + th) / fh, wi / fw, (th - 0.08 * k) / fh])
        a.set_xticks([])
        a.set_yticks([])
        a.set_facecolor(PH_FILL)
        a.text(0.5, 0.5, "Ribo-seq track", transform=a.transAxes, fontsize=z["txt"], ha="center", va="center",
               color=PH_TEXT)
    # squares, side by side under the track
    img = IMAGES.get(r["pan_id"], {})
    image_box(fig, xi, y + g["sq_top"], g["sq"], "Marker", z, img.get("Marker"))
    image_box(fig, xi, y + g["sq_top"] + g["sq"] + z["sq_gap"], g["sq"], "ALFA", z, img.get("ALFA"))
    image_box(fig, xi + g["sq"] + z["sq_gap"], y + g["sq_top"], g["big"], "Merge", z, img.get("Merge"))
    # padj line, box plot
    lines = r["if_result"].split(" / ", 1)
    lines = [lines[0] + " /", lines[1]] if len(lines) == 2 else lines
    for n_, t in enumerate(lines):
        fig.text(xi / fw, 1 - (y + g["if_top"] + n_ * z["line_h"]) / fh, t, fontsize=z["txt"], va="top", ha="left")
    pt = fig.text(xi / fw, 1 - (y + g["padj_top"]) / fh, padj_line(r), fontsize=z["txt"], va="top", ha="left")
    if pt.get_window_extent(rend).x1 / fig.dpi > x + w - pad * 0.5:
        print(f"  WARNING: padj line runs past the unit: {gene}")
    a = fig.add_axes([(xi + z["box_l"]) / fw, 1 - (y + g["box_top"] + z["box_h"]) / fh,
                      (wi - z["box_l"] - 0.02 * k) / fw, z["box_h"] / fh])
    box_panel(a, r["count_row"], {**z, "ylabel": z.get("ylabel_now")})
    return ymax


def volcano_grid(fig, dsets, title, sub, x0, y0, w, h, lims, face, z):
    """2x2 exercise volcanoes (rows M, F; columns ZT4, ZT16); dsets = {"rev": UniProt 5/5 genes, "unrev":
    DeepLoc}. z: margins (inches) and sizes. -> {set: per-cell stats}."""
    fw, fh = fig.get_size_inches()
    xl, yl = lims
    fig.text(x0 / fw, 1 - y0 / fh, title, fontsize=z["ttl"], va="top", ha="left", color=TXT)
    fig.text(x0 / fw, 1 - (y0 + z["sub_dy"]) / fh, sub, fontsize=z["txt"], va="top", ha="left", color=TXT,
             linespacing=1.15)
    LM, RM, TM, BM, GX, GY = z["m"]
    mw, mh = (w - LM - RM - GX) / 2, (h - TM - BM - GY) / 2
    stats = {kk: {} for kk in dsets}
    for i, (s, t) in enumerate(CELLS):
        r, c = divmod(i, 2)
        a = fig.add_axes([(x0 + LM + c * (mw + GX)) / fw, 1 - (y0 + TM + r * (mh + GY) + mh) / fh, mw / fw, mh / fh])
        a.set_facecolor(face)                           # compartment colour (Figure 5A chips)
        for kind, zz in (("unrev", 3), ("rev", 4)):     # 5/5 diamonds over the DeepLoc dots
            v = dsets[kind][(s, t)]
            fc = v["log2FoldChange"].clip(-xl, xl)
            y = (-np.log10(v["padj"])).clip(upper=yl)
            sig = v["padj"] < PADJ
            col = np.where(~sig, NS, np.where(v["log2FoldChange"] > 0, UP, DOWN))
            o = np.argsort(sig.to_numpy())              # significant on top
            if kind == "rev":
                ec = np.where(sig.to_numpy(), TXT, DIA_EDGE_NS)
                a.scatter(fc.to_numpy()[o], y.to_numpy()[o], s=z["dia"], marker="D", c=col[o], edgecolors=ec[o],
                          linewidths=z["dia_ew"], zorder=zz)
            else:
                a.scatter(fc.to_numpy()[o], y.to_numpy()[o], s=z["dot"], c=col[o], linewidths=0, zorder=zz)
            stats[kind][(s, t)] = (len(v), int((sig & (v["log2FoldChange"] > 0)).sum()),
                                   int((sig & (v["log2FoldChange"] < 0)).sum()),
                                   int(((v["log2FoldChange"].abs() > xl) | (-np.log10(v["padj"]) > yl)).sum()))
        a.axhline(-np.log10(PADJ), color=TXT, lw=z["lw_ref"], ls=(0, (2, 1.5)), zorder=2)
        a.axvline(0, color="#7f7f7f", lw=z["lw_ref"], ls=(0, (2, 1.5)), zorder=2)
        a.set_xlim(-xl * 1.05, xl * 1.05)
        a.set_ylim(0, yl * 1.06)
        if r == 0:
            a.text(0.5, 1.03, t, transform=a.transAxes, fontsize=z["txt"], ha="center", va="bottom")
        a.yaxis.set_major_locator(MaxNLocator(nbins=2, integer=True))
        if c:
            a.text(1.04, 0.5, s, transform=a.transAxes, fontsize=z["txt"], ha="left", va="center")
            a.set_yticklabels([])
        xt = max(q for q in (0.5, 1, 2, 3, 4, 5, 6, 8, 10) if q <= 0.75 * xl)
        a.set_xticks([-xt, 0, xt])
        a.set_xticklabels([] if not r else [f"{-xt:g}".replace("-", "−"), "0", f"{xt:g}"])
    fig.text((x0 + LM + mw + GX / 2) / fw, 1 - (y0 + h - 0.015) / fh, "log$_2$ FC (RW / Sed)",
             fontsize=z["txt"], ha="center", va="bottom")
    fig.text((x0 + 0.02) / fw, 1 - (y0 + TM + mh + GY / 2) / fh, "−log$_{10}$ padj", fontsize=z["txt"],
             rotation=90, ha="left", va="center")
    return stats


def s8_title(k):
    rev_ids, unrev_ids, _ = S7_SETS[k]
    return (SHORT[k], f"UniProt 5/5: {len(rev_ids):,} genes\nDeepLoc: {len(SETS[k]['unrev']):,} smORFs + "
                      f"{len(SETS[k]['rev_dl_genes']):,} genes")


TIS_RGBA = {matplotlib.colors.to_rgba(c) for _, _, c in sc.TISSUES}
DIA_EDGE_NS = "#8c8c8c"                                 # n.s. diamonds recede
KEY_GREY = "#8c8c8c"


def track_key(short=False):
    """Ribo-seq key items, labels capitalized (in-frame colour = quadriceps)."""
    h, lab = sc.key_items(tissues=["muscle"])
    return h, [{"start": "Start", "stop": "Stop"}.get(t, t) for t in lab]


# print unit geometry (inches) and sizes
UZ = dict(k=1.0, ttl=T_TTL, txt=T_TXT, lw=LW, lw_ph=0.5, tick=2, pt=0.9, sq_gap=0.025, fs=0.33, pad=0.025,
          title_h=0.17, fonts={"end": T_TXT, "tick": T_TXT, "label": T_TXT, "legend": T_TXT, "caption": T_TXT,
                               "header": T_TTL, "header_right": T_TXT},
          gut=0.25, track_h=0.35, box_gap=0.155, box_h=0.26, tick_h=0.105, box_l=0.235, nbins=2, border_k=1.0,
          line_h=0.08)


# ── drawing ──────────────────────────────────────────────────────────────────
plt.rcParams.update({"font.family": "Arial", "font.size": T_TXT, "axes.linewidth": LW,
                     "xtick.major.width": LW, "ytick.major.width": LW, "xtick.major.size": 2,
                     "ytick.major.size": 2, "xtick.labelsize": T_TXT, "ytick.labelsize": T_TXT,
                     "xtick.major.pad": 1.5, "ytick.major.pad": 1.5, "pdf.fonttype": 42,
                     "text.color": TXT, "axes.labelcolor": TXT, "xtick.color": TXT, "ytick.color": TXT})

# construct rows (one page, <= 200 mm): one compartment per row, seven cards each (B nuclear, C ER / SR,
# D mitochondrial); a grey bar over each row names the compartment.
PER_ROW_PRINT = 7
UX0 = 0.10                                              # left margin: the box plots' y label
U_GAP = 0.05                                            # between unit borders
UW = (W - UX0 - (PER_ROW_PRINT - 1) * U_GAP - 0.01) / PER_ROW_PRINT
U_G = unit_geom(UW, UZ)
CHIP_H, CHIP_GAP, ROW_GAP = 0.09, 0.01, 0.025
ROW_PITCH = CHIP_H + CHIP_GAP + U_G["h"] + ROW_GAP
KEY_H = 0.26
SLOTS = []                                              # one compartment per row: 7 + 7 + 7
for b, k in enumerate(BLOCK_ORDER):
    ids = list(con.index[con["comp"] == k])
    assert len(ids) <= PER_ROW_PRINT, (k, len(ids))
    SLOTS += [(k, p) for p in ids] + [(k, None)] * (PER_ROW_PRINT - len(ids))
N_ROWS = int(np.ceil(len(SLOTS) / PER_ROW_PRINT))
B_Y0 = TOP + A_H + 0.035
H = B_Y0 + N_ROWS * ROW_PITCH + KEY_H
print(f"Figure 5: {W * 25.4:.0f} x {H * 25.4:.1f} mm; unit {UW:.2f} x {U_G['h']:.2f} in (Marker / ALFA "
      f"{U_G['sq'] * 25.4:.1f} mm, Merge {U_G['big'] * 25.4:.1f} mm), "
      f"{len(SLOTS)} slots in {N_ROWS} rows of {PER_ROW_PRINT}")
assert H <= 200 / 25.4 + 1e-9, f"Figure 5 is {H * 25.4:.1f} mm tall (limit 200 mm)"
fig = plt.figure(figsize=(W, H))
renderer = fig.canvas.get_renderer()


def iax(x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def tag(x, y, letter, f=None, fh=None):
    f, fh = f or fig, fh or H
    f.text(x / f.get_size_inches()[0], 1 - y / fh, letter, fontsize=T_TAG, fontweight="bold", va="top", ha="left",
           color=TXT)


tag(0.0, 0.01, "A")


# A: schematic, in a row-sized axes with inch data units (y up)
def rbox(a, x, y, w, h, lines, ec=TXT, fc="white"):
    a.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.03", fc=fc, ec=ec,
                               lw=0.8, clip_on=False))
    hs = [sz * 1.22 / 72 for _, sz, _ in lines]
    yy = y + h / 2 + sum(hs) / 2
    for (t, sz, st), hh in zip(lines, hs):
        a.text(x + w / 2, yy - hh / 2, t, fontsize=sz, style=st, ha="center", va="center", color=TXT)
        yy -= hh


def rarrow(a, x0, y0, x1, y1):
    a.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=0.8, color=TXT,
                                shrinkA=0, shrinkB=0, clip_on=False))


ah = A_H
aa_ = iax(0, TOP, W, ah)
aa_.set_xlim(0, W)
aa_.set_ylim(A_LO, A_LO + ah)
aa_.axis("off")
ct.schematic_card(fig, 0.0, TOP - 0.01, W, ah - 0.03)   # A on the grey schematic card
n_all, n_rev_all, n_unrev_all = len(dl), int((dl["set"] == "reviewed").sum()), len(dl_unrev)
n5, nlow = int((ann_score == 5).sum()), int((ann_score < 5).sum())
L1, L2, L3 = 0.60, 0.37, 0.13                           # row centres: score 5, score < 5 / Reviewed, Unreviewed


def cbox(x0, x1, yc, h, lines):
    rbox(aa_, x0, yc - h / 2, x1 - x0, h, [(t, T_TXT, "normal") for t in lines])


cbox(0.10, 1.08, L2, 0.24, ["Comprehensive smORFs", f"n = {n_all:,}"])
cbox(1.24, 2.22, (L1 + L2) / 2, 0.24, [f"Reviewed, {n_rev_all:,}", "Swiss-Prot protein"])
cbox(1.24, 2.22, L3, 0.22, [f"Unreviewed, {n_unrev_all:,}", f"{len(dl_ok):,} are ≥ {MIN_AA} aa"])
cbox(2.38, 3.38, L1, 0.21, ["UniProt annotation", f"score 5/5: {n5:,}"])
cbox(2.38, 3.38, L2, 0.21, ["UniProt annotation", f"score 1–4/5: {nlow:,}"])
cbox(3.54, 4.70, L1, 0.21, ["UniProt subcellular", "location, curated"])
cbox(3.54, 4.70, (L2 + L3) / 2, 0.40, ["DeepLoc 2.1", "(ProtT5 model)", f"calls kept for ≥ {MIN_AA} aa"])
rarrow(aa_, 1.08, L2 + 0.04, 1.24, (L1 + L2) / 2)
rarrow(aa_, 1.08, L2 - 0.06, 1.24, L3)
rarrow(aa_, 2.22, (L1 + L2) / 2 + 0.05, 2.38, L1)
rarrow(aa_, 2.22, (L1 + L2) / 2 - 0.05, 2.38, L2)
rarrow(aa_, 3.38, L1, 3.54, L1)
rarrow(aa_, 3.38, L2, 3.54, L2)
rarrow(aa_, 2.22, L3, 3.54, L3)
# (the counts table takes the place of the removed cell cartoon)
# counts: compartment x source (all Comprehensive smORFs; multi-label calls count in each)
tx0, cols_x = 5.24, (6.10, 6.72)                       # chip centre; UniProt, DeepLoc right edges
aa_.text(cols_x[0], L1 + 0.06, "UniProt", fontsize=T_TXT, ha="right", va="center")
aa_.text(cols_x[1], L1 + 0.06, "DeepLoc", fontsize=T_TXT, ha="right", va="center")
for i, (k, word, cls, band, st) in enumerate(COMPS):
    y = L1 - 0.11 - i * 0.155
    lab = {"nucleus": "Nucleus", "mitochondrion": "Mitochondrion", "endoplasmic_reticulum": "ER / SR"}[k]
    aa_.add_patch(FancyBboxPatch((tx0 - 0.36, y - 0.06), 0.72, 0.12, boxstyle="round,pad=0,rounding_size=0.02",
                                 fc=band, ec=st, lw=0.8, clip_on=False))
    aa_.text(tx0, y, lab, fontsize=T_TXT, ha="center", va="center")
    aa_.text(cols_x[0], y, f"{STEPS[k]['uniprot_all']:,}", fontsize=T_TXT, ha="right", va="center")
    aa_.text(cols_x[1], y, f"{STEPS[k]['deeploc_40'] + STEPS[k]['deeploc_rev']:,}", fontsize=T_TXT, ha="right",
             va="center")
# second row: the smORFs Comprehensive in quadriceps Ribo-seq (the muscle run), and the exercise response in
# quadriceps bulk RNA-seq (Figure S7; the construct box plots use the same DESeq2)
# one-line boxes across the full width (one page)
LQ, LQH = A_LO + 0.10, 0.13
cbox(0.06, 3.37, LQ, LQH, [f"Comprehensive in quadriceps Ribo-seq: {len(musc):,} Unreviewed; {len(rv_pans):,} Reviewed "
                           f"({len(rev_gene):,} genes)"])
cbox(3.49, 6.84, LQ, LQH, ["Exercise response, quadriceps bulk RNA-seq: RW vs Sed per sex × time"])
rarrow(aa_, 0.59, L2 - 0.12, 0.59, LQ + LQH / 2)
rarrow(aa_, 3.37, LQ, 3.49, LQ)
# dashed link: the DeepLoc calls are what Figure S7 plots
aa_.plot([4.12, 4.12], [(L2 + L3) / 2 - 0.20, LQ + LQH / 2], ls=(0, (2, 1.5)), lw=0.8, color=TXT, clip_on=False)

# B-D: the constructs; per row, a chip over each run of one compartment (tag B / C / D at its first run)
TRACK_SCALE = {}
tagged = set()
for row in range(N_ROWS):
    y = B_Y0 + row * ROW_PITCH
    uy = y + CHIP_H + CHIP_GAP
    slots = SLOTS[row * PER_ROW_PRINT:(row + 1) * PER_ROW_PRINT]
    for j, (k, p) in enumerate(slots):
        if p is not None:
            TRACK_SCALE[p] = draw_unit(fig, con.loc[p], UX0 + j * (UW + U_GAP), uy, UW, {**UZ, "ylabel_now": None})
    runs, j = [], 0                                     # (compartment, first slot, last slot) of filled slots
    while j < len(slots):
        k, p = slots[j]
        if p is None:
            j += 1
            continue
        j1 = j
        while j1 + 1 < len(slots) and slots[j1 + 1][0] == k and slots[j1 + 1][1] is not None:
            j1 += 1
        runs.append((k, j, j1))
        j = j1 + 1
    for k, j0, j1 in runs:
        word, band, st = COMP[k]
        x0, x1 = UX0 + j0 * (UW + U_GAP), UX0 + j1 * (UW + U_GAP) + UW
        if k not in tagged:
            tag(x0 - 0.10 if j0 else 0.0, y - 0.02, "BCD"[BLOCK_ORDER.index(k)])
            tagged.add(k)
        fig.add_artist(FancyBboxPatch((x0 / W, 1 - (y + CHIP_H) / H), (x1 - x0) / W, CHIP_H / H,
                                      boxstyle="round,pad=0,rounding_size=0.004", transform=fig.transFigure,
                                      fc=BAR_FILL, ec="none", lw=0))
        fig.text((x0 + x1) / 2 / W, 1 - (y + CHIP_H / 2) / H, SHORT[k], fontsize=T_TXT, ha="center", va="center")
    by = uy + U_G["box_top"] + UZ["box_h"] / 2           # one y label per row, left of the first box plot
    j_first = next(j for j, (_, p) in enumerate(slots) if p is not None)   # beside the row's first box plot
    fig.text((UX0 + j_first * (UW + U_GAP) - 0.055) / W, 1 - by / H, "Counts", fontsize=T_TXT, rotation=90,
             ha="center", va="center")

# bottom, two lines: box fill (Sed / RW) and the Ribo-seq track key; card borders and the H badge
KW = dict(frameon=False, fontsize=T_TXT, handletextpad=0.4, columnspacing=1.0, borderaxespad=0, borderpad=0)
bleg = fig.legend(handles=group_key_handles(BOX_LW), labels=GROUPS, handler_map=sc.KEY_HANDLER,
                  loc="lower left", bbox_to_anchor=(0.06 / W, 0.15 / H), ncol=2, handlelength=2.2, handleheight=0.7,
                  **KW)
leg_x = bleg.get_window_extent(renderer).x1 / fig.dpi + 0.3
_h, _l = track_key()
fig.legend(handles=_h, labels=_l, handler_map=sc.KEY_HANDLER, loc="lower left",
           bbox_to_anchor=(leg_x / W, 0.15 / H), ncol=len(_h), handlelength=1.4, handleheight=0.7, **KW)
# second key line: Reviewed 5/5 | Reviewed < 5/5 | H (applies to Reviewed < 5/5) | Unreviewed
def _bkey(keys, x):
    lg = fig.legend(handles=[Patch(fc=BORDER[c].get("fc", "none"), ec=BORDER[c]["ec"], ls=BORDER[c]["ls"],
                                   lw=BORDER[c]["lw"]) for c in keys], labels=[BORDER[c]["label"] for c in keys],
                    loc="lower left", bbox_to_anchor=(x / W, 0.02 / H), ncol=len(keys), handlelength=2.2,
                    handleheight=0.9, **KW)
    fig.add_artist(lg)
    return lg.get_window_extent(renderer).x1 / fig.dpi


_bx = _bkey(["rev5", "revlow"], 0.06) + 0.10
hbadge(fig, _bx, H - 0.035, UZ, ha="left")
_ht = fig.text((_bx + 0.13) / W, 0.035 / H, "Human ortholog 5/5", fontsize=T_TXT, ha="left", va="baseline")
_bkey(["unrev"], _ht.get_window_extent(renderer).x1 / fig.dpi + 0.10)

# ── Figure S7: the exercise volcano grids, one per compartment ─────────────────────────────
S7_W, S7_H, S7_KEY = W / 3, 2.0, 0.22
HS = 0.02 + S7_H + S7_KEY
figS7 = plt.figure(figsize=(W, HS))
VZ = dict(ttl=T_TTL, txt=T_TXT, sub_dy=0.12, m=(0.30, 0.13, 0.46, 0.24, 0.06, 0.05), dot=2.0, dia=6.0, dia_ew=0.35,
          lw_ref=0.5)
volc_stats, s7_lims = {}, {}
for i, k in enumerate(BLOCK_ORDER):
    x0 = i * S7_W
    tag(x0, 0.02, "ABC"[i], figS7, HS)
    ttl, sub = s8_title(k)
    s7_lims[k] = limits(*S7_SETS[k][2].values())
    st_ = volcano_grid(figS7, S7_SETS[k][2], ttl, sub, x0 + 0.17, 0.02, S7_W - 0.19, S7_H, s7_lims[k],
                       COMP[k][1], VZ)
    volc_stats.update({(k, kind): v for kind, v in st_.items()})
vleg = [Line2D([], [], ls="", marker="o", ms=3, mfc=UP, mec="none", label="Up"),
        Line2D([], [], ls="", marker="o", ms=3, mfc=DOWN, mec="none", label="Down"),
        Line2D([], [], ls="", marker="o", ms=3, mfc=NS, mec="none", label="n.s."),
        Line2D([], [], ls="", marker="D", ms=3, mfc=KEY_GREY, mec=TXT, mew=0.35, label="UniProt 5/5"),
        Line2D([], [], ls="", marker="o", ms=2.2, mfc=KEY_GREY, mec="none", label="DeepLoc")]
figS7.legend(handles=vleg, loc="lower left", bbox_to_anchor=(0.17 / W, 0.03 / HS), ncol=5, frameon=False,
             fontsize=T_TXT, handlelength=0.8, handletextpad=0.3, columnspacing=1.2, borderaxespad=0, borderpad=0)


# ---- Cell checks: text 6-8 pt, strokes >= 0.5 pt at print (from figure1.py) --------
def cell_check(f):
    bad = []
    for t in f.findobj(matplotlib.text.Text):
        if t.get_visible() and t.get_text().strip() and not 6 - 1e-6 <= t.get_fontsize() <= 8 + 1e-6:
            bad.append(f"text {t.get_fontsize():.2f} pt: {t.get_text()[:40]!r}")
    for ln in f.findobj(matplotlib.lines.Line2D):
        if ln.get_visible() and ln.get_linestyle() not in ("None", "") and len(ln.get_xdata()) > 1 \
                and 0 < ln.get_linewidth() < 0.5 - 1e-6:
            bad.append(f"line {ln.get_linewidth():.2f} pt")
    for pa in f.findobj(matplotlib.patches.Patch):
        ec = pa.get_edgecolor()
        if pa.get_visible() and ec[3] > 0 and 0 < pa.get_linewidth() < 0.5 - 1e-6:
            bad.append(f"stroke {pa.get_linewidth():.2f} pt on {type(pa).__name__}")
    for b in sorted(set(bad)):
        print("CELL:", b)
    print(f"cell_check: {len(set(bad))} problem(s)")


from PIL import Image  # noqa: E402


def save(f, out):
    cell_check(f)
    ct.cell_save(f, f"{out}.pdf")
    ct.cell_save(f, f"{out}.tif")
    # matplotlib writes RGBA; Cell wants RGB, so flatten onto white and rewrite (LZW, same dpi)
    im = Image.open(f"{out}.tif")
    dpi = im.info.get("dpi", (300, 300))
    rgb = Image.new("RGB", im.size, "white")
    rgb.paste(im, mask=im.split()[3] if im.mode == "RGBA" else None)
    rgb.save(f"{out}.tif", compression="tiff_lzw", dpi=dpi)
    f.savefig(f"{out}.png", dpi=300)
    w, h = f.get_size_inches()
    print(f"wrote {out}.pdf / .tif / .png ({w * 25.4:.0f} x {h * 25.4:.0f} mm)")


save(fig, OUT)
save(figS7, S7DIR / "figureS7")


# ---- statistics ----------------------------------------------------------------------
def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


L = ["# Figure 5 statistics", "",
     f"_Generated by code/figures/figure5.py on {pd.Timestamp.now():%Y-%m-%d %H:%M}._", "",
     f"Size: {W * 25.4:.0f} x {H * 25.4:.1f} mm. Cards {UW * 25.4:.1f} x {U_G['h'] * 25.4:.1f} mm, seven per row, one "
     f"compartment per row; image squares: Marker and ALFA {U_G['sq'] * 25.4:.1f} mm, Merge {U_G['big'] * 25.4:.1f} mm.",
     "",
     "## A: compartment assignment", "",
     f"Comprehensive smORFs {n_all:,}. Reviewed {n_rev_all:,}: UniProt annotation score 5/5 ({n5:,}) take UniProt's "
     f"curated subcellular location (release in results/localization/reviewed/uniprot_raw/); score 1-4/5 ({nlow:,}) go "
     f"to DeepLoc like the Unreviewed {n_unrev_all:,}. DeepLoc 2.1 Accurate, calls kept for >= {MIN_AA} aa "
     f"(Unreviewed: {len(dl_ok):,}). A protein with several locations counts in each. Secreted "
     "(DeepLoc Extracellular) is not shown. Columns below: UniProt = 5/5 Reviewed; A's DeepLoc count = "
     f"Unreviewed >= {MIN_AA} aa + Reviewed 1-4/5 >= {MIN_AA} aa. Muscle columns: Comprehensive in muscle (the "
     "Figure S7 universe). ER also takes UniProt's sarcoplasmic reticulum (DeepLoc has no such class).", "",
     md_table(["Compartment", "UniProt (Reviewed 5/5)", "DeepLoc Unreviewed, all lengths",
               f"DeepLoc Unreviewed, >= {MIN_AA} aa", f"DeepLoc Reviewed 1-4/5, >= {MIN_AA} aa", "DeepLoc (A)",
               "UniProt 5/5 in muscle (pan_ids / genes)", "DeepLoc Reviewed 1-4/5 in muscle (pan_ids / genes)",
               "DeepLoc Unreviewed in muscle"],
              [[w, f"{STEPS[k]['uniprot_all']:,}", f"{STEPS[k]['deeploc_all']:,}", f"{STEPS[k]['deeploc_40']:,}",
                f"{STEPS[k]['deeploc_rev']:,}", f"{STEPS[k]['deeploc_40'] + STEPS[k]['deeploc_rev']:,}",
                f"{STEPS[k]['uniprot_muscle']:,} / {STEPS[k]['genes']:,}",
                f"{STEPS[k]['rev_dl_muscle']:,} / {STEPS[k]['rev_dl_genes']:,}", f"{STEPS[k]['unrev_muscle']:,}"]
               for k, w, *_ in COMPS]), "",
     "Reviewed genes whose muscle-Comprehensive smORFs disagree on the flag (counted in the set): "
     + "; ".join(f"{w}: {', '.join(CONFLICTS[k]) or 'none'}" for k, w, *_ in COMPS) + ".", "",
     "## B-D: the 21 constructs", "",
     "Order: nuclear (B), ER / SR (C), mitochondrial (D); within each, Reviewed 5/5, Reviewed < 5/5, Unreviewed, "
     "the chosen order within a class and a control last in its class "
     f"({', '.join(f'{SHORT[k]} {int((con[chr(99) + 'omp'] == k).sum())}' for k in BLOCK_ORDER)}; {N_ROWS} rows of "
     f"{PER_ROW_PRINT}, one empty slot between compartments). pan_ids in "
     "data/figure5_construct_pan_ids.txt (the chosen order). Ribo-seq: quadriceps (muscle run) for every "
     "construct that has quadriceps P-sites in the smORF (all 21 here; otherwise its best-covered dataset, "
     "named under the track); y max = the 95th percentile of the smORF's non-zero per-nt values, rounded up. "
     "Codon coverage = share of codons with >= 1 in-frame P-site; in frame = in-frame / all P-sites in the smORF. "
     "Counts: DESeq2 normalized counts (deseq_quad, 24 libraries, 3 per sex x group x time); Unreviewed "
     "smORFs are their own featureCounts row (-O, so overlapping smORFs share their host's reads), Reviewed "
     "ones their GENCODE gene. Best cell = lowest RW vs Sed padj of the four sex x time cells. "
     "Images: micrographs for all 21 constructs placed in Illustrator (figure5.py draws grey placeholders; IMAGES empty). IF result = the label under the images (CONSTRUCTS if_result)"
     ".", "",
     md_table(["Panel", "Gene", "pan_id", "Role", "Annotation class (border)", "Type", "aa", "Comprehensive in", "Primary in",
               "Comprehensive in muscle", "Counts row", "Best cell", "log2 FC", "padj", "Ribo-seq run",
               "Codon coverage", "In frame", "Track y max", "IF result"],
              [["BCD"[BLOCK_ORDER.index(r.comp)], r.gene, r.pan_id, r.role, BORDER[r.ann_class]["label"]
                + (f" ({int(r.ann_score)}/5{'; H' if r.human_mark else ''})" if r.reviewed else ""),
                r.smorf_type, r.aa, r.comprehensive_in, r.primary_in if isinstance(r.primary_in, str) else "",
                "yes" if r.muscle_comprehensive else "no", r.count_name,
                r.best_cell.replace("_", " ") if isinstance(r.best_cell, str) else "n/a",
                f"{r.best_lfc:+.2f}" if pd.notna(r.best_lfc) else "", f"{r.best_padj:.2e}" if pd.notna(r.best_padj) else "",
                RIBO_RUN.get(r.pan_id, ("none",))[0], f"{RIBO_RUN[r.pan_id][1]:.2f}" if r.pan_id in RIBO_RUN else "",
                f"{RIBO_RUN[r.pan_id][2]:.2f}" if r.pan_id in RIBO_RUN else "", f"{TRACK_SCALE.get(r.pan_id, np.nan):g}",
                r.if_result] for r in con.itertuples()]), "",
     "UniProt annotation scores of the Reviewed constructs (UniProt REST, 2026-11-23; UNIPROT_SCORES). Border = mouse "
     "score (Reviewed 5/5 solid black, < 5/5 dashed black; Unreviewed, incl. TrEMBL-identical, solid blue); "
     "H badge = mouse < 5/5 and human ortholog 5/5.", "",
     md_table(["Construct", "UniProt gene", "Mouse entry", "Mouse score", "Human ortholog", "Human score", "Class",
               "H badge"],
              [[g, v[0], v[1], f"{v[2]}/5", v[3], f"{v[4]}/5", BORDER["rev5" if v[2] == 5 else "revlow"]["label"],
                "yes" if v[2] < 5 and v[4] == 5 else ""] for g, v in UNIPROT_SCORES.items()]), "",
     "RW vs Sed log2 FC / padj in every cell:", "",
     md_table(["Gene", "pan_id"] + [f"{s} {t}" for s, t in CELLS],
              [[r["gene"], p] + [f"{r[f'lfc_{s}_{t}']:+.2f} / {r[f'padj_{s}_{t}']:.1e}"
                                 if pd.notna(r[f"padj_{s}_{t}"]) else "n/a" for s, t in CELLS]
               for p, r in con.iterrows()]), "",
     "Gm10039 (dagger on its card): " + DAGGER["Gm10039"], "",
     "Not Comprehensive in muscle (track and counts shown anyway): "
     + (", ".join(f"{r.gene} ({r.pan_id}; Comprehensive in {r.comprehensive_in})"
                  for r in con.itertuples() if not r.muscle_comprehensive) or "none") + ".", ""]
(FIGDIR / "figure5_statistics.md").write_text("\n".join(L))
print("wrote results/figures/figure5/figure5_statistics.md")

L = ["# Figure S7 statistics", "",
     f"_Generated by code/figures/figure5.py on {pd.Timestamp.now():%Y-%m-%d %H:%M}._", "",
     f"Universe as Figure 4: smORFs Comprehensive in muscle ({len(musc):,} Unreviewed; {len(rv_pans):,} Reviewed "
     f"pan_ids as {len(rev_gene):,} GENCODE genes). Compartments as Figure 5A. RW vs Sed within each sex x time "
     f"cell (deseq_quad), plotted = non-NA padj; padj < {PADJ}. Limits shared within a grid; points beyond are "
     "drawn at the edge (Clipped).", "",
     md_table(["Panel", "Compartment", "UniProt 5/5 genes", "DeepLoc Unreviewed smORFs", "DeepLoc Reviewed < 5/5 genes",
               "log2 FC limit (+/-)", "-log10 padj limit"],
              [["ABC"[i], SHORT[k], f"{len(S7_SETS[k][0]):,}", f"{len(SETS[k]['unrev']):,}",
                f"{len(SETS[k]['rev_dl_genes']):,}", f"{s7_lims[k][0]:g}", f"{s7_lims[k][1]:g}"]
               for i, k in enumerate(BLOCK_ORDER)]), ""]
rows = []
for i, k in enumerate(BLOCK_ORDER):
    for side, lab in (("rev", "UniProt 5/5 (genes, diamonds)"), ("unrev", "DeepLoc (smORFs + Reviewed < 5/5 genes)")):
        for (s, t), (n, up, dn, clip) in volc_stats[(k, side)].items():
            rows.append(["ABC"[i], SHORT[k], lab, f"{s} / {t}", f"{n:,}", up, dn, clip])
L += [md_table(["Panel", "Compartment", "Set", "Cell", "Plotted", "Up", "Down", "Clipped"], rows), ""]
(S7DIR / "figureS7_statistics.md").write_text("\n".join(L))
print("wrote results/figures/figureS7/figureS7_statistics.md")
