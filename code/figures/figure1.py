#!/usr/bin/env python3
"""Figure 1: the ORF-calling workflow's path from Ribo-seq reads to the Primary smORF set.

Writes results/figures/figure1/figure1.pdf, .tif (LZW, RGB) and .png, laid out for Cell
(code/figures/): drawn at print size, 17.4 cm wide (full page), Arial embedded, text
6-8 pt and strokes >= 0.5 pt at print (checked at the end), panel labels A-I in bold.
Also writes results/figures/figure1/figure1_statistics.md: every number shown, panel by panel.

    python code/figures/figure1.py        (from the project root; ~1 min)

Panel I reads results/figures/figure1/data/figure1_tracks.pkl / .tsv, which code/analysis/combine_results.py
writes (loading every dataset's P-sites needs a batch job); rerun that after any rerun.

Counts are read from each run's results/summary.csv and from
results/catalog/orfs.csv (cross-tissue totals by pan_id), so rerun this after
combine_results.py.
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
from matplotlib.patches import Ellipse, FancyBboxPatch, FancyArrowPatch

SCRIPTS = rp.SCRIPTS
sys.path.insert(0, str(SCRIPTS))
import smorf_cartoons as sc  # noqa: E402  (track panel)

# Arial (code/analysis/fonts/, Microsoft core fonts 2.82; see ARIAL_SOURCE.txt), embedded as
# TrueType so the PDF text stays editable. smorf_cartoons registers the same files.
FONT_DIR = SCRIPTS / "fonts"
for ttf in FONT_DIR.glob("Arial*.ttf"):
    fm.fontManager.addfont(str(ttf))
sys.path.insert(0, str(rp.TYPOGRAPHY))
import cell_typography as ct  # noqa: E402

# the canvas IS the print size (R = 1), so every size below is the printed point size
W, H = ct.PRINT_MM["full"] / 25.4, 7.4          # 17.4 x 18.8 cm
SZ = ct.cell_sizes(canvas_width=W, print_layout="full")   # sets Arial + Cell rcParams
T_TAG, T_TTL, T_BOX, T_TXT = SZ.tag, 7.0, 7.0, 6.0          # tag 8 bold; titles 7; text 6

ROOT = rp.ROOT
FIGDIR = rp.fig_dir("figure1")
DATA = rp.fig_data("figure1")
OUT = FIGDIR / "figure1"

COL_PRE = "white"        # read processing
COL_REF = "white"        # reference
COL_COMP = "#a4c8ff"     # Comprehensive
COL_PRIM = "#3d5a8a"     # Primary
COL_MED = "#1f3354"      # Primary above the CDS median density (the workflow's above_cds_median flag)
EDGE = "#3d5a8a"
A_LINE = "#000000"       # panel A: box outlines, arrows and connectors
TXT = "#000000"          # all text black

# (label, run dir, tissue key in combined orfs.csv, fill, text color)
# colors match code/analysis/smorf_cartoons.py
TISSUES = [
    ("Heart", "heart", "heart", "#b3122e", "white"),
    ("Muscle", "muscle", "muscle", "#e07a8e", "white"),
    ("Liver", "liver", "liver", "#6e8b2e", "white"),      # olive (ochre was too close to WAT)
    ("Brain", "brain", "brain", "#6a3d9a", "white"),
    ("Kidney", "kidney", "kidney", "#0f7a6e", "white"),
    ("Lung", "lung", "lung", "#6c8fc9", "white"),
    ("BAT", "adipose/bat", "bat", "#5a3519", "white"),
    ("Beige", "adipose/beige", "beige", "#a4683a", "white"),
    ("WAT", "adipose/wat", "wat", "#c9900f", "white"),
]

# bulk RNA-seq behind the de novo transcriptome (bulk_transcriptome/bam_ids.txt),
# grouped brain/endocrine, organs, adipose, muscle, tendon
RNA_TISSUES = ["Cortex", "Cerebellum", "Hypothalamus", "Pituitary", "Adrenal", "Heart",
               "Lung", "Liver", "Kidney", "BAT", "eWAT", "iWAT", "BF", "Diaphragm",
               "EDL", "Gastrocnemius", "Quadriceps", "SM", "ST", "Soleus", "TA", "EDL tendon",
               "Gastrocnemius tendon", "TA tendon"]
# 569, not bam_ids.txt's 571: two BAMs (Adrenal_F_RW_ZT4_S2, BF_M_Sed_ZT4_S33) never count,
# so the library count matches Figure 2 (results/bulk_rnaseq/counts.tsv columns)
RNA_LIBS = len(open(rp.BULK / "counts.tsv").readline().split("\t")) - 1


# --- counts ------------------------------------------------------------------
def run_counts(run):
    s = pd.read_csv(rp.run_results(run) / "summary.csv")
    s = s[s.section == "orfs"].set_index("item")
    m = s.loc["smORFs (<= 150 aa)"]
    return [m["all"], m["primary"] + m["comprehensive"], m["primary"],
            s.loc["smORFs above CDS median", "primary"]]


counts = {t[0]: run_counts(t[2]) for t in TISSUES}


def cfg_value(run, key):
    """Top-level `key: value` from a run's config.yaml (no yaml module in this env)."""
    m = re.search(rf"^{key}:\s*([^#\n]+)", (rp.run_dir(run) / "config.yaml").read_text(), re.M)
    return m.group(1).strip() if m else None


CFG = {t[0]: {k: cfg_value(t[2], k) for k in ("unshared_min_inframe_psites", "min_unique_rpkm",
                                              "novel_class_codes", "cds_median_fdr", "unique_min_positions")}
       for t in TISSUES}
if len({tuple(v.items()) for v in CFG.values()}) != 1:
    raise SystemExit(f"runs differ in filter settings, so one figure label can't describe them: {CFG}")
MIN_PSITES = CFG["Heart"]["unshared_min_inframe_psites"]
MIN_RPKM = CFG["Heart"]["min_unique_rpkm"]
CLASSES = ", ".join(re.findall(r"[a-z]", CFG["Heart"]["novel_class_codes"]))
THR = {t[0]: pd.read_csv(rp.run_results(t[2]) / "scoring" / "thresholds.tsv", sep="\t").iloc[0]
       for t in TISSUES}

orfs = pd.read_csv(rp.CATALOG / "orfs.csv", low_memory=False,
                   usecols=["pan_id", "orf_set", "is_smorf", "blastoff_class",
                            "shortstop_class", "diamond_species", "primary_in", "general_smorf_type",
                            "above_cds_median_in"])
orfs["is_smorf"] = orfs.is_smorf.astype(str).eq("True")
supported = orfs.orf_set.isin(["primary", "comprehensive"])
primary = orfs.orf_set.eq("primary")
smorf = orfs.is_smorf
counts["Unique"] = [orfs[smorf].pan_id.nunique(), orfs[supported & smorf].pan_id.nunique(),
                    orfs[primary & smorf].pan_id.nunique(),
                    orfs[smorf & orfs.above_cds_median_in.fillna("").ne("")].pan_id.nunique()]

sm = orfs[primary & orfs.is_smorf].drop_duplicates("pan_id")
# Reviewed = the protein is exactly a Swiss-Prot sequence (sp_identical); Unreviewed = everything
# else: non-identical Swiss-Prot (near-identical, isoforms, partial, homolog), any TrEMBL, novel
# (as reviewed_/unreviewed_smorfs)
bc = sm.blastoff_class.fillna("novel")
N_REV = int((bc == "sp_identical").sum())
N_SP_OTHER = int((bc.str.startswith("sp_") & (bc != "sp_identical")).sum())
N_TR = int(bc.str.startswith("tr_").sum())
N_NOVEL = int((bc == "novel").sum())
unrev = sm[bc != "sp_identical"]
N_UNREV = len(unrev)
ss = unrev.shortstop_class.value_counts()
ss_unscored = ss[ss.index.str.startswith("not_scored")].sum()
human = int(unrev.diamond_species.fillna("").str.split(",").apply(lambda x: "human" in x).sum())
N_SM = len(sm)

# Primary smORFs by transcript architecture: the workflow's general_smorf_type (GENERAL_TYPE in
# join_annotations.py), rows 5' to 3'. The rows must partition the Primary set.
ARCH = [(g, None) for g in ["Upstream", "Internal", "Isoform", "Downstream", "Non-coding",
                            "Reviewed", "TrEMBL"]]
arch = sm.general_smorf_type.fillna("")
if (arch == "").any() or not set(arch) <= {g for g, _ in ARCH}:
    raise SystemExit(f"Primary smORFs without a known general_smorf_type: "
                     f"{sorted(set(arch) - {g for g, _ in ARCH})}")
arch_n = arch.value_counts().reindex([r for r, _ in ARCH], fill_value=0)
assert arch_n.sum() == N_SM, (arch_n.sum(), N_SM)


def f(n):
    return f"{int(n):,}"


# --- drawing -----------------------------------------------------------------
# three columns: A schematic | B table, C architecture, D UpSet, E PCA | F example smORFs
C1, C2, C3 = (0.0, 2.35), (2.50, 4.64), (4.74, W)        # column x ranges, inches
A_BG, A_BG_R, A_PAD = "#e6e6e6", 2.345, 0.045             # panel A sits on a 10% grey card, 0..A_BG_R in
TOP = H - 0.17                                         # panel tops sit under the tag row
LW = 0.6                                               # thin rules / spines, pt (>= 0.5)
fig = plt.figure(figsize=(W, H))


def iax(x0, y0, w, h):
    """Axes at (x0, y0, w, h) in inches; data coordinates default to inches too."""
    a = fig.add_axes([x0 / W, y0 / H, w / W, h / H])
    a.set_xlim(0, w)
    a.set_ylim(0, h)
    a.axis("off")
    return a


def tag(x, y, letter):
    fig.text(x / W, y / H, letter, fontsize=T_TAG, fontweight="bold", ha="left", va="top")


# column 1: data x runs 0..C1 width as before, drawn inset A_PAD inside A's grey card (x scaled ~0.96;
# text is not scaled), data y = figure inches
ax = fig.add_axes([A_PAD / W, 0, (A_BG_R - 2 * A_PAD) / W, 1])
ax.set_xlim(0, C1[1] - C1[0])
ax.set_ylim(0, H)
ax.axis("off")
A_TOP = TOP - 0.03                                     # column-1 content top, under the card's top pad


def lines_block(a, xc, yc, lines, color=TXT):
    """Stack (text, size, style) lines centred on (xc, yc)."""
    hs = [sz_ * 1.22 / 72 for _, sz_, _ in lines]
    y = yc + sum(hs) / 2
    for (t, sz_, st), h in zip(lines, hs):
        a.text(xc, y - h / 2, t, fontsize=sz_, style=st, ha="center", va="center", color=color)
        y -= h


def block_h(lines, pad=0.07):
    return sum(sz_ * 1.22 / 72 for _, sz_, _ in lines) + pad


def box(xc, top, w, title, *sub, fc="white", tc=TXT, ls="-", italic_sub=False, a=None):
    """Box whose top edge is at `top`; returns its bottom."""
    a = a or ax
    lines = [(title, T_BOX, "normal")] + [(t, T_TXT, "italic" if italic_sub else "normal") for t in sub]
    h = block_h(lines)
    a.add_patch(FancyBboxPatch((xc - w / 2, top - h), w, h, boxstyle="round,pad=0,rounding_size=0.03",
                               fc=fc, ec=A_LINE, lw=0.8, ls=ls))
    lines_block(a, xc, top - h / 2, lines, color=tc)
    return top - h


def arrow(x0, y0, x1, y1, a=None):
    (a or ax).add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6,
                                        lw=0.8, color=A_LINE, shrinkA=0, shrinkB=0))


def chip(a, x, y, w, h, label, fc, tc, fs=T_TXT):
    a.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.02",
                               fc=fc, ec=fc, lw=0.5, clip_on=False))
    a.text(x, y, label, ha="center", va="center", fontsize=fs, color=tc)


# ---- A: schematic -------------------------------------------------------------
tag(C1[0], H, "A")
cw = C1[1] - C1[0]
XL, XR, SW = 0.56, cw - 0.56, 1.12                     # left / right sub-column centres, width
XM = cw / 2

# bulk RNA-seq -> de novo transcriptome
b_top, b_bot = A_TOP, A_TOP - 1.84
ax.add_patch(FancyBboxPatch((0, b_bot), cw, b_top - b_bot, boxstyle="round,pad=0,rounding_size=0.04",
                            fc="white", ec=A_LINE, lw=0.8))
ax.text(0.07, b_top - 0.1, "Bulk RNA-seq", fontsize=T_TTL, ha="left", va="center")
ax.text(0.07, b_top - 0.24, f"{len(RNA_TISSUES)} tissues, {RNA_LIBS} libraries", fontsize=T_TXT,
        ha="left", va="center")


def wheel(x, y, r=0.07):
    ax.add_patch(Ellipse((x, y), 2 * r, 2 * r, fc="none", ec=A_LINE, lw=0.6))
    ax.plot([x - 0.7 * r, x + 0.7 * r], [y - 0.7 * r, y + 0.7 * r], color=A_LINE, lw=0.5)
    ax.plot([x, x - 0.6 * r, x + 0.6 * r], [y, y - 1.15 * r, y - 1.15 * r], color=A_LINE, lw=0.6)


def clock(x, y, r=0.07):
    ax.add_patch(Ellipse((x, y), 2 * r, 2 * r, fc="white", ec=A_LINE, lw=0.8))
    ax.plot([x, x], [y, y + 0.7 * r], color=A_LINE, lw=0.6)
    ax.plot([x, x + 0.5 * r], [y, y], color=A_LINE, lw=0.6)


# condition icons in one row under the title: wheel / sed, ZT4 / ZT16, M / F
iy = b_top - 0.43
for ix, (draw, lab) in zip((0.15, 0.91, 1.66), [(wheel, "wheel / sed"), (clock, "ZT4 / ZT16"),
                                                 (None, "M / F")]):
    if draw:
        draw(ix, iy)
        ax.text(ix + 0.11, iy, lab, ha="left", va="center", fontsize=T_TXT)
    else:
        ax.text(ix - 0.05, iy, "♂", ha="center", va="center", fontsize=T_BOX, color="#5aa0d0")
        ax.text(ix + 0.06, iy, "♀", ha="center", va="center", fontsize=T_BOX, color="#f08090")
        ax.text(ix + 0.14, iy, lab, ha="left", va="center", fontsize=T_TXT)
GW, GH, GX, GY = 0.72, 0.12, 0.755, 0.145
for i, t in enumerate(RNA_TISSUES):
    r_, c_ = divmod(i, 3)
    tendon = t.endswith(" tendon")          # the tendon row is two-line ("Gastrocnemius tendon" > cell)
    gh = 0.2 if tendon else GH
    x, y = 0.07 + GW / 2 + c_ * GX, b_top - 0.64 - r_ * GY - (0.04 if tendon else 0)
    ax.add_patch(FancyBboxPatch((x - GW / 2, y - gh / 2), GW, gh, boxstyle="round,pad=0,rounding_size=0.02",
                                fc="white", ec=A_LINE, lw=0.5))
    ax.text(x, y, t.replace(" tendon", "\ntendon"), ha="center", va="center", fontsize=T_TXT,
            linespacing=1.05)

# Ribo-seq tissues (left) | de novo transcriptome, ORF assembly (right)
r_top = b_bot - 0.12
others = [t for t in TISSUES if not t[1].startswith("adipose/")]
adipose = [t for t in TISSUES if t[1].startswith("adipose/")]
CHIP_ROWS = -(-len(others) // 2)                 # 2 per row (3 rows with 9 datasets)
ADI_Y = r_top - 0.27 - CHIP_ROWS * 0.15
r_bot = ADI_Y - 0.25
ax.add_patch(FancyBboxPatch((0, r_bot), SW, r_top - r_bot, boxstyle="round,pad=0,rounding_size=0.04",
                            fc="white", ec=A_LINE, lw=0.8))
ax.text(XL, r_top - 0.1, "Ribo-seq", fontsize=T_TTL, ha="center", va="center")
for i, (lab, _, _, fc, tc) in enumerate(others):
    r_, c_ = divmod(i, 2)
    chip(ax, 0.29 + c_ * 0.54, r_top - 0.27 - r_ * 0.15, 0.5, 0.12, lab, fc, tc)
for i, (lab, _, _, fc, tc) in enumerate(adipose):
    chip(ax, 0.2 + i * 0.36, ADI_Y, 0.34, 0.12, lab, fc, tc)
yb = ADI_Y - 0.08
ax.plot([0.03, 0.03, SW - 0.03, SW - 0.03], [yb + 0.02, yb, yb, yb + 0.02], color=A_LINE, lw=0.6)
ax.text(XL, yb - 0.075, "adipose", fontsize=T_TXT, style="italic", ha="center", va="center")

y = box(XR, r_top, SW, "De novo transcriptome", "StringTie assembly")
arrow(XR, b_bot, XR, r_top)
o_top = y - 0.1
arrow(XR, y, XR, o_top)
o_bot = box(XR, o_top, SW, "ORF assembly", "Ensembl 110 + novel", "transcripts (gffcompare",
            f"{CLASSES})")

# reads (left) and ORF calling (right)
rp_top = r_bot - 0.12
arrow(XL, r_bot, XL, rp_top)
y = box(XL, rp_top, SW, "Read preprocessing", "Trim Galore + SortMeRNA")
ga_top = y - 0.1
arrow(XL, y, XL, ga_top)
ga_bot = box(XL, ga_top, SW, "Genome alignment", "STAR, GRCm39")
ps_top = ga_bot - 0.1
arrow(XL, ga_bot, XL, ps_top)
ps_bot = box(XL, ps_top, SW, "P-site offsets", "plastid, per read length")

cl_top = ga_top                                          # callers sit level with the alignment
arrow(XR, o_bot, XR, cl_top)
cl_h = ga_top - ga_bot
ax.add_patch(FancyBboxPatch((XR - SW / 2, cl_top - cl_h), SW, cl_h, boxstyle="round,pad=0,rounding_size=0.03",
                            fc="white", ec=A_LINE, lw=0.8, ls=(0, (3, 2))))
for dx, name in ((-0.28, "RiboCode"), (0.28, "PRICE")):
    ax.add_patch(FancyBboxPatch((XR + dx - 0.25, cl_top - cl_h + 0.04), 0.5, cl_h - 0.08,
                                boxstyle="round,pad=0,rounding_size=0.02", fc="white", ec=A_LINE, lw=0.8))
    ax.text(XR + dx, cl_top - cl_h / 2, name, fontsize=T_BOX, ha="center", va="center")
arrow(XL + SW / 2, cl_top - cl_h / 2, XR - SW / 2, cl_top - cl_h / 2)
mc_top = cl_top - cl_h - 0.1
for dx in (-0.28, 0.28):
    arrow(XR + dx, cl_top - cl_h + 0.04, XR + dx, mc_top)
mc_bot = box(XR, mc_top, SW, "Merged ORF catalogue")

# own evidence -> Comprehensive -> scores -> Primary
fl_top = min(ps_bot, mc_bot) - 0.12
arrow(XL, ps_bot, XL, fl_top)
arrow(XR, mc_bot, XR, fl_top)
y = box(XM, fl_top, cw, f"≥ {MIN_PSITES} in-frame P-sites  +  > {MIN_RPKM} unique RPKM")
c_top = y - 0.1
arrow(XM, y, XM, c_top)
y = box(XM, c_top, 2.0, f"Comprehensive smORFs (n = {f(counts['Unique'][1])})", fc=COL_COMP)
s_top = y - 0.1
arrow(XM, y, XM, s_top)
s_bot = s_top - 0.56
ax.add_patch(FancyBboxPatch((0, s_bot), cw, s_top - s_bot, boxstyle="round,pad=0,rounding_size=0.04",
                            fc="white", ec=A_LINE, lw=0.8, ls=(0, (3, 2))))
ax.text(XM, s_top - 0.09, "Translation-signature scoring", fontsize=T_BOX, ha="center", va="center")
ax.text(XM, s_top - 0.2, "thresholds fitted per dataset on annotated CDS", fontsize=T_TXT,
        style="italic", ha="center", va="center")
for x, t, sub in [(0.42, "PIF", "≥ CDS 5th pct"), (XM, "Uniformity", "≥ CDS 5th pct"),
                  (cw - 0.42, "Drop-off", "≥ CDS mean")]:
    box(x, s_top - 0.27, 0.74, t, sub)
p_top = s_bot - 0.1
arrow(XM, s_bot, XM, p_top)
p_bot = box(XM, p_top, 2.0, f"Primary smORFs (n = {f(N_SM)})", "pass all three scores", fc=COL_PRIM,
            tc="white")

# Reviewed / Unreviewed, then annotation of Unreviewed
fork = p_bot - 0.1
RVX, RVW, UNX, UNW = 0.4, 0.8, cw - 0.72, 1.44
ax.plot([XM, XM], [p_bot, fork], color=A_LINE, lw=0.8)
ax.plot([RVX, UNX], [fork, fork], color=A_LINE, lw=0.8)
ax.text(XM + 0.05, fork + 0.05, "blastp vs mouse UniProt", fontsize=T_TXT, style="italic",
        ha="left", va="center")
rv_top = fork - 0.1
arrow(RVX, fork, RVX, rv_top)
arrow(UNX, fork, UNX, rv_top)
box(RVX, rv_top, RVW, "Reviewed", f"n = {f(N_REV)}")
un_bot = box(UNX, rv_top, UNW, "Unreviewed", f"n = {f(N_UNREV)}")
an_top = un_bot - 0.1
SSX, SSW, DMX, DMW = 0.73, 1.46, cw - 0.42, 0.84    # ShortStop wider: its longest line is 1.31 in (x ~0.96)
for x in (1.0, DMX):
    arrow(x, un_bot, x, an_top)
n_sam = ss.get("sam_intracellular", 0) + ss.get("sam_secreted", 0)
a_bot = box(SSX, an_top, SSW, "ShortStop", "SAM or PRISM")           # no panel pointers in the scheme
a_bot = min(a_bot, box(DMX, an_top, DMW, "Conservation", "DIAMOND", "ORBL"))
# the grey card behind A, in figure inches (behind every column-1 artist)
fig.add_artist(FancyBboxPatch((0, (a_bot - 0.06) / H), A_BG_R / W, (TOP + 0.05 - a_bot + 0.06) / H,
                              boxstyle="round,pad=0,rounding_size=0.008", transform=fig.transFigure,
                              fc=A_BG, ec="none", lw=0, zorder=-10))
ax.set_zorder(1)


# ---- column 2 -----------------------------------------------------------------
c2w = C2[1] - C2[0]


def recessive(a):
    for sp in ("top", "right"):
        a.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        a.spines[sp].set_color("#555555")
        a.spines[sp].set_linewidth(LW)
    a.tick_params(labelsize=T_TXT, colors=TXT, width=LW, length=2, color="#555555", pad=1.5)


LAB = 0.5                                        # left gutter of the PCA and the UpSet matrix (tissue chips)

# B: PCA of the Ribo-seq featureCounts matrix: canonical genes (counted in every library),
# log2(CPM + 1), 2,000 most variable genes, centred per gene. First in column 2 since 2026-12-08
# (user's order: PCA, counts, sharing, architecture)
tag(C2[0] - 0.12, H, "B")
smp = pd.read_csv(rp.CATALOG / "samples.tsv", sep="\t")
cnt = pd.read_csv(rp.CATALOG / "counts.tsv", sep="\t", low_memory=False)
can = cnt[cnt.feature_type == "canonical"].set_index("feature_id")[smp["sample"]].astype(float).fillna(0)
lg = np.log2(can / can.sum() * 1e6 + 1)
lg = lg.loc[lg.var(axis=1).nlargest(2000).index]
Xc = (lg.T - lg.T.mean()).to_numpy()
U, S, _ = np.linalg.svd(Xc, full_matrices=False)
pcs, ve = U[:, :2] * S[:2], S ** 2 / (S ** 2).sum()
P_H = 1.2
y_c2 = TOP + 0.05
pca = fig.add_axes([(C2[0] + LAB) / W, (y_c2 - 0.14 - P_H) / H, (c2w - LAB) / W, P_H / H])
fig.text(C2[1] / W, (y_c2 - 0.05) / H, "Ribo-seq PCA", fontsize=T_TTL, ha="right", va="center")
LOFF = {"Heart": (3, -7, "left"), "Muscle": (-7, 0, "right"), "Liver": (0, -7, "center"),
        "Brain": (0, -8, "center"), "BAT": (0, -8, "center"), "Beige": (0, 7, "center"),
        "WAT": (12, 0, "left"), "Kidney": (5, 3, "left"), "Lung": (-5, 3, "right")}
# adipose points bottom to top: BAT, WAT, beige (labels placed accordingly)
for lab, _, key, fc, _ in TISSUES:
    m = (smp["tissue"] == key).to_numpy()
    pca.scatter(pcs[m, 0], pcs[m, 1], s=12, color=fc, edgecolor="white", linewidth=0.5, zorder=3)
    dx, dy, ha = LOFF.get(lab, (5, 3, "left"))
    pca.annotate(lab, (pcs[m, 0].mean(), pcs[m, 1].mean()), xytext=(dx, dy), ha=ha, va="center",
                 textcoords="offset points", fontsize=T_TXT, zorder=4)
recessive(pca)
pca.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
pca.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3))
pca.set_xlabel(f"PC1 ({ve[0]:.0%})", fontsize=T_TXT, labelpad=1)
pca.set_ylabel(f"PC2 ({ve[1]:.0%})", fontsize=T_TXT, labelpad=1)
pca.margins(x=0.22, y=0.15)
y_c2 = y_c2 - 0.14 - P_H - 0.36                  # room for the PC1 label

# C: counts table
tag(C2[0] - 0.12, y_c2 + 0.14, "C")
ROW_STEP = 0.145 if len(TISSUES) <= 7 else 0.13
t_h = 0.425 + len(TISSUES) * ROW_STEP            # 1.44 for 7 datasets
t_top = y_c2 - 0.11
tab = iax(C2[0], t_top - t_h, c2w, t_h)
hy = t_h - 0.11                       # header row: "> CDS median" takes two lines
tab.text(0.12, t_h + 0.06, "smORFs per dataset", fontsize=T_TTL, ha="left", va="bottom")
cx = [0.76, 1.38, 1.77, c2w - 0.02]
for x, (c, fc, tc) in zip(cx, [("Candidate", "none", TXT), ("Comprehensive", COL_COMP, TXT),
                                ("Primary", COL_PRIM, "white"), ("> CDS\nmedian", COL_MED, "white")]):
    tab.text(x, hy, c, ha="right", va="center", fontsize=T_TXT, color=tc, linespacing=1.0,
             bbox=dict(boxstyle="round,pad=0.15,rounding_size=0.2", fc=fc, ec="none") if fc != "none" else None)
tab.plot([0, c2w], [hy - 0.13, hy - 0.13], color="#555555", lw=LW)
for i, (lab, _, _, fc, tc) in enumerate(TISSUES):
    y = hy - 0.22 - i * ROW_STEP
    chip(tab, 0.22, y, 0.42, 0.115, lab, fc, tc)
    for x, n in zip(cx, counts[lab]):
        tab.text(x, y, f(n), ha="right", va="center", fontsize=T_TXT)
yu = hy - 0.22 - len(TISSUES) * ROW_STEP - 0.02
tab.plot([0, c2w], [yu + 0.08, yu + 0.08], color="#555555", lw=LW)
tab.text(0, yu, "Unique", fontsize=T_TXT, ha="left", va="center")
for x, n in zip(cx, counts["Unique"]):
    tab.text(x, yu, f(n), ha="right", va="center", fontsize=T_TXT)
y_c2 = t_top - t_h - 0.26

# D: UpSet of Primary smORFs by the tissues they are Primary in
tag(C2[0] - 0.12, y_c2 + 0.14, "D")
N_TOP = 15
keys = [t[2] for t in TISSUES]
combo = sm.primary_in.fillna("").map(lambda v: frozenset(x for x in v.split(",") if x))
sizes = combo.value_counts()
top = sizes.head(N_TOP)
bar_h, mat_h = 0.72, 0.8 * len(TISSUES) / 7
bar_b = y_c2 - 0.13 - bar_h
mat_b = bar_b - 0.03 - mat_h
bars = fig.add_axes([(C2[0] + LAB) / W, bar_b / H, (c2w - LAB) / W, bar_h / H])
mat = iax(C2[0] + LAB, mat_b, c2w - LAB, mat_h)
labs = iax(C2[0], mat_b, LAB - 0.04, mat_h)
fig.text(C2[1] / W, (y_c2 - 0.05) / H, "Shared across datasets", fontsize=T_TTL, ha="right", va="center")
xs = range(len(top))
bars.bar(xs, top.values, width=0.62, color=COL_PRIM, edgecolor="none")
for x, n in zip(xs, top.values):
    if x < 4:       # 9 datasets: the top bars are close in height, so every label goes above its bar
        bars.text(x, n + sizes.max() * 0.03, f(n), ha="center", va="bottom", rotation=90, fontsize=T_TXT)
bars.set_xlim(-0.6, len(top) - 0.4)
bars.set_ylim(0, sizes.max() * 1.35)
bars.set_xticks([])
recessive(bars)
bars.spines["bottom"].set_visible(False)
bars.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f(v)))
bars.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(2))
bars.set_ylabel("Primary smORFs", fontsize=T_TXT, labelpad=1.5)
nrow = len(keys)
for a in (mat, labs):
    a.set_ylim(-0.6, nrow - 0.4)
mat.set_xlim(-0.6, len(top) - 0.4)
labs.set_xlim(0, 1)
row_y = {k: nrow - 1 - i for i, k in enumerate(keys)}
for lab, _, key, fc, tc in TISSUES:
    chip(labs, 0.5, row_y[key], 0.95, 0.78, lab, fc, tc)
col_of = {t[2]: t[3] for t in TISSUES}
for x, members in zip(xs, top.index):
    ys = sorted(row_y[k] for k in members)
    if len(ys) > 1:
        mat.plot([x, x], [ys[0], ys[-1]], color="#333333", lw=0.8, zorder=1)
    for k in keys:
        mat.scatter([x], [row_y[k]], s=9, zorder=2, linewidths=0,
                    color=col_of[k] if k in members else "#d9d9d9")
y_c2 = mat_b - 0.2

# E: Primary smORFs by architecture (rows partition the Primary set); last in column 2
tag(C2[0] - 0.12, y_c2 + 0.14, "E")
a_h = 1.3
ar = iax(C2[0], y_c2 - a_h, c2w, a_h)
ar.text(c2w, a_h - 0.06, "Primary smORFs by architecture", fontsize=T_TTL, ha="right", va="center")
SK0, SKW = 0.6, 0.66
CNT_X, BAR0 = 1.6, 1.65
BARW = c2w - BAR0
TH, TN, UP, UH = 0.055, 0.025, 0.04, 0.03


def seg(y, a0, b0, col, h):
    ar.add_patch(plt.Rectangle((SK0 + a0 * SKW, y - h / 2), (b0 - a0) * SKW, h, fc=col, ec="none"))


def coding(y):
    seg(y, 0.0, 0.25, sc.UTR_COL, TN)
    seg(y, 0.25, 0.75, sc.CDS_COL, TH)
    seg(y, 0.75, 1.0, sc.UTR_COL, TN)


def sketch(y, row):
    up = y + UP                          # smORFs that overlap the CDS are drawn above it
    if row == "Upstream":
        coding(y); seg(y, 0.07, 0.19, sc.SMORF_COL, TH)
    elif row == "Internal":              # inside the CDS, another frame
        coding(y); seg(up, 0.4, 0.6, sc.SMORF_COL, UH)
    elif row == "Isoform":               # shares the CDS start, own residues after a splice
        coding(y); seg(up, 0.25, 0.5, sc.SMORF_COL, UH)
        ar.plot([SK0 + 0.5 * SKW, SK0 + 0.8 * SKW], [up, up], color=sc.LINE_COL, lw=0.5)
        seg(up, 0.8, 0.9, sc.SMORF_COL, UH)
    elif row == "Downstream":
        coding(y); seg(y, 0.81, 0.93, sc.SMORF_COL, TH)
    elif row == "Non-coding":            # non-coding exons, no CDS
        ar.plot([SK0 + 0.1 * SKW, SK0 + 0.9 * SKW], [y, y], color=sc.LINE_COL, lw=0.5, zorder=0)
        seg(y, 0.1, 0.42, sc.UTR_COL, TN); seg(y, 0.58, 0.9, sc.UTR_COL, TN)
        seg(y, 0.2, 0.34, sc.SMORF_COL, TH)
    else:                                # Reviewed / TrEMBL: the annotated CDS is the smORF
        seg(y, 0.0, 0.25, sc.UTR_COL, TN); seg(y, 0.25, 0.75, sc.SMORF_COL, TH)
        seg(y, 0.75, 1.0, sc.UTR_COL, TN)


nmax = arch_n.max()
for i, (row, _) in enumerate(ARCH):
    y = a_h - 0.22 - i * 0.14
    ar.text(0, y, row, fontsize=T_TXT, ha="left", va="center")
    sketch(y, row)
    ar.text(CNT_X, y, f(arch_n[row]), fontsize=T_TXT, ha="right", va="center")
    ar.add_patch(plt.Rectangle((BAR0, y - 0.04), max(arch_n[row] / nmax * BARW, 0.01), 0.08,
                               fc=COL_PRIM, ec="none"))
yt = a_h - 0.22 - len(ARCH) * 0.14
ar.plot([0, c2w], [yt + 0.07, yt + 0.07], color="#555555", lw=LW)
ar.text(0, yt, "Total", fontsize=T_TXT, ha="left", va="center")
ar.text(CNT_X, yt, f(arch_n.sum()), fontsize=T_TXT, ha="right", va="center")
y_c2 = y_c2 - a_h - 0.2

# ---- F-H: the Unreviewed smORFs' conservation, ShortStop class and ORBL constraint --------
# F-H share their data with Figure S3 (conservation_data.py: Primary smORFs, one row per pan_id).
sys.path.insert(0, str(rp.fig_dir("figureS3")))
import conservation_data as cd  # noqa: E402
c3w = C3[1] - C3[0]
COL_UNT = "#bdbdbd"
COL_CONS = "#4f7cac"                                  # F and H bars (one colour; ShortStop is G)
RP = 0.105                                            # row pitch, inches
RX = c3w - 0.04                                       # right edge for titles (the canvas edge clips)
Y3 = H - 0.14                                         # top of F (DIAMOND): its tag on the tag row


def rect(a, x, y, w, col, h=0.075):
    a.add_patch(plt.Rectangle((x, y - h / 2), max(w, 0.006), h, fc=col, ec="none"))


# F: DIAMOND, AUG-start UniProt-absent smORFs (no Swiss-Prot or TrEMBL match: blastoff 'novel') beside the Reviewed control
#   . Rows: 'Mouse only' (testable, but matched with an ORF in no species), then each species, then
#    too short in all five. Bar = % of n; the novel bar is split by ShortStop class (share of n, not the class rate);
#    the identical / same / different-start split is Figure S3's. Matched = DIAMOND call with an ORF across the match.
NOVEL = cd.rep[cd.rep.blastoff_class.fillna("novel").eq("novel") & cd.rep.start_codon.eq("ATG")]
RV_A = cd.rv[cd.rv.start_codon.eq("ATG")]


def hits(g):
    """smORF x species: matched by DIAMOND with an ORF across the match (results/conservation/diamond_start no_orf false)."""
    out = {}
    for s_ in cd.SPECIES:
        x = g[["tissue", "orf_id"]].merge(cd.ds.loc[cd.ds.species.eq(s_), ["tissue", "orf_id", "no_orf"]],
                                          on=["tissue", "orf_id"], how="left")
        assert len(x) == len(g)
        out[s_] = g[s_].eq("conserved").to_numpy() & ~x.no_orf.eq(True).to_numpy()
    m = pd.DataFrame(out, index=g.index)
    unt = g[cd.SPECIES].eq("untestable").all(axis=1)
    m.insert(0, "mouse_only", ~unt & ~m.any(axis=1))
    m["untestable"] = unt
    return m


G_ROWS = ["mouse_only"] + cd.SPECIES + ["untestable"]
G_LAB = dict(cd.LABEL, mouse_only="Mouse only", untestable="Too short")
SS_CLS = [("SAM", ["sam_intracellular", "sam_secreted"], "#d9822b"), ("PRISM", ["prisms"], "#f5cfa3"),   # orange
          ("< 9 aa", ["not_scored_length"], COL_UNT)]
HN, HR = hits(NOVEL), hits(RV_A)
assert int(HN.untestable.sum()) == cd.aug_levels(NOVEL)[0]["untestable"]
N_NOV, N_RVA = len(NOVEL), len(RV_A)
gh = 0.44 + (len(G_ROWS) - 1) * RP + 0.24                 # rows, x axes (key and footer in G / legend)
tag(C3[0] - 0.03, Y3 + 0.14, "F")         # clear of column 2 (D title, E bars)
ga = iax(C3[0], Y3 - gh, c3w, gh)
ga.text(RX, gh - 0.05, "Microprotein sequence match (DIAMOND)", fontsize=T_TTL, ha="right", va="center")
LBW, GBW = 0.55, 0.45                                  # row labels; novel bar length at 100%
RX0, RBW = 1.5, 0.33                                   # Reviewed column start and bar length at 100%
GCOL = RX0 - LBW
for x0, head in ((LBW, f"UniProt-absent\nAUG, n = {f(N_NOV)}"), (RX0, f"Reviewed\nn = {f(N_RVA)}")):
    ga.text(x0, gh - 0.22, head, fontsize=T_TXT, ha="left", va="center",
            linespacing=1.0)
G_VALS = {}
GLX = 0.085                                            # row labels start here; the mammal bracket sits left of them
_ym = [gh - 0.44 - G_ROWS.index(r) * RP for r in ("mouse_only", "cow")]   # mouse, rat, human, cow
_bx = GLX - 0.025
ga.plot([_bx + 0.015, _bx, _bx, _bx + 0.015], [_ym[0] + 0.04, _ym[0] + 0.04, _ym[1] - 0.04, _ym[1] - 0.04],
        color=TXT, lw=LW, solid_joinstyle="miter")
ga.text(_bx - 0.035, (_ym[0] + _ym[1]) / 2, "Mammals", fontsize=T_TXT, rotation=90, ha="center", va="center")
for i, r in enumerate(G_ROWS):
    y = gh - 0.44 - i * RP
    ga.text(GLX, y, G_LAB[r], fontsize=T_TXT, ha="left", va="center")
    if r == "mouse_only":                         # set apart from the species rows
        ga.plot([GLX, c3w - 0.05], [y - RP / 2, y - RP / 2], color="#bbbbbb", lw=0.5)
    tot = int(HN[r].sum())                        # one colour; ShortStop is its own panel (G)
    for nm, cls, col in SS_CLS:                   # per-class counts kept for the statistics
        G_VALS[(r, nm)] = int((HN[r] & NOVEL.shortstop_class.isin(cls)).sum())
    w_ = GBW * tot / N_NOV
    if tot:
        rect(ga, LBW, y, w_, COL_UNT if r == "untestable" else COL_CONS)
    lab_ = f"{100 * tot / N_NOV:.0f}%" + ("" if r == "untestable" else f" ({f(tot)})")
    ga.text(LBW + w_ + 0.03, y, lab_, fontsize=T_TXT, ha="left", va="center")
    for nm, cls, col in SS_CLS:
        G_VALS[(r, "Reviewed " + nm)] = int((HR[r] & RV_A.shortstop_class.isin(cls)).sum())
    x = RX0 + RBW * int(HR[r].sum()) / N_RVA
    if r != "mouse_only" and HR[r].sum():
        rect(ga, RX0, y, x - RX0, COL_UNT if r == "untestable" else COL_CONS)
    c_ = int(HR[r].sum())
    G_VALS[(r, "Reviewed")] = c_
    if r == "mouse_only":                         # the novel counts run into this column: value at the right edge
        ga.text(RX, y, f"{100 * c_ / N_RVA:.0f}%", fontsize=T_TXT, ha="right", va="center")
    else:
        ga.text(x + 0.03, y, f"{100 * c_ / N_RVA:.0f}%", fontsize=T_TXT, ha="left", va="center")
y_last = gh - 0.44 - (len(G_ROWS) - 1) * RP
for x0, bw in ((LBW, GBW), (RX0, RBW)):             # x axis per column: 0-100% of n
    ya_g = y_last - 0.09
    ga.plot([x0, x0 + bw], [ya_g, ya_g], color=TXT, lw=LW)
    for v_ in (0, 50, 100):
        ga.plot([x0 + bw * v_ / 100] * 2, [ya_g, ya_g - 0.03], color=TXT, lw=LW)
        if x0 == LBW or v_ != 50:                 # Reviewed axis is short: 0 and 100% only
            ga.text(x0 + bw * v_ / 100, ya_g - 0.05, f"{v_}%" if v_ == 100 else f"{v_}", fontsize=T_TXT,
                    ha="center", va="top")
# per-class rate in human, and PRISMs at the SAMs' lengths (DIAMOND finds longer proteins more easily)
_len = pd.read_csv(rp.CATALOG / "orfs.csv", usecols=["tissue", "orf_id", "aa_length"], low_memory=False)
_d = NOVEL[["tissue", "orf_id", "shortstop_class"]].merge(_len, on=["tissue", "orf_id"], how="left")
assert len(_d) == N_NOV
_d["hit"] = HN.human.to_numpy()
_d["bin"] = pd.cut(_d.aa_length, [8, 15, 25, 40, 60, 150])
_sam = _d[_d.shortstop_class.isin(["sam_intracellular", "sam_secreted"])]
_pri = _d[_d.shortstop_class.eq("prisms")]
R_SAM, R_PRI = 100 * _sam.hit.mean(), 100 * _pri.hit.mean()
R_PRI_LM = 100 * (_sam.bin.value_counts(normalize=True) * _pri.groupby("bin", observed=True).hit.mean()).sum()


# Trend test (statistics only; Results text): does the SAM share rise with the distance of the farthest species
# matched? SAM + PRISM UniProt-absent smORFs testable in >= 1 species; depth 0 = mouse only, 1-5 = rat ... zebrafish.
def _logit(X, y):
    """Logistic regression by maximum likelihood (statsmodels is not in riboseq-figs): coef, SE, Wald p."""
    from scipy import optimize, stats
    X = np.column_stack([np.ones(len(y)), X])
    b = optimize.minimize(lambda b: -(y * (X @ b) - np.logaddexp(0, X @ b)).sum(), np.zeros(X.shape[1]),
                          jac=lambda b: -X.T @ (y - 1 / (1 + np.exp(-X @ b))), method="BFGS").x
    pr = 1 / (1 + np.exp(-X @ b))
    se = np.sqrt(np.diag(np.linalg.inv(X.T @ (X * (pr * (1 - pr))[:, None]))))
    return b, se, 2 * stats.norm.sf(np.abs(b / se))


_t = _d.assign(depth=np.where(HN[cd.SPECIES].to_numpy(), np.arange(1, 6), 0).max(axis=1),
               sam=_d.shortstop_class.isin(["sam_intracellular", "sam_secreted"]).astype(int))
_keep = (_t.shortstop_class.isin(["sam_intracellular", "sam_secreted", "prisms"]) & ~HN.untestable.to_numpy()).to_numpy()
_hk = HN.to_numpy()[_keep]                                  # HN rows by position (_d has a fresh index)
_t = _t[_keep]
_hk = pd.DataFrame(_hk, columns=HN.columns)
TR_DEPTH = _t.groupby("depth").sam.agg(["sum", "count"])
TR_SPECIES = {s_: (int(_t.sam.to_numpy()[_hk[s_].to_numpy(bool)].sum()), int(_hk[s_].sum())) for s_ in cd.SPECIES}
_p, _N = _t.sam.mean(), len(_t)
_sc, _ni, _ri = TR_DEPTH.index.to_numpy(float), TR_DEPTH["count"].to_numpy(float), TR_DEPTH["sum"].to_numpy(float)
TR_CA_Z = (_sc * (_ri - _ni * _p)).sum() / np.sqrt(_p * (1 - _p) * ((_sc ** 2 * _ni).sum() - (_sc * _ni).sum() ** 2 / _N))
from scipy import stats as _st  # noqa: E402
TR_CA_P = 2 * _st.norm.sf(abs(TR_CA_Z))
TR_U = _logit(_t.depth.to_numpy(float)[:, None], _t.sam.to_numpy(float))
TR_A = _logit(np.column_stack([_t.depth.to_numpy(float), np.log(_t.aa_length.to_numpy(float))]), _t.sam.to_numpy(float))
TR_N = _N
# the per-class human rates are in the statistics only; the dagger is on G

# G: ShortStop class by UniProt match, AUG-start Primary smORFs (ShortStop on its own panel, F and H
#    one colour). Reviewed is the reader's anchor (in ShortStop's training data, dagger); TrEMBL identical, every other
#    UniProt match, then the UniProt-absent set of F and H. Bar = 100% of the group, SAM shaded by consensus tier;
#    right, cumulative % SAM, SAM-C50, SAM-C90; n on each label.
_aug_u = cd.rep[cd.rep.start_codon.eq("ATG")]
_bc_u = _aug_u.blastoff_class.fillna("novel")
SS_GROUPS = [("Reviewed\u2020", RV_A), ("TrEMBL identical", _aug_u[_bc_u.eq("tr_identical")]),
             ("Other UniProt match", _aug_u[~_bc_u.isin(["novel", "tr_identical"])]), ("UniProt-absent", NOVEL)]
assert len(SS_GROUPS[3][1]) == N_NOV
SS_CONS = pd.read_csv(rp.CATALOG / "orfs.csv", usecols=["pan_id", "shortstop_sam_consensus_percentage"],
                      low_memory=False).dropna().drop_duplicates("pan_id").set_index("pan_id")[
    "shortstop_sam_consensus_percentage"].to_dict()      # % of the 100 SAM-Consensus models calling the smORF SAM
# SAM tiers, nested: SAM call; SAM-C50 = SAM call and >= 50 of the 100 models; SAM-C90 = >= 90.
# PRISM calls with >= 50 models stay PRISM (not in any tier).
S_VALS, S_TIER = [], []
for lab, g_ in SS_GROUPS:
    n_ = len(g_)
    S_VALS.append((lab, n_, {nm: int(g_.shortstop_class.isin(cls).sum()) for nm, cls, _ in SS_CLS}))
    sam_ = g_.shortstop_class.isin(SS_CLS[0][1]).to_numpy()
    con_ = g_.pan_id.map(SS_CONS).fillna(-1).to_numpy()
    S_TIER.append((lab, n_, int(sam_.sum()), int((sam_ & (con_ >= 50)).sum()), int((sam_ & (con_ >= 90)).sum()),
                   sam_, con_))
TIER_COL = ("#a8561a", "#d9822b", "#f2b880")          # SAM-C90; SAM-C50 (50-89 models); SAM (< 50 models)
PRISM_COL = "#fbe8d3"
ys = Y3 - gh - 0.15
tag(C3[0] - 0.03, ys + 0.14, "G")


def _pc(k, n):
    v = 100 * k / n
    return f"{v:.1f}" if v < 10 else f"{v:.0f}"


# nested stacked bar (chosen over a cumulative curve): dark + mid + light = SAM; dark + mid = SAM-C50
SRP, SL, SBW = 0.11, 1.04, 0.41                   # row pitch; bar start; bar length at 100%
sh = 0.88
sa = iax(C3[0], ys - sh, c3w, sh)
sa.text(RX, sh - 0.05, "Microprotein physicochemistry classification", fontsize=T_TTL, ha="right", va="center")
CX = (RX - 0.40, RX - 0.20, RX)                   # % SAM, SAM-C50, SAM-C90 columns
for cx, h_ in zip(CX, ("SAM", "C50", "C90")):
    sa.text(cx, sh - 0.17, h_, fontsize=T_TXT, ha="right", va="center")
for i, (lab, n_, s_, s50, s90, _, _) in enumerate(S_TIER):
    y = sh - 0.30 - i * SRP
    parts = S_VALS[i][2]
    sa.text(0, y, f"{lab} ({f(n_)})", fontsize=T_TXT, ha="left", va="center")   # n on the label
    x = SL
    for v, col in ((s90, TIER_COL[0]), (s50 - s90, TIER_COL[1]), (s_ - s50, TIER_COL[2]),
                   (parts["PRISM"], PRISM_COL), (parts["< 9 aa"], COL_UNT)):
        if v:
            rect(sa, x, y, SBW * v / n_, col, h=0.085)
        x += SBW * v / n_
    for cx, v in zip(CX, (s_, s50, s90)):
        sa.text(cx, y, _pc(v, n_), fontsize=T_TXT, ha="right", va="center")
ya_s = sh - 0.30 - (len(SS_GROUPS) - 1) * SRP - 0.09
sa.plot([SL, SL + SBW], [ya_s, ya_s], color=TXT, lw=LW)
for v_ in (0, 50, 100):
    sa.plot([SL + SBW * v_ / 100] * 2, [ya_s, ya_s - 0.03], color=TXT, lw=LW)
    sa.text(SL + SBW * v_ / 100, ya_s - 0.05, f"{v_}%" if v_ == 100 else f"{v_}", fontsize=T_TXT,
            ha="center", va="top")
for kx, ky, nm, col in ((0, sh - 0.17, "SAM", TIER_COL[2]), (0.33, sh - 0.17, "SAM-C50", TIER_COL[1]),  # key order SAM, SAM-C50, SAM-C90
                        (0.82, sh - 0.17, "SAM-C90", TIER_COL[0]), (0, ya_s - 0.06, "PRISM", PRISM_COL),
                        (0.4, ya_s - 0.06, "< 9 aa", COL_UNT)):
    rect(sa, kx, ky, 0.08, col, h=0.07)
    sa.text(kx + 0.11, ky, nm, fontsize=T_TXT, ha="left", va="center")
print(f"column 3: G bottom {ys - sh:.2f} in")

# H: ORBLq > 0.9 by ORF type, % of the UniProt-absent smORFs of the type (F's set), one colour
#    (ShortStop is G; per-class counts kept for the statistics). Deutsch et al. 2026 Fig. 4c layout.
RPI = 0.12
yi = ys - sh - 0.21
ih = 1.13                                             # H content height (its x axis labels end at 0)
tag(C3[0] - 0.03, yi + 0.14, "H")
ia = iax(C3[0], yi - ih, c3w, ih)
ia.text(RX, ih - 0.05, "Mammalian ORF constraint (ORBL)", fontsize=T_TTL, ha="right", va="center")
ia.text(0, ih - 0.2, "ORBLq > 0.9, % of the type", fontsize=T_TXT, ha="left", va="center")
IL, IBW, IMAX = 1.02, 0.55, 30                        # labels; bar length at IMAX %
H_ORBL = cd.aug[cd.aug.blastoff_class.fillna("novel").eq("novel")]
I_VALS, H_LIFT = [], {}
y_1 = ih - 0.45
ia.text(RX, y_1 + 0.1, "Lifted\nto hg38", fontsize=T_TXT, ha="right", va="bottom", linespacing=1.0)
for i, t in enumerate(cd.TYPES):
    g_ = H_ORBL[H_ORBL.otype == t]
    c_, n_ = int(g_.orbl_q.sum()), len(g_)
    parts = {nm: int((g_.orbl_q & g_.shortstop_class.isin(cls)).sum()) for nm, cls, _ in SS_CLS}
    I_VALS.append((t, c_, n_, parts))
    y = y_1 - i * RPI
    ia.text(0, y, f"{cd.TYPE_LABEL[t]} ({f(c_)} of {f(n_)})", fontsize=T_TXT, ha="left", va="center")
    x = IL + IBW * 100 * c_ / n_ / IMAX
    if c_:
        rect(ia, IL, y, x - IL, COL_CONS, h=0.085)
    ia.text(x + 0.03, y, f"{100 * c_ / n_:.0f}%", fontsize=T_TXT, ha="left", va="center", zorder=4,
            bbox=dict(facecolor="white", edgecolor="none", pad=0.3))
    H_LIFT[t] = int(g_.h_lift.sum())                  # lifted to hg38 (the first step of S3H's funnel)
    ia.text(RX, y, f"{100 * H_LIFT[t] / n_:.0f}%", fontsize=T_TXT, ha="right", va="center", color=TXT)
y_n = y_1 - (len(cd.TYPES) - 1) * RPI
xq = IL + IBW * 10 / IMAX
ia.plot([xq, xq], [y_1 + 0.09, y_n - 0.09], color=TXT, lw=0.6, ls=(0, (2, 2)), zorder=3)
ia.text(xq, y_1 + 0.1, "10%, chance", fontsize=T_TXT, ha="center", va="bottom")
_q = H_ORBL[H_ORBL.otype.ne("")]
H_RATE = {nm: (int((_q.orbl_q & _q.shortstop_class.isin(cls)).sum()), int(_q.shortstop_class.isin(cls).sum()))
          for nm, cls, _ in SS_CLS}
ya = y_n - 0.12                                       # x axis: 0-30%
ia.plot([IL, IL + IBW], [ya, ya], color=TXT, lw=LW)
for v_ in (0, 10, 20, 30):
    ia.plot([IL + IBW * v_ / IMAX] * 2, [ya, ya - 0.03], color=TXT, lw=LW)
    ia.text(IL + IBW * v_ / IMAX, ya - 0.05, f"{v_}", fontsize=T_TXT, ha="center", va="top")
print(f"column 3: H content bottom {yi - ih + ya - 0.15:.2f} in (above H)")


# ---- I: example smORFs, every dataset each (smorf_cartoons.draw_panel); last in column 3 -----
TRACK_JOB = DATA / "figure1_tracks.pkl"
TRACK_TSV = DATA / "figure1_tracks.tsv"
TR_TOP = yi - ih - 0.17                               # top of the tracks, under G
tag(C3[0] - 0.03, TR_TOP + 0.12, "I")
TRACK_SCALE, pick, NOTE, EVID = {}, {}, {}, {}




def evidence(pan):
    """ShortStop class, human DIAMOND level (F, S3) and ORBLq (G) of one smORF, as three short lines."""
    r_ = cd.rep[cd.rep.pan_id.eq(pan)].iloc[0]
    cls = {"sam_intracellular": "SAM", "sam_secreted": "SAM", "prisms": "PRISM"}.get(r_.shortstop_class, "not scored")
    sam_share = SS_CONS.get(pan, float("nan")) / 100   # share of the 100 SAM-Consensus models calling it SAM
    if cls == "SAM":                                   # SAM tier as in G (Vgll3 'SAM-C50')
        cls = "SAM-C90" if sam_share >= 0.9 else "SAM-C50" if sam_share >= 0.5 else "SAM"
    elif cls == "PRISM":                               # share of the models that agree with the class
        cls += f" {1 - sam_share:.2f}"
    x_ = cd.ds[cd.ds.tissue.eq(r_.tissue) & cd.ds.orf_id.eq(r_.orf_id) & cd.ds.species.eq("human")]
    if r_.human != "conserved" or x_.empty or bool(x_.no_orf.iloc[0]):
        hum = "no ORF match"
    else:
        hum = "identical" if x_.identical.iloc[0] else "same start" if x_.same_start.iloc[0] else "different start"
    q = r_.orblq_hg38
    return [cls, f"Human: {hum}", "ORBLq n/a" if pd.isna(q) else f"ORBLq {q:.2f}"]


if TRACK_JOB.exists() and TRACK_TSV.exists():
    import pickle
    with open(TRACK_JOB, "rb") as fh:
        jobs = pickle.load(fh)
    pick = dict(line.strip().split(":") for line in open(TRACK_TSV) if line.strip())
    short = {t[2]: t[0] for t in TISSUES}
    NOTE = {"adipose": "muscle, beige, BAT", "heart_muscle": "heart, muscle", "liver": "liver only",
            "brain": "brain only"}
    order = [k for k in ("adipose", "heart_muscle") if k in pick]     # 2 of the 4 examples
    bot_in = 0.36
    ph = (TR_TOP - bot_in - 0.02) / 2                                   # two examples fill what G leaves
    print(f"column 3: I caption bottom {TR_TOP - 2 * ph - bot_in:.2f} in (>= 0)")
    fonts = {"end": T_TXT, "tick": T_TXT, "label": T_TXT, "legend": T_TXT, "caption": T_TXT,
             "header": T_TTL, "header_right": T_TXT}
    for k, key in enumerate(order):
        job = jobs[pick[key]]
        y0 = TR_TOP - (k + 1) * ph
        rib = sc.draw_panel(fig, (C3[0] - 0.06, y0, C3[1] - C3[0] + 0.06, ph - 0.06), job["r"], job["host"],
                      job["blocks"], job["segs"], job["counts"], labels=short, ink=TXT, muted=TXT,
                      fs=0.6, fonts=fonts, legend_short=True, gutter=0.78, t_row="fill", true_row=True,
                      legend=(k == 0), caption=(k == len(order) - 1), caption_below=True,
                      header_right=False, min_share=0.5, note=NOTE[key], scale_smorf=True,
                      zero_tick=False,
                      caption_text="P-sites/nt per million CDS\nP-sites; scale = 95th pct\n"
                                   "of smORF, taller bars clipped")
        TRACK_SCALE[key] = rib[0].get_ylim()[1]
        EVID[key] = evidence(pick[key])                # under the gene name, in the gutter
        for m_, line in enumerate([EVID[key][0], EVID[key][2]]):     # class, ORBLq (human line dropped; user)
            fig.text((C3[0] - 0.06 + 0.0864) / W, (y0 + ph - 0.06 - 0.2 - m_ * 0.1) / H, line, fontsize=T_TXT,
                     color=TXT, ha="left", va="top")
else:
    print(f"no {TRACK_JOB.name}: run code/analysis/combine_results.py for the track panels")




# ---- Cell checks: text 6-8 pt, strokes >= 0.5 pt at print -------------------------
def cell_check(fig):
    bad = []
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_visible() and t.get_text().strip() and not 6 - 1e-6 <= t.get_fontsize() <= 8 + 1e-6:
            bad.append(f"text {t.get_fontsize():.2f} pt: {t.get_text()[:40]!r}")
    for ln in fig.findobj(matplotlib.lines.Line2D):
        if ln.get_visible() and ln.get_linestyle() not in ("None", "") and len(ln.get_xdata()) > 1 \
                and 0 < ln.get_linewidth() < 0.5 - 1e-6:
            bad.append(f"line {ln.get_linewidth():.2f} pt")
    for pa in fig.findobj(matplotlib.patches.Patch):
        ec = pa.get_edgecolor()
        if pa.get_visible() and ec[3] > 0 and 0 < pa.get_linewidth() < 0.5 - 1e-6:
            bad.append(f"stroke {pa.get_linewidth():.2f} pt on {type(pa).__name__}")
    for b in sorted(set(bad)):
        print("CELL:", b)
    print(f"cell_check: {len(set(bad))} problem(s)")


for artist in ax.patches + ax.lines:         # panel A borders sit on the axes edge: draw them whole
    artist.set_clip_on(False)
cell_check(fig)
ct.cell_save(fig, f"{OUT}.pdf")
ct.cell_save(fig, f"{OUT}.tif")
# matplotlib writes RGBA; Cell wants RGB, so flatten onto white and rewrite (LZW, same dpi)
from PIL import Image  # noqa: E402
_im = Image.open(f"{OUT}.tif")
_dpi = _im.info.get("dpi", (300, 300))
_rgb = Image.new("RGB", _im.size, "white")
_rgb.paste(_im, mask=_im.split()[3] if _im.mode == "RGBA" else None)
_rgb.save(f"{OUT}.tif", compression="tiff_lzw", dpi=_dpi)
fig.savefig(f"{OUT}.png", dpi=300)
print(f"wrote {OUT}.pdf / .tif / .png")


# ---- figure1_statistics.md: every number in the figure, panel by panel ---------------
def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def pct(n, d):
    return f"{100 * n / d:.1f}%" if d else "n/a"


import datetime  # noqa: E402
libs = smp.groupby("tissue").size()
diam = unrev.diamond_species.fillna("").str.split(",").explode()
diam = diam[diam != ""].value_counts()
ss_rows = [("SAMs (intracellular + secreted)", n_sam), ("  intracellular", ss.get("sam_intracellular", 0)),
           ("  secreted", ss.get("sam_secreted", 0)), ("PRISMs", ss.get("prisms", 0)),
           ("Unscored (non-AUG / length)", ss_unscored),
           ("  non-AUG start", ss.get("not_scored_non_AUG", 0)),
           ("  shorter than 9 aa", ss.get("not_scored_length", 0))]
if ss.get("not_scored_sequence", 0):
    ss_rows.append(("  sequence not scorable", ss.get("not_scored_sequence", 0)))
det = pd.read_csv(rp.CATALOG / "orfs.csv", low_memory=False,
                  usecols=["pan_id", "tissue", "orf_set", "chrom", "start", "end", "strand",
                           "host_gene_name", "smorf_type", "general_smorf_type", "aa_length",
                           "primary_in", "ppm", "pif", "uniformity", "dropoff", "unique_rpkm",
                           "blastoff_class"])
sub_types = (orfs.loc[primary & smorf].drop_duplicates("pan_id").pan_id.map(
    det.drop_duplicates("pan_id").set_index("pan_id").smorf_type))
arch_sub = pd.crosstab(sm.general_smorf_type.values, sub_types.values)
# the <= 100-aa subset (Results, for comparison with catalogs bounded at 100 aa); one row per pan_id
_cat = det[det.orf_set.isin(["comprehensive", "primary"])].groupby("pan_id").agg(
    aa=("aa_length", "first"), prim=("orf_set", lambda s: (s == "primary").any()))
_cat = _cat[_cat.aa <= 150]
assert len(_cat) == counts["Unique"][1] and _cat.prim.sum() == N_SM, (len(_cat), _cat.prim.sum())
LEN100 = [(nm, int((x.aa <= 100).sum()), len(x)) for nm, x in (("Comprehensive", _cat), ("Primary", _cat[_cat.prim]))]

L = [f"# Figure 1 statistics",
     "",
     f"Written by `code/figures/figure1.py` on {datetime.date.today()} from `results/catalog/` "
     f"and each run's `results/`. smORF = <= 150 aa. Unique = one ORF structure (pan_id) "
     f"across tissues. Counts are smORFs unless stated.",
     "",
     "## A. Pipeline",
     "",
     f"- Bulk RNA-seq for the de novo transcriptome: {len(RNA_TISSUES)} tissues, {RNA_LIBS} "
     f"libraries (sex x time of day x exercise): {', '.join(RNA_TISSUES)}.",
     f"- Ribo-seq: {len(smp)} libraries: " + ", ".join(f"{t[0]} {libs.get(t[2], 0)}" for t in TISSUES) + ".",
     f"- ORF assembly: Ensembl 110 + novel transcripts, gffcompare classes {CLASSES}.",
     f"- Evidence filters (exclusion rules E1-E6, STAR Methods): (1) >= {MIN_PSITES} in-frame "
     f"P-sites in the ORF's own sequence, i.e. nt no annotated CDS reads in the ORF's frame "
     f"(`unshared_min_inframe_psites`; sequence a CDS covers only in another frame counts as own); (2) psORFs: "
     f">= {MIN_PSITES} of them from uniquely mapped reads, on >= {CFG['Heart']['unique_min_positions']} "
     f"distinct codons; (3) Trunc-Iso excluded; (4) no own sequence excluded unless the protein is identical to a "
     f"Swiss-Prot or TrEMBL entry; (5) chrM excluded; (6) Unreviewed smORFs not identical to a TrEMBL entry need "
     f"pooled RPKM > {MIN_RPKM} from uniquely mapped reads outside annotated CDS widened by fitted flanks "
     f"(`min_unique_rpkm`). Every distinct ORF structure is its own row (start variants kept).",
     f"- Comprehensive smORFs (unique): {f(counts['Unique'][1])}.",
     f"- Primary smORFs (unique): {f(N_SM)} ({pct(N_SM, counts['Unique'][1])} of Comprehensive).",
     "- At most 100 aa (Results): " + "; ".join(f"{nm} {f(k)} of {f(n)} ({pct(k, n)})" for nm, k, n in LEN100) + ".",
     "",
     "Translation-signature thresholds, fitted per run on annotated CDS (PIF and uniformity: "
     "5th percentile; drop-off: CDS mean):",
     "",
     md_table(["Tissue", "CDS used", "PIF", "Uniformity", "Drop-off"],
              [(t[0], f(THR[t[0]]["n_cds_used"]), f"{THR[t[0]]['pif']:.3f}",
                f"{THR[t[0]]['uniformity']:.3f}", f"{THR[t[0]]['dropoff']:.3f}") for t in TISSUES]),
     "",
     f"- Reviewed (protein exactly a Swiss-Prot sequence): {f(N_REV)} ({pct(N_REV, N_SM)} of Primary).",
     f"- Unreviewed: {f(N_UNREV)} ({pct(N_UNREV, N_SM)}): non-identical Swiss-Prot hit {f(N_SP_OTHER)}, "
     f"TrEMBL hit {f(N_TR)} (of which {f(arch_n['TrEMBL'])} are exact TrEMBL sequences, the TrEMBL row in E), "
     f"no UniProt match {f(N_NOVEL)}.",
     "",
     f"ShortStop, Unreviewed Primary smORFs (n = {f(N_UNREV)}):",
     "",
     md_table(["Class", "n", "% of Unreviewed"], [(k, f(v), pct(v, N_UNREV)) for k, v in ss_rows]),
     "",
     f"DIAMOND: Unreviewed Primary smORFs called conserved in each species (a smORF can count "
     f"in several), out of {f(N_UNREV)}; the figure shows human:",
     "",
     md_table(["Species", "n", "% of Unreviewed"], [(k, f(v), pct(v, N_UNREV)) for k, v in diam.items()]),
     "",
     "## B. Ribo-seq PCA",
     "",
     f"featureCounts, {f(len(can))} canonical genes counted in all {len(smp)} libraries; log2(CPM + 1), "
     f"2,000 most variable genes, centred per gene. PC1 {ve[0]:.1%}, PC2 {ve[1]:.1%}, PC3 {ve[2]:.1%} "
     f"of variance. Heart's 6 libraries are chunks of 2 sequencing runs, so they cluster "
     f"tightly by construction.",
     "",
     md_table(["Library", "Tissue", "PC1", "PC2"],
              [(smp["sample"][i], smp["tissue"][i], f"{pcs[i, 0]:.1f}", f"{pcs[i, 1]:.1f}") for i in range(len(smp))]),
     "",
     "## C. smORFs per dataset",
     "",
     md_table(["Tissue", "Candidate", "Comprehensive", "Primary", "> CDS median"],
              [(t[0], *[f(n) for n in counts[t[0]]]) for t in TISSUES]
              + [("Unique", *[f(n) for n in counts["Unique"]])]),
     "",
     "Comprehensive = caller-supported and passes the evidence filters (includes Primary); "
     "Primary = Comprehensive that passes all three scores. Candidate = every catalogue smORF. "
     "> CDS median = Primary smORFs whose in-frame ribosome density (uniquely mapped reads, codons "
     "between start and stop; for Unreviewed smORFs overlapping an annotated CDS, only codons no CDS "
     "touches) is significantly above the tissue's median annotated CDS (one-sided negative-binomial test, BH FDR < "
     f"{CFG['Heart']['cds_median_fdr']}; flag `above_cds_median` in orfs.csv). Unique: in at least one tissue.",
     "",
     md_table(["Tissue", "CDS median density", "CDS used"],
              [(t[0], f"{THR[t[0]]['cds_median_density_unique']:.4g}", f(int(THR[t[0]]['n_cds_density'])))
               for t in TISSUES]),
     "",
     "CDS median density: in-frame unique P-sites per body codon per million in-frame unique P-sites "
     "in annotated CDS (complete CDS, one per gene, >= 100 P-sites).",
     "",
     "## D. Primary smORFs shared across tissues (UpSet)",
     "",
     f"{len(sizes)} distinct tissue sets. Top {N_TOP} shown; the other {len(sizes) - N_TOP} sets "
     f"hold {f(sizes.iloc[N_TOP:].sum())} smORFs.",
     "",
     md_table(["Rank", "Primary in", "n", "% of Primary"],
              [(i + 1, ", ".join(t[0] for t in TISSUES if t[2] in s_), f(n), pct(n, N_SM))
               for i, (s_, n) in enumerate(top.items())]),
     "",
     f"- Tissue-specific (one tissue only): {f(sum(n for s_, n in sizes.items() if len(s_) == 1))}; "
     f"Primary in all {len(TISSUES)}: {f(sizes.get(frozenset(keys), 0))}.",
     "",
     "## E. Primary smORFs by architecture (`general_smorf_type`)",
     "",
     md_table(["Architecture", "n", "% of Primary", "smorf_type"],
              [(r, f(arch_n[r]), pct(arch_n[r], N_SM),
                ", ".join(f"{t} {f(n)}" for t, n in arch_sub.loc[r].sort_values(ascending=False).items() if n)
                if r in arch_sub.index else "") for r, _ in ARCH]
              + [("Total", f(arch_n.sum()), pct(arch_n.sum(), N_SM), "")]),
     "",
     ""]
L += ["## F. DIAMOND, UniProt-absent smORFs (AUG start, Primary, no Swiss-Prot or TrEMBL match: blastoff class 'novel') vs Reviewed "
      "(bars as drawn)", "",
      "Data: code/figures/conservation_data.py (one row per pan_id, its Primary row in the first run). Matched = "
      "DIAMOND call conserved (e <= 1e-3, >= 50% coverage of the smORF protein) against the species' Ensembl 110 "
      "cDNA + ncRNA, with an ORF across the match (results/conservation/diamond_start: no stop inside the match, an ATG "
      "before the next stop). Mouse only = testable in >= 1 species and matched with an ORF in none. Too short = too "
      "short in all five species for even a perfect match to pass. Bars one colour (ShortStop is G); the per-class "
      "columns below are not drawn. Identical / same start / different start: Figure S3.", ""]
_cls_n = {nm: int(NOVEL.shortstop_class.isin(cls).sum()) for nm, cls, _ in SS_CLS}
L.append(md_table(["Row", f"UniProt-absent, all (n = {f(N_NOV)})", *[f"{nm} (n = {f(_cls_n[nm])}): % of n / rate in class"
                                                            for nm, _, _ in SS_CLS], f"Reviewed (n = {f(N_RVA)})"],
                  [(G_LAB[r], pct(int(HN[r].sum()), N_NOV),
                    *[f"{pct(G_VALS[(r, nm)], N_NOV)} / {pct(G_VALS[(r, nm)], _cls_n[nm])}" for nm, _, _ in SS_CLS],
                    pct(G_VALS[(r, "Reviewed")], N_RVA)) for r in G_ROWS]))
_n_test = N_NOV - int(HN.untestable.sum())
L += ["", f"Long enough to test in at least one species: {f(_n_test)} of {f(N_NOV)}; matched in human "
      f"{f(int(HN.human.sum()))} ({pct(int(HN.human.sum()), _n_test)} of the testable; Discussion)."]
L += ["", "Reviewed by ShortStop class (in ShortStop's training data; dagger in G): " + ", ".join(
      f"{nm} {f(int(RV_A.shortstop_class.isin(cls).sum()))}" for nm, cls, _ in SS_CLS) + f" of {f(N_RVA)}; matched "
      "per row by class: " + "; ".join(f"{G_LAB[r]} " + ", ".join(f"{nm} {G_VALS[(r, 'Reviewed ' + nm)]}"
                                                               for nm, _, _ in SS_CLS) for r in G_ROWS) + "."]
L += ["", f"Human, rate per class (legend of F): SAM {R_SAM:.1f}% (n = {len(_sam)}), PRISM {R_PRI:.1f}% "
      f"(n = {len(_pri)}); PRISM at the SAMs' length distribution {R_PRI_LM:.1f}% (PRISM rate per aa-length bin "
      "8-15, 16-25, 26-40, 41-60, 61-150, weighted by the SAMs' share of each bin). Median length SAM "
      f"{_sam.aa_length.median():.0f} aa, PRISM {_pri.aa_length.median():.0f} aa.", "",
      md_table(["Length (aa)", "SAM n", "SAM in human", "PRISM n", "PRISM in human"],
               [(str(b), len(_sam[_sam.bin == b]), pct(int(_sam[_sam.bin == b].hit.sum()), len(_sam[_sam.bin == b])),
                 len(_pri[_pri.bin == b]), pct(int(_pri[_pri.bin == b].hit.sum()), len(_pri[_pri.bin == b])))
                for b in _d.bin.cat.categories]), "",
      "### SAM share by evolutionary distance (Results text; not drawn)", "",
      f"SAM + PRISM UniProt-absent smORFs testable in >= 1 species (n = {f(TR_N)}). Depth = farthest species matched with an "
      "ORF (0 = mouse only; 1 rat, 2 human, 3 cow, 4 chicken, 5 zebrafish). Outcome = SAM (intracellular or "
      "secreted) vs PRISM.", "",
      md_table(["Species", "Matched (SAM + PRISM)", "SAM", "SAM share"],
               [(cd.LABEL[s_], f(n_), f(k_), pct(k_, n_)) for s_, (k_, n_) in TR_SPECIES.items()]), "",
      md_table(["Depth", "n", "SAM", "SAM share"],
               [(f"{int(d_)} ({['mouse only', *[cd.LABEL[s_] for s_ in cd.SPECIES]][int(d_)]})", f(int(r_['count'])),
                 f(int(r_['sum'])), pct(int(r_['sum']), int(r_['count']))) for d_, r_ in TR_DEPTH.iterrows()]), "",
      f"- Cochran-Armitage trend test (depth scores 0-5, two-sided): z = {TR_CA_Z:.2f}, p = {TR_CA_P:.2g}.",
      f"- Logistic regression, SAM ~ depth: OR {np.exp(TR_U[0][1]):.2f} per step "
      f"(95% CI {np.exp(TR_U[0][1] - 1.96 * TR_U[1][1]):.2f}-{np.exp(TR_U[0][1] + 1.96 * TR_U[1][1]):.2f}), "
      f"Wald p = {TR_U[2][1]:.2g}.",
      f"- Adjusted for length, SAM ~ depth + log(aa length): depth OR {np.exp(TR_A[0][1]):.2f} "
      f"(95% CI {np.exp(TR_A[0][1] - 1.96 * TR_A[1][1]):.2f}-{np.exp(TR_A[0][1] + 1.96 * TR_A[1][1]):.2f}), "
      f"p = {TR_A[2][1]:.2g}; log length OR {np.exp(TR_A[0][2]):.2f}, p = {TR_A[2][2]:.2g}.",
      "- Logistic fit by maximum likelihood (scipy BFGS), Wald SEs from the observed information.", "",
      "## G. ShortStop class by UniProt match, AUG-start Primary smORFs (bars as drawn)", "",
      "One row per pan_id (conservation_data.py). Reviewed = sp_identical (in ShortStop's training data; dagger). "
      "TrEMBL identical = blastoff tr_identical. Other UniProt match = every other blastoff class (Swiss-Prot or "
      "TrEMBL partial, homolog, extended, truncated, internal, insertion, deletion, near-identical). UniProt-absent "
      "= F's set. SAM = sam_intracellular + sam_secreted; PRISM = prisms; < 9 aa = not_scored_length. Bar = 100% "
      "of the group; SAM shaded by tier (dark SAM-C90, mid SAM-C50 only, light SAM below 50 models). Right "
      "columns: cumulative % SAM, SAM-C50, SAM-C90. Tiers are nested: SAM-C50 = SAM call and >= 50 of the 100 "
      "SAM-Consensus models (orfs.csv shortstop_sam_consensus_percentage); SAM-C90 = >= 90. PRISM calls with >= 50 "
      "models stay PRISM.", "",
      md_table(["Group", "n", "SAM", "SAM-C50", "SAM-C90", "SAM-C50 of SAM", "SAM-C90 of SAM"],
               [(lab, f(n_), f"{f(s_)} ({pct(s_, n_)})", f"{f(s50)} ({pct(s50, n_)})", f"{f(s90)} ({pct(s90, n_)})",
                 pct(s50, s_), pct(s90, s_)) for lab, n_, s_, s50, s90, _, _ in S_TIER]), "",
      "PRISM calls with >= 50 models (not drawn as SAM): " + "; ".join(
          f"{lab} {int(((~sam_) & (con_ >= 50)).sum())}" for lab, _, _, _, _, sam_, con_ in S_TIER) + ".", "",
      md_table(["Group", "n", *[nm for nm, _, _ in SS_CLS]],
               [(lab, f(n_), *[f"{f(parts[nm])} ({pct(parts[nm], n_)})" for nm, _, _ in SS_CLS])
                for lab, n_, parts in S_VALS]), "",
      "Other UniProt match by blastoff class (n, SAM, PRISM, < 9 aa): " + "; ".join(
          f"{k_} {len(g_)}, " + ", ".join(str(int(g_.shortstop_class.isin(cls).sum())) for _, cls, _ in SS_CLS)
          for k_, g_ in SS_GROUPS[2][1].groupby(SS_GROUPS[2][1].blastoff_class)) + ".", "",
      "## H. ORBLq > 0.9 by ORF type, % of the UniProt-absent smORFs of the type (bars as drawn)", "",
      "ORBL_tools v1.0.0 (Deutsch et al., Nature 2026; results/conservation/orbl/). ORBLq = quantile of the ORF's relative "
      "branch length on the 116 placental mammals of hg38_120mammals among untranslated human ORFs of the same type "
      "and length; > 0.9 is reached by 10% of them by chance (dashed line). smORFs not lifted to hg38, not an intact "
      "ORF there, or with no ORBLq count as not constrained. Type = mm39 ORBL type (uoORF and iORF only when out of "
      "frame with the CDS). The funnel to an ORBLq: Figure S3H.", "",
      "H counts F's UniProt-absent smORFs. Bars one colour; the per-class columns are not drawn.", "",
      md_table(["Type", "AUG-start smORFs", "Lifted to hg38 (right column)", "ORBLq > 0.9",
                *[f"{nm}: % of type / rate in class" for nm, _, _ in SS_CLS]],
               [(cd.TYPE_LABEL[t], f(n_), f"{f(H_LIFT[t])} ({pct(H_LIFT[t], n_)})", pct(c_, n_),
                 *[f"{pct(parts[nm], n_)} / {pct(parts[nm], int(H_ORBL[H_ORBL.otype == t].shortstop_class.isin(cls).sum()))}"
                   for nm, cls, _ in SS_CLS]) for t, c_, n_, parts in I_VALS]), "",
      "All five types, ORBLq > 0.9 per class (not drawn): " + ", ".join(
          f"{nm} {c_:,} of {n_:,} ({100 * c_ / n_:.1f}%)" for nm, (c_, n_) in H_RATE.items()) + ".", ""]
L += ["## I. Example smORFs",
     "",
     "Tracks: P-sites per nt per million P-sites in annotated CDS, pooled per tissue; each "
     "panel's scale is the 95th percentile of the smORF's non-zero nt (taller bars clipped). "
     "'not in catalogue' = no caller found this ORF structure in that tissue; drop-off n/a = "
     "too few reads around the stop to measure.",
     ""]
for key in [k for k in ("adipose", "heart_muscle") if k in pick]:     # the two drawn
    pan = pick[key]
    d = det[det.pan_id == pan]
    r0 = d.iloc[0]
    job = jobs[pan]
    L += [f"### {r0.host_gene_name} {r0.smorf_type}, {int(r0.aa_length)} aa ({NOTE[key]})",
          "",
          f"- {pan}; {r0.chrom}:{int(r0.start) + 1:,}-{int(r0.end):,} ({r0.strand}); "
          f"general type {r0.general_smorf_type}; UniProt {r0.blastoff_class}; host transcript "
          f"{job['host']['label'] if job['host'] else 'none'}.",
          f"- Primary in: {r0.primary_in}. Panel scale: {sc.fmt_num(TRACK_SCALE.get(key, float('nan')))}.",
          f"- Under the name: {EVID[key][0]}; ORBLq {EVID[key][2].split()[-1]} (drawn; SAM tier as in G, or for a PRISM the share of the 100 SAM-Consensus models agreeing; SAM-Consensus "
          f"{SS_CONS.get(pick[key], float('nan')):.0f} of 100). {EVID[key][1]} (DIAMOND match "
          "with an ORF, level as in Figure S3; not drawn).",
          "",
          md_table(["Tissue", "Set", "ppm", "PIF", "Uniformity", "Drop-off", "Unique RPKM"],
                   [(t[0], *(lambda x: (x.orf_set, f"{x.ppm:.2f}", f"{x.pif:.3f}", f"{x.uniformity:.3f}",
                                        "n/a" if pd.isna(x.dropoff) else f"{x.dropoff:.3f}",
                                        "n/a" if pd.isna(x.unique_rpkm) else f"{x.unique_rpkm:.1f}"))(
                       d[d.tissue == t[2]].iloc[0]))
                    if (d.tissue == t[2]).any() else (t[0], "not in catalogue", "", "", "", "", "")
                    for t in TISSUES]),
          ""]
(FIGDIR / "figure1_statistics.md").write_text("\n".join(L) + "\n")
print(f"wrote {FIGDIR / 'figure1_statistics.md'}")
