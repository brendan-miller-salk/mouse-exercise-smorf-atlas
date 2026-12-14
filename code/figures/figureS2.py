#!/usr/bin/env python3
"""Figure S2: start codons and lengths of the smORFs (supplement to Figure 1).

  A  start-codon tree of the Comprehensive and Primary smORFs (unique pan_ids, as Figure 1): AUG and
     near-cognate (one substitution from AUG). Every non-AUG start is near-cognate (PRICE scores only
     AUG and near-cognate starts, RiboCode only AUG), so the not-near-cognate branch is not drawn;
     the script stops if one ever appears.
  B  the nine near-cognate codons, grouped by the position that differs from AUG
  C  share of near-cognate starts per architecture (Figure 1E's rows)
  D  length of Reviewed vs Unreviewed smORFs (aa, stop excluded)
  E-G  Ribo-seq in all nine datasets for one near-cognate smORF per mismatch position

Start codon: the first three nt of the ORF's spliced BED12 blocks (scoring/orf_candidates.bed12 of
its representative run: a Primary row, else Comprehensive, first in smorf_cartoons.TISSUES order),
read from the GRCm39 genome; checked against the first residue of aa_seq (literal translation).
Reviewed = blastoff sp_identical (Figure 1A). Examples: Unreviewed, Primary in >= 1 tissue, a type
whose P-sites are its own (uORF, dORF, lncRNA, intergenic), >= MIN_AA aa, not a Figure 3-5 example;
the N_SHORT densest per mismatch position (in-frame P-sites per codon in the best Primary tissue, at
most 2 per codon) get tracks; the first passing Figure 5's track rule wins. PINNED overrides.

Inputs: results/catalog/orfs.csv, each run's scoring/orf_candidates.bed12, the genome;
results/figures/figureS2/data/figureS2_tracks.pkl from code/analysis/smorf_cartoons.py --save-job, for the smORFs this
script writes to data/figureS2_shortlist.txt (run it, then the track job, then this again).

    python code/figures/figureS2.py        (from the project root)

Writes results/figures/figureS2/figureS2.{pdf,tif,png}, figureS2_statistics.md and data/start_codons.tsv (one
row per smORF: the supplementary table). Cell layout as figure1.py: 17.4 cm wide, text 6-8 pt.
"""
import pickle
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
from matplotlib.legend_handler import HandlerTuple
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch
from scipy.stats import mannwhitneyu

ROOT = rp.ROOT
FIGDIR = rp.fig_dir("figureS2")
DATA = rp.fig_data("figureS2")
DATA.mkdir(parents=True, exist_ok=True)
OUT = FIGDIR / "figureS2"
for ttf in (rp.SCRIPTS / "fonts").glob("Arial*.ttf"):
    fm.fontManager.addfont(str(ttf))
sys.path.insert(0, str(rp.TYPOGRAPHY))
import cell_typography as ct  # noqa: E402
sys.path.insert(0, str(rp.SCRIPTS))
import smorf_cartoons as sc  # noqa: E402

GENOME = sc.REFS + "/GRCm39.primary_assembly.genome.fa"   # only read when start_codons.tsv is stale (cluster)
START_TSV = DATA / "start_codons.tsv"
SHORTLIST = DATA / "figureS2_shortlist.txt"
TRACKS = DATA / "figureS2_tracks.pkl"
PICKS = DATA / "figureS2_picks.tsv"

TOP, ROW1_H, ROW2_H, KEY_H = 0.05, 2.05, 2.2, 0.32
W, H = ct.PRINT_MM["full"] / 25.4, TOP + ROW1_H + ROW2_H + KEY_H   # canvas = print (R = 1)
SZ = ct.cell_sizes(canvas_width=W, print_layout="full")
T_TAG, T_TTL, T_TXT = SZ.tag, 7.0, 6.0
LW = 0.6
TXT = "#000000"

# Comprehensive light / Primary dark (Figure 1); start classes: AUG grey, near-cognate orange
COL_COMP, COL_PRIM = "#a4c8ff", "#3d5a8a"
COL_AUG, COL_NC, COL_NC_DARK, COL_OTHER = "#8c8c8c", "#f0a660", "#b85c12", "#ffffff"
COL_REV, COL_UNREV = ct.REVIEWED_COLOR, ct.UNREVIEWED_COLOR

NEAR = {1: ["CTG", "GTG", "TTG"], 2: ["AAG", "ACG", "AGG"], 3: ["ATA", "ATC", "ATT"]}   # by differing position
NEAR_SET = {c for v in NEAR.values() for c in v}
POS_WORD = {1: "1st", 2: "2nd", 3: "3rd"}
OWN_TYPES = ["uORF", "dORF", "lncRNA", "intergenic"]      # P-sites are the smORF's own (Figure S1)
MIN_AA = 20
N_SHORT = 6
MIN_COV, MIN_INFRAME = 0.5, 0.6                         # track rule (Figure 5)
ARCH = ["Reviewed", "Upstream", "Downstream", "Internal", "Isoform", "Non-coding", "TrEMBL"]   # Figure 1E
PINNED = {}                                             # {position: pan_id} overrides a pick
TRACK_LABELS = {"heart": "Heart", "muscle": "Muscle", "liver": "Liver", "brain": "Brain", "kidney": "Kidney",
                "lung": "Lung", "bat": "BAT",
                "beige": "Beige", "wat": "WAT"}


def rna(codon):
    return codon.replace("T", "U")


# ── start codons (cached; recomputed when orfs.csv is newer) ─────────────────────
ORFS = rp.CATALOG / "orfs.csv"
cols = ["pan_id", "tissue", "orf_id", "orf_set", "is_smorf", "strand", "chrom", "start", "end", "aa_length",
        "aa_seq", "general_smorf_type", "smorf_type", "blastoff_class", "host_gene_name", "callers",
        "unshared_inframe_psites", "pif", "primary_in"]
orfs = pd.read_csv(ORFS, usecols=cols, low_memory=False, dtype=str)
orfs = orfs[(orfs["is_smorf"] == "True") & orfs["orf_set"].isin(["primary", "comprehensive"])].copy()
if not START_TSV.exists() or START_TSV.stat().st_mtime < ORFS.stat().st_mtime:
    from Bio.Seq import Seq
    from pyfaidx import Fasta
    g = Fasta(GENOME, as_raw=True)
    order = {t: i for i, (t, _, _) in enumerate(sc.TISSUES)}
    rep = (orfs.assign(_p=(orfs["orf_set"] != "primary").astype(int), _o=orfs["tissue"].map(order))
           .sort_values(["pan_id", "_p", "_o"]).drop_duplicates("pan_id"))
    blocks = {}
    for t, _, _ in sc.TISSUES:
        sub = rep[rep["tissue"] == t]
        b = sc.read_bed12(f"{rp.run_results(t)}/scoring/orf_candidates.bed12", set(sub["orf_id"]))
        blocks.update({p: b[i] for p, i in zip(sub["pan_id"], sub["orf_id"]) if i in b})
    missing = sorted(set(rep["pan_id"]) - set(blocks))
    assert not missing, f"no BED12 blocks for {missing[:5]}"

    def codon(chrom, strand, blk):
        s = "".join(g[chrom][a:b] for a, b in sorted(blk)).upper()
        return s[:3] if strand == "+" else str(Seq(s[-3:]).reverse_complement())

    rep["start_codon"] = [codon(c, s, blocks[p]) for c, s, p in zip(rep["chrom"], rep["strand"], rep["pan_id"])]
    tr = rep["start_codon"].map(lambda c: str(Seq(c).translate()))
    bad = rep.loc[tr != rep["aa_seq"].str[0], "pan_id"]
    assert bad.empty, f"start codon disagrees with aa_seq for {list(bad[:5])}"
    callers = orfs.groupby("pan_id")["callers"].apply(
        lambda s: "+".join(sorted({c for v in s.dropna() for c in v.replace("+", ",").split(",")})))
    tab = pd.DataFrame({
        "pan_id": rep["pan_id"], "start_codon": rep["start_codon"].map(rna),
        "start_class": ["AUG" if c == "ATG" else "near-cognate" if c in NEAR_SET else "other"
                        for c in rep["start_codon"]],
        "differing_position": [next((k for k, v in NEAR.items() if c in v), "") for c in rep["start_codon"]],
        "set": np.where(rep["blastoff_class"] == "sp_identical", "Reviewed", "Unreviewed"),
        "primary": rep["pan_id"].isin(set(orfs.loc[orfs["orf_set"] == "primary", "pan_id"])),
        "callers": rep["pan_id"].map(callers), "aa_length": rep["aa_length"].astype(int),
        "architecture": np.where(rep["blastoff_class"] == "sp_identical", "Reviewed", rep["general_smorf_type"]),
        "smorf_type": rep["smorf_type"], "gene": rep["host_gene_name"],
        "coords": rep["chrom"] + ":" + rep["start"] + "-" + rep["end"] + ":" + rep["strand"]})
    tab.to_csv(START_TSV, sep="\t", index=False)
st = pd.read_csv(START_TSV, sep="\t")
st["differing_position"] = pd.to_numeric(st["differing_position"], errors="coerce")
sets = {"Comprehensive": st, "Primary": st[st["primary"]]}
print({k: len(v) for k, v in sets.items()}, st["start_class"].value_counts().to_dict())

# ── examples: shortlist (needs tracks), then picks ───────────────────────────────
excl_pans = set()
for f, col in ((rp.fig_data("figure3") / "figure3_cartoon_picks.tsv", None),
               (rp.fig_data("figure4") / "figure4_example_picks.tsv", None),
               (rp.fig_data("figure5") / "figure5_construct_pan_ids.txt", None)):   # figure5.py writes it
    if f.exists():
        d = pd.read_csv(f, sep="\t", header=0 if col else None)
        excl_pans |= set(d[col] if col else d.iloc[:, 0].astype(str))
excl_genes = set(st.loc[st["pan_id"].isin(excl_pans), "gene"].dropna())
prim_rows = orfs[orfs["orf_set"] == "primary"].copy()
prim_rows["dens"] = prim_rows["unshared_inframe_psites"].astype(float) / (prim_rows["aa_length"].astype(int) + 1)
best = prim_rows.sort_values("dens", ascending=False).drop_duplicates("pan_id").set_index("pan_id")
ex = st[(st["start_class"] == "near-cognate") & (st["set"] == "Unreviewed") & st["primary"]
        & st["smorf_type"].isin(OWN_TYPES) & (st["aa_length"] >= MIN_AA)
        & ~st["pan_id"].isin(excl_pans) & ~st["gene"].isin(excl_genes)].copy()
ex["dens"] = ex["pan_id"].map(best["dens"])
ex["best_tissue"] = ex["pan_id"].map(best["tissue"])
ex = ex.sort_values("dens", ascending=False)
short = {}
for pos in NEAR:
    d = ex[ex["differing_position"] == pos]
    d = d[d.groupby("start_codon").cumcount() < 2]              # at most two per codon
    short[pos] = list(d["pan_id"].head(N_SHORT))
SHORTLIST.write_text("\n".join(sorted({p for v in short.values() for p in v} | set(PINNED.values()))) + "\n")
jobs = {}
if TRACKS.exists():
    with open(TRACKS, "rb") as fh:
        jobs = pickle.load(fh)


def ribo_quality(job):
    """Best Primary tissue's (codon coverage, in-frame share) inside the smORF (Figure 5's rule). Only
    datasets where the smORF is Primary are scanned (scanning all of them let heart pass Ociad1, Primary elsewhere)."""
    ax = sc.Axis(job["segs"], job["r"]["strand"], job["blocks"])
    fr = ax.frame[ax.inside]
    out = ("", 0.0, 0.0)
    prim = set(str(job["r"].get("primary_in") or "").split(","))
    for t, _, _ in sc.TISSUES:
        if t not in prim:
            continue
        v = job["counts"][t][ax.inside]
        if v.sum() <= 0:
            continue
        cov, inf = float((v[fr == 0] > 0).mean()), float(v[fr == 0].sum() / v.sum())
        if (cov >= MIN_COV and inf >= MIN_INFRAME, cov) > (out[1] >= MIN_COV and out[2] >= MIN_INFRAME, out[1]):
            out = (t, cov, inf)
    return out


picks, qual = {}, {}
for pos in NEAR:
    for p in ([PINNED[pos]] if pos in PINNED else short[pos]):
        if p not in jobs:
            continue
        qual[p] = ribo_quality(jobs[p])
        if pos in PINNED or (qual[p][1] >= MIN_COV and qual[p][2] >= MIN_INFRAME):
            picks[pos] = p
            break
missing = sorted(set(SHORTLIST.read_text().split()) - set(jobs))
if missing:
    print(f"{len(missing)} shortlisted smORFs have no tracks: code/analysis/smorf_cartoons.py --save-job, then rerun")
pd.DataFrame([(pos, p) for pos, p in picks.items()], columns=["position", "pan_id"]).to_csv(PICKS, sep="\t", index=False)
print("picks:", {pos: st.set_index("pan_id").at[p, "gene"] for pos, p in picks.items()})

# ── drawing ──────────────────────────────────────────────────────────────────────
plt.rcParams.update({"font.family": "Arial", "font.size": T_TXT, "axes.linewidth": LW, "xtick.major.width": LW,
                     "ytick.major.width": LW, "xtick.major.size": 2, "ytick.major.size": 2,
                     "xtick.labelsize": T_TXT, "ytick.labelsize": T_TXT, "xtick.major.pad": 1.5,
                     "ytick.major.pad": 1.5, "pdf.fonttype": 42, "text.color": TXT, "axes.labelcolor": TXT})
fig = plt.figure(figsize=(W, H))
renderer = fig.canvas.get_renderer()


def iax(x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def tag(x, y, letter):
    fig.text(x / W, 1 - y / H, letter, fontsize=T_TAG, fontweight="bold", va="top", ha="left", color=TXT)


def title(x, y, text):
    fig.text(x / W, 1 - y / H, text, fontsize=T_TTL, va="top", ha="left", color=TXT)


def clean(a, keep=("left", "bottom")):
    for s in ("top", "right", "left", "bottom"):
        a.spines[s].set_visible(s in keep)
    a.tick_params(length=2, width=LW, pad=1.5, labelsize=T_TXT)


def pct(n, d):
    return f"{100 * n / d:.0f}%" if d else "–"


# A: start-codon tree, Comprehensive | Primary in every box
Y1 = TOP
tag(0, Y1, "A")
title(0.17, Y1, "Start codons of the smORFs")
aa_ = iax(0, Y1 + 0.2, 2.56, ROW1_H - 0.25)
aa_.set_xlim(0, 2.56)
aa_.set_ylim(ROW1_H - 0.25, 0)                           # inches, y down
aa_.axis("off")
cnt = {k: v["start_class"].value_counts() for k, v in sets.items()}
tot = {k: len(v) for k, v in sets.items()}
rev = {k: int((v["set"] == "Reviewed").sum()) for k, v in sets.items()}


def tbox(xc, yc, w, label, n_comp, n_prim, ec, of=None, h=0.36):
    aa_.add_patch(FancyBboxPatch((xc - w / 2, yc - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.03",
                                 fc="white", ec=ec, lw=1.0 if ec != TXT else 0.8))
    aa_.text(xc, yc - 0.09, label, fontsize=T_TXT, ha="center", va="center", fontweight="bold")
    for k, (n, col) in enumerate(((n_comp, COL_COMP), (n_prim, COL_PRIM))):
        y = yc + 0.03 + k * 0.1
        aa_.add_patch(plt.Rectangle((xc - w / 2 + 0.07, y - 0.03), 0.06, 0.06, fc=col, ec="none"))
        share = f" ({pct(n, of[k])})" if of else ""
        aa_.text(xc - w / 2 + 0.17, y, f"{n:,}{share}", fontsize=T_TXT, ha="left", va="center")


def tarrow(x0, y0, x1, y1):
    aa_.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=0.8, color=TXT,
                                  shrinkA=0, shrinkB=0))


ofs = (tot["Comprehensive"], tot["Primary"])
non = {k: tot[k] - cnt[k].get("AUG", 0) for k in sets}
assert all(cnt[k].get("other", 0) == 0 for k in sets), "non-near-cognate starts appeared: redraw A with that branch"
tbox(1.15, 0.25, 1.0, "smORFs", tot["Comprehensive"], tot["Primary"], TXT)
tbox(0.55, 0.92, 0.95, "AUG", cnt["Comprehensive"].get("AUG", 0), cnt["Primary"].get("AUG", 0), COL_AUG, ofs)
tbox(1.8, 0.92, 1.05, "Near-cognate (non-AUG)", cnt["Comprehensive"].get("near-cognate", 0),
     cnt["Primary"].get("near-cognate", 0), COL_NC_DARK, ofs)
tarrow(0.95, 0.43, 0.65, 0.74)
tarrow(1.35, 0.43, 1.68, 0.74)
aa_.text(0.55, 1.18, f"incl. all {rev['Comprehensive']:,} Reviewed", fontsize=T_TXT, ha="center", va="center")
for k, (lab, col) in enumerate((("Comprehensive", COL_COMP), ("Primary", COL_PRIM))):
    aa_.add_patch(plt.Rectangle((1.78, 0.12 + k * 0.12 - 0.03), 0.06, 0.06, fc=col, ec="none"))
    aa_.text(1.88, 0.12 + k * 0.12, lab, fontsize=T_TXT, ha="left", va="center")

# B: near-cognate codons by differing position, Comprehensive vs Primary
BX = 2.62
tag(BX, Y1, "B")
title(BX + 0.17, Y1, "Near-cognate start codons")
rows = [c for pos in NEAR for c in NEAR[pos]]
yy = np.arange(len(rows)) + np.repeat([0, 0.6, 1.2], 3)       # gaps between the position groups
ab = iax(BX + 0.62, Y1 + 0.3, 1.2, ROW1_H - 0.72)
nc = {k: v[v["start_class"] == "near-cognate"]["start_codon"].value_counts() for k, v in sets.items()}
for j, (k, col) in enumerate((("Comprehensive", COL_NC), ("Primary", COL_NC_DARK))):
    ab.barh(yy + (j - 0.5) * 0.38, [nc[k].get(rna(c), 0) for c in rows], height=0.38, color=col, lw=0)
ab.set_yticks(yy)
ab.set_yticklabels([rna(c) for c in rows], fontsize=T_TXT, family="monospace")
ab.set_ylim(yy.max() + 0.6, -0.6)
ab.set_xlabel("smORFs", fontsize=T_TXT, labelpad=1)
ab.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v / 1000:g}k" if v else "0"))
clean(ab)
for pos in NEAR:                                            # group labels, left of the codons
    ys = yy[[rows.index(c) for c in NEAR[pos]]]
    ab.text(-0.42, ys.mean(), f"{POS_WORD[pos]}\nposition", transform=ab.get_yaxis_transform(), fontsize=T_TXT,
            ha="center", va="center", linespacing=1.1)
ab.legend(handles=[Patch(fc=COL_NC, ec="none"), Patch(fc=COL_NC_DARK, ec="none")], labels=["Comprehensive", "Primary"],
          loc="lower right", frameon=False, fontsize=T_TXT, handlelength=1.0, handleheight=0.7, borderaxespad=0)

# C: near-cognate share per architecture
CX = 4.72
tag(CX, Y1, "C")
title(CX + 0.17, Y1, "Near-cognate starts by type")
ac = iax(CX + 0.62, Y1 + 0.3, 1.12, ROW1_H - 0.72)
share = {k: v.groupby("architecture")["start_class"].apply(lambda s: (s == "near-cognate").mean()).reindex(ARCH)
         for k, v in sets.items()}
nn = {k: v["architecture"].value_counts().reindex(ARCH).fillna(0).astype(int) for k, v in sets.items()}
# n at the right = near-cognate smORFs of the type, Comprehensive
ncn = {k: v.loc[v["start_class"] == "near-cognate", "architecture"].value_counts().reindex(ARCH).fillna(0).astype(int)
       for k, v in sets.items()}
yc = np.arange(len(ARCH))
for j, (k, col) in enumerate((("Comprehensive", COL_NC), ("Primary", COL_NC_DARK))):
    ac.barh(yc + (j - 0.5) * 0.38, 100 * share[k].fillna(0).to_numpy(), height=0.38, color=col, lw=0)
ac.set_yticks(yc)
ac.set_yticklabels(ARCH, fontsize=T_TXT)
ac.set_ylim(len(ARCH) - 0.4, -0.6)
ac.set_xlim(0, 60)
for i, a_ in enumerate(ARCH):                              # near-zero rows would look empty
    v_ = 100 * share["Comprehensive"].fillna(0)[a_]
    if v_ < 1:
        ac.text(1, i, "0%" if v_ == 0 else "< 1%", fontsize=T_TXT, ha="left", va="center")
ac.set_xlabel("Near-cognate start (%)", fontsize=T_TXT, labelpad=1)
clean(ac)
for i, a_ in enumerate(ARCH):
    ac.text(1.02, i, f"{ncn['Comprehensive'][a_]:,}", transform=ac.get_yaxis_transform(), fontsize=T_TXT,
            ha="left", va="center")
ac.text(1.02, -0.9, "n", transform=ac.get_yaxis_transform(), fontsize=T_TXT, ha="left", va="center", style="italic")

# D: length, Reviewed vs Unreviewed (Comprehensive and Primary)
Y2 = TOP + ROW1_H + 0.05
tag(0, Y2, "D")
title(0.17, Y2, "smORF length")
bins = np.arange(0, 155, 5)
med = {}
for i, k in enumerate(sets):
    a = iax(0.45, Y2 + 0.48 + i * 0.82, 1.75, 0.52)
    v = sets[k]
    for s_, fc, ec in (("Unreviewed", COL_UNREV, COL_UNREV), ("Reviewed", COL_REV, "#5a7896")):
        x = v.loc[v["set"] == s_, "aa_length"]
        h_, _ = np.histogram(x, bins=bins)
        a.stairs(100 * h_ / len(x), bins, fill=True, color=fc, alpha=0.85 if s_ == "Unreviewed" else 0.9, zorder=2)
        a.stairs(100 * h_ / len(x), bins, color=ec, lw=0.6, zorder=3)
        med[(k, s_)] = float(x.median())
        a.axvline(med[(k, s_)], color=ec, lw=0.6, ls=(0, (2, 1.5)), zorder=4)
    a.set_xlim(0, 150)
    a.set_ylabel("% of set", fontsize=T_TXT, labelpad=1)
    clean(a)
    a.text(0.0, 1.06, f"{k}: median {med[(k, 'Reviewed')]:.0f} (Reviewed) vs {med[(k, 'Unreviewed')]:.0f} aa",
           transform=a.transAxes, fontsize=T_TXT, ha="left", va="bottom")
    if i == 1:
        a.set_xlabel("Length (aa)", fontsize=T_TXT, labelpad=1)
    else:
        a.set_xticklabels([])
fig.legend(handles=[Patch(fc=COL_REV, ec="#5a7896", lw=0.6), Patch(fc=COL_UNREV, ec=COL_UNREV, lw=0.6),
                    Line2D([], [], color=TXT, lw=0.6, ls=(0, (2, 1.5)))],
           labels=["Reviewed", "Unreviewed", "median"], loc="upper left", ncol=3,
           bbox_to_anchor=(0.45 / W, 1 - (Y2 + 0.12) / H), frameon=False, fontsize=T_TXT, handlelength=1.2,
           handleheight=0.7, columnspacing=0.8, borderaxespad=0, borderpad=0)

# E-G: one near-cognate example per differing position, all nine datasets (Figure 5's layout)
FONTS = {"end": T_TXT, "tick": T_TXT, "label": T_TXT, "legend": T_TXT, "caption": T_TXT, "header": T_TTL,
         "header_right": T_TXT}
FS, HEAD, LINE, GUT1, GUT2 = 0.4, 0.42, 0.1, 0.66, 0.26
EX0 = 2.45
EXW = (W - 0.02 - EX0 - (GUT1 - GUT2)) / 3
EX_X = [EX0 + j * EXW + (GUT1 - GUT2 if j else 0) for j in range(3)]
EX_W = [EXW + (GUT1 - GUT2 if not j else 0) for j in range(3)]
TIS_RGBA = {matplotlib.colors.to_rgba(c) for _, _, c in sc.TISSUES}
stp = st.set_index("pan_id")
for j, pos in enumerate(NEAR):
    x0, gut = EX_X[j], (GUT1 if not j else GUT2)
    hx = x0 + gut - 0.24
    tag(hx - 0.17, Y2, "EFG"[j])
    p = picks.get(pos)
    if p is None:
        fig.text((x0 + EX_W[j] / 2) / W, 1 - (Y2 + 1.0) / H, "run code/analysis/smorf_cartoons.py --save-job",
                 fontsize=T_TXT, ha="center", va="center")
        continue
    r, job = stp.loc[p], jobs[p]
    prim_in = ", ".join(sorted(set(prim_rows.loc[prim_rows["pan_id"] == p, "tissue"]),
                               key=lambda t: [t_ for t_, _, _ in sc.TISSUES].index(t)))
    lines = [(job["r"]["gene_label"], T_TTL, "italic", "normal"),
             (f"{r['start_codon']} start ({POS_WORD[pos]} position)", T_TXT, "normal", "bold"),
             (f"{r['smorf_type']}, {int(r['aa_length'])} aa", T_TXT, "normal", "normal"),
             (f"Primary in {prim_in}", T_TXT, "normal", "normal")]
    for n, (t, sz, sty, wt) in enumerate(lines):
        tt = fig.text(hx / W, 1 - (Y2 + n * LINE) / H, t, fontsize=sz, style=sty, fontweight=wt, va="top",
                      ha="left", color=TXT)
        if tt.get_window_extent(renderer).x1 / fig.dpi > (EX_X[j + 1] if j < 2 else W) - 0.03:
            print(f"  WARNING: header runs into the next column: {t!r}")
    ph = ROW2_H - HEAD - 0.06 + 0.05
    n0 = len(fig.axes)
    rib = sc.draw_panel(fig, (x0, H - (Y2 + HEAD - 0.05 + ph), EX_W[j] - 0.02, ph), job["r"], job["host"],
                        job["blocks"], job["segs"], job["counts"],
                        labels=TRACK_LABELS if not j else {t: "" for t in TRACK_LABELS}, ink=TXT, muted=TXT,
                        fs=FS, fonts=FONTS, gutter=gut, t_row="fill", true_row=True, header=False, legend=False,
                        caption=False, min_share=0.5, scale_smorf=True, zero_tick=False)
    for a in fig.axes[n0:]:
        a.set_facecolor("none")
        if j:
            for pa in [pa for pa in a.patches if not pa.get_clip_on() and tuple(pa.get_facecolor()) in TIS_RGBA]:
                pa.remove()

# key: P-site frames and codon marks
_h, _l = sc.key_items()
fig.legend(handles=_h, labels=_l, handler_map=sc.KEY_HANDLER, loc="lower left",
           bbox_to_anchor=(0.06 / W, 0.04 / H), ncol=len(_h), frameon=False, fontsize=T_TXT, handlelength=1.8,
           handleheight=0.7, handletextpad=0.4, columnspacing=1.0, borderaxespad=0, borderpad=0)
fig.text((W - 0.06) / W, 0.04 / H, "Ribo-seq: P-sites/nt per million CDS P-sites; y max = 95th pct of the smORF",
         fontsize=T_TXT, ha="right", va="bottom", color=TXT)


# ---- Cell checks: text 6-8 pt, strokes >= 0.5 pt at print (from figure1.py) --------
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


cell_check(fig)
ct.cell_save(fig, f"{OUT}.pdf")
ct.cell_save(fig, f"{OUT}.tif")
from PIL import Image  # noqa: E402
_im = Image.open(f"{OUT}.tif")
_dpi = _im.info.get("dpi", (300, 300))
_rgb = Image.new("RGB", _im.size, "white")
_rgb.paste(_im, mask=_im.split()[3] if _im.mode == "RGBA" else None)
_rgb.save(f"{OUT}.tif", compression="tiff_lzw", dpi=_dpi)
fig.savefig(f"{OUT}.png", dpi=300)
print(f"wrote {OUT}.pdf / .tif / .png ({W * 2.54:.1f} x {H * 2.54:.1f} cm)")


# ---- figureS2_statistics.md ----------------------------------------------------------
def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    return "\n".join(out + ["| " + " | ".join(str(c) for c in r) + " |" for r in rows])


L = ["# Figure S2 statistics", "", f"_Generated by code/figures/figureS2.py on {pd.Timestamp.now():%Y-%m-%d %H:%M}._",
     "", "smORFs = unique pan_ids Comprehensive (or Primary) in >= 1 of the 9 runs, as Figure 1. Per-smORF table: "
     "results/figures/figureS2/data/start_codons.tsv.", "", "## A: start codons", "",
     md_table(["Set", "smORFs", "AUG", "Near-cognate (all non-AUG)", "Reviewed (all AUG)"],
              [[k, f"{tot[k]:,}", f"{cnt[k].get('AUG', 0):,} ({pct(cnt[k].get('AUG', 0), tot[k])})",
                f"{cnt[k].get('near-cognate', 0):,} ({pct(cnt[k].get('near-cognate', 0), tot[k])})", f"{rev[k]:,}"]
               for k in sets]), "",
     "No smORF starts with a codon that is not near-cognate (0 in both sets), so A draws no such branch.", "",
     "Start class by caller set (Comprehensive): every near-cognate start is a PRICE-only call; RiboCode's "
     "calls (alone or with PRICE) all start at AUG.", "",
     md_table(["Callers", "AUG", "Near-cognate"],
              [[c, int(((st["callers"] == c) & (st["start_class"] == "AUG")).sum()),
                int(((st["callers"] == c) & (st["start_class"] == "near-cognate")).sum())]
               for c in sorted(st["callers"].unique())]), "",
     "## B: near-cognate codons", "",
     md_table(["Position", "Codon", "Comprehensive", "Primary"],
              [[POS_WORD[pos], rna(c), f"{nc['Comprehensive'].get(rna(c), 0):,}", f"{nc['Primary'].get(rna(c), 0):,}"]
               for pos in NEAR for c in NEAR[pos]]), "",
     "## C: near-cognate share by architecture", "",
     "Figure n = near-cognate smORFs of the type (Comprehensive).", "",
     md_table(["Architecture", "Comprehensive n", "Near-cognate n", "Near-cognate %", "Primary n", "Near-cognate n",
               "Near-cognate %"],
              [[a_, f"{nn['Comprehensive'][a_]:,}", f"{ncn['Comprehensive'][a_]:,}",
                f"{100 * share['Comprehensive'].fillna(0)[a_]:.1f}%", f"{nn['Primary'][a_]:,}",
                f"{ncn['Primary'][a_]:,}", f"{100 * share['Primary'].fillna(0)[a_]:.1f}%"] for a_ in ARCH]), "",
     "## D: length (aa, stop excluded)", ""]
rows_ = []
for k, v in sets.items():
    rv, un = v.loc[v["set"] == "Reviewed", "aa_length"], v.loc[v["set"] == "Unreviewed", "aa_length"]
    p_ = mannwhitneyu(rv, un).pvalue
    for s_, x in (("Reviewed", rv), ("Unreviewed", un)):
        rows_.append([k, s_, f"{len(x):,}", f"{x.median():.0f}", f"{x.quantile(.25):.0f}-{x.quantile(.75):.0f}",
                      f"{x.min()}-{x.max()}", (f"{p_:.1e}" if p_ >= 1e-300 else "< 1e-300") if s_ == "Reviewed" else ""])  # 0 = float underflow
u = st[st["set"] == "Unreviewed"]
L += [md_table(["Set", "Group", "n", "Median", "IQR", "Range", "Mann-Whitney p"], rows_), "",
      "Unreviewed median length by start class (Comprehensive): "
      + "; ".join(f"{c} {u.loc[u['start_class'] == c, 'aa_length'].median():.0f} aa" for c in ("AUG", "near-cognate"))
      + ".", "", "## E-G: examples", "",
      f"Rule: Unreviewed, near-cognate, Primary in >= 1 tissue, type in {OWN_TYPES}, >= {MIN_AA} aa, not a Figure "
      f"3-5 example or host; ranked by in-frame P-sites per codon in the best Primary tissue (<= 2 per codon), top "
      f"{N_SHORT} per position get tracks; first with >= {MIN_COV:.0%} of codons in frame and >= {MIN_INFRAME:.0%} "
      f"of P-sites in frame in one tissue wins. PINNED: {PINNED or 'none'}.", ""]
L += [md_table(["Panel", "Position", "pan_id", "Gene", "Codon", "Type", "aa", "Best tissue", "Codon coverage",
                "In frame"],
               [["EFG"[j], POS_WORD[pos], p, stp.at[p, "gene"], stp.at[p, "start_codon"], stp.at[p, "smorf_type"],
                 stp.at[p, "aa_length"], qual[p][0], f"{qual[p][1]:.2f}", f"{qual[p][2]:.2f}"]
                for j, (pos, p) in enumerate(picks.items())]), ""]
(FIGDIR / "figureS2_statistics.md").write_text("\n".join(L))
print("wrote results/figures/figureS2/figureS2_statistics.md")
