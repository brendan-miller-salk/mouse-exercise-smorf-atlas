#!/usr/bin/env python3
"""Figure S3: conservation of Primary Unreviewed smORFs by subtype: DIAMOND per architecture, non-AUG, ORBL funnel.

Writes results/figures/figureS3/figureS3.pdf, .tif (LZW, RGB) and .png, and results/figures/figureS3/figureS3_statistics.md.
Cell layout as figure1.py: drawn at print size, 17.4 cm wide, Arial embedded, text 6-8 pt.

    python code/figures/figureS3.py        (from the project root; < 1 min)

A-F  AUG-start Primary Unreviewed smORFs of each architecture (Figure 1E's classes): Upstream, Internal, Isoform,
     Downstream, Non-coding, TrEMBL.  G  non-AUG Primary Unreviewed smORFs.
     Each bar: smORFs whose protein DIAMOND matched in the species and whose matched transcript holds an ORF across
     the match, split identical ORF / same start, different stop / different start (results/conservation/diamond_start);
     matches with no ORF are counted in the statistics, not drawn.
H    ORBL funnel: AUG-start Unreviewed smORFs -> lifted to hg38 -> intact ORF in human -> ORF type with an ORBLq.
All Unreviewed together, the Reviewed control, ShortStop and ORBLq by ORF type are Figure 1F-H;
the data are shared through conservation_data.py (Primary only). figureS3_slides.py (an older design) still
executes the data section below.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.transforms  # noqa: F401  (offset_copy)
import matplotlib.pyplot as plt
import numpy as np  # noqa: F401
import pandas as pd  # noqa: F401

ROOT = rp.ROOT
SCRIPTS = rp.SCRIPTS
for ttf in (SCRIPTS / "fonts").glob("Arial*.ttf"):
    fm.fontManager.addfont(str(ttf))
sys.path.insert(0, str(rp.TYPOGRAPHY))
import cell_typography as ct  # noqa: E402

W, H = ct.PRINT_MM["full"] / 25.4, 4.6
SZ = ct.cell_sizes(canvas_width=W, print_layout="full")
T_TAG, T_TTL, T_TXT = SZ.tag, 7.0, 6.0
FIGDIR = rp.fig_dir("figureS3")
OUT = FIGDIR / "figureS3"

TXT = "#000000"
GREY_TXT = "#555555"
COL_UNT = "#bdbdbd"      # too short to test (not a match count)
COL_TRACK = "#ececec"
COL_FUN = "#5f6b7a"
LW = 0.6

# ── data (shared with Figure 1F-H: conservation_data.py) ──────────────────────────────────────────
sys.path.insert(0, str(Path(__file__).resolve().parent))
from conservation_data import *  # noqa: E402,F401,F403
SETS = [("prim", "Primary", COL_PRIM)]                             # figureS3_slides.py (older design)
N = {"prim": len(rep)}
tab = {("prim", s): rep[s].value_counts().reindex(["conserved", "not_conserved", "untestable"], fill_value=0)
       for s in SPECIES}

# ── figure ────────────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(W, H))


def iax(x0, y0, w, h):
    """Axes from inches, y0 measured from the top of the canvas."""
    return fig.add_axes((x0 / W, 1 - (y0 + h) / H, w / W, h / H))


def tag(x, y, letter):
    fig.text(x / W, 1 - y / H, letter, fontsize=T_TAG, fontweight="bold", ha="left", va="top")


def f(n):
    return f"{n:,}"


PAD = 2                      # points between a bar end (or tree tip) and its label


def after(ax):
    """Data transform shifted PAD points right: labels clear bar ends and tree tips at any scale."""
    return matplotlib.transforms.offset_copy(ax.transData, fig=fig, x=PAD, units="points")


def count_axis(a, n, nticks=4):
    """x from 0 to n, the panel's denominator: bar length = % of n in every panel."""
    a.set_xlim(0, n)
    for sp in ("left", "right", "top"):
        a.spines[sp].set_visible(False)
    a.spines["bottom"].set_linewidth(LW)
    a.set_yticks([])
    a.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nticks, steps=[1, 2, 2.5, 5, 10]))
    a.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f(int(v))))
    a.tick_params(axis="x", labelsize=T_TXT, width=LW, length=2, pad=1.5)


def title(a, text, x=0):
    a.set_title(text, fontsize=T_TXT, loc="left", pad=3, x=x, fontweight="bold")


def row_label(x_in, y_in, text):
    """One axis title per row of panels, centred at x_in (inches), top at y_in (inches from the top)."""
    fig.text(x_in / W, 1 - y_in / H, text, fontsize=T_TXT, ha="center", va="top")


TIPS = ["mouse"] + SPECIES
A_ROWS = TIPS + ["untestable"]
ROW = {s: i for i, s in enumerate(A_ROWS)}
TIP_LABEL = dict(LABEL, mouse="Mouse (query)")
UNT_LABEL = "Too short to test"


def tree_panel(x0, y0, w, h):
    """Species tree, one row per tip plus the unlabelled-branch 'Too short to test' row; labels right of the tips."""
    tr = iax(x0, y0, w, h)
    tr.set_ylim(len(A_ROWS) - 0.5, -0.5)
    xmax_t = MYA["zebrafish"] * 1.04
    tr.set_xlim(xmax_t, 0)
    node_y, node_x = ROW["mouse"], 0.0     # running clade: mouse, then each species joins it
    for s in SPECIES:
        ys, nx = ROW[s], MYA[s]
        tr.plot([node_x, nx], [node_y, node_y], color=TXT, lw=LW, solid_capstyle="butt")   # clade stem
        tr.plot([0, nx], [ys, ys], color=TXT, lw=LW, solid_capstyle="butt")                # species branch
        tr.plot([nx, nx], [node_y, ys], color=TXT, lw=LW, solid_capstyle="butt")           # join
        node_y, node_x = (node_y + ys) / 2, nx
    tr.plot([node_x, xmax_t], [node_y, node_y], color=TXT, lw=LW, solid_capstyle="butt")    # root
    tf = after(tr)
    for s in TIPS:
        tr.text(0, ROW[s], TIP_LABEL[s], fontsize=T_TXT, ha="left", va="center", transform=tf)
    tr.text(0, ROW["untestable"], UNT_LABEL, fontsize=T_TXT, ha="left", va="center", transform=tf)
    for sp in ("left", "right", "top", "bottom"):
        tr.spines[sp].set_visible(False)
    tr.set_yticks([])
    tr.set_xticks([])
    return tr


def level_bars(x0, y0, w, h, v, den, nticks):
    """Stacked bars per species; label 'matched (% of n)' then the identical-ORF count in green (the
    identical ORF is the point of the panel and needs its own number)."""
    ax = iax(x0, y0, w, h)
    ax.set_ylim(len(A_ROWS) - 0.5, -0.5)
    count_axis(ax, den, nticks)
    for s in SPECIES:
        x = 0
        for k, _, col in LEVELS:
            ax.barh(ROW[s], v[s][k], left=x, height=0.58, color=col, lw=0)
            x += v[s][k]
        t1 = ax.text(x, ROW[s], f"{f(x)} ({100 * x / den:.0f}%)", fontsize=T_TXT, ha="left", va="center",
                     transform=after(ax))
        ax.annotate(f"  {f(v[s]['ident'])}", xy=(1, 0.5), xycoords=t1, fontsize=T_TXT, ha="left", va="center",
                    color=COL_IDENT, fontweight="bold")
    u = v["untestable"]
    if u:                                           # no '0 (0%)' rows
        ax.barh(ROW["untestable"], u, height=0.58, color=COL_UNT, lw=0)
        ax.text(u, ROW["untestable"], f"{f(u)} ({100 * u / den:.0f}%)", fontsize=T_TXT, ha="left", va="center",
                transform=after(ax))
    ax.axhline(ROW["untestable"] - 0.5, color="#bbbbbb", lw=0.5)
    return ax


GAP = 0.18                                          # axis-title bottom -> next row's tag
MH, MTREE = 0.74, 0.4                               # axes height; tree width (one tree per row, left column)
BX0_ = 1.3                                          # first bar column (right of the tree and its labels)
MP = (W - BX0_ - 0.05) / 3                          # bar-column pitch
MBW = MP - 0.78                                     # bar axes width; the rest is 'n (%)  identical'
KEY_TOP = 0.05                                      # key on top, above A
T_LINE = 0.17                                       # panel title line above the axes
M_TOP = [KEY_TOP + 0.42 + GAP + T_LINE]
M_TOP.append(M_TOP[0] + MH + 0.13 + 0.15 + T_LINE)                  # A-C -> D-F: no axis title between them
M_TOP.append(M_TOP[1] + MH + 0.13 + 0.17 + 0.15 + T_LINE)           # D-F -> G-H: the shared axis title
PANELS = ([(arch, rep[rep.general_smorf_type == arch]) for arch in ARCH_ROWS]
          + [("Non-AUG Unreviewed", rep)])
lv = {}
for i, (name, g) in enumerate(PANELS):
    col, row = i % 3, i // 3
    bx, y0 = BX0_ + col * MP, M_TOP[row]
    lv[name] = nonaug_levels(g) if name.startswith("Non-AUG") else aug_levels(g)
    v, n = lv[name]
    if col == 0:                                    # rows line up across the grid row: one tree per row
        tr = tree_panel(0.15, y0, MTREE, MH)
    tag(0.0 if col == 0 else bx - 0.17, y0 - 0.165, "ABCDEFG"[i])     # on the title line
    ax = level_bars(bx, y0, MBW, MH, v, n, 3)
    title(ax, f"{name} (n = {f(n)})" if name.startswith("Non-AUG") else f"{name}, AUG start (n = {f(n)})",
          x=-(bx - 0.16) / MBW if col == 0 else 0)
row_label(W / 2, M_TOP[1] + MH + 0.15, "A-F: AUG-start Unreviewed smORFs of each architecture whose protein sequence "
          "DIAMOND matched, with an ORF across the match: number (% of n)")
row_label(BX0_ + MBW / 2 - 0.1, M_TOP[2] + MH + 0.15, "Matched, with an ORF across the match: number (% of n)")
# time scale: 100 My bar in the empty left end of G's 'Too short to test' row
tr.plot([MYA["zebrafish"], MYA["zebrafish"] - 100], [ROW["untestable"]] * 2, color=TXT, lw=LW,
        solid_capstyle="butt", clip_on=False)
tr.text(MYA["zebrafish"] - 50, ROW["untestable"] + 0.35, "100 My", fontsize=T_TXT, ha="center", va="top")

# H: ORBL funnel, AUG-start Unreviewed -> lifted -> intact ORF in human -> ORBLq (moved from Fig. 1)
FUN = [("aug", "All"), ("h_lift", "Lifted to human (hg38)"), ("h_orf", "Intact ORF in human"),
       ("q_def", "ORF type with an ORBLq")]
fun = aug.assign(aug=True)
HX0 = BX0_ + MP + 1.25
HW = W - HX0 - 0.75
tag(BX0_ + MP - 0.17, M_TOP[2] - 0.165, "H")
fa = iax(HX0, M_TOP[2], HW, MH)
fa.set_ylim(len(FUN) - 0.5, -0.5)
count_axis(fa, N_AUG, 3)
for j, (c, lab) in enumerate(FUN):
    n_ = int(fun[c].sum())
    fa.barh(j, N_AUG, height=0.6, color=COL_TRACK, lw=0, zorder=0)
    fa.barh(j, n_, height=0.6, color=COL_FUN, lw=0, zorder=1)
    fa.text(n_, j, f"{f(n_)} ({100 * n_ / N_AUG:.0f}%)", fontsize=T_TXT, ha="left", va="center", transform=after(fa))
    fig.text((HX0 - 0.04) / W, 1 - (M_TOP[2] + MH * (j + 0.5) / len(FUN)) / H, lab, fontsize=T_TXT, ha="right",
             va="center")
title(fa, f"ORBL, AUG-start Unreviewed (n = {f(N_AUG)})", x=-(HX0 - BX0_ - MP + 0.0) / HW)
row_label(HX0 + HW / 2, M_TOP[2] + MH + 0.15, "smORFs: number (% of n)")

# key, one block on top: title, swatches, then what the green number is
KX = 1.6
fig.text(0.15 / W, 1 - (KEY_TOP + 0.08) / H, "ORF in the matched transcript:", fontsize=T_TXT, fontweight="bold",
         ha="left", va="center")
fig.legend(handles=[matplotlib.patches.Patch(color=c, label=nm) for _, nm, c in LEVELS]
           + [matplotlib.patches.Patch(color=COL_UNT, label="Too short to test")],
           loc="center left", bbox_to_anchor=(KX / W, 1 - (KEY_TOP + 0.08) / H), ncol=4, frameon=False,
           fontsize=T_TXT, handlelength=1.2, handleheight=0.8, borderaxespad=0, columnspacing=1.4)
fig.text(KX / W, 1 - (KEY_TOP + 0.22) / H, "Bar label: number matched (% of n), then in green the number with the "
         "identical ORF (same start and stop codon).\nMatches with no ORF (a stop codon inside the match) are not "
         "counted.", fontsize=T_TXT, ha="left", va="top", color=GREY_TXT, linespacing=1.1)
print(f"layout bottom {M_TOP[2] + MH + 0.3:.2f} in of {H:.2f}")


# ── Cell checks: text 6-8 pt, strokes >= 0.5 pt at print (as figure1.py) ─────────────────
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
print(f"wrote {OUT}.pdf / .tif / .png")


# ── figureS3_statistics.md ───────────────────────────────────────────────────────────────
def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def pct(n, d):
    return f"{n:,} ({100 * n / d:.1f}%)" if d else f"{n:,}"


L = ["# Figure S3 statistics", "",
     "Written by `code/figures/figureS3.py`. Primary Unreviewed smORFs (not sp_identical; Primary in >= 1 "
     f"tissue), counted once per pan_id across the 9 runs: n = {f(len(rep))}, AUG start {pct(N_AUG, len(rep))}. "
     "UniProt-absent smORFs together, the Reviewed control, ShortStop and ORBLq by ORF type: Figure 1F-H "
     "(figure1_statistics.md).", "",
     "DIAMOND (the pipeline's `diamond_classify.py`): each species' Ensembl 110 cDNA + ncRNA searched with the "
     "smORF protein; matched (conserved) = e <= 1e-3 and >= 50% coverage of the smORF protein; untestable = too "
     "short for even a perfect match to pass. Calls read from the pan_id's Primary row in the first run. "
     f"pan_ids called differently in two runs: {f(n_disagree)}. "
     "The ORF there (results/conservation/diamond_start): DIAMOND's best hit as the pipeline picks it, then the hit "
     "transcript in the match's frame: nearest in-frame stop upstream of the match, first ATG after it, next in-frame "
     "stop after that ATG. Same start = that ATG at the smORF's residue 1 (extrapolated from the match start without "
     "gaps) and no stop codon inside the match; identical ORF = same start and the stop at the smORF's stop "
     "(extrapolated from the match end). Different start = an ATG ORF there, starting upstream or downstream. "
     "No ORF = a stop codon inside the match, or no ATG between the upstream stop and the next stop (counted here, "
     f"not drawn). Matched smORFs whose start_met.py best hit does not pass (should be 0): {f(e_off)}.", "",
     "G (non-AUG): same start = the smORF's own start codon (e.g. CTG) at residue 1 in the other species, with no "
     "stop between it and the match; identical ORF = same start and the first stop after the match at the smORF's "
     "stop; different start = the rest with an ORF across the match; no ORF = a stop codon inside the match.", "",
     "Divergence from mouse (TimeTree 5 adjusted times, Mya): "
     + ", ".join(f"{LABEL[s]} {MYA[s]}" for s in SPECIES) + ".", "",
     "## A-G. DIAMOND per species (bars as drawn; green bar-label number = identical ORF)", ""]
rows = []
for name, _g in PANELS:
    v, n = lv[name]
    for s_ in SPECIES:
        m = sum(v[s_].values())
        rows.append((name, f(n), LABEL[s_], pct(m, n), pct(m - v[s_]["noorf"], n), pct(v[s_]["ident"], m),
                     pct(v[s_]["same"], m), pct(v[s_]["diff"], m), pct(v[s_]["noorf"], m)))
    rows.append((name, f(n), "Too short to test", pct(v["untestable"], n), pct(v["untestable"], n), "", "", "", ""))
L.append(md_table(["Panel", "n", "Species", "Matched (% of n)", "Matched with an ORF (bar label)",
                   "Identical ORF (% of matched)", "Same start, different stop", "Different start",
                   "No ORF (not drawn)"], rows))
L += ["", "More detail: results/conservation/diamond_start/summary.tsv.", "",
      "## H. ORBL funnel, AUG-start Unreviewed smORFs (bars as drawn)", "",
      "ORBL_tools v1.0.0 (Deutsch et al., Nature 2026; code/conservation/orbl/README.md). Scores AUG starts only. "
      "Lifted to human = every exon end of the mm39 smORF lifted to hg38, one chromosome and strand, same order; exon "
      "lengths may change (code/conservation/orbl/lift_hg38.py). Intact ORF in human = ORBL scored it on hg38 (aligned "
      "AUG, stop, open frame in human). ORF type with an ORBLq = code/conservation/orbl/make_input.py maps smorf_type onto "
      "ORBL's types (uORF, dORF, lncRNA-ORF; uoORF/doORF/iORF only when out of frame with the overlapping CDS); every "
      "other type is 'mixed' and gets ORBLv only.", ""]
L.append(md_table(["Step", f"AUG-start Unreviewed (n = {f(N_AUG)})"],
                  [(lab, pct(int(fun[c].sum()), N_AUG)) for c, lab in FUN]))
(FIGDIR / "figureS3_statistics.md").write_text("\n".join(L) + "\n")
print(f"wrote {FIGDIR / 'figureS3_statistics.md'}")
