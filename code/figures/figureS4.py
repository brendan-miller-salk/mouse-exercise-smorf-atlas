#!/usr/bin/env python3
"""Figure S4: ShortStop calls of the Unreviewed smORFs by smORF type, with the SAM-Consensus.

One panel. Per general smORF type, a horizontal bar of smORF
counts split into SAM called by all 100 ShortStop consensus models, SAM called by fewer, and PRISM.
SAM = intracellular + secreted (the split is in the statistics file).

Writes results/figures/figureS4/figureS4.pdf, .tif (LZW, RGB) and .png, and results/figures/figureS4/figureS4_statistics.md.
Cell layout as figure1.py: drawn at print size (1.5 columns, 11.4 cm), Arial embedded, text 6-8 pt.

    python code/figures/figureS4.py        (from the project root; < 1 min)

Set: Unreviewed smORFs (not sp_identical, as Figure 1A) Comprehensive in >= 1 dataset that ShortStop scores
(not not_scored_*: non-AUG start or < 9 aa), one per pan_id; ShortStop calls and SAM-Consensus are
sequence-based, so the same in every dataset.
"""
import datetime
import sys
from pathlib import Path

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import pandas as pd

ROOT = rp.ROOT
SCRIPTS = rp.SCRIPTS
for ttf in (SCRIPTS / "fonts").glob("Arial*.ttf"):
    fm.fontManager.addfont(str(ttf))
sys.path.insert(0, str(rp.TYPOGRAPHY))
import cell_typography as ct  # noqa: E402

W, H = ct.PRINT_MM["1.5col"] / 25.4, 1.9
SZ = ct.cell_sizes(canvas_width=W, print_layout="1.5col")
T_TXT = 6.0
FIGDIR = rp.fig_dir("figureS4")
OUT = FIGDIR / "figureS4"
TXT = "#000000"
LW = 0.6

# segments, left to right
SEGS = [("sam_all", "SAM, SAM-Consensus-100", "#c46a1b"),
        ("sam_some", "SAM, below SAM-Consensus-100", "#f2c391"),
        ("prism", "PRISM", "#bdbdbd")]
SAM = ["sam_intracellular", "sam_secreted"]

# ── data ──────────────────────────────────────────────────────────────────────────
orfs = pd.read_csv(rp.CATALOG / "orfs.csv", low_memory=False,
                   usecols=["pan_id", "is_smorf", "blastoff_class", "general_smorf_type", "comprehensive_in",
                            "primary_in", "shortstop_class", "shortstop_sam_consensus"])
orfs = orfs[orfs.is_smorf.astype(str).eq("True") & orfs.blastoff_class.ne("sp_identical")
            & orfs.comprehensive_in.notna()]
uniq = orfs.drop_duplicates("pan_id")
n_unrev = len(uniq)
unscored = uniq.shortstop_class[uniq.shortstop_class.str.startswith("not_scored")].value_counts()
u = uniq[uniq.shortstop_class.isin(SAM + ["prisms"])].copy()
assert u.shortstop_sam_consensus.notna().all()
is_sam = u.shortstop_class.isin(SAM)
all100 = u.shortstop_sam_consensus.eq("SAM-Consensus-100")
u["seg"] = "prism"
u.loc[is_sam & all100, "seg"] = "sam_all"
u.loc[is_sam & ~all100, "seg"] = "sam_some"
tab = pd.crosstab(u.general_smorf_type, u.seg).reindex(columns=[k for k, _, _ in SEGS], fill_value=0)
tab = tab.loc[tab.sum(axis=1).sort_values(ascending=False).index]          # largest type on top
N = len(u)
print(f"Unreviewed Comprehensive smORFs {n_unrev:,}; ShortStop-scored {N:,}")
print(tab)

# ── figure ────────────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(W, H))


def f(n):
    return f"{int(n):,}"


# key
x = 0.75
for _, lab, col in SEGS:
    fig.patches.append(matplotlib.patches.Rectangle((x / W, 1 - 0.2 / H), 0.09 / W, 0.09 / H,
                                                    transform=fig.transFigure, facecolor=col, lw=0))
    t = fig.text((x + 0.13) / W, 1 - 0.155 / H, lab, fontsize=T_TXT, ha="left", va="center")
    fig.canvas.draw()
    x += 0.13 + t.get_window_extent().width / fig.dpi + 0.15

AX0, AY, AW, AH = 0.75, 0.38, 2.55, 1.15
ax = fig.add_axes((AX0 / W, 1 - (AY + AH) / H, AW / W, AH / H))
xmax = tab.sum(axis=1).max()
for i, (typ, r) in enumerate(tab.iterrows()):
    left = 0
    for k, _, col in SEGS:
        ax.barh(i, r[k], left=left, height=0.7, color=col, lw=0)
        left += r[k]
    sam = r["sam_all"] + r["sam_some"]
    ax.text(left + 0.015 * xmax, i, f"{f(sam)} SAM / {f(r['prism'])} PRISM", fontsize=T_TXT,
            ha="left", va="center")
ax.set_ylim(len(tab) - 0.5, -0.5)
ax.set_xlim(0, xmax)
ax.set_yticks(range(len(tab)))
ax.set_yticklabels(tab.index)
for sp in ("left", "right", "top"):
    ax.spines[sp].set_visible(False)
ax.spines["bottom"].set_linewidth(LW)
ax.tick_params(labelsize=T_TXT, width=LW, length=2, pad=1.5)
ax.tick_params(axis="y", length=0)
ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{int(v):,}"))
ax.set_xlabel("smORFs", fontsize=T_TXT, labelpad=1)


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


# ── figureS4_statistics.md ───────────────────────────────────────────────────────────────
def md_table(header, rws):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rws]
    return "\n".join(out)


def pct(n, d):
    return f"{int(n):,} ({100 * n / d:.1f}%)" if d else f"{int(n):,}"


LEVELS = ["SAM-Consensus-100", "SAM-Consensus-90", "SAM-Consensus-50", "none"]
LEV_LAB = ["100%", "90-99%", "51-89%", "<= 50%"]
CLS = [("sam_intracellular", "SAM, intracellular"), ("sam_secreted", "SAM, secreted"), ("prisms", "PRISM")]
L = ["# Figure S4 statistics", "",
     f"_Generated by code/figures/figureS4.py on {datetime.datetime.now():%Y-%m-%d %H:%M}._", "",
     f"Unreviewed (not sp_identical) smORFs Comprehensive in >= 1 dataset: {f(n_unrev)} pan_ids. ShortStop scores "
     f"{f(N)}; not scored {f(unscored.sum())} (" + ", ".join(f"{k} {f(v)}" for k, v in unscored.items())
     + "; ShortStop's input needs an AUG start and >= 9 aa). Calls are sequence-based, the same in every dataset.",
     "", "SAM-Consensus: 100 models, each voting SAM when P(intracellular) + P(secreted) > 0.5. 'SAM-Consensus-100' "
     "= all 100 vote SAM. SAM = intracellular + secreted.", "",
     "## Panel (as plotted)", "",
     md_table(["Type", "n", *[lab for _, lab, _ in SEGS]],
              [(t, f(r.sum()), *[pct(r[k], r.sum()) for k, _, _ in SEGS]) for t, r in tab.iterrows()]
              + [("All", f(tab.values.sum()), *[pct(tab[k].sum(), tab.values.sum()) for k, _, _ in SEGS])]),
     "", "## By ShortStop class and consensus level (share of models voting SAM, highest level reached)", ""]
ct2 = pd.crosstab(u.shortstop_class, u.shortstop_sam_consensus).reindex(index=[k for k, _ in CLS],
                                                                       columns=LEVELS, fill_value=0)
L.append(md_table(["Class", "n", *LEV_LAB],
                  [(lab, f(ct2.loc[k].sum()), *[pct(ct2.at[k, lv], ct2.loc[k].sum()) for lv in LEVELS])
                   for k, lab in CLS]))
L += ["", "## By type and ShortStop class", ""]
ct3 = pd.crosstab(u.general_smorf_type, u.shortstop_class).reindex(index=tab.index, columns=[k for k, _ in CLS],
                                                                   fill_value=0)
L.append(md_table(["Type", *[lab for _, lab in CLS]],
                  [(t, *[pct(r[k], r.sum()) for k, _ in CLS]) for t, r in ct3.iterrows()]))
(FIGDIR / "figureS4_statistics.md").write_text("\n".join(L) + "\n")
print(f"wrote {FIGDIR / 'figureS4_statistics.md'}")
