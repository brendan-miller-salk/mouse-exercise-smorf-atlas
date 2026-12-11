#!/usr/bin/env python3
"""Figure S1: what the three translation scores reject. smORFs that are Comprehensive but fail
Primary, beside Primary smORFs matched to them, in muscle (quadriceps) and brain.

Writes results/figures/figureS1/figureS1.pdf, .tif (LZW, RGB) and .png, results/figures/figureS1/figureS1_statistics.md, and the
picks to results/figures/figureS1/data/picks.tsv (+ tracks_pan_ids.txt). Cell layout as figure1.py.

    python code/figures/figureS1.py                 (from the project root; picks, then draws)
    code/analysis/smorf_cartoons.py --save-job      (P-site tracks for the picks -> figureS1_tracks.pkl)
    python code/figures/figureS1.py                 (again, with the tracks)

A, B  Score distributions per run: annotated CDS (the calibration set, >= 100 P-sites) against
      the run's Comprehensive smORFs, with the fitted threshold (score >= threshold passes).
C, D  Five Comprehensive-only smORFs, one per failure mode (PIF only, uniformity only, drop-off
      only, drop-off not assessable, all three), each beside the Primary smORF of the same type
      closest in length and depth (ppm) in the same run whose track passes figure4/5.py's rule
      (N_PARTNER shortlisted per slot get tracks).

Example rule: smORF types whose P-sites are their own (uORF, dORF, lncRNA, intergenic: no
annotated CDS under them), ATG start, >= MIN_AA aa, typical depth (ppm within DEPTH quantiles of the
run's Primary candidates). Within a failure mode the clearest failure (summed relative shortfall
below threshold) wins, preferring a type not used yet in that run. PINNED overrides a slot.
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
from matplotlib.patches import Rectangle

ROOT = rp.ROOT
SCRIPTS = rp.SCRIPTS
sys.path.insert(0, str(SCRIPTS))
import smorf_cartoons as sc  # noqa: E402
for ttf in (SCRIPTS / "fonts").glob("Arial*.ttf"):
    fm.fontManager.addfont(str(ttf))
sys.path.insert(0, str(rp.TYPOGRAPHY))
import cell_typography as ct  # noqa: E402

W, H = ct.PRINT_MM["full"] / 25.4, 7.7
SZ = ct.cell_sizes(canvas_width=W, print_layout="full")
T_TAG, T_TTL, T_TXT = SZ.tag, 7.0, 6.0
FIGDIR = rp.fig_dir("figureS1")
DATA = rp.fig_data("figureS1")
DATA.mkdir(exist_ok=True)
OUT = FIGDIR / "figureS1"
PICKS = DATA / "picks.tsv"
PANS = DATA / "tracks_pan_ids.txt"
TRACKS = DATA / "figureS1_tracks.pkl"

COL_COMP = "#a4c8ff"     # Comprehensive (figure1.py)
COL_PRIM = "#3d5a8a"     # Primary
COL_FAIL = "#b35806"     # a score below its threshold
TXT = "#000000"
LW = 0.6

RUNS = [("muscle", "Muscle (Quadriceps)"), ("brain", "Brain")]
TYPES = ["uORF", "dORF", "lncRNA", "intergenic"]
MIN_AA = 10
SLOTS = [("pif", "PIF"), ("uniformity", "Uniformity"), ("dropoff", "Drop-off"),
         ("dropoff n/a", "Drop-off n/a"), ("pif, uniformity, dropoff", "All three")]
SCORES = [("pif", "PIF"), ("uniformity", "Uniformity"), ("dropoff", "Drop-off")]
SHORT = {"pif": "PIF", "uniformity": "Unif.", "dropoff": "Drop-off"}
DEPTH = (0.75, 0.95)    # fail examples: ppm within these quantiles of the run's Primary examples
N_PARTNER = 3          # Primary partners shortlisted per slot; the closest passing the track rule wins
MIN_COV, MIN_INFRAME = 0.5, 0.6         # track rule, as figure4/5.py
PINNED = {}      # {(run, slot): (fail pan_id, pass pan_id)}

THR = {r: pd.read_csv(rp.run_results(r) / "scoring" / "thresholds.tsv", sep="\t").iloc[0] for r, _ in RUNS}

# ── picks ─────────────────────────────────────────────────────────────────────────
cols = ["pan_id", "tissue", "orf_set", "is_smorf", "smorf_type", "host_gene_name", "aa_length", "aa_seq",
        "ppm", "pif", "uniformity", "dropoff", "failed", "primary_in"]
orfs = pd.read_csv(rp.CATALOG / "orfs.csv", usecols=cols, low_memory=False)
orfs = orfs[orfs.tissue.isin([r for r, _ in RUNS]) & orfs.is_smorf.astype(str).eq("True")
            & orfs.orf_set.isin(["primary", "comprehensive"])]
cand = orfs[orfs.smorf_type.isin(TYPES) & orfs.aa_seq.fillna("").str.startswith("M")
            & (orfs.aa_length >= MIN_AA) & (orfs.ppm > 0)]

jobs = {}
if TRACKS.exists():
    with open(TRACKS, "rb") as fh:
        jobs = pickle.load(fh)


def ribo_quality(job, run):
    """(codon coverage, in-frame share) inside the smORF in `run` (figure4/5.py's rule)."""
    ax = sc.Axis(job["segs"], job["r"]["strand"], job["blocks"])
    fr = ax.frame[ax.inside]
    v = job["counts"][run][ax.inside]
    if v.sum() <= 0:
        return 0.0, 0.0
    return float((v[fr == 0] > 0).mean()), float(v[fr == 0].sum() / v.sum())


rows, shortlist, qual = [], set(), {}
for run, _ in RUNS:
    c = cand[cand.tissue == run]
    passes = c[c.orf_set == "primary"]
    lo, hi = passes.ppm.quantile(DEPTH)
    fails = c[(c.orf_set == "comprehensive") & c.ppm.between(lo, hi)].copy()
    # clearest failure first: summed shortfall below threshold, relative (drop-off n/a: deepest)
    fails["_miss"] = sum(((THR[run][s] - fails[s]) / THR[run][s]).clip(lower=0).fillna(0) for s, _ in SCORES)
    fails = fails.sort_values(["_miss", "ppm"], ascending=False)
    # `taken` holds every fail pick and every shortlisted partner, so later slots' shortlists don't
    # depend on which partner the tracks select (the two passes see the same shortlists)
    taken, types = set(), set()
    for slot, _ in SLOTS:
        if (run, slot) in PINNED:
            fp, pp = PINNED[(run, slot)]
            f_ = c[c.pan_id == fp].iloc[0]
            short = c[c.pan_id == pp]
        else:
            pool = fails[fails.failed.eq(slot) & ~fails.pan_id.isin(taken)]
            if pool.empty:
                print(f"  {run} {slot}: no candidate")
                continue
            fresh = pool[~pool.smorf_type.isin(types)]
            f_ = (fresh if len(fresh) else pool).iloc[0]
            m = passes[passes.smorf_type.eq(f_.smorf_type) & ~passes.pan_id.isin(taken | {f_.pan_id})]
            if m.empty:
                print(f"  {run} {slot}: no Primary {f_.smorf_type} to match {f_.pan_id}")
                continue
            d = np.abs(np.log2(m.aa_length / f_.aa_length)) + np.abs(np.log2(m.ppm / f_.ppm))
            short = m.loc[d.sort_values(kind="stable").index[:N_PARTNER]]
        taken |= {f_.pan_id, *short.pan_id}
        types.add(f_.smorf_type)
        shortlist |= {f_.pan_id, *short.pan_id}
        # partner: the closest shortlisted Primary whose track passes the quality rule
        p_ = None
        for r_ in short.itertuples(index=False):
            if r_.pan_id in jobs:
                qual[(run, r_.pan_id)] = ribo_quality(jobs[r_.pan_id], run)
                cov, inf = qual[(run, r_.pan_id)]
                if cov >= MIN_COV and inf >= MIN_INFRAME:
                    p_ = pd.Series(r_._asdict())
                    break
        if p_ is None:
            p_ = short.iloc[0]
            if jobs:
                print(f"  {run} {slot}: no shortlisted Primary passes the track rule; closest used ({p_.pan_id})")
        for role, r_ in (("fail", f_), ("pass", p_)):
            q = qual.get((run, r_.pan_id)) or (ribo_quality(jobs[r_.pan_id], run) if r_.pan_id in jobs else (np.nan, np.nan))
            rows.append({"tissue": run, "slot": slot, "role": role,
                         **{k: r_[k] for k in ["pan_id", "smorf_type", "host_gene_name", "aa_length", "ppm",
                                               "pif", "uniformity", "dropoff", "failed", "primary_in"]},
                         "codon_cov": q[0], "inframe_share": q[1]})
picks = pd.DataFrame(rows)
picks.to_csv(PICKS, sep="\t", index=False)
PANS.write_text("\n".join(sorted(shortlist)) + "\n")
print(f"wrote {PICKS} ({picks.pan_id.nunique()} smORFs; {len(shortlist)} shortlisted for tracks)")
missing = sorted(shortlist - set(jobs))
if missing:
    print(f"{len(missing)} shortlisted smORFs have no track: run code/analysis/smorf_cartoons.py --save-job, then this again")

# ── figure ────────────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(W, H))


def iax(x0, y0, w, h):
    """Axes from inches, y0 measured from the top of the canvas."""
    return fig.add_axes((x0 / W, 1 - (y0 + h) / H, w / W, h / H))


def ftext(x, y, s, **kw):
    kw.setdefault("fontsize", T_TXT)
    kw.setdefault("color", TXT)
    return fig.text(x / W, 1 - y / H, s, **kw)


def tag(x, y, letter):
    ftext(x, y, letter, fontsize=T_TAG, fontweight="bold", ha="left", va="top")


HALF = W / 2
GAP = 0.2

# A, B: score distributions
DY, DH = 0.45, 0.8
for i, (run, name) in enumerate(RUNS):
    x0 = i * HALF
    tag(x0, 0.02, "AB"[i])
    ftext(x0 + 0.2, 0.03, name, fontsize=T_TTL, va="top")
    cds = pd.read_csv(rp.run_results(run) / "scoring" / "cds_calibration.tsv", sep="\t")
    cds = cds[cds.psites_total >= THR[run]["min_psites"]]
    sm = orfs[orfs.tissue == run]
    pw = (HALF - GAP - 0.35) / 3
    for j, (sc_, lab) in enumerate(SCORES):
        a = iax(x0 + 0.3 + j * pw + 0.12, DY, pw - 0.2, DH)
        bins = np.linspace(0, 1, 41)
        a.hist(sm[sc_].dropna(), bins=bins, density=True, color=COL_COMP, lw=0, label="smORFs")
        a.hist(cds[sc_].dropna(), bins=bins, density=True, histtype="step", color=TXT, lw=LW,
               label="Annotated CDS")
        t = THR[run][sc_]
        a.axvline(t, color=TXT, lw=LW, ls=(0, (2, 1.5)))
        a.text(t, 1.02, f"≥ {t:.3f}", transform=a.get_xaxis_transform(), fontsize=T_TXT,
               ha="center", va="bottom")
        if sc_ == "dropoff":        # nearly all CDS sit at 1: a log axis shows the tail
            a.set_yscale("log")
            a.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        a.set_xlim(0, 1)
        a.set_xticks([0, 0.5, 1])
        a.set_xticklabels(["0", "0.5", "1"])
        a.set_yticks([])
        a.set_xlabel(lab, fontsize=T_TXT, labelpad=1)
        a.tick_params(labelsize=T_TXT, width=LW, length=2, pad=1.5)
        for sp in ("left", "right", "top"):
            a.spines[sp].set_visible(False)
        a.spines["bottom"].set_linewidth(LW)
        if i == 0 and j == 0:
            a.set_ylabel("Density", fontsize=T_TXT, labelpad=2)
            a.spines["left"].set_visible(True)
            a.spines["left"].set_linewidth(LW)
        if i == 1 and j == 2:
            h_, l_ = a.get_legend_handles_labels()
            fig.legend(h_, l_, fontsize=T_TXT, frameon=False, loc="upper right", ncol=2,
                       bbox_to_anchor=(1.0, 1 - 0.02 / H), handlelength=1.0, handleheight=0.7,
                       borderaxespad=0.1, labelcolor=TXT)

# C, D: examples
EY = DY + DH + 0.62                      # top of the example block
ROWH = 1.08
COLW = (HALF - GAP) / 2
FONTS = {"end": T_TXT, "tick": T_TXT, "label": T_TXT, "legend": T_TXT, "caption": T_TXT,
         "header": T_TTL, "header_right": T_TXT}


def fmt(v):
    return "n/a" if pd.isna(v) else f"{v:.2f}"


for i, (run, name) in enumerate(RUNS):
    x0 = i * HALF
    tag(x0, EY - 0.3, "CD"[i])
    ftext(x0 + 0.2, EY - 0.3, name, fontsize=T_TTL, va="top")
    for k, (role, head) in enumerate([("fail", "Comprehensive only"), ("pass", "Primary")]):
        cx = x0 + k * COLW
        fig.add_artist(Rectangle(((cx + 0.06) / W, 1 - (EY - 0.04) / H), 0.09 / W, 0.07 / H,
                                 transform=fig.transFigure, fc=COL_COMP if role == "fail" else COL_PRIM, ec="none"))
        ftext(cx + 0.19, EY - 0.075, head, va="center")
    for s, (slot, slot_lab) in enumerate(SLOTS):
        y = EY + 0.05 + s * ROWH
        for k, role in enumerate(["fail", "pass"]):
            p = picks[(picks.tissue == run) & (picks.slot == slot) & (picks.role == role)]
            cx = x0 + k * COLW
            if p.empty:
                continue
            p = p.iloc[0]
            gene = jobs[p.pan_id]["r"]["gene_label"] if p.pan_id in jobs else p.host_gene_name
            gene = f"{gene}  " if isinstance(gene, str) and gene and gene != "intergenic" else ""
            ftext(cx + 0.06, y, f"{gene}{p.smorf_type}, {int(p.aa_length)} aa", va="top")
            # the three scores, a failing one in COL_FAIL
            xx = cx + 0.06
            for sc_, lab in SCORES:
                v = p[sc_]
                bad = pd.isna(v) or v < THR[run][sc_]
                t_ = ftext(xx, y + 0.13, f"{SHORT[sc_]} {fmt(v)}", va="top", color=COL_FAIL if bad else TXT)
                xx += {"pif": 0.42, "uniformity": 0.5, "dropoff": 0.6}[sc_]
            box = (cx, H - (y + ROWH - 0.2), COLW - 0.05, ROWH - 0.42)   # 0.2 in gap before the next row
            if p.pan_id in jobs:
                job = jobs[p.pan_id]
                sc.draw_panel(fig, box, job["r"], job["host"], job["blocks"], job["segs"], job["counts"],
                              labels={run: ""}, ink=TXT, muted=TXT, fs=0.6, fonts=FONTS, gutter=0.3,
                              t_row="fill", true_row=False, header=False, tissues=[run], legend=False,
                              caption=False, min_share=0.5, scale_smorf=True, zero_tick=False)
            else:
                ftext(cx + COLW / 2, y + 0.5, "run code/analysis/smorf_cartoons.py --save-job", ha="center")

# key: P-site frames and codon marks, once for the figure
ky = EY + 0.05 + len(SLOTS) * ROWH + 0.02
kx = 0.06
for col, lab in [(None, "in frame (tissue colour)"), (sc.OFF_COL[0], "+1"), (sc.OFF_COL[1], "+2"),
                 (sc.START_COL, "start"), (sc.STOP_COL, "stop")]:
    if col is None:
        for m, (t, _, c) in enumerate([t for t in sc.TISSUES if t[0] in dict(RUNS)]):
            fig.add_artist(Rectangle(((kx + m * 0.09) / W, 1 - (ky + 0.08) / H), 0.09 / W, 0.07 / H,
                                     transform=fig.transFigure, fc=c, ec="none"))
        kx += 0.2
    else:
        fig.add_artist(Rectangle((kx / W, 1 - (ky + 0.08) / H), 0.09 / W, 0.07 / H,
                                 transform=fig.transFigure, fc=col, ec="none"))
        kx += 0.13
    t_ = ftext(kx, ky + 0.045, lab, va="center")
    kx += 0.07 + 0.045 * len(lab)
ftext(kx + 0.1, ky + 0.045, "Score below threshold", va="center", color=COL_FAIL)
ftext(0.06, ky + 0.2, "Tracks: P-sites per nt per million CDS P-sites; scale = 95th percentile of the "
      "smORF's nt, taller bars clipped. Unif., uniformity", va="center")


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


# ── figureS1_statistics.md ───────────────────────────────────────────────────────────────
def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


L = ["# Figure S1 statistics", "",
     "## A, B. Score distributions", "",
     "Annotated CDS = the run's calibration set (`scoring/cds_calibration.tsv`, >= "
     f"{int(THR[RUNS[0][0]]['min_psites'])} P-sites); smORFs = the run's Comprehensive smORFs (Primary + "
     "Comprehensive only). Thresholds fitted per run: PIF and uniformity at the 5th percentile of CDS, "
     "drop-off at the CDS mean; a score passes at >= threshold. Drop-off n/a (not assessable) is left out of "
     "the histogram and fails.", ""]
L.append(md_table(["Run", "CDS", "smORFs", "PIF", "Uniformity", "Drop-off", "smORF drop-off n/a"],
                  [(name, f"{int(THR[r]['n_cds_used']):,}",
                    f"{int((orfs.tissue == r).sum()):,}",
                    *[f"{THR[r][s]:.3f}" for s, _ in SCORES],
                    f"{int(orfs[(orfs.tissue == r)].dropoff.isna().sum()):,}") for r, name in RUNS]))
L += ["", "Comprehensive-only smORFs per failure mode (all types):", ""]
fm_ = orfs[orfs.orf_set == "comprehensive"].groupby("tissue").failed.value_counts().unstack(0).fillna(0)
L.append(md_table(["Failed", *[n for _, n in RUNS]],
                  [(k, *[f"{int(fm_.loc[k, r]):,}" if r in fm_ else "0" for r, _ in RUNS])
                   for k in fm_.sum(axis=1).sort_values(ascending=False).index]))
L += ["", "## C, D. Examples", "",
      f"Types {', '.join(TYPES)}; ATG start; >= {MIN_AA} aa. Comprehensive only: ppm within the "
      f"{DEPTH[0]:.0%}-{DEPTH[1]:.0%} quantiles of the run's Primary candidates; exactly that failure; largest summed "
      "relative shortfall below threshold (drop-off n/a: deepest), preferring a type not yet used in the run. Primary partner: same run and type, "
      f"the {N_PARTNER} with the smallest |log2 length ratio| + |log2 ppm ratio| get tracks; the closest whose "
      f"track has >= {MIN_COV:.0%} of codons with an in-frame P-site and >= {MIN_INFRAME:.0%} of P-sites in frame "
      "wins (figure4/5.py's rule).", ""]
L.append(md_table(["Run", "Failure", "Role", "pan_id", "Gene", "Type", "aa", "ppm", "PIF", "Uniformity",
                   "Drop-off", "Codon cov.", "In frame", "Primary in"],
                  [(dict(RUNS)[p.tissue], dict(SLOTS)[p.slot], p.role, p.pan_id,
                    p.host_gene_name if isinstance(p.host_gene_name, str) else "", p.smorf_type,
                    int(p.aa_length), f"{p.ppm:.2f}", fmt(p.pif), fmt(p.uniformity), fmt(p.dropoff),
                    fmt(p.codon_cov), fmt(p.inframe_share), p.primary_in if isinstance(p.primary_in, str) else "")
                   for p in picks.itertuples()]))
(FIGDIR / "figureS1_statistics.md").write_text("\n".join(L) + "\n")
print(f"wrote {FIGDIR / 'figureS1_statistics.md'}")
