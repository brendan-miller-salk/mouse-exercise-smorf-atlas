#!/usr/bin/env python3
"""Figure 3: translated lncRNA smORFs of the muscle cluster (Figure 2's old panels D-G).

  A    genome circos of the Muscle cluster's lncRNA smORFs, its key beside it. Rings, outside in: chromosomes
       (chr11, zoomed in B, darker); smORF ticks (Primary / Comprehensive / not called in muscle: in the cluster by
       bulk RNA only); muscle bulk RNA log2RPKM; muscle Ribo-seq own density, log10(x + 1); the cluster's
       protein-coding genes. Inner labels: hosts with a smORF <= 100 kb from one of those genes ("Host-Gene").
  B    chromosome 11: every cluster lncRNA host on it, and the loci of the hosts shown in C-E (gene arrows,
       no smORF marks)
  C-E  one example per chr11 host (minus ZOOM_EXCLUDE), in genomic order under its locus: host transcript +
       smORF, quadriceps P-sites (smorf_cartoons.draw_panel), bulk RNA strip over the nine skeletal muscles
In-figure keys carry names only (first word capitalized); scales and units are in figure3_legend.md.

Clusters, champions and every table they come from are Figure 2's: this script runs code/figures/figure2.py's
analysis section (everything above its drawing-helpers header) unchanged, then picks A-E from it.

Inputs: figure2.py's (results/figures/figure2/data/, results/catalog/orfs.csv), plus results/figures/figure3/data/
  figure3_tracks.pkl        code/analysis/smorf_cartoons.py --save-job, for the smORFs this script writes to
                            figure3_cartoon_picks.tsv (C-E's picks + the undrawn example; run it, then rerun)
  genome_chrom_sizes.tsv    GRCm39 chr1-19, X lengths          } code/analysis/figure3_genome_data.py (cluster)
  genome_genes.tsv          Ensembl 110 pc + lncRNA genes      }

    python code/figures/figure3.py        (from the project root)

Writes results/figures/figure3/figure3.{pdf,tif,png}, results/figures/figure3/figure3_statistics.md, results/figures/figure3/data/
figure3_cartoon_picks.tsv and panelA_lncRNA_hosts.tsv (A's hosts, nearest muscle-cluster gene, distance).
Drawn at print size for Cell (17.4 cm wide), Arial embedded, text 6-8 pt (checked).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

_SRC2 = rp.fig_script("figure2")
_code2 = _SRC2.read_text()
_MARK = "# ── drawing" + " helpers"                 # split, so this line is not itself the marker
exec(compile(_code2[:_code2.index(_MARK)], str(_SRC2), "exec"))   # noqa: S102

from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.patches import Polygon, Wedge  # noqa: E402
from scipy.stats import fisher_exact  # noqa: E402

FIGDIR = rp.fig_dir("figure3")
DATA3 = rp.fig_data("figure3")
OUT = FIGDIR / "figure3"
TRACKS = DATA3 / "figure3_tracks.pkl"             # code/analysis/smorf_cartoons.py --save-job (smorf_cartoons --save-job)
CARTOON_PICKS = DATA3 / "figure3_cartoon_picks.tsv"
MUSCLES = ["Quadriceps", "Biceps femoris", "Semitendinosus", "Semimembranosus", "Gastrocnemius",
           "Soleus", "Tibialis anterior", "EDL", "Diaphragm"]
MUSCLE_COLS = [f"log2RPKM_muscle_{m}" for m in MUSCLES]
MUSCLE_SHORT = ["Quad", "BF", "ST", "SM", "Gas", "Sol", "TA", "EDL", "Dia"]   # library codes, MUSCLES order
MC = champ["Muscle"]                               # the Muscle cluster (Figure 2E)

# ── track picks (C-E): Primary-in-muscle lncRNA smORFs of the muscle clusters, muscle the top Ribo run ─
# muscle clusters = every cluster whose centroid has Muscle z >= 1 (RPKM splits muscle in two:
# muscle-high and muscle + tendon; both count)
MUSCLE_Z = 1.0
muscle_clusters = [i + 1 for i in range(K) if cen[i, RNA_COLS.index("log2RPKM_Muscle")] >= MUSCLE_Z]
cart = spec[spec["tau_cluster"].isin(muscle_clusters) & (spec["smorf_type"] == "lncRNA")
            & spec["primary_in"].fillna("").str.split(",").map(lambda v: "muscle" in v)]
cd = dens.reindex(cart.index)
keep = ((cd[RIBO_COLS].idxmax(axis=1) == "density_muscle")
        & orfs["aa_seq"].reindex(cart.index).fillna("").str.startswith("M"))
cd = cd[keep].assign(host=orfs["host_gene_name"].reindex(cart.index[keep]).fillna(cart["gene_name"]))
cart_pool = len(cart)
cart_eligible = len(cd)
# chr11 zoom: every eligible host on ZOOM_CHROM, its top-density smORF, as track rows under the
# zoom (C-E; minus ZOOM_EXCLUDE); the top host elsewhere (example_pick, the old stand-alone example) is no longer drawn but stays in
# the picks file: figureS2.py reads it to keep its examples off these genes.
ZOOM_CHROM = "chr11"
cd["chrom"] = orfs["chrom"].reindex(cd.index)
by_dens = cd.sort_values("density_muscle", ascending=False).drop_duplicates("host")
ZOOM_EXCLUDE = {"Gm12224"}       # weak track (133 unique P-sites); its chr11 tick stays, grey
zoom_picks = list(by_dens[(by_dens["chrom"] == ZOOM_CHROM) & ~by_dens["host"].isin(ZOOM_EXCLUDE)].index)
example_pick = list(by_dens[by_dens["chrom"] != ZOOM_CHROM].index[:1])
zoom_picks.sort(key=lambda p: orfs.at[p, "start"])            # C-E: genomic order, left to right
DATA3.mkdir(parents=True, exist_ok=True)
CARTOON_PICKS.write_text("\n".join(dict.fromkeys(zoom_picks + example_pick)) + "\n")
print(f"C-E muscle clusters {muscle_clusters}; {ZOOM_CHROM} tracks:",
      ", ".join(f"{p} ({cd.at[p, 'host']})" for p in zoom_picks),
      "| example:", ", ".join(f"{p} ({cd.at[p, 'host']})" for p in example_pick))

# ── A: the Muscle cluster's lncRNA smORFs on the genome ──────────────────────
NEAR_BP = 100_000                                  # "near": smORF within 100 kb of a muscle-cluster pc gene body
CHROM_LEN = pd.read_csv(DATA3 / "genome_chrom_sizes.tsv", sep="\t").set_index("chrom")["len"]
GENES = pd.read_csv(DATA3 / "genome_genes.tsv", sep="\t")
GENES["start0"] = GENES["start"] - 1               # 0-based half-open, as orfs.csv
lnc_all = spec[spec["is_smorf"] & (spec["smorf_type"] == "lncRNA")].copy()
lnc_all["host"] = lnc_all["host_gene"].fillna(lnc_all["gene_name"]).fillna(pd.Series(lnc_all.index, index=lnc_all.index))
lnc_all = lnc_all.join(orfs[["chrom", "start", "end", "strand"]])


def _in_muscle(col, idx):
    return spec.loc[idx, col].fillna("").str.split(",").map(lambda v: "muscle" in v).to_numpy()


circ = lnc_all[lnc_all["tau_cluster"] == MC].copy()
circ["muscle_set"] = np.select([_in_muscle("primary_in", circ.index), _in_muscle("comprehensive_in", circ.index)],
                               ["primary", "comprehensive"], "none")
# the grey class: no caller support in muscle, Comprehensive in another dataset instead (smORFs per dataset)
other_ds = (circ.loc[circ["muscle_set"] == "none", "comprehensive_in"].fillna("").str.split(",").explode()
            .loc[lambda v: v != ""].value_counts())
n_none_nocall = int((circ.loc[circ["muscle_set"] == "none", "comprehensive_in"].fillna("") == "").sum())
circ["rna"] = circ["log2RPKM_Muscle"]
circ["density"] = dens["density_muscle"].reindex(circ.index).fillna(0.0)
circ["ribo"] = np.log10(circ["density"] + 1)
mpc_ids = spec.index[(spec["gene_type"] == "protein_coding") & (spec["tau_cluster"] == MC)]
mpc = GENES[GENES["gene_id"].isin(set(mpc_ids.str.split(".").str[0]))].copy()   # tau ids are versioned
n_mpc, n_mpc_mapped = len(mpc_ids), len(mpc)


def nearest_mpc(df):
    """Per smORF: the nearest muscle-cluster protein-coding gene on its chromosome and the gap to its body
    (0 = overlapping), from smORF and gene coordinates."""
    nb, dist = [], []
    for ch, s, e in zip(df["chrom"], df["start"], df["end"]):
        g = mpc[mpc["chrom"] == ch]
        if g.empty:
            nb.append(None)
            dist.append(np.inf)
            continue
        gap = np.maximum(0, np.maximum(g["start0"].to_numpy() - e, s - g["end"].to_numpy()))
        i = int(gap.argmin())
        nb.append(g["gene_name"].iat[i])
        dist.append(float(gap[i]))
    return df.assign(partner=nb, dist=dist)


def per_host(df):
    """One row per host gene: its smORF closest to a muscle-cluster pc gene."""
    return nearest_mpc(df).sort_values(["dist", "start"]).drop_duplicates("host")


hosts_mc = per_host(circ)
hosts_oth = per_host(lnc_all[lnc_all["tau_cluster"] != MC])
n_host_shared = int(hosts_oth["host"].isin(hosts_mc["host"]).sum())   # hosts with smORFs in both: muscle side only
hosts_oth = hosts_oth[~hosts_oth["host"].isin(hosts_mc["host"])]
near_mc = hosts_mc[hosts_mc["dist"] <= NEAR_BP].copy()
near_oth = hosts_oth[hosts_oth["dist"] <= NEAR_BP]
fisher_tab = [[len(near_mc), len(hosts_mc) - len(near_mc)], [len(near_oth), len(hosts_oth) - len(near_oth)]]
fisher_or, fisher_p = fisher_exact(fisher_tab, alternative="two-sided")
circ_drawn = circ[circ["chrom"].isin(CHROM_LEN.index)]
print(f"A: {len(circ)} lncRNA smORFs, {circ['host'].nunique()} hosts ({len(circ) - len(circ_drawn)} off chr1-19/X); "
      f"near (<= {NEAR_BP // 1000} kb) a muscle-cluster pc gene: {len(near_mc)}/{len(hosts_mc)} vs other clusters "
      f"{len(near_oth)}/{len(hosts_oth)}; Fisher OR {fisher_or:.2f}, P = {fisher_p:.2g}")
(hosts_mc.assign(near=hosts_mc["dist"] <= NEAR_BP).sort_values(["near", "dist"], ascending=[False, True])
 [["host", "chrom", "start", "end", "strand", "muscle_set", "partner", "dist", "near"]]
 .to_csv(DATA3 / "panelA_lncRNA_hosts.tsv", sep="\t"))

# ── B: chr11 loci. One window per group of chr11 hosts: the host gene plus its muscle-cluster partner
# (<= 100 kb), or, with none, the protein-coding genes it overlaps; hosts within LOCUS_MERGE merge; padded.
LOCUS_MERGE = 150_000
LOCUS_PAD = 0.15
c_hosts = {orfs.at[p, "host_gene_name"] for p in zoom_picks}
hg = GENES[(GENES["chrom"] == ZOOM_CHROM) & GENES["gene_name"].isin(c_hosts)]
pc_chr = GENES[(GENES["chrom"] == ZOOM_CHROM) & (GENES["biotype"] == "protein_coding")]
_hm = hosts_mc.set_index("host")
spans = []
for _, h in hg.sort_values("start0").iterrows():
    s, e = h["start0"], h["end"]
    if _hm.at[h["gene_name"], "dist"] <= NEAR_BP:
        ctx = mpc[(mpc["chrom"] == ZOOM_CHROM) & (mpc["gene_name"] == _hm.at[h["gene_name"], "partner"])]
    else:
        ctx = pc_chr[(pc_chr["end"] > s) & (pc_chr["start0"] < e)]
    spans.append([min([s] + list(ctx["start0"])), max([e] + list(ctx["end"])), [h["gene_name"]]])
loci = []
for s, e, hs in spans:
    if loci and s - loci[-1]["b"] <= LOCUS_MERGE:
        loci[-1]["b"] = max(loci[-1]["b"], e)
        loci[-1]["hosts"] += hs
    else:
        loci.append({"a": s, "b": e, "hosts": hs})
mpc_chr = mpc[mpc["chrom"] == ZOOM_CHROM]
for lc in loci:
    pad = LOCUS_PAD * (lc["b"] - lc["a"])
    lc["a"], lc["b"] = int(lc["a"] - pad), int(lc["b"] + pad)
    lc["picks"] = [p for p in zoom_picks if orfs.at[p, "host_gene_name"] in lc["hosts"]]
    # genes drawn: hosts, muscle-cluster pc genes in the window, pc genes a host overlaps (others left out)
    inwin = GENES[(GENES["chrom"] == ZOOM_CHROM) & (GENES["end"] > lc["a"]) & (GENES["start0"] < lc["b"])]
    hspan = hg[hg["gene_name"].isin(lc["hosts"])]
    over = inwin[(inwin["biotype"] == "protein_coding")
                 & np.any([(inwin["end"] > s) & (inwin["start0"] < e) for s, e in zip(hspan["start0"], hspan["end"])], axis=0)]
    lc["genes"] = inwin[inwin["gene_name"].isin(lc["hosts"]) | inwin["gene_id"].isin(mpc_chr["gene_id"])
                        | inwin["gene_id"].isin(over["gene_id"])].sort_values("start0")
chr11_hosts = (circ[circ["chrom"] == ZOOM_CHROM].groupby("host")
               .agg(start=("start", "min"), density=("density", "max")).sort_values("start"))
print("C loci:", "; ".join(f"{lc['a'] / 1e6:.3f}-{lc['b'] / 1e6:.3f} Mb {'/'.join(lc['hosts'])}: "
                           f"{', '.join(lc['genes']['gene_name'])}" for lc in loci))

# ── colours shared by the print and slide versions ───────────────────────────
COL_PRIM, COL_COMP, COL_NONE = "#3d5a8a", "#a4c8ff", "#bdbdbd"   # Primary / Comprehensive (Figure 1) / neither
COL_RNA = "#e6550d"                                # muscle bulk RNA ring
COL_RIBO = sc.TISSUES[[t for t, _, _ in sc.TISSUES].index("muscle")][2]   # muscle Ribo-seq (the track colour)
COL_MPC = "#31a354"                                # muscle-cluster protein-coding genes
COL_HOST = sc.SMORF_COL                            # smORF host lncRNAs (C)
COL_OTHER = "#c4c4c4"
COL_CHR, COL_CHR_HI, COL_RING_BG = "#c8c8c8", "#525252", "#f2f2f2"
SET_COL = {"primary": COL_PRIM, "comprehensive": COL_COMP, "none": COL_NONE}
CHR_ORDER = list(CHROM_LEN.index)
GROUP_RAD = 0.35                                   # A: same-chromosome hosts this close share a label block
RINGS = {"chr": (0.955, 1.0), "orf": (0.885, 0.935), "rna": (0.775, 0.865), "ribo": (0.665, 0.755),
         "pc": (0.605, 0.645)}
RNA_MAX = float(np.ceil(circ_drawn["rna"].max()))
RIBO_MAX = float(np.ceil(circ_drawn["ribo"].max() * 2) / 2)
_GAP = 0.012                                       # radians between chromosomes
_scale = (2 * np.pi - _GAP * len(CHROM_LEN)) / CHROM_LEN.sum()
_off = dict(zip(CHR_ORDER, np.concatenate([[0], np.cumsum(CHROM_LEN.to_numpy() * _scale + _GAP)[:-1]])))


def ang(chrom, pos):
    """Angle (radians, maths convention) of a genome position: clockwise from 12 o'clock, chr1 first."""
    return np.pi / 2 - (np.asarray([_off[c] for c in np.atleast_1d(chrom)]) + np.asarray(pos) * _scale)


def draw_circos(ax, fs, lw, label_fs=None, mid=None):
    """A in a square axes (data units: ring radius 1). fs = text size, lw = tick width (pt)."""
    label_fs = label_fs or fs
    ax.set_xlim(-1.1, 1.1)
    ax.set_ylim(-1.1, 1.1)
    ax.set_aspect("equal")
    ax.axis("off")
    for c, n in CHROM_LEN.items():
        t0, t1 = np.degrees(ang(c, 0)[0]), np.degrees(ang(c, n)[0])
        r0, r1 = RINGS["chr"]
        ax.add_patch(Wedge((0, 0), r1, t1, t0, width=r1 - r0, fc=COL_CHR_HI if c == ZOOM_CHROM else COL_CHR, lw=0))
        for k in ("rna", "ribo"):
            ax.add_patch(Wedge((0, 0), RINGS[k][1], t1, t0, width=RINGS[k][1] - RINGS[k][0], fc=COL_RING_BG, lw=0))
        tm = np.radians((t0 + t1) / 2)
        ax.text(1.065 * np.cos(tm), 1.065 * np.sin(tm), c.replace("chr", ""), ha="center", va="center",
                fontsize=fs, color=TXT)
    d = circ_drawn.assign(t=ang(circ_drawn["chrom"], (circ_drawn["start"] + circ_drawn["end"]) / 2))

    def radial(t, r0, r1, color, z=2):
        t = np.asarray(t)
        r0, r1 = np.broadcast_to(r0, t.shape), np.broadcast_to(r1, t.shape)
        segs = np.stack([np.c_[r0 * np.cos(t), r0 * np.sin(t)], np.c_[r1 * np.cos(t), r1 * np.sin(t)]], axis=1)
        ax.add_collection(LineCollection(segs, colors=color, linewidths=lw, zorder=z, capstyle="butt"))

    for k in ("none", "comprehensive", "primary"):             # Primary on top
        radial(d.loc[d["muscle_set"] == k, "t"], *RINGS["orf"], SET_COL[k])
    for key, col, vmax in (("rna", COL_RNA, RNA_MAX), ("ribo", COL_RIBO, RIBO_MAX)):
        v = d[d[key] > 0]
        lo, hi = RINGS[key]
        radial(v["t"], lo, lo + (hi - lo) * np.clip(v[key] / vmax, 0, 1), col)
    m = mpc[mpc["chrom"].isin(CHROM_LEN.index)]
    radial(ang(m["chrom"], (m["start0"] + m["end"]) / 2), *RINGS["pc"], COL_MPC)
    # inner labels "Host-Gene": hosts on one chromosome within GROUP_RAD share one block (lines in genome order)
    # and one leader; blocks are stacked by their anchors' height (no two share a height), each hugging its own
    # side of the inner circle, leaders to the pc ring at the block's mean angle
    P = near_mc[near_mc["chrom"].isin(CHROM_LEN.index)].copy()
    P["t"] = ang(P["chrom"], (P["start"] + P["end"]) / 2)
    P = P.sort_values("t", ascending=False)                   # clockwise from 12 o'clock = genome order
    groups = []
    for _, r in P.iterrows():
        if groups and groups[-1][-1]["chrom"] == r["chrom"] and groups[-1][-1]["t"] - r["t"] < GROUP_RAD:
            groups[-1].append(r)
        else:
            groups.append([r])
    r_lab, r_anchor, y_lim = 0.575, RINGS["pc"][0] - 0.01, 0.45
    line = label_fs / 72 * 1.25 / (ax.get_window_extent().height / ax.figure.dpi / 2.2)   # line height, data units
    t_g = np.array([np.mean([r["t"] for r in g]) for g in groups])
    h_g = np.array([len(g) * line for g in groups])
    o = np.argsort(-np.sin(t_g))                               # top to bottom
    ys = list(np.clip(r_lab * np.sin(t_g[o]), -y_lim, y_lim))
    hs = h_g[o]
    for _ in range(2000):                                       # push apart, keep near the anchors, stay in band
        moved = False
        for i in range(1, len(ys)):
            need = (hs[i - 1] + hs[i]) / 2 + 0.25 * line
            if ys[i - 1] - ys[i] < need - 1e-9:
                dd = (need - (ys[i - 1] - ys[i])) / 2
                ys[i - 1] += dd
                ys[i] -= dd
                moved = True
        ys = [float(np.clip(y, -y_lim + h / 2, y_lim - h / 2)) for y, h in zip(ys, hs)]
        if not moved:
            break
    # x: each block hugs its side of the circle, but starts beyond the leaders of the blocks above it on that
    # side, so no leader crosses a label; leaders run from the block's outer end to the anchor
    placed = {1: [], -1: []}
    for k, y in zip(o, ys):
        g, t = groups[k], t_g[k]
        side = 1 if np.cos(t) > 0 else -1
        y_out = max(abs(y - h_g[k] / 2), abs(y + h_g[k] / 2))  # the block's corner nearest the circle
        x = side * (np.sqrt(max(r_lab ** 2 - y_out ** 2, 0)) - 0.015)
        for (xa, ya), (xb, yb) in placed[side]:             # leaders above on this side
            for yy in (y + h_g[k] / 2, y, y - h_g[k] / 2):
                if min(ya, yb) <= yy <= max(ya, yb) and ya != yb:
                    xl = xa + (xb - xa) * (yy - ya) / (yb - ya)
                    x = min(x, xl - 0.04) if side > 0 else max(x, xl + 0.04)
        anchor = (r_anchor * np.cos(t), r_anchor * np.sin(t))
        ax.text(x, y, "\n".join(f"{r['host']}–{r['partner']}" for r in g), style="italic", ha="right" if side > 0
                else "left", va="center", fontsize=label_fs, color=TXT,
                multialignment="right" if side > 0 else "left", linespacing=1.1)
        start = (x + side * 0.012, y)
        ax.plot([start[0], anchor[0]], [start[1], anchor[1]], color="#8a8a8a", lw=lw, solid_capstyle="butt")
        placed[side].append((start, anchor))
    if mid:
        ax.text(0, 0, mid, ha="center", va="center", fontsize=fs, color=TXT)


def nice_len(w):
    """A round scale-bar length near a quarter of w (bp)."""
    e = 10 ** np.floor(np.log10(w / 4))
    return int(max(m * e for m in (1, 2, 5) if m * e <= w / 4) if w / 4 >= e else e)


def draw_zoom(fig, iax, FW_, FH_, x0, x1, y_bar, y_loc, h_loc, cols, fs, lw, bar_h=0.07):
    """C top: chr11 bar (x0..x1, top y_bar, inches from the top-left), connectors, and one gene-arrow axes per
    locus at (cols[k], y_loc, h_loc). fs text size."""
    lab_w = 0.42 * fs / 6
    bx0 = x0 + lab_w
    top = iax(bx0, y_bar, x1 - bx0, bar_h)
    L11 = CHROM_LEN[ZOOM_CHROM]
    top.set_xlim(0, L11)
    top.set_ylim(0, 1)
    top.axis("off")
    top.add_patch(Rectangle((0, 0.15), L11, 0.7, fc="#d9d9d9", lw=0))
    fig.text((bx0 - 0.05) / FW_, 1 - (y_bar + bar_h / 2) / FH_, ZOOM_CHROM, ha="right", va="center", fontsize=fs,
             color=TXT)
    shown = {h for lc in loci for h in lc["hosts"]}
    for h, r in chr11_hosts.iterrows():
        col = COL_HOST if h in shown else COL_NONE
        top.plot([r["start"]] * 2, [-0.15, 1.15], color=col, lw=lw * 1.6, solid_capstyle="butt", clip_on=False)
        if h not in shown:
            top.text(r["start"], 1.35, h, ha="center", va="bottom", fontsize=fs, style="italic", color=TXT)
    gx = lambda g: bx0 + (x1 - bx0) * g / L11       # noqa: E731
    for lc, (cx0, cx1) in zip(loci, cols):
        yb, yt = 1 - (y_bar + bar_h) / FH_, 1 - (y_loc - 0.13 * fs / 6) / FH_
        fig.add_artist(Polygon([[gx(lc["a"]) / FW_, yb], [gx(lc["b"]) / FW_, yb], [cx1 / FW_, yt], [cx0 / FW_, yt]],
                               closed=True, transform=fig.transFigure, fc="#ececec", lw=0, zorder=-1))
        a, b = lc["a"], lc["b"]
        ax = iax(cx0, y_loc, cx1 - cx0, h_loc)
        ax.set_xlim(a, b)
        ax.set_ylim(-1.7, 1.7)
        ax.axis("off")
        ax.plot([a, b], [0, 0], color="#969696", lw=lw)
        # title: coordinates, scale bar to the right
        sl = nice_len(b - a)
        ax.text(a, 1.75, f"{a / 1e6:.2f}–{b / 1e6:.2f} Mb", ha="left", va="bottom", fontsize=fs, color="#555555")
        ax.plot([b - sl, b], [1.95, 1.95], color=TXT, lw=lw * 1.2, solid_capstyle="butt", clip_on=False)
        ax.text(b - sl - (b - a) * 0.015, 1.95, f"{sl // 1000:g} kb", ha="right", va="center", fontsize=fs,
                color=TXT)
        for _, g in lc["genes"].iterrows():
            name = g["gene_name"]
            c = COL_HOST if name in lc["hosts"] else COL_MPC if g["gene_id"] in set(mpc["gene_id"]) else COL_OTHER
            plus = g["strand"] == "+"
            y = 0.6 if plus else -0.6
            s, e = max(g["start0"], a), min(g["end"], b)
            hl = min((b - a) * 0.02, e - s)
            xs = [s, e - hl, e, e - hl, s] if plus else [e, s + hl, s, s + hl, e]
            ys = [y - 0.25, y - 0.25, y, y + 0.25, y + 0.25]
            if (plus and g["end"] > b) or (not plus and g["start0"] < a):   # runs off the window: no arrowhead
                xs = [s, e, e, s] if plus else [e, s, s, e]
                ys = [y - 0.25, y - 0.25, y + 0.25, y + 0.25]
            ax.add_patch(Polygon(np.c_[xs, ys], closed=True, fc=c, lw=0))
            ax.text((s + e) / 2, y + (0.4 if plus else -0.4), name, ha="center", va="bottom" if plus else "top",
                    fontsize=fs, style="italic", color=TXT)


# in-figure keys: names only, first word capitalized (scales and units are in the legend)
KEY_A = [(COL_CHR_HI, "Chromosome 11"),   # no plain "Chromosome" entry (its grey clashed)
          (COL_PRIM, "Primary in muscle"),
         (COL_COMP, "Comprehensive in muscle"), (COL_NONE, "Called in other tissues"), (COL_RNA, "Muscle bulk RNA"),
         (COL_RIBO, "Muscle Ribo-seq"), (COL_MPC, f"Cluster {MC} protein-coding gene")]


def track_key():
    """smorf_cartoons' track key with each label's first word capitalized (smORF and +1/+2 stay as written)."""
    h, lab = sc.key_items(tissues=["muscle"])
    return h, [x if x.startswith(("smORF", "+")) else x[:1].upper() + x[1:] for x in lab]


# the key line at the bottom (only A's ring key sits beside A): B's gene colours, then C-E's track
# encoding; the strips' colour scale follows it
_th, _tl = track_key()
KEY_BOTTOM = ([(COL_HOST, "smORF host"), (COL_MPC, f"Cluster {MC} protein-coding gene")]
              + ([(COL_OTHER, "Other gene")] if any((~lc["genes"]["gene_name"].isin(lc["hosts"])
                                                     & ~lc["genes"]["gene_id"].isin(mpc["gene_id"])).any()
                                                    for lc in loci) else [])
              + [(matplotlib.colors.to_hex(h_.get_facecolor()), l_) for h_, l_ in zip(_th, _tl)])


def drop_swatch(rib, bx, FW_):
    """Remove draw_panel's tissue swatch from the track gutter (the row is named once, in the left margin)."""
    for ax in rib:
        for pa in list(ax.patches):
            if isinstance(pa, Rectangle) and abs(pa.get_x() - (bx + 0.0864) / FW_) < 1e-6:
                pa.remove()


def track_label(p):
    """C / D row label pieces: host (italic), aa, smORF type, set in muscle."""
    r = orfs.loc[p]
    st = "Primary" if "muscle" in str(spec.at[p, "primary_in"]).split(",") else "Comprehensive"
    return r["host_gene_name"], f"{int(r['aa_length'])} aa", f"{r['smorf_type']}, {st} in muscle"



# ── drawing helpers (inches from the top-left corner) ────────────────────────
# layout: A circos (square) with its ring key beside it, the pair centred; B chr11 bar and loci,
# full width; C-E one example per chr11 host, in genomic order under its locus (title, transcript + quadriceps
# track, bulk RNA strip); the key lines for B-E at the bottom (B's gene colours, C-E's track encoding, strip scale)
A_SIDE = 4.00
LM = 0.44                                          # left margin: the C-E row names
BY = A_SIDE + 0.02                                 # top of B
LOC_Y, LOC_H = BY + 0.48, 0.56                     # B's gene-arrow axes
CY = LOC_Y + LOC_H + 0.07                          # top of C-E
TRACK_H = 0.82                                     # draw_panel box: smORF-zoom note, transcript, track
GUT = 0.30                                         # track gutter (scale label), every column
STRIP_H = 0.10
K_LH, K_SW, K_SEP = 0.16, 0.10, 0.10               # bottom key: line height, swatch width, gap between items
CB_W = 0.6
_mf = plt.figure()                                 # text widths (inches) for the key layouts, before H is known
_mr = _mf.canvas.get_renderer()


def _w(s_, **kw):
    t_ = _mf.text(0, 0, s_, fontsize=T_TXT, **kw)
    return t_.get_window_extent(_mr).width / _mf.dpi


KEYA_W = K_SW + 0.08 + max(_w(lab) for _, lab in KEY_A)
_items = [(c_, lab, K_SW + 0.05 + _w(lab)) for c_, lab in KEY_BOTTOM] + [(None, "Bulk RNA RPKM-Z",
                                                                         _w("Bulk RNA RPKM-Z") + 0.08 + CB_W)]
key_lines, _x = [[]], 0.0
for it in _items:                                  # flow the bottom key into lines of the figure width
    if key_lines[-1] and _x + it[2] > W:
        key_lines.append([])
        _x = 0.0
    key_lines[-1].append(it)
    _x += it[2] + K_SEP
plt.close(_mf)
KEY_Y = CY + 0.14 + TRACK_H + 0.03 + STRIP_H + 0.24   # centre of the first bottom key line
H = KEY_Y + K_LH * (len(key_lines) - 1) + 0.20
fig = plt.figure(figsize=(W, H))
renderer = fig.canvas.get_renderer()


def iax(x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def tag(x, y, letter):
    fig.text(x / W, 1 - y / H, letter, fontsize=T_TAG, fontweight="bold", va="top", ha="left", color=TXT)


def text(x, y, s, size=T_TXT, **kw):
    kw = {"va": "top", "ha": "left", "color": TXT, **kw}
    return fig.text(x / W, 1 - y / H, s, fontsize=size, **kw)


def x1(t):
    return t.get_window_extent(renderer).x1 / fig.dpi


def swatch(x, y, color, w=0.12, h=0.07):
    """A key swatch, left edge x, vertically centred on y."""
    fig.add_artist(Rectangle((x / W, 1 - (y + h / 2) / H), w / W, h / H, transform=fig.transFigure, fc=color, lw=0))


def heat(a, z, xlabels, ylabels, vmax=Z_LIM, rot=45):
    a.pcolormesh(np.clip(z, -vmax, vmax), cmap=HM_CMAP, vmin=-vmax, vmax=vmax,
                 edgecolors="white", linewidth=0.5)
    a.set_xlim(0, z.shape[1])
    a.set_ylim(z.shape[0], 0)
    a.set_xticks(np.arange(z.shape[1]) + 0.5)
    a.set_xticklabels(xlabels, rotation=rot, ha="right" if rot not in (0, 90) else "center",
                      va="top", rotation_mode="anchor" if rot not in (0, 90) else "default", fontsize=T_TXT)
    a.set_yticks(np.arange(z.shape[0]) + 0.5)
    a.set_yticklabels(ylabels, fontsize=T_TXT)
    a.tick_params(length=0, pad=1.5)
    for s in a.spines.values():
        s.set_visible(True)
        s.set_linewidth(LW)
        s.set_color("black")


def hcolorbar(a):
    """Horizontal bulk RNA RPKM-Z colour scale in axes a."""
    a.imshow(np.linspace(-Z_LIM, Z_LIM, 100)[None, :], aspect="auto", cmap=HM_CMAP, vmin=-Z_LIM, vmax=Z_LIM,
             extent=(-Z_LIM, Z_LIM, 0, 1))
    a.set_yticks([])
    a.set_xticks([-2, 0, 2])
    a.tick_params(labelsize=T_TXT, length=2, width=LW, pad=1)
    for s_ in a.spines.values():
        s_.set_linewidth(LW)


# ── A: genome circos; the key column beside it (A's rings, B's genes, C-E's tracks and strips) ─
tag(0.0, 0.0, "A")
AX0 = (W - (A_SIDE + 0.1 + KEYA_W)) / 2             # circos + ring key, centred
draw_circos(iax(AX0, 0.0, A_SIDE, A_SIDE), fs=T_TXT, lw=0.5)
KX, LH = AX0 + A_SIDE + 0.1, 0.165
ky = A_SIDE / 2 - LH * (len(KEY_A) - 1) / 2         # centred on the circle
for c_, lab in KEY_A:
    swatch(KX, ky, c_)
    text(KX + K_SW + 0.08, ky, lab, va="center")
    ky += LH

# ── B: chr11, its loci ───────────────────────────────────────────────────────
tag(0.0, BY, "B")
COLW = (W - LM) / len(zoom_picks)                    # one column per example
col_x = {p: LM + i * COLW for i, p in enumerate(zoom_picks)}
R_M = 0.2 * 0.6                                      # draw_panel's right margin at fs 0.6
cols = [(col_x[lc["picks"][0]] + GUT, col_x[lc["picks"][-1]] + COLW - R_M) for lc in loci]
draw_zoom(fig, iax, W, H, 0.0, W - 0.02, BY + 0.17, LOC_Y, LOC_H, cols, fs=T_TXT, lw=0.5)

# ── C-E: one example per chr11 host, under its locus ─────────────────────────
jobs = sc.load_tracks(TRACKS) if TRACKS.exists() else {}
FONTS = {"end": T_TXT, "tick": T_TXT, "label": T_TXT, "legend": T_TXT, "caption": T_TXT,
         "header": T_TTL, "header_right": T_TXT}
TRACK_KW = dict(ink=TXT, muted=TXT, fs=0.6, fonts=FONTS, t_row="fill", true_row=False, header=False,
                tissues=["muscle"], legend=False, caption=False, min_share=0.5, scale_smorf=True, zero_tick=False)
for letter, p in zip("CDEFGH", zoom_picks):
    x0 = col_x[p]
    tag(x0, CY, letter)
    host, aa, _ = track_label(p)
    t_ = text(x0 + 0.17, CY + 0.005, host, T_TTL, style="italic")
    text(x1(t_) + 0.04, CY + 0.005, aa, T_TTL)
    if p not in jobs:
        text(x0 + COLW / 2, CY + 0.5, "run code/analysis/smorf_cartoons.py --save-job", ha="center")
        continue
    j = jobs[p]
    rib = sc.draw_panel(fig, (x0, H - (CY + 0.14) - TRACK_H, COLW, TRACK_H), j["r"], j["host"], j["blocks"],
                        j["segs"], j["counts"], labels={"muscle": ""}, gutter=GUT, **TRACK_KW)
    drop_swatch(rib, x0, W)
    _p = rib[0].get_position()                       # the track axis: the strip spans exactly the same x
    x_l, x_r = _p.x0 * W, _p.x1 * W
    track_mid = (1 - (_p.y0 + _p.y1) / 2) * H
    sy = CY + 0.14 + TRACK_H + 0.03
    ar = iax(x_l, sy, x_r - x_l, STRIP_H)
    heat(ar, row_z(spec.loc[[p], MUSCLE_COLS].to_numpy()), MUSCLE_SHORT, [""], rot=0)
    ar.set_yticks([])
# row names, once, in the left margin
if jobs:
    text(0.0, track_mid, "Ribo-seq", va="center")
    text(0.0, sy + STRIP_H / 2, "Bulk RNA", va="center")

# ── bottom key: B's gene colours, C-E's track encoding, the strips' colour scale ─
for i, line in enumerate(key_lines):
    y_, x_ = KEY_Y + i * K_LH, 0.0
    for c_, lab, w_ in line:
        if c_ is None:                                 # the colour scale
            text(x_, y_, lab, va="center")
            hcolorbar(iax(x_ + w_ - CB_W, y_ - 0.035, CB_W, 0.07))
        else:
            swatch(x_, y_, c_)
            text(x_ + K_SW + 0.05, y_, lab, va="center")
        x_ += w_ + K_SEP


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
    for lc_ in fig.findobj(LineCollection):
        lws = [w_ for w_ in np.atleast_1d(lc_.get_linewidth()) if 0 < w_ < 0.5 - 1e-6]
        if lws:
            bad.append(f"line collection {min(lws):.2f} pt")
    for pa in fig.findobj(matplotlib.patches.Patch):
        ec = pa.get_edgecolor()
        if pa.get_visible() and ec[3] > 0 and 0 < pa.get_linewidth() < 0.5 - 1e-6:
            bad.append(f"stroke {pa.get_linewidth():.2f} pt on {type(pa).__name__}")
    for b in sorted(set(bad)):
        print("CELL:", b)
    print(f"cell_check: {len(set(bad))} problem(s); height {H:.2f} in = {H * 2.54:.1f} cm")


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


# ---- figure3_statistics.md ----------------------------------------------------------
def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def kb(d):
    return "overlap" if d == 0 else f"{d / 1000:.1f} kb"


set_n = circ["muscle_set"].value_counts()
L = ["# Figure 3 statistics", "",
     f"_Generated by code/figures/figure3.py on {pd.Timestamp.now():%Y-%m-%d %H:%M}._", "",
     f"Clusters are Figure 2B's (code/figures/figure2.py, k = {K}); the Muscle cluster is the Muscle "
     f"champion, cluster {MC} (Figure 2E).", "",
     "## Panel A: genome circos", "",
     f"lncRNA smORFs of cluster {MC}: {len(circ)} ({circ['host'].nunique()} host genes; "
     f"{len(circ) - len(circ_drawn)} off chr1-19/X, not drawn). Muscle set: Primary {set_n.get('primary', 0)}, "
     f"Comprehensive (not Primary) {set_n.get('comprehensive', 0)}, called in other tissues {set_n.get('none', 0)} "
     f"(no caller support in muscle Ribo-seq; Comprehensive in: "
     f"{', '.join(f'{k} {v}' for k, v in other_ds.items())}; in none: {n_none_nocall}).", "",
     f"Rings: muscle bulk RNA log2RPKM (pooled Muscle, as Figure 2), bars scaled 0-{RNA_MAX:g}; muscle Ribo-seq own "
     f"density, log10(density + 1), bars scaled 0-{RIBO_MAX:g} ({int((circ_drawn['density'] > 0).sum())} of "
     f"{len(circ_drawn)} smORFs > 0); cluster {MC} protein-coding genes: {n_mpc} rows, {n_mpc_mapped} placed by "
     "unversioned Ensembl gene_id in genome_genes.tsv.", "",
     f"Proximity: a host is near when any of its smORFs lies within {NEAR_BP // 1000} kb of the body of a cluster "
     f"{MC} protein-coding gene (gap between smORF and gene coordinates; 0 = overlap). Comparison: lncRNA smORF "
     f"hosts of the other {K - 1} clusters ({n_host_shared} hosts with smORFs in both cluster {MC} and another "
     f"cluster counted only with cluster {MC}).", "",
     md_table(["Hosts", "Near", "Not near", "Share"],
              [[f"cluster {MC}", fisher_tab[0][0], fisher_tab[0][1], f"{fisher_tab[0][0] / len(hosts_mc):.1%}"],
               ["other clusters", fisher_tab[1][0], fisher_tab[1][1], f"{fisher_tab[1][0] / len(hosts_oth):.1%}"]]), "",
     f"Two-sided Fisher exact test: odds ratio {fisher_or:.2f}, P = {fisher_p:.2g}.", "",
     f"Cluster {MC} hosts near a cluster {MC} protein-coding gene (A's inner labels):", "",
     md_table(["Host", "Gene", "Distance", "smORF", "Coordinates", "Muscle set"],
              [[r["host"], r["partner"], kb(r["dist"]), p, coord(p), r["muscle_set"]]
               for p, r in near_mc.sort_values("dist").iterrows()]), "",
     "Other-cluster hosts near a cluster {} protein-coding gene:".format(MC), "",
     md_table(["Host", "Cluster", "Gene", "Distance"],
              [[r["host"], int(r["tau_cluster"]), r["partner"], kb(r["dist"])]
               for _, r in near_oth.sort_values("dist").iterrows()]), "",
     "## Panel B: chr11 loci", "",
     f"{ZOOM_CHROM} hosts of cluster {MC} lncRNA smORFs (bar in B; blue = has an example in C-E, grey = none):", "",
     md_table(["Host", "First smORF start", "Max muscle density", "Example (C-E)"],
              [[h, f"{int(r['start']) + 1:,}", f"{r['density']:.1f}",
                "yes" if any(h in lc["hosts"] for lc in loci) else "no"] for h, r in chr11_hosts.iterrows()]), "",
     f"Loci: host gene plus its cluster {MC} protein-coding partner (<= {NEAR_BP // 1000} kb), or with none the "
     f"protein-coding genes it overlaps; hosts within {LOCUS_MERGE // 1000} kb merged; padded "
     f"{LOCUS_PAD:.0%} each side. Genes drawn: hosts, cluster {MC} protein-coding genes in the window and "
     "protein-coding genes a host overlaps (other genes in the window are not drawn).", "",
     md_table(["Locus", "Window (1-based)", "Hosts", "Genes drawn"],
              [[i + 1, f"{ZOOM_CHROM}:{lc['a'] + 1:,}-{lc['b']:,}", ", ".join(lc["hosts"]),
                ", ".join(lc["genes"]["gene_name"])]for i, lc in enumerate(loci)]), "",
     "## Panels C-E: chr11 examples", "",
     f"Pool: lncRNA smORFs of the muscle clusters (centroid Muscle z >= {MUSCLE_Z:g}: "
     f"{', '.join(map(str, muscle_clusters))}) that are Primary in muscle: {cart_pool}; with muscle the "
     f"highest-density Ribo-seq run and an ATG start: {cart_eligible}. Per host the highest muscle density; every "
     f"such host on {ZOOM_CHROM} except {', '.join(sorted(ZOOM_EXCLUDE))} (weak track) "
     f"({len(zoom_picks)}), in genomic order (C-E, left to right, each under its locus "
     "in B). Track: quadriceps P-sites per nt per million CDS P-sites, y max = 95th percentile of the smORF's "
     f"non-zero nt (taller bars clipped). Strip: bulk RNA row z of log2(RPKM + 1) over the {len(MUSCLES)} skeletal "
     f"muscles, one colour scale (clipped at +/-{Z_LIM:g}); "
     f"{', '.join(f'{a} {m}' for a, m in zip(MUSCLE_SHORT, MUSCLES))}.", "",
     md_table(["Panel", "smORF", "Host", "Coordinates", "aa", "Set in muscle", "Muscle density"]
              + [f"z {m}" for m in MUSCLE_SHORT],
              [[l, p, cd.at[p, "host"], coord(p), int(orfs.at[p, "aa_length"]), track_label(p)[2].split(", ")[1],
                f"{cd.at[p, 'density_muscle']:.1f}"] + [f"{v:.2f}" for v in row_z(spec.loc[[p], MUSCLE_COLS].to_numpy())[0]]
               for l, p in zip("CDEFGH", zoom_picks)]), "",
     f"Not drawn, kept in the picks file (figureS2.py reads it): {', '.join(q + ' (' + cd.at[q, 'host'] + ')' for q in example_pick)}.", "",
     "## Tables", "",
     md_table(["File", "Rows", "Contents"], [
         ["figure3/data/panelA_lncRNA_hosts.tsv", len(hosts_mc), "A: hosts, nearest cluster pc gene, distance"],
         ["figure3/data/figure3_cartoon_picks.tsv", len(zoom_picks) + len(example_pick),
          "C-E smORFs + the undrawn example (code/analysis/smorf_cartoons.py --save-job)"]]), ""]
(FIGDIR / "figure3_statistics.md").write_text("\n".join(L) + "\n")
print(f"wrote {FIGDIR / 'figure3_statistics.md'}")
