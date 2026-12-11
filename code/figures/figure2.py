#!/usr/bin/env python3
"""Figure 2: tissue-specific (tau > 0.9) bulk RNA-seq clusters and their smORFs' Ribo-seq.

Port of the original submission's Figure 2 script to the revision's data.
  A  how the figure was made
  B  k-means of row-z-scored log2RPKM over 14 tissues, every tau > 0.9 counts row (GENCODE genes
     and Unreviewed Comprehensive smORFs) except the iWAT carryover rows (inguinal lymph node,
     female mammary gland; code/analysis/tau_carryover_check.py); rows are the cluster centroids (as
     pheatmap kmeans_k), ordered by complete-linkage hclust. k = the WSS elbow (kneedle) over
     k = 2-28 (two per tissue), not set by hand; Figure S5
  C  known markers of B's clusters: the top 2 protein-coding GENCODE genes of each by expression
     in its highest tissue, row z over the 14 tissues (validates B)
  D-J  one panel per champion (Heart, Muscle, Liver, Brain = cortex + cerebellum + hypothalamus, Kidney,
     Lung, Adipose = BAT + eWAT + iWAT): the cluster most specific to it (greedy, fold = mean of its tissues /
     (max other + 0.01), each cluster once); above, its rows by class; below, its top-10 smORFs' Ribo-seq
     density over the 9 Ribo-seq datasets, row-z-scored log2(density + 1); ranked by own-dataset density minus
     the best other (OWN_RIBO). Drawn as
     small multiples (smORFs as columns): D-E beside C (drawn at B's cell size), F-J in the row below.
The muscle lncRNA panels (old D-G) are Figure 3 (code/figures/figure3.py, which runs this script's
analysis section (everything above the drawing-helpers header), so its clusters are these).

Inputs (batch jobs; rerun them first after a recount or a combine_results.py):
  results/figures/figure2/data/tau_scores.tsv       code/analysis/tau.py
  results/figures/figure2/data/carryover/iwat_lymph.tsv  code/analysis/tau_carryover_check.py (after tau)
  results/figures/figure2/data/ribo_density.tsv     code/analysis/ribo_density.py
  results/catalog/orfs.csv        coordinates, ucsc, aa_seq

    python code/figures/figure2.py        (from the project root)

Writes results/figures/figure2/figure2.{pdf,tif,png}, results/figures/figure2/figure2_statistics.md,
results/figures/figure2/data/figure2_tau_clusters.tsv and kmeans_elbow.tsv (supplementary table; cached,
recomputed when the clustered matrix changes), and Figure S5 (the elbow) as results/figures/figureS5/figureS5.{pdf,tif,png}.
Drawn at print size for Cell (17.4 cm wide, <= 20 cm), Arial embedded, text 6-8 pt (checked).
"""
import hashlib
import os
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
from matplotlib.patches import Patch
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage
from scipy.cluster.vq import kmeans2

ROOT = rp.ROOT
FIGDIR = rp.fig_dir("figure2")
DATA = rp.fig_data("figure2")
OUT = FIGDIR / "figure2"

# Arial (code/analysis/fonts/, see ARIAL_SOURCE.txt), embedded as TrueType
for ttf in (rp.SCRIPTS / "fonts").glob("Arial*.ttf"):
    fm.fontManager.addfont(str(ttf))
# mathtext in Arial, so a label can mix an italic gene name with upright text (D-J column labels)
plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
                     "mathtext.bf": "Arial:bold"})
sys.path.insert(0, str(rp.TYPOGRAPHY))
import cell_typography as ct  # noqa: E402
sys.path.insert(0, str(rp.SCRIPTS))
import smorf_cartoons as sc  # noqa: E402  (Figure 3's track panels, when it runs this section)

# vertical layout (inches), four rows: A across the full width, then B | C at equal
# width (both heatmaps keep the same cell size, so their 14 tissue columns line up), then the seven
# champion small multiples 4 + 3 over rows 3 and 4.
BAR_RH, MRH = 0.068, 0.076                       # champion class-bar row, heatmap row (9 Ribo-seq datasets)
TOP_H = 1.02                                      # A row: the schematic, now laid out across the page
W = ct.PRINT_MM["full"] / 25.4                    # canvas = print (R = 1); H is set in the drawing section
SZ = ct.cell_sizes(canvas_width=W, print_layout="full")
T_TAG, T_TTL, T_TXT = SZ.tag, 7.0, 6.0
LW = 0.6
TXT = "#000000"

# ── analysis settings (the original's, where they still apply) ───────────────
TAU_MIN = 0.9
K_SEEDS = (41, 1, 7)     # elbow scan seeds (k = the first one's knee; the others are a check)
N_MARK = 1               # C: known markers per cluster (1 per cluster: C's 9 rows match B's)
CARRYOVER = DATA / "carryover" / "iwat_lymph.tsv"
CARRY_OUT = ["lymph node", "lymph node + mammary", "mammary"]   # carryover calls left out of B
SEED = 41
N_RESTARTS = 20
TOP_N = 10
MIN_DENSITY = 1.0        # Ribo-seq density floor in some tissue (old: CPM/kb > 1)

# bulk RNA tissues (code/analysis/tau.py codes -> display)
RNA = [("Cortex", "Cortex"), ("Cerebel", "Cerebellum"), ("Hypothal", "Hypothalamus"),
       ("Pituitary", "Pituitary"), ("Adrenal", "Adrenal"), ("Heart", "Heart"), ("Lung", "Lung"),
       ("Liver", "Liver"), ("Kidney", "Kidney"), ("BrownAdip", "BAT"), ("epididWAT", "eWAT"),
       ("inguinWAT", "iWAT"), ("Muscle", "Muscle"), ("Tendon", "Tendon")]
RNA_COLS = [f"log2RPKM_{c}" for c, _ in RNA]   # mean CPM per CDS kb (tau.py)
RNA_LAB = dict(RNA) | {"Adipose": "Adipose", "Brain": "Brain"}
N_TIS = len(RNA)
K_RANGE = range(2, 2 * N_TIS + 1)   # elbow scan: up to two clusters per tissue
# Ribo-seq runs (code/analysis/smorf_cartoons.py TISSUES order)
RIBO = [("heart", "Heart"), ("muscle", "Muscle"), ("liver", "Liver"), ("brain", "Brain"),
        ("kidney", "Kidney"), ("lung", "Lung"), ("bat", "BAT"), ("beige", "Beige"), ("wat", "WAT")]
RIBO_COLS = [f"density_{t}" for t, _ in RIBO]
# champions in greedy order, each with the tissues it is scored on (one per Ribo-seq tissue group),
# and their panels
CHAMPIONS = {"Muscle": ["Muscle"], "Heart": ["Heart"], "Adipose": ["BrownAdip", "epididWAT", "inguinWAT"],
             "Brain": ["Cortex", "Cerebel", "Hypothal"], "Liver": ["Liver"], "Kidney": ["Kidney"], "Lung": ["Lung"]}
# champion panels D-J, drawn as small multiples
PANELS = [("D", "Heart"), ("E", "Muscle"), ("F", "Liver"), ("G", "Brain"), ("H", "Kidney"), ("I", "Lung"),
          ("J", "Adipose")]
# each champion's own Ribo-seq runs: D-J rank smORFs by own-run density minus the best other run,
# so a panel only shows smORFs whose top Ribo tissue is its own (the old any-tissue
# gap put heart-top smORFs in 6 of H's 10 rows)
OWN_RIBO = {"Liver": ["liver"], "Adipose": ["bat", "beige", "wat"], "Brain": ["brain"], "Heart": ["heart"],
            "Muscle": ["muscle"], "Kidney": ["kidney"], "Lung": ["lung"]}

# blue -> white -> red (the original's gradient; no green)
HM_CMAP = LinearSegmentedColormap.from_list("bwr_cell", ["#4575b4", "white", "#d73027"])
Z_LIM = 2.5
COL_SMORF = ct.UNREVIEWED_COLOR
COL_GENE = "#a3a29c"


# ── smORF classes (supplemental table) ─────────
def consolidate_smorf(stype):
    if stype == "annotated_CDS":
        return "Reviewed"
    if stype == "TrEMBL":
        return "TrEMBL"
    if stype in ("N-Iso", "C-Iso", "NC-Iso", "Ins-Iso", "Del-Iso"):
        return stype
    if stype in ("uORF", "uaORF", "uaoORF", "uoORF"):
        return "Upstream ORF"
    if stype in ("dORF", "daORF", "daoORF", "doORF"):
        return "Downstream ORF"
    return {"iORF": "Internal ORF", "lncRNA": "lncRNA", "psORF": "psORF", "intergenic": "Intergenic",
            "eORF": "Other altORF", "udORF": "Other altORF", "aORF": "Other altORF",
            "riORF": "Other altORF", "UA": "Intronic",   # UA: in an Ensembl intron of a coding gene
            "not_annotated_scaffold": "Unannotated"}.get(stype, "Unannotated")


def row_z(m):
    m = np.asarray(m, float)
    sd = m.std(axis=1, ddof=1, keepdims=True)
    z = (m - m.mean(axis=1, keepdims=True)) / np.where(sd > 0, sd, np.nan)
    return np.nan_to_num(z)


def hclust_order(z):
    if len(z) < 3:
        return np.arange(len(z))
    return leaves_list(linkage(z, method="complete", metric="euclidean"))


def kmeans(z, k, seed, restarts):
    """Best of `restarts` k-means++ runs (lowest within-cluster SS, no empty cluster)."""
    rng = np.random.default_rng(seed)
    best = None
    for _ in range(restarts):
        cen, lab = kmeans2(z, k, minit="++", iter=100, seed=rng)
        if len(np.unique(lab)) < k:
            continue
        ss = ((z - cen[lab]) ** 2).sum()
        if best is None or ss < best[0]:
            best = (ss, cen, lab)
    if best is None:
        raise SystemExit("k-means left a cluster empty in every restart")
    return best


# ── load ─────────────────────────────────────────────────────────────────────
tau = pd.read_csv(DATA / "tau_scores.tsv", sep="\t", index_col="gene_id",
                  dtype={"gene_name": str, "host_gene": str, "smorf_type": str, "blastoff_class": str,
                         "comprehensive_in": str, "primary_in": str})
dens = pd.read_csv(DATA / "ribo_density.tsv", sep="\t", index_col="pan_id")
# density_<run> = the smORF's OWN signal (unique-read, in-frame P-sites on sequence no annotated CDS reads in
# its frame). No own sequence (e.g. exact TrEMBL matches) -> no own signal -> 0.
_dc = [c for c in dens.columns if c.startswith("density_") and not c.startswith("density_all_")]
dens[_dc] = dens[_dc].fillna(0.0)
orfs = pd.read_csv(rp.CATALOG / "orfs.csv",
                   usecols=["pan_id", "orf_set", "ucsc", "chrom", "start", "end", "strand",
                            "host_gene_name", "smorf_type", "general_smorf_type", "isoform_group",
                            "aa_length", "aa_seq"])
orfs = orfs[orfs["pan_id"].isin(tau.index)]
orfs = (orfs.assign(_p=orfs["orf_set"] != "primary").sort_values(["pan_id", "_p"])
        .drop_duplicates("pan_id").set_index("pan_id"))

# Reviewed smORFs (annotated_CDS = sp_identical, <= 150 aa, Comprehensive in some tissue) were
# counted only as their GENCODE gene: mark that gene Reviewed. Match on any of the smORF's
# Ensembl gene_ids across tissues, else on host/UniProt gene name.
rv = pd.read_csv(rp.CATALOG / "orfs.csv",
                 usecols=["pan_id", "gene_id", "host_gene_name", "blastoff_gene", "smorf_type", "is_smorf",
                          "orf_set"], dtype={"is_smorf": str})
rv = rv[(rv["smorf_type"] == "annotated_CDS") & (rv["is_smorf"] == "True") & (rv["orf_set"] != "excluded")]
gen = tau[tau["gene_type"] != "smORF"]
by_base = dict(zip(gen.index.str.split(".").str[0], gen.index))
by_name = gen.reset_index().drop_duplicates("gene_name").set_index("gene_name")["gene_id"]
reviewed_gene, n_rev_unmapped = {}, 0
for pan, d in rv.groupby("pan_id"):
    hit = sorted({by_base[g] for g in d["gene_id"].dropna() if g in by_base})
    if not hit:
        hit = sorted({by_name[n] for n in set(d["host_gene_name"].dropna()) | set(d["blastoff_gene"].dropna())
                      if n in by_name.index})
    if not hit:
        n_rev_unmapped += 1
    for g in hit:
        reviewed_gene.setdefault(g, []).append(pan)
n_rev_smorfs = rv["pan_id"].nunique()
print(f"Reviewed smORFs: {n_rev_smorfs:,} -> {len(reviewed_gene):,} GENCODE genes ({n_rev_unmapped} unmapped)")

n_rows = len(tau)
n_floor = int(tau["low_expr"].sum())
spec = tau[tau["Tau"] > TAU_MIN].copy()
n_spec_all, n_spec_all_smorf = len(spec), int((spec["gene_type"] == "smORF").sum())
# iWAT carryover: rows whose iWAT signal is the inguinal lymph node or (female) mammary gland
carry = pd.read_csv(CARRYOVER, sep="\t", index_col="gene_id", usecols=["gene_id", "kind", "call"])
carry = carry[carry["call"].isin(CARRY_OUT)]
if not carry.index.isin(spec.index).all():
    raise SystemExit(f"{CARRYOVER} is stale (rows not tau > {TAU_MIN}); rerun code/analysis/tau_carryover_check.py")
spec = spec.drop(carry.index)
print(f"iWAT carryover removed: {len(carry):,} rows ({(carry['kind'] == 'smORF').sum()} smORF)")
spec["is_smorf"] = spec["gene_type"] == "smORF"                 # Unreviewed smORF rows
spec["is_reviewed"] = spec.index.isin(list(reviewed_gene))      # gene encoding a Reviewed smORF
gene_class = np.where(spec["is_reviewed"], "Reviewed", "GENCODE gene")
spec["row_class"] = np.where(spec["is_smorf"], spec["smorf_type"].map(consolidate_smorf), gene_class)
# bars: Figure 1E's architecture groups (general_smorf_type), Reviewed, then the other genes
spec["bar_class"] = np.where(spec["is_smorf"], orfs["general_smorf_type"].reindex(spec.index), gene_class)
BAR_ORDER = ["Reviewed", "Upstream", "Downstream", "Internal", "Isoform", "Non-coding", "TrEMBL", "GENCODE gene"]
print(f"tau > {TAU_MIN}: {len(spec):,} rows ({spec['is_smorf'].sum():,} smORF)")

# ── k: WSS elbow over K_RANGE, kneedle (the k farthest below the chord), per seed. Cached on the matrix.
Z = row_z(spec[RNA_COLS].to_numpy())
tss = ((Z - Z.mean(axis=0)) ** 2).sum()
ELBOW = DATA / "kmeans_elbow.tsv"
key = hashlib.sha1(Z.tobytes() + repr((list(K_RANGE), K_SEEDS, N_RESTARTS)).encode()).hexdigest()[:16]
if ELBOW.exists() and ELBOW.read_text().startswith(f"# {key}\n"):
    elbow = pd.read_csv(ELBOW, sep="\t", comment="#", index_col="k")
else:
    rows_ = []
    for k in K_RANGE:
        res = {s: kmeans(Z, k, s, N_RESTARTS)[0] for s in K_SEEDS}
        rows_.append({"k": k, **{f"wss_seed{s}": w for s, w in res.items()},
                      **{f"r2_seed{s}": 1 - w / tss for s, w in res.items()}})
    elbow = pd.DataFrame(rows_).set_index("k")
    with open(ELBOW, "w") as fh:
        fh.write(f"# {key}\n")
        elbow.to_csv(fh, sep="\t", float_format="%.6g")


def kneedle(w):
    x = (w.index - w.index[0]) / (w.index[-1] - w.index[0])
    y = (w - w.iloc[-1]) / (w.iloc[0] - w.iloc[-1])
    return int(w.index[np.argmax((1 - x) - y.to_numpy())])


wss = elbow[f"wss_seed{SEED}"]
knees = {s: kneedle(elbow[f"wss_seed{s}"]) for s in K_SEEDS}
K = knees[SEED]
knee_by_max = {hi: kneedle(wss.loc[:hi]) for hi in (16, 20, 24, K_RANGE.stop - 1)}   # reported only
print(f"elbow (kneedle, k {K_RANGE.start}-{K_RANGE.stop - 1}): k = {K}; per seed {knees}; "
      f"by scan max {knee_by_max}; R^2 {1 - wss[K] / tss:.3f}")
if len(set(knees.values())) > 1:
    print(f"WARNING: the knee differs between seeds {knees}")

# ── B: k-means of tau > 0.9 rows ────────────────────────────────────────────
# Frozen (fixed before the paper was written): cluster membership, numbering and the
# dendrogram never change on a rerun. A near-tie in the centroid hclust once swapped two pairs of
# numbers after two rows dropped out (memberships identical). With the frozen files present, every row
# keeps its frozen cluster; a row not in them goes to the nearest frozen centroid (reported); centroids
# are the member means (= k-means centroids at convergence). Refit only on purpose:
#   FIGURE2_REFIT_CLUSTERS=1 python code/figures/figure2.py   (rewrites both files)
# k rule: the elbow's k, raised until every champion's greedy cluster peaks in one of its
# own tissues. On the 9-dataset tau the knee is 8, where adipose has no cluster (the Adipose champion
# lands on adrenal); k = 9 separates eWAT. Applied only on a refit.
K_MAX_RAISE = 4


def assign_champions(lab_):
    means_ = spec.assign(_c=lab_).groupby("_c")[RNA_COLS].mean()
    champ_, used_, bad_ = {}, set(), {}
    for tis, tcols in CHAMPIONS.items():
        col = [f"log2RPKM_{t}" for t in tcols]
        others = [c for c in RNA_COLS if c not in col]
        cand = means_.drop(index=list(used_))
        fold = cand[col].mean(axis=1) / (cand[others].max(axis=1) + 0.01)
        champ_[tis] = int(fold.idxmax())
        used_.add(champ_[tis])
        peak = means_.loc[champ_[tis]].idxmax()
        if peak not in col:
            bad_[tis] = peak
    return champ_, bad_, means_


FROZEN = DATA / "figure2_clusters_frozen.tsv"
FROZEN_LINK = DATA / "figure2_clusters_frozen_linkage.tsv"
K_FIT = K                                       # the elbow's k on the current data (S5)
if FROZEN.exists() and FROZEN_LINK.exists() and os.environ.get("FIGURE2_REFIT_CLUSTERS") != "1":
    fz = pd.read_csv(FROZEN, sep="\t", comment="#", index_col="gene_id")["tau_cluster"].astype(int)
    K = int(fz.max())
    lab = fz.reindex(spec.index).to_numpy(dtype=float)
    new = np.isnan(lab)
    cen = np.vstack([Z[lab == i + 1].mean(axis=0) for i in range(K)])
    if new.any():
        lab[new] = ((Z[new][:, None, :] - cen[None]) ** 2).sum(axis=-1).argmin(axis=1) + 1
    spec["tau_cluster"] = lab.astype(int)
    cen = np.vstack([Z[spec["tau_cluster"].to_numpy() == i + 1].mean(axis=0) for i in range(K)])
    Zlink = np.loadtxt(FROZEN_LINK, ndmin=2) if K > 2 else None
    n_gone = int((~fz.index.isin(spec.index)).sum())
    CLUSTER_NOTE = (f"Clusters frozen ({FROZEN.name}): {len(spec) - int(new.sum()):,} rows keep their cluster, "
                    f"{int(new.sum())} new rows assigned to the nearest frozen centroid, {n_gone} frozen rows "
                    "no longer tau > 0.9 (dropped).")
    if K_FIT != K:
        print(f"note: the elbow gives k = {K_FIT}; the frozen clustering has k = {K} (k rule, see above)")
else:
    for K in range(K_FIT, K_FIT + K_MAX_RAISE + 1):
        ss, cen, lab = kmeans(Z, K, SEED, N_RESTARTS)
        _, bad, _ = assign_champions(lab)
        if not bad:
            break
        print(f"k = {K}: champion cluster(s) peak outside their tissues {bad}; raising k")
    else:
        sys.exit(f"no k in {K_FIT}-{K} gives every champion its own tissue's cluster")
    order = hclust_order(cen)                   # display order, top to bottom
    renum = {int(old): i + 1 for i, old in enumerate(order)}
    spec["tau_cluster"] = [renum[int(x)] for x in lab]
    cen = cen[order]
    Zlink = linkage(cen, method="complete", metric="euclidean") if K > 2 else None
    with open(FROZEN, "w") as fh:
        fh.write(f"# figure2.py k-means, k = {K} (elbow {K_FIT}; k rule: champions peak in own tissues), seed {SEED}, written {pd.Timestamp.now():%Y-%m-%d %H:%M}; "
                 "frozen: rerun with FIGURE2_REFIT_CLUSTERS=1 to change\n")
        spec[["tau_cluster"]].rename_axis("gene_id").to_csv(fh, sep="\t")
    if Zlink is not None:
        np.savetxt(FROZEN_LINK, Zlink, fmt="%.10g", delimiter="\t")
    CLUSTER_NOTE = f"Clusters fitted now and frozen to {FROZEN.name}."
print(CLUSTER_NOTE)
sizes = spec["tau_cluster"].value_counts().sort_index()
smorf_share = (spec["is_smorf"] | spec["is_reviewed"]).groupby(spec["tau_cluster"]).mean()

# champions: greedy, on raw log2RPKM cluster means
champ, bad, means = assign_champions(spec["tau_cluster"].to_numpy())
for tis, peak in bad.items():
    print(f"WARNING: champion {tis} = cluster {champ[tis]} peaks in {peak}, not {', '.join(CHAMPIONS[tis])}")
print("champion clusters:", champ)

# ── C: known markers per cluster: protein-coding GENCODE genes (not Gm/Rik/Ensembl-named), the top
# N_MARK by mean log2RPKM in the cluster's highest tissue (all have tau > 0.9, so all are specific)
known = spec[(spec["gene_type"] == "protein_coding")
             & ~spec["gene_name"].fillna("ENSMUSG").str.match(r"^(Gm\d+|.*Rik\d*|ENSMUSG.*)$")]
markers = []
for c in sizes.index:
    pk = means.loc[c].idxmax()
    d = (known[known["tau_cluster"] == c].sort_values(pk, ascending=False)
         .drop_duplicates("gene_name").head(N_MARK))
    markers += [{"cluster": c, "gene_id": g, "gene": d.at[g, "gene_name"],
                 "peak": RNA_LAB[pk.replace("log2RPKM_", "")], "log2RPKM_peak": d.at[g, pk]} for g in d.index]
markers = pd.DataFrame(markers)
print("C markers:", "; ".join(f"{c}: {', '.join(g['gene'])}" for c, g in markers.groupby("cluster")))

# ── D-J: top smORFs per champion cluster by Ribo-seq density ─────────────────
def coord(p):
    r = orfs.loc[p]
    return f"{r['chrom']}:{int(r['start']) + 1}-{int(r['end'])}"


# display names for Annotator types: UA = no Ensembl exon/UTR/CDS overlap, inside a gene
# (all 416 UA ORFs lie in Ensembl introns, 414 of them in protein-coding genes, on assembled novel exons)
TYPE_DISPLAY = {"UA": "intronic"}


def col_label(p):
    """D-J column label: italic host gene and the smORF type, e.g. Myhas (lncRNA);
    no host (intergenic) -> the coordinate and the type."""
    r = orfs.loc[p]
    host, typ = r["host_gene_name"], TYPE_DISPLAY.get(r["smorf_type"], r["smorf_type"])
    if isinstance(host, str) and host:
        return rf"$\mathit{{{host}}}$ ({typ})"
    return f"{coord(p)} ({typ})"


MIN_AA = 10      # same as the Figure 4/S6 examples; a 2-aa Mib1 ORF was a muscle column
pool_n, picks = {}, {}
for tis, cid in champ.items():
    p = spec[(spec["tau_cluster"] == cid) & spec["is_smorf"]].index
    d = dens.reindex(p)[RIBO_COLS]
    atg = orfs.reindex(p)["aa_seq"].fillna("").str.startswith("M")
    # no TrEMBL: mostly pieces of an annotated protein, so their Ribo-seq is the host's
    not_tr = spec.loc[p, "smorf_type"].ne("TrEMBL")
    long_ = orfs.reindex(p)["aa_seq"].fillna("").str.len() >= MIN_AA
    ok = d.index[(d.max(axis=1) >= MIN_DENSITY) & atg.to_numpy() & not_tr.to_numpy() & long_.to_numpy()]
    d = d.loc[ok]
    own = [f"density_{t}" for t in OWN_RIBO[tis]]
    rank = pd.DataFrame({"gap": d[own].max(axis=1) - d.drop(columns=own).max(axis=1),
                         "tot": d.sum(axis=1)}, index=d.index)
    rank = rank[rank["gap"] > 0]                                  # own run is the top Ribo tissue
    rank["iso"] = orfs["isoform_group"].reindex(rank.index)       # one per shared stop
    top = (rank.sort_values(["gap", "tot"], ascending=False).drop_duplicates("iso")
           .head(TOP_N).index)
    if len(top) < TOP_N:
        print(f"  WARNING: {tis}: only {len(top)} smORFs have their top Ribo-seq density in {OWN_RIBO[tis]}")
    pool_n[tis] = {"smorfs": len(p), "eligible": len(ok), "own_top": len(rank)}
    picks[tis] = top

# (the muscle lncRNA heatmap and cartoons, old panels D-G, are Figure 3: code/figures/figure3.py)

# ── tables ───────────────────────────────────────────────────────────────────
DATA.mkdir(exist_ok=True)
# D-J each show one representative Ribo-seq track. The top TRACK_SHORT_N of a
# panel's heatmap smORFs are rendered by code/analysis/smorf_cartoons.py --save-job; the pick is then the
# best-ranked one whose track actually reads well (figure4/figure5's rule: at least MIN_COV of its
# in-frame codons covered and MIN_INFRAME of its P-sites in frame). Until the pickle exists the
# strip draws a placeholder and the label falls back to the top-ranked smORF.
TRACK_SHORT_N = 4        # all 10 rendered ~40 tracks that no panel ever used
(DATA / "figure2_track_shortlist.tsv").write_text(
    "\n".join(f"{tis}\t{p}" for tis in champ for p in picks[tis][:TRACK_SHORT_N]) + "\n")
s2 = spec[["gene_type", "gene_name", "row_class", "smorf_type", "tau_cluster", "Tau", "tau_driver",
           "comprehensive_in", "primary_in"]].join(orfs[["ucsc", "chrom", "start", "end", "strand"]])
s2.sort_values(["tau_cluster", "Tau"], ascending=[True, False]).to_csv(
    DATA / "figure2_tau_clusters.tsv", sep="\t", float_format="%.4g")


# ── drawing helpers (inches from the top-left corner) ────────────────────────
def text_w_in(s_, size=None):
    t_ = fig.text(0, 0, s_, fontsize=size or T_TXT)
    w_ = t_.get_window_extent(renderer).width / fig.dpi
    t_.remove()
    return w_


# champion panels (D-J): sizes from their labels, measured on a scratch canvas; then the figure height
fig = plt.figure(figsize=(W, 1))
renderer = fig.canvas.get_renderer()
champ_rows = spec[spec["tau_cluster"].isin(champ.values())]
BAR_SHOW = [c for c in BAR_ORDER if (champ_rows["bar_class"] == c).any()]   # same rows in every panel
A_W = W                                           # A spans the page
CH_GAP = 0.12                                     # between champion panels
CH_HM_Y = 0.22                                    # heatmap, below the panel's title
TRACK_H = 0.72                                    # the representative Ribo-seq track, below the heatmap
TRACK_GUT = 0.38                                  # its left gutter, drawn outside the panel so the
                                                  # track spans the heatmap: the colour swatch
                                                  # (0.09-0.15 in) and the widest scale label
                                                  # ("150", 0.14 in). The dataset name is dropped,
                                                  # which is what let this come down from 0.72.
# label gutter left of each champion row: class names (+ the smORF bracket) and dataset names
# a Figure 1 tissue colour chip sits left of each heatmap row name, matching the one on the track
SWATCH_W, SWATCH_PAD = 0.075, 0.05
TICK_PAD_IN = 1.5 / 72                            # heat()'s tick_params(pad=1.5), in inches
# the gutter holds the row names plus that chip and, below, the track's own gutter
CH_GUT = max(max(text_w_in(l) for _, l in RIBO) + TICK_PAD_IN + SWATCH_PAD + SWATCH_W + 0.04,
             TRACK_GUT)
# Row 2: B and C at equal width, both at the same cell size so their 14 tissue columns match.
# Each half carries one heatmap plus its own labels and key.
HALF = W / 2
RH = 0.128                                        # B's centroid row height, also C's: squarer cells
                                                  # than the old 0.105, which looked crunched
B_CW = 0.165                                      # B's column width, also C's
C_X0, C_Y0 = 0.42, 0.3                            # C's heatmap, from its block's top left (gene names
                                                  # left of it); 0.3 == B's, so the two heatmaps align
C_CB_X = C_X0 + B_CW * N_TIS + 0.38               # C's colorbar (its title clears the cluster numbers)
C_RIGHT = C_CB_X + 0.3                            # C's colorbar ticks and title
C_LAB_H = np.sin(np.radians(45)) * max(text_w_in(l) for _, l in RNA)   # rotated tissue labels
B_LAB_H = C_LAB_H                                 # B carries the same rotated tissue labels
C_H = C_Y0 + RH * len(markers) + C_LAB_H + 0.10   # the shared key sits under B, not below C
# Rows 3 and 4: the seven champions 4 + 3, each row sharing one label gutter at its left and the
# Ribo-seq key at its right.
KEY_TW = text_w_in("density-Z")
# Both champion rows use the four-panel width, so every heatmap cell in D-J is the same size; row 4
# holds three panels and leaves the fourth slot empty.
# every panel's track draws its gutter to the left, outside the panel, so each of the four needs one
# (CH_GUT covers the first; the gaps between panels must hold the other three)
CH_GAP = max(CH_GAP, TRACK_GUT)
CH_PW = (W - 0.02 - CH_GUT - KEY_TW - 0.06 - 3 * CH_GAP) / 4
# column labels (gene (type)) under the columns at 45 deg: with four panels per row
# the columns are wide enough that 45 deg no longer collides, and it costs less height than 60 deg
# over two champion rows (parallel, so they never cross the next panel's)
CH_ROT = 45


def _row_label_depth(tissues):
    """Label depth of one champion row, from that row's own longest column label."""
    w = [text_w_in(col_label(p)) for t in tissues for p in picks.get(t, [])]
    return np.sin(np.radians(CH_ROT)) * (max(w) if w else 0.3)


ROW3_TIS = [t for _, t in PANELS[:4]]
ROW4_TIS = [t for _, t in PANELS[4:]]
#  title | heatmap | rotated column labels | smORF name | track
CH_H3 = CH_HM_Y + MRH * len(RIBO) + _row_label_depth(ROW3_TIS) + 0.20 + TRACK_H + 0.12
CH_H4 = CH_HM_Y + MRH * len(RIBO) + _row_label_depth(ROW4_TIS) + 0.20 + TRACK_H + 0.12
ROW2_Y = TOP_H + 0.02
ROW3_Y = ROW2_Y + C_H
ROW4_Y = ROW3_Y + CH_H3
H = ROW4_Y + CH_H4
plt.close(fig)
fig = plt.figure(figsize=(W, H))
renderer = fig.canvas.get_renderer()


def iax(x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def tag(x, y, letter):
    fig.text(x / W, 1 - y / H, letter, fontsize=T_TAG, fontweight="bold", va="top", ha="left", color=TXT)


def heat(a, z, xlabels, ylabels, vmax=Z_LIM, rot=45):
    a.pcolormesh(np.clip(z, -vmax, vmax), cmap=HM_CMAP, vmin=-vmax, vmax=vmax,
                 edgecolors="white", linewidth=0.5)
    a.set_xlim(0, z.shape[1])
    a.set_ylim(z.shape[0], 0)
    a.set_xticks(np.arange(z.shape[1]) + 0.5)
    a.set_xticklabels(xlabels, rotation=rot, ha="right", rotation_mode="anchor", fontsize=T_TXT)
    a.set_yticks(np.arange(z.shape[0]) + 0.5)
    a.set_yticklabels(ylabels, fontsize=T_TXT)
    a.tick_params(length=0, pad=1.5)
    for s in a.spines.values():
        s.set_visible(True)
        s.set_linewidth(LW)
        s.set_color("black")


def colorbar_h(x, y, w, title, vmax=Z_LIM):
    """Horizontal colorbar with its title beneath; used under C."""
    a = iax(x, y, w, 0.07)
    a.imshow(np.linspace(-vmax, vmax, 100)[None, :], aspect="auto", cmap=HM_CMAP, vmin=-vmax,
             vmax=vmax, extent=(-vmax, vmax, 0, 1))
    a.set_yticks([])
    a.set_xticks([-2, 0, 2])
    a.tick_params(labelsize=T_TXT, length=2, width=LW, pad=1)
    for s in a.spines.values():
        s.set_linewidth(LW)
    a.set_xlabel(title, fontsize=T_TXT, labelpad=2, color=TXT)


def colorbar(x, y, h, title, vmax=Z_LIM):
    a = iax(x, y, 0.07, h)
    a.imshow(np.linspace(vmax, -vmax, 100)[:, None], aspect="auto", cmap=HM_CMAP, vmin=-vmax,
             vmax=vmax, extent=(0, 1, -vmax, vmax))
    a.set_xticks([])
    a.yaxis.tick_right()
    a.set_yticks([-2, 0, 2])
    a.tick_params(labelsize=T_TXT, length=2, width=LW, pad=1)
    for s in a.spines.values():
        s.set_linewidth(LW)
    a.set_title(title, fontsize=T_TXT, pad=3, color=TXT)


# ── A, B ─────────────────────────────────────────────────────────────────────
tag(0.0, 0.0, "A")                                 # tags above the schematic card
A_CARD_H = TOP_H - 0.15
aa_ = iax(0, 0, A_W, TOP_H)
aa_.set_xlim(0, A_W)
aa_.set_ylim(TOP_H, 0)
aa_.axis("off")
ct.schematic_card(fig, 0.0, 0.12, A_W, A_CARD_H)   # A on the grey schematic card (all figures)


def sbox(xc, yc, w, text, h=0.25, fc="white"):
    aa_.add_patch(FancyBboxPatch((xc - w / 2, yc - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.03",
                                 fc=fc, ec="black", lw=LW))
    aa_.text(xc, yc, text, ha="center", va="center", fontsize=T_TXT, color=TXT, linespacing=1.15)


def sarrow(x0, y0, x1, y1):
    aa_.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=5,
                                  lw=LW, color="black", shrinkA=0, shrinkB=0))


COL_COMP = "#a4c8ff"                              # Comprehensive, as Figure 1
# A runs left to right across the page: the two inputs feed their own branch, the
# branches meet in the box at the right.
BW_ = 1.30
AX = [0.06 + BW_ / 2 + i * (BW_ + 0.30) for i in range(4)]         # column centres
AY_T, AY_B = 0.33, 0.76                           # the bulk row and the Ribo-seq row
BH_T, BH_B = 0.28, 0.38
ribo_names = [l if l in ("BAT", "WAT") else l.lower() for _, l in RIBO]
lib_codes = {c.split("_")[0] for c in open(rp.BULK / "summary.tsv").readline().split("\t")[1:]}
# top branch: bulk RNA-seq -> featureCounts -> tau -> k-means
sbox(AX[0], AY_T, BW_, f"Bulk RNA-seq\n{len(lib_codes)} tissues", h=BH_T)
sbox(AX[1], AY_T, BW_, "featureCounts\nvM33 genes + smORFs", h=BH_T)
sbox(AX[2], AY_T, BW_, f"Tau over {N_TIS} tissues\n{len(spec):,} rows > {TAU_MIN}", h=BH_T)
sbox(AX[3], AY_T, BW_, f"k-means, k = {K}", h=BH_T)
# bottom branch: Ribo-seq -> Comprehensive smORFs -> own-sequence density
sbox(AX[0], AY_B, BW_, "Ribo-seq\n" + ", ".join(ribo_names[:5]) + ",\n" + ", ".join(ribo_names[5:]), h=BH_B)
sbox(AX[1], AY_B, BW_, f"Unreviewed Comprehensive\nsmORFs, {int((tau['gene_type'] == 'smORF').sum()):,}",
     h=BH_B, fc=COL_COMP)
sbox(AX[2], AY_B, BW_, "Own-sequence P-site density\n(unique reads, in frame)", h=BH_B)
sbox(AX[3], AY_B, BW_, "Integrating translated\nsmORFs with clusters", h=BH_B)
for i in range(3):                                # along each branch
    sarrow(AX[i] + BW_ / 2, AY_T, AX[i + 1] - BW_ / 2, AY_T)
    sarrow(AX[i] + BW_ / 2, AY_B, AX[i + 1] - BW_ / 2, AY_B)
sarrow(AX[1], AY_B - BH_B / 2, AX[1], AY_T + BH_T / 2)             # smORFs into featureCounts
sarrow(AX[3], AY_T + BH_T / 2, AX[3], AY_B - BH_B / 2)             # clusters into the last box

# B's title is set like C's (block_title, at the block's top left) so the two line up; it was an
# axes title centred over the heatmap and sat 0.17 in lower.
hx, hy, hw = 0.40, ROW2_Y + 0.3, N_TIS * B_CW   # RH: centroid row height (B keeps ~1.1 in)
hh = K * RH
a = iax(hx, hy, hw, hh)
heat(a, cen, [RNA_LAB[c] for c, _ in RNA], [f"{i + 1} ({sizes[i + 1]:,})" for i in range(K)])
a.yaxis.tick_right()
if Zlink is not None:                          # dendrogram over the reordered centroids
    dd = dendrogram(Zlink, no_plot=True)
    # the (frozen) tree was built on the centroids in display order, so its leaves are 0..K-1 in order
    assert dd["leaves"] == list(range(K)), dd["leaves"]
    ad = iax(hx - 0.3, hy, 0.28, hh)
    for xs, ys in zip(dd["dcoord"], dd["icoord"]):
        ad.plot(xs, ys, color="black", lw=0.5, solid_capstyle="butt")
    ad.set_ylim(10 * K, 0)
    ad.set_xlim(max(max(x) for x in dd["dcoord"]) * 1.02, 0)
    ad.axis("off")
# B's own Bulk RNA RPKM-Z key, right of its cluster labels: B's cells carry a
# colour scale too -- each row is one cluster's mean over its genes -- so it needs its own key.
colorbar(hx + hw + 0.54, hy + 0.08, hh - 0.16, "Bulk RNA\nRPKM-Z")

# The smORF-share stacked bar was dropped: it sat under B and made that half of
# the row taller than C. Its numbers are in figure2_statistics.md and the Results text.

# ── C markers; D-J champions (class bars over a Ribo-seq heatmap) ─────────────────────────────────
# The seven champions are small multiples, to fit 17.4 x 20 cm:
# smORFs as columns (coordinates below), the 9 Ribo-seq datasets as rows; class and dataset
# names once per row of panels, in the gutter at its left. D-E sit beside C, F-J in the row below.
ribo_lab = [l for _, l in RIBO]
# D-J representative tracks: rendered on the cluster by code/analysis/smorf_cartoons.py --save-job.
FONTS = {"end": T_TXT, "tick": T_TXT, "label": T_TXT, "legend": T_TXT, "caption": T_TXT,
         "header": T_TTL, "header_right": T_TXT}
TRACKS = DATA / "figure2_tracks.pkl"
track_jobs = sc.load_tracks(TRACKS) if TRACKS.exists() else {}
if not track_jobs:
    print(f"  NOTE: {TRACKS.name} missing; D-J draw a track placeholder "
          f"(run code/analysis/smorf_cartoons.py --save-job on the cluster)")
MIN_COV, MIN_INFRAME = 0.5, 0.6                   # as figure4.py / figure5.py


def ribo_quality(job, runs):
    """Best of `runs` for this smORF: (run, codon coverage, in-frame share) inside the ORF."""
    ax = sc.Axis(job["segs"], job["r"]["strand"], job["blocks"])
    fr = ax.frame[ax.inside]
    best = ("", 0.0, 0.0)
    for t in runs:
        v = job["counts"][t][ax.inside]
        if v.sum() <= 0:
            continue
        cov, inf = float((v[fr == 0] > 0).mean()), float(v[fr == 0].sum() / v.sum())
        if ((cov >= MIN_COV and inf >= MIN_INFRAME), cov) > ((best[1] >= MIN_COV and best[2] >= MIN_INFRAME), best[1]):
            best = (t, cov, inf)
    return best


# Panels whose track is chosen by hand, overriding the quality ranking. Lung: the two better-scoring
# candidates are Sftpc (a 14-aa uoORF) and an Scgb1a1 C-Iso whose 27 nt of own sequence sits on an
# assembled junction -- the situation that removed Ank1 / Tmem258 from Figure 5 -- so Lung shows
# the Calcrl uORF instead.
TRACK_PINNED = {"Lung": "pan_085117"}             # Calcrl (uORF)
TRACK_RUNS = {"Adipose": ["bat"]}                 # draw BAT alone, not all three adipocyte datasets

# the best-ranked smORF per panel whose track reads well; falls back to the top-ranked one
TRACK_PICK, TRACK_Q = {}, {}
for tis in champ:
    if not len(picks[tis]):
        continue
    TRACK_PICK[tis] = picks[tis][0]
    if tis in TRACK_PINNED:
        TRACK_PICK[tis] = TRACK_PINNED[tis]
        job = track_jobs.get(TRACK_PICK[tis])
        if job is not None:
            run, cov, inf = ribo_quality(job, OWN_RIBO[tis])
            TRACK_Q[tis] = dict(pan=TRACK_PICK[tis], rank=0, run=run, cov=cov, inf=inf)
            print(f"  track {tis}: {TRACK_PICK[tis]} (PINNED, {run}, cov {cov:.2f}, in-frame {inf:.2f})")
        continue
    for rank_, p in enumerate(picks[tis][:TRACK_SHORT_N], 1):
        job = track_jobs.get(p)
        if job is None:
            continue
        run, cov, inf = ribo_quality(job, OWN_RIBO[tis])
        if cov >= MIN_COV and inf >= MIN_INFRAME:
            TRACK_PICK[tis] = p
            TRACK_Q[tis] = dict(pan=p, rank=rank_, run=run, cov=cov, inf=inf)
            break
    if track_jobs:
        q = TRACK_Q.get(tis)
        print(f"  track {tis}: " + (f"{q['pan']} (rank {q['rank']}, {q['run']}, cov {q['cov']:.2f}, "
                                    f"in-frame {q['inf']:.2f})" if q else
                                    f"no pick passes cov >= {MIN_COV} / in-frame >= {MIN_INFRAME}; "
                                    f"showing the top-ranked {TRACK_PICK[tis]}"))


def block_title(x0, y0, letter, title):
    tag(x0, y0, letter)
    fig.text((x0 + 0.17) / W, 1 - y0 / H, title, fontsize=T_TTL, va="top", ha="left", color=TXT)


def smorf_bracket(ax_x, ax_y, rows):
    """A bracket left of the class labels over the blue (smORF) bars, labelled smORFs, so only
    the grey bar reads as GENCODE genes."""
    lab_w = max(text_w_in(c) for c in BAR_SHOW if c != "GENCODE gene")
    bx_ = ax_x - 0.05 - lab_w - 0.04                 # tick (2 pt) + pad, the labels, a gap
    y_a, y_b = ax_y + (min(rows) + 0.1) * BAR_RH, ax_y + (max(rows) + 0.9) * BAR_RH
    for xs, ys in (([bx_, bx_], [y_a, y_b]), ([bx_, bx_ + 0.03], [y_a, y_a]), ([bx_, bx_ + 0.03], [y_b, y_b])):
        fig.add_artist(Line2D([x_ / W for x_ in xs], [1 - y_ / H for y_ in ys], lw=LW, color=TXT,
                              transform=fig.transFigure))
    fig.text((bx_ - 0.03) / W, 1 - (y_a + y_b) / 2 / H, "smORFs", fontsize=T_TXT, rotation=90,
             ha="right", va="center", color=TXT)


_RIBO_COL = {t: c for t, _, c in sc.TISSUES}


def ribo_swatches(am, cw):
    """A Figure 1 tissue colour chip left of each dataset row name, matching the chip the track
    below carries. x is in heatmap columns, so it scales with the panel."""
    col = cw / len(RIBO_COLS)                       # one column, inches
    # the row names sit between chip and heatmap, offset from the axis by the tick pad (1.5 pt)
    lab_w = max(text_w_in(l) for _, l in RIBO) + TICK_PAD_IN
    x0 = -(lab_w + SWATCH_PAD + SWATCH_W) / col
    for i, (t, _) in enumerate(RIBO):
        am.add_patch(Rectangle((x0, i + 0.22), SWATCH_W / col, 0.56, transform=am.transData,
                               clip_on=False, fc=_RIBO_COL.get(t, "#888888"), ec="none"))


def champion_block(letter, tis, x0, y0, first, cw):
    """One champion: title, rows by class (bars), its top smORFs' Ribo-seq density (heatmap,
    smORFs as columns). first: the leftmost panel of its row carries the class and dataset names."""
    cid = champ[tis]
    tag(x0 - 0.13, y0, letter)
    fig.text((x0 + 0.02) / W, 1 - y0 / H, f"{RNA_LAB[tis]} (cluster {cid})", fontsize=T_TTL, va="top",
             ha="left", color=TXT)
    top = picks[tis]
    my = y0 + CH_HM_Y
    if len(top) == 0:
        fig.text((x0 + cw / 2) / W, 1 - (my + 0.3) / H, "No smORF passes", fontsize=T_TXT, ha="center")
        return
    z = row_z(np.log2(dens.loc[top, RIBO_COLS].to_numpy() + 1))
    o = hclust_order(z)
    # Datasets stay on the y axis. Tried tissues-on-x to match B and C and
    # reverted: these panels are ~10.8 mm wide for 9 columns (1.2 mm per column, against 4.19 mm
    # in C), so nine dataset labels collide under the axis at any rotation.
    am = iax(x0, my, cw, MRH * len(RIBO))
    heat(am, z[o].T, [col_label(p) for p in np.asarray(top)[o]], ribo_lab if first else [""] * len(RIBO), rot=CH_ROT)
    if first:                                       # Figure 1's tissue colour beside each row name
        ribo_swatches(am, cw)

    # A representative Ribo-seq track below the heatmap: the panel's top-ranked
    # smORF, in the panel's own dataset. Collecting all seven into one panel K was tried and
    # reverted -- K ran 2.5x the height of a heatmap, which unbalanced row 4.
    pan = TRACK_PICK.get(tis)
    job = track_jobs.get(pan) if pan else None
    # the row's deepest column labels, not this panel's, so every track in a row shares a baseline
    ty = my + MRH * len(RIBO) + _row_label_depth(ROW3_TIS if y0 == ROW3_Y else ROW4_TIS) + 0.20
    fig.text((x0 + 0.02) / W, 1 - (ty - 0.03) / H, col_label(pan), fontsize=T_TXT, va="bottom",
             ha="left", color=TXT)
    if job is not None:
        # one track per panel: adipose would otherwise stack BAT, beige and WAT.
        # OWN_RIBO still drives the ranking, so only the drawn track is narrowed.
        runs = TRACK_RUNS.get(tis, OWN_RIBO[tis])
        # the panel is widened left by the gutter so the drawn track spans the heatmap's width
        sc.draw_panel(fig, (x0 - TRACK_GUT, H - ty - TRACK_H, cw + TRACK_GUT, TRACK_H), job["r"], job["host"],
                      job["blocks"], job["segs"], job["counts"],
                      # no dataset name beside the track: the panel title already names the tissue,
                      # and its gutter was what pushed the panels narrow. The
                      # colour swatch stays, so the track still keys to Figure 1's tissue colours.
                      labels={t: "" for t in runs}, ink=TXT, muted=TXT,
                      fs=0.72, fonts=FONTS, gutter=TRACK_GUT, t_row="fill", true_row=False,
                      header=False, tissues=runs, legend=False, caption=False, min_share=0.5,
                      scale_smorf=True, zero_tick=False)
    else:
        at = iax(x0, ty, cw, TRACK_H)
        at.set_xticks([]); at.set_yticks([])
        for sp in at.spines.values():
            sp.set_linewidth(LW)
        at.text(0.5, 0.5, "run code/analysis/smorf_cartoons.py --save-job", transform=at.transAxes,
                fontsize=T_TXT, ha="center", va="center", color=TXT)


def marker_block(x0, y0):
    """C: N_MARK known genes per cluster (rows, grouped in B's order) over the 14 tissues, row z of
    log2RPKM as B, with its own colorbar; cluster numbers at the right."""
    block_title(x0, y0, "C", "GENCODE genes of k-means clusters")
    z = row_z(spec.loc[markers["gene_id"], RNA_COLS].to_numpy())
    am = iax(x0 + C_X0, y0 + C_Y0, B_CW * N_TIS, RH * len(markers))   # B's cell size
    # One Bulk RNA RPKM-Z key for B and C (same scale; the duplicate in B was dropped),
    # vertical at the right of C, level with its heatmap.
    colorbar(x0 + C_CB_X, y0 + C_Y0 + 0.14, 0.95, "Bulk RNA\nRPKM-Z")
    heat(am, z, [RNA_LAB[c] for c, _ in RNA], list(markers["gene"]), rot=45)   # 45 as B
    for t_ in am.get_yticklabels():
        t_.set_fontstyle("italic")
    for c, g in markers.groupby("cluster"):
        i0, i1 = g.index.min(), g.index.max() + 1
        am.text(N_TIS + 0.35, (i0 + i1) / 2, str(c), fontsize=T_TXT, ha="left", va="center", color=TXT)
        # with one marker per cluster every row is its own group, so the rules would just be grid lines
        if i0 > 0 and N_MARK > 1:
            am.axhline(i0, color="black", lw=0.5)


block_title(0.0, ROW2_Y, "B", f"Tau > {TAU_MIN}, k-means (k = {K})")   # aligned with C's title
marker_block(HALF, ROW2_Y)                          # C fills the right half of row 2
# the seven champions over rows 3 and 4, four then three
for i, (letter, tis) in enumerate(PANELS):
    cw = CH_PW                                      # one panel width for both rows
    if i < 4:                                       # D-G
        x0, y0 = CH_GUT + i * (cw + CH_GAP), ROW3_Y
    else:                                           # H-J, the fourth slot left empty
        x0, y0 = CH_GUT + (i - 4) * (cw + CH_GAP), ROW4_Y
    champion_block(letter, tis, x0, y0, first=i in (0, 4), cw=cw)
# One Ribo density-Z key per champion row, at the row's right edge, level with the heatmaps it serves.
# A single full-height bar spanning both rows was tried and reverted: it ran through a panel title and
# its own title collided with a neighbouring axis label.
# row 3 fills its four slots, so its key sits at the page edge; row 4 has three panels, so its key
# goes right against J rather than floating in the empty fourth slot
for ry, n_ in ((ROW3_Y, 4), (ROW4_Y, 3)):
    kx = CH_GUT + n_ * (CH_PW + CH_GAP) - CH_GAP + 0.06
    colorbar(kx, ry + CH_HM_Y, MRH * len(RIBO), "")
    fig.text(kx / W, 1 - (ry + CH_HM_Y - 0.04) / H, "Ribo\ndensity-Z", fontsize=T_TXT, ha="left",
             va="bottom", color=TXT, linespacing=1.1)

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
# matplotlib writes RGBA; Cell wants RGB, so flatten onto white and rewrite (LZW, same dpi)
from PIL import Image  # noqa: E402
_im = Image.open(f"{OUT}.tif")
_dpi = _im.info.get("dpi", (300, 300))
_rgb = Image.new("RGB", _im.size, "white")
_rgb.paste(_im, mask=_im.split()[3] if _im.mode == "RGBA" else None)
_rgb.save(f"{OUT}.tif", compression="tiff_lzw", dpi=_dpi)
fig.savefig(f"{OUT}.png", dpi=300)
print(f"wrote {OUT}.pdf / .tif / .png")


# ---- figure2_statistics.md ----------------------------------------------------------
def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


is_s = tau["gene_type"] == "smORF"
L = ["# Figure 2 statistics", "",
     f"_Generated by code/figures/figure2.py on {pd.Timestamp.now():%Y-%m-%d %H:%M}._", "",
     "## Tau (code/analysis/tau.py)", "",
     "Bulk RNA-seq, 566 libraries (569 counted, 3 QC exclusions, results/bulk_rnaseq/excluded_libraries.tsv); CPM per library (library size = GENCODE-gene read pairs), "
     "mean per tissue; tau = sum(1 - x/max)/(n - 1) over 14 tissues. "
     "Rows whose highest tissue mean is < 1 CPM have no tau.", "",
     md_table(["Rows", "All", "smORF", "GENCODE gene"], [
         ["Counted", f"{n_rows:,}", f"{is_s.sum():,}", f"{(~is_s).sum():,}"],
         ["Below the 1 CPM floor", f"{n_floor:,}", f"{tau.loc[is_s, 'low_expr'].sum():,}",
          f"{tau.loc[~is_s, 'low_expr'].sum():,}"],
         ["Scored (at or above the floor; Results)", f"{n_rows - n_floor:,}",
          f"{(is_s & ~tau['low_expr']).sum():,}", f"{(~is_s & ~tau['low_expr']).sum():,}"],
         ["Tau > 0.8", f"{(tau['Tau'] > 0.8).sum():,}", f"{(tau.loc[is_s, 'Tau'] > 0.8).sum():,}",
          f"{(tau.loc[~is_s, 'Tau'] > 0.8).sum():,}"],
         [f"Tau > {TAU_MIN}", f"{n_spec_all:,}", f"{n_spec_all_smorf:,}", f"{n_spec_all - n_spec_all_smorf:,}"],
         [f"Tau > {TAU_MIN}, % of scored (Results)", f"{100 * n_spec_all / (n_rows - n_floor):.1f}%",
          f"{100 * n_spec_all_smorf / (is_s & ~tau['low_expr']).sum():.1f}%",
          f"{100 * (n_spec_all - n_spec_all_smorf) / (~is_s & ~tau['low_expr']).sum():.1f}%"],
         ["iWAT carryover removed", f"{len(carry):,}", f"{(carry['kind'] == 'smORF').sum():,}",
          f"{(carry['kind'] != 'smORF').sum():,}"],
         ["Clustered (panel B)", f"{len(spec):,}", f"{spec['is_smorf'].sum():,}",
          f"{(~spec['is_smorf']).sum():,}"]]), "",
     "smORFs scored for tau by smORF type (Results: uORFs and lncRNA smORFs against the 22.2% of genes):", "",
     md_table(["smORF type", "Scored", "Tau > 0.9", "%"],
              [[t_, f"{len(g_):,}", f"{int((g_['Tau'] > TAU_MIN).sum()):,}", f"{100 * (g_['Tau'] > TAU_MIN).mean():.1f}%"]
               for t_, g_ in tau[is_s & ~tau["low_expr"].astype(str).eq("True")].groupby("smorf_type")
               if len(g_) >= 100]), "",
     f"smORF = Unreviewed Comprehensive smORF rows. Reviewed smORFs (annotated_CDS, <= 150 aa, "
     f"Comprehensive in some tissue; {n_rev_smorfs:,}) were counted only as their GENCODE gene: "
     f"{len(reviewed_gene):,} genes encode one ({n_rev_unmapped} smORF had no counted gene), and "
     f"{int(spec['is_reviewed'].sum()):,} of them have tau > {TAU_MIN}. Those genes are 'Reviewed' in the "
     "D-J bars and count toward the smORF share in B.", "",
     f"Tissues: {', '.join(l for _, l in RNA)}.", "",
     "## iWAT carryover (code/analysis/tau_carryover_check.py)", "",
     "The inguinal fat pad holds the inguinal lymph node and, in females, mammary gland 4. Three iWAT "
     "libraries were dissected without the node (lymph marker score ~3.2 vs 6.8-8.3 log2 CPM; S322, "
     "S330, S334). Of the tau > 0.9 rows whose highest tissue is iWAT, those whose iWAT mean in the "
     "node-free libraries is < 50% of the all-library mean or that follow the lymph score (Spearman "
     "r > 0.5 across iWAT libraries) are 'lymph node'; those > 4-fold higher in female than male iWAT "
     "but < 2-fold in eWAT and BAT are 'mammary'. Both leave the clustered set:", "",
     md_table(["Call", "Rows", "smORF"], [[c, f"{(carry['call'] == c).sum():,}",
                                            f"{((carry['call'] == c) & (carry['kind'] == 'smORF')).sum():,}"]
                                           for c in CARRY_OUT]), "",
     "The eWAT check (male vs female eWAT; female eWAT is periovarian) found 5 male-tract GENCODE genes "
     "(Svs5, Mmp7, Cuzd1, Col6a5, Slpi) and no smORF among eWAT-highest rows; nothing is removed for it.", "",
     "## Panel B: k-means clusters", "",
     f"k = {K}, k-means++ (scipy kmeans2), best of {N_RESTARTS} restarts, seed {SEED}, on row-z-scored "
     f"log2(mean RPKM + 1) (RPKM = mean CPM per CDS kb); centroids ordered by complete-linkage hclust and numbered top to bottom. " + CLUSTER_NOTE, "",
     f"Choice of k (Figure S5; table figure2/data/kmeans_elbow.tsv): k-means at every k = "
     f"{K_RANGE.start}-{K_RANGE.stop - 1} (up to two clusters per tissue), {N_RESTARTS} restarts each; "
     f"k = the elbow of the within-cluster SS curve (kneedle: the k farthest below the chord from the "
     f"first to the last k), seed {SEED}: k = {K_FIT}, R^2 = {1 - wss[K_FIT] / tss:.3f}. Seeds "
     f"{', '.join(map(str, K_SEEDS))} give k = {', '.join(str(knees[x]) for x in K_SEEDS)}. The knee "
     f"depends on the scan's upper end (" + ", ".join(f"2-{hi}: {kk}" for hi, kk in knee_by_max.items())
     + "); the range was fixed at two per tissue before k was read off. k is then raised from the elbow "
     "until every champion's cluster (greedy, below) has its highest mean in one of the champion's own "
     f"tissues: k = {K}, R^2 = {1 - wss[K] / tss:.3f}"
     + (f" (at k = {K_FIT} adipose has no cluster of its own; its champion fell on an adrenal cluster)."
        if K != K_FIT else ".") , "",
     md_table(["Cluster", "Rows", "smORF rows", "Highest mean tissue"],
              [[c, f"{sizes[c]:,}", f"{int((spec['tau_cluster'] == c).mul(spec['is_smorf']).sum()):,}",
                RNA_LAB[means.loc[c].idxmax().replace('log2RPKM_', '')]] for c in sizes.index]), "",
     "## Panel C: known markers", "",
     f"Per cluster, the top {N_MARK} protein-coding GENCODE genes (names not Gm#, *Rik or Ensembl IDs) by "
     "mean log2RPKM in the cluster's highest tissue; heatmap = row z of log2RPKM over the 14 tissues, "
     "as B.", "",
     md_table(["Cluster", "Highest tissue", "Gene", "log2RPKM there", "Tau"],
              [[r.cluster, r.peak, f"*{r.gene}*", f"{r.log2RPKM_peak:.2f}", f"{spec.at[r.gene_id, 'Tau']:.3f}"]
               for r in markers.itertuples()]), "",
     "## Panels D-J: champion clusters", "",
     f"Greedy in the order {', '.join(RNA_LAB[t] for t in CHAMPIONS)}: fold = mean log2RPKM over the "
     "champion's tissues (Adipose: BAT, eWAT, iWAT; Brain: cortex, cerebellum, hypothalamus) / (highest other "
     "tissue + 0.01), each cluster used once.", "",
     md_table(["Panel", "Tissue", "Cluster", "Rows", "smORFs", "Eligible", "Top in own Ribo run", "Shown"],
              [[l, RNA_LAB[t], champ[t], f"{sizes[champ[t]]:,}", f"{pool_n[t]['smorfs']:,}",
                f"{pool_n[t]['eligible']:,}", f"{pool_n[t]['own_top']:,}", len(picks[t])] for l, t in PANELS]), "",
     f"Eligible: Ribo-seq density >= {MIN_DENSITY:g} in some tissue, an ATG start, >= {MIN_AA} aa, not TrEMBL (their "
     "Ribo-seq is mostly the host CDS's). Shown: top "
     f"{TOP_N} by (density in the panel's own Ribo-seq run - highest other run; Adipose = max of BAT, beige, "
     "WAT), among smORFs where that difference is > 0, then total density; one per shared stop. Density = the "
     "smORF's own signal: in-frame P-sites from uniquely mapped reads on its own sequence (nt no annotated CDS "
     "reads in the smORF's frame), per million uniquely mapped annotated-CDS P-sites, per kb of own sequence; "
     "libraries pooled per run (code/analysis/ribo_density.py; smORFs without own sequence count as 0). Counting all "
     "reads over the whole ORF instead would rank pseudogene and CDS-overlapping smORFs by their parent's or "
     "host's translation. Heatmaps show row-z-scored log2(density + 1).", ""]
for l, t in PANELS:
    cnt = spec.loc[spec["tau_cluster"] == champ[t], "row_class"].value_counts()
    bars = spec.loc[spec["tau_cluster"] == champ[t], "bar_class"].value_counts().reindex(BAR_SHOW, fill_value=0)
    L += [f"### Panel {l}: {RNA_LAB[t]} (cluster {champ[t]})", "",
          "Bars as drawn (architecture groups as in Figure 1E, then genes):", "",
          md_table(["Bar", "Rows"], [[k, f"{v:,}"] for k, v in bars.items()]), "",
          "Finer classes (row_class):", "",
          md_table(["Class", "Rows"], [[k, f"{v:,}"] for k, v in cnt.items()]), ""]
    if len(picks[t]):
        L += [md_table(["smORF", "Coordinates", "Host", "Type"] + [lab for _, lab in RIBO],
                       [[p, coord(p), orfs.at[p, "host_gene_name"] if isinstance(orfs.at[p, "host_gene_name"], str) else "",
                         orfs.at[p, "smorf_type"]] + [f"{dens.at[p, c]:.1f}" for c in RIBO_COLS]
                        for p in picks[t]]), ""]
L += ["## Tables", "",
      md_table(["File", "Rows", "Contents"], [
          ["figure2/data/tau_scores.tsv", f"{n_rows:,}", "tau, driver, log2CPM and log2RPKM for every counts row"],
          ["figure2/data/figure2_tau_clusters.tsv", f"{len(spec):,}", "tau > 0.9 rows with cluster"],
          ["figure2/data/carryover/iwat_lymph.tsv", "", "iWAT carryover calls (code/analysis/tau_carryover_check.py)"],
          ["figure2/data/kmeans_elbow.tsv", len(elbow), "WSS and R^2 per k and seed (supplement)"],
          ["figure2/data/ribo_density.tsv", f"{len(dens):,}", "Ribo-seq density per smORF and run"]]), ""]
(FIGDIR / "figure2_statistics.md").write_text("\n".join(L) + "\n")
print(f"wrote {FIGDIR / 'figure2_statistics.md'}")


# ---- Figure S5: within-cluster SS over k, the chord and the knee -------------
# one panel, one series (seed SEED); the other seeds' knees are in the statistics
figk = plt.figure(figsize=(ct.PRINT_MM["single"] / 25.4, 1.9))
KW, KH = figk.get_size_inches()
pa = figk.add_axes([0.45 / KW, 0.36 / KH, (KW - 0.6) / KW, (KH - 0.5) / KH])
ks = wss.index.to_numpy()
pa.plot([ks[0], ks[-1]], [wss.iloc[0] / 1e3, wss.iloc[-1] / 1e3], color=COL_GENE, lw=0.5, ls=(0, (2, 2)))
pa.plot(ks, wss / 1e3, color="black", lw=0.75, marker="o", ms=2.2, mew=0)
pa.plot([K_FIT], [wss[K_FIT] / 1e3], marker="o", ms=4.5, mfc="none", mec="black", mew=0.75, ls="none")
pa.annotate(f"elbow, k = {K_FIT}\nR$^2$ = {1 - wss[K_FIT] / tss:.2f}", (K_FIT, wss[K_FIT] / 1e3),
            xytext=(10, 10) if K == K_FIT else (8, 26),
            textcoords="offset points", fontsize=T_TXT, color=TXT, ha="left", va="bottom",
            arrowprops=dict(arrowstyle="-", lw=0.5, color=TXT, shrinkA=0, shrinkB=3))
if K != K_FIT:   # k used: elbow raised until each champion has its own tissue's cluster
    pa.plot([K], [wss[K] / 1e3], marker="o", ms=4.5, mfc="black", mec="black", mew=0.75, ls="none")
    pa.annotate(f"used, k = {K}\nR$^2$ = {1 - wss[K] / tss:.2f}", (K, wss[K] / 1e3), xytext=(26, 4),
                textcoords="offset points", fontsize=T_TXT, color=TXT, ha="left", va="bottom",
                arrowprops=dict(arrowstyle="-", lw=0.5, color=TXT, shrinkA=0, shrinkB=3))
pa.set_ylabel("Within-cluster SS (x 1,000)", fontsize=T_TXT, labelpad=2)
pa.set_xlabel("k (clusters)", fontsize=T_TXT, labelpad=1)
pa.set_xlim(ks[0] - 0.5, ks[-1] + 0.5)
pa.set_xticks([2, 5, 10, 15, 20, 25, ks[-1]])
pa.tick_params(labelsize=T_TXT, length=2, width=LW, pad=1)
for sp in ("top", "right"):
    pa.spines[sp].set_visible(False)
for sp in ("left", "bottom"):
    pa.spines[sp].set_linewidth(LW)
cell_check(figk)
KOUT = rp.fig_dir("figureS5") / "figureS5"
ct.cell_save(figk, f"{KOUT}.pdf")
ct.cell_save(figk, f"{KOUT}.tif")
_im = Image.open(f"{KOUT}.tif")                     # RGBA -> RGB, LZW, as Figure 2
_rgb = Image.new("RGB", _im.size, "white")
_rgb.paste(_im, mask=_im.split()[3] if _im.mode == "RGBA" else None)
_rgb.save(f"{KOUT}.tif", compression="tiff_lzw", dpi=_im.info.get("dpi", (300, 300)))
figk.savefig(f"{KOUT}.png", dpi=300)
print(f"wrote {KOUT}.pdf / .tif / .png")
