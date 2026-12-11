#!/usr/bin/env python3
"""Figure 4: muscle-specific smORFs under exercise x sex x time of day, and Figure S6 (other tissues).

  A  schematic: the bulk tissues matched to the Ribo-seq, the 2 x 2 x 2 design, tissue-specific,
     RW vs Sed, the MetaMEx check
  B  muscle-specific protein-coding genes (the smORFs' rule below): RW vs Sed volcanoes
     per sex x time (code/analysis/deseq_quad.R) with n up / down per volcano, and the fast-fibre genes behind the
     female drop labelled in every cell
  C  MetaMEx (mouse endurance training, code/analysis/metamex_meta.py): its 5 largest up / down genes in our
     quad RW vs Sed cells, and Spearman rho per cell over every MetaMEx FDR < 0.05 gene
  D-I  muscle-specific Unreviewed smORFs (Comprehensive in muscle Ribo-seq; group vs the mean of the other
     groups, padj < 0.05 and log2 FC >= 1; code/analysis/deseq_tissues.R), RW vs Sed by architecture
     (general_smorf_type, Figure 1E's rows). The all-smORF grid that sat beside B's genes was dropped;
     its counts stay in the statistics file
  J-L  lncRNA smORFs of the Muscle tau cluster (figure2), Comprehensive in muscle, with
     padj < 0.05 for the exercise, sex and time main effects (one each, lowest padj): DESeq2
     normalized counts, and quadriceps Ribo-seq P-sites (smorf_cartoons.draw_panel)
  Figure S6  as D-I, unsplit, for heart, liver, brain (cortex) and the pooled adipose runs in BAT, iWAT, eWAT
     (deseq_quad.R <Tissue>; adipose depots with muscle + lymph-node carryover covariates, deseq_<Tissue>_adj/)
  Volcano grids: two tiers, padj < 0.05 and < 0.2; Figure S6's backgrounds = the tissue's Figure 1 colour
  at 10% (Figure 4's stay white).

Inputs (batch jobs; rerun them first after a recount or a combine_results.py):
  results/bulk_rnaseq/deseq_tissues/    code/analysis/deseq_tissues.R
  results/bulk_rnaseq/deseq_quad/, deseq_<Tissue>/
                                       code/analysis/deseq_quad.R [Tissue], one per non-Quad tissue
  results/figures/figure2/data/tau_scores.tsv, figure2_tau_clusters.tsv
                                       code/analysis/tau.py, code/figures/figure2.py
  results/catalog/orfs.csv        coordinates, aa_length
  results/figures/figure4/data/figure4_tracks.pkl   code/analysis/smorf_cartoons.py --save-job, for the smORFs this script
                                       writes to figure4/data/figure4_example_picks.tsv (run it, then rerun)

    python code/figures/figure4.py        (from the project root)

Writes results/figures/figure4/figure4.{pdf,tif,png}, results/figures/figureS6/figureS6.{pdf,tif,png}, results/figures/figure4/figure4_statistics.md and
results/figures/figure4/data/figure4_example_candidates.tsv.
Drawn at print size for Cell (17.4 cm wide), Arial embedded, text 6-8 pt (checked).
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
from matplotlib.lines import Line2D

ROOT = rp.ROOT
FIGDIR = rp.fig_dir("figure4")
DESEQ = rp.BULK / "deseq_quad"
DESEQ_T = rp.BULK / "deseq_tissues"
FIG2 = rp.fig_data("figure2")
S6DIR = rp.fig_dir("figureS6")
DATA = rp.fig_data("figure4")
OUT = FIGDIR / "figure4"
DATA.mkdir(exist_ok=True)

for ttf in (rp.SCRIPTS / "fonts").glob("Arial*.ttf"):
    fm.fontManager.addfont(str(ttf))
sys.path.insert(0, str(rp.TYPOGRAPHY))
import cell_typography as ct  # noqa: E402
sys.path.insert(0, str(rp.SCRIPTS))
import smorf_cartoons as sc  # noqa: E402  (I-K track panels)

# layout (inches): A | B | C, the volcano key line, D-F, G-I, J-L. Figure S6: two rows of three
W = ct.PRINT_MM["full"] / 25.4
ROW_H = [1.85, 1.6, 1.6, 2.0]
KEY_H = 0.2                                             # one-line volcano key under row 1
ROW_Y = [0.02, 0.02 + ROW_H[0] + KEY_H]
ROW_Y += [ROW_Y[1] + ROW_H[1], ROW_Y[1] + ROW_H[1] + ROW_H[2]]
H = ROW_Y[3] + ROW_H[3] + 0.13                          # canvas = print (R = 1)
GRID = W / 3                                            # one 2x2 volcano grid (D-I)
A_W, C_W = 1.50, 1.78                                   # row 1: A | B (protein-coding volcano) | C (MetaMEx)
EXW = W / 3                                             # one example, row 4
S6_ROW_H = 1.75
SZ = ct.cell_sizes(canvas_width=W, print_layout="full")
T_TAG, T_TTL, T_TXT = SZ.tag, 7.0, 6.0
LW = 0.6
TXT = "#000000"

PADJ = 0.05
PADJ2 = 0.2                                             # second, exploratory tier
UP, DOWN, NS = "#c44e52", "#3b7ddd", "#c8c8c8"          # the original's volcano colours
UP2, DOWN2 = "#e2a7a9", "#9dbeee"                       # the same at 50% tint: 0.05 <= padj < 0.2
MUSCLE_COL = dict((t, c) for t, _, c in sc.TISSUES)["muscle"]   # Ribo-seq legend
GROUP_FILL = {"Sed": "#d4d4d4", "RW": "#3d3d3d"}       # ~17% / ~76% grey
SEX_MARK = {"M": "o", "F": "^"}
TIMES, SEXES, GROUPS = ["ZT4", "ZT16"], ["M", "F"], ["Sed", "RW"]
SEX_WORD = {"M": "Male", "F": "Female"}

# A-B: tissue groups -> (Ribo-seq runs pooled, deseq_tissues group). Brain (C57BL/6 brain, GSE94982) is
# assessed in the three bulk brain regions and the three adipose Ribo-seq runs (cultured adipocytes) in the
# three bulk depots, each set averaged as one group
SPEC_GROUPS = {"heart": (["heart"], "Heart"), "muscle": (["muscle"], "Quad"), "liver": (["liver"], "Liver"),
               "brain": (["brain"], "Brain"), "kidney": (["kidney"], "Kidney"), "lung": (["lung"], "Lung"),
               "adipose": (["bat", "beige", "wat"], "Adipose")}
# B's grids: (tissue group, bulk tissue whose exercise DESeq2 is plotted, title)
B_PANELS = [("heart", "Heart", "Heart"), ("muscle", "Quad", "Muscle"), ("liver", "Liver", "Liver"),
            ("kidney", "Kid", "Kidney"), ("lung", "Lung", "Lung"),
            ("brain", "Cortex", "Brain: cortex"), ("brain", "Cerebel", "Brain: cerebellum"),
            ("brain", "Hypothal", "Brain: hypothalamus"), ("adipose", "BrownAdip", "Adipose: BAT"),
            ("adipose", "inguinWAT", "Adipose: iWAT"), ("adipose", "epididWAT", "Adipose: eWAT")]
# depots whose exercise DESeq2 adjusts for dissection carryover (skeletal muscle, lymph node):
# deseq_<Tissue>_adj/
CARRYOVER_ADJ = {"BrownAdip", "inguinWAT", "epididWAT", "Hypothal"}   # Hypothal: choroid
# Figure S6: the main figure keeps muscle; the other tissues go to the supplement, as one volcano-only figure
# (no example-track panels): ten volcano grids in a 3-column layout, in the Figure 1 tissue order.
S6_PANELS = [("A", "heart", "Heart", "Heart"), ("B", "liver", "Liver", "Liver"),
             ("C", "kidney", "Kid", "Kidney"), ("D", "lung", "Lung", "Lung"),
             ("E", "brain", "Cortex", "Brain: cortex"), (None, "brain", "Cerebel", "Brain: cerebellum"),
             (None, "brain", "Hypothal", "Brain: hypothalamus"),
             ("F", "adipose", "BrownAdip", "Adipose: BAT"), (None, "adipose", "inguinWAT", "Adipose: iWAT"),
             (None, "adipose", "epididWAT", "Adipose: eWAT")]
# grid backgrounds: the tissue's Figure 1 colour at 10% (beige = iWAT, WAT = eWAT, as the Ribo-seq pairing)
TINT_ALPHA = 0.1
_tc = {t: c for t, _, c in sc.TISSUES}
TINT = {"Quad": _tc["muscle"], "Heart": _tc["heart"], "Liver": _tc["liver"], "Cortex": _tc["brain"],
        "Cerebel": _tc["brain"], "Hypothal": _tc["brain"], "Kid": _tc["kidney"], "Lung": _tc["lung"],
        "BrownAdip": _tc["bat"], "inguinWAT": _tc["beige"], "epididWAT": _tc["wat"]}
SPEC_LFC = 1.0                                                    # tissue-specific: padj < PADJ, LFC >= this

# smORF architectures: the workflow's general_smorf_type, Figure 1E's rows and order (Unreviewed only)
ARCH = ["Upstream", "Internal", "Isoform", "Downstream", "Non-coding", "TrEMBL"]
VOLC_PANELS = list(zip("DEFGHI", ARCH))
EX_PANELS = [("J", "Exercise_main", "Exercise"), ("K", "Sex_main", "Sex"), ("L", "Time_main", "Time of day")]

# figure2's tau clustering: the Muscle champion, recomputed (cluster numbers are not stable)
RNA = ["Cortex", "Cerebel", "Hypothal", "Pituitary", "Adrenal", "Heart", "Lung", "Liver", "Kidney",
       "BrownAdip", "epididWAT", "inguinWAT", "Muscle", "Tendon"]
RNA_COLS = [f"log2RPKM_{c}" for c in RNA]
CHAMPIONS = ["Muscle", "Heart", "BrownAdip", "inguinWAT", "Liver"]   # Muscle first, as figure2.py, so champ["Muscle"] = Figure 2's

# hand picks over the automatic one; K's Gm15543 is heart-driven, kept by choice.
# J: Myhas pan_022968, the Primary muscle lncRNA smORF with the strongest exercise-only
# effect (sex, time n.s.); replaces 2310020H05Rik pan_042444 (Comprehensive only, PIF 0.33, one RiboCode library)
PINNED = {"Exercise_main": "pan_022968", "Sex_main": "pan_129811", "Time_main": "pan_125994"}

TRACKS = DATA / "figure4_tracks.pkl"
PICKS = DATA / "figure4_example_picks.tsv"
CANDIDATES = DATA / "figure4_example_candidates.tsv"


# ── load ─────────────────────────────────────────────────────────────────────
annot = pd.read_csv(rp.BULK / "gene_annotation.tsv", sep="\t", index_col="gene_id",
                    dtype=str)
res = pd.read_csv(DESEQ / "results.tsv.gz", sep="\t")
samples = pd.read_csv(DESEQ / "samples.tsv", sep="\t", index_col="sample")
norm = pd.read_csv(DESEQ / "normalized_counts.tsv.gz", sep="\t", index_col="gene_id")
assert len(samples) == 24 and (samples.groupby(["Sex", "Group", "Time"]).size() == 3).all()
res_t = pd.read_csv(DESEQ_T / "results.tsv.gz", sep="\t")
EXCL = pd.read_csv(rp.BULK / "excluded_libraries.tsv", sep="\t")


def contrast(name, r=res):
    r = r[r["contrast"] == name].set_index("gene_id")
    assert len(r), name
    return r


smorf = annot[annot["gene_type"] == "smORF"]
comp_tok = smorf["comprehensive_in"].fillna("").str.split(",").map(set)
# B: per group, Unreviewed smORFs Comprehensive in any of its Ribo-seq runs, group vs the mean of the other groups
# Tissue-specific: padj < PADJ and LFC >= SPEC_LFC vs the mean of the other
# groups, AND the group's mean is the highest of all groups (the contrast alone let a smORF be "kidney-specific"
# while higher in liver). A group's mean = the mean of its tissues' mean normalized counts. Brain also drops
# smORFs hosted by pituitary hormone genes (pituitary carryover in some brain libraries made Gh/Prl "brain").
GROUP_TISSUES = {"Heart": ["Heart"], "Quad": ["Quad"], "Liver": ["Liver"], "Brain": ["Cortex", "Cerebel", "Hypothal"],
                 "Kidney": ["Kid"], "Lung": ["Lung"], "Adipose": ["BrownAdip", "inguinWAT", "epididWAT"]}
PITUITARY = {"Gh", "Prl", "Pomc", "Cga", "Tshb", "Pou1f1", "Lhb", "Fshb"}
tmean = pd.read_csv(DESEQ_T / "tissue_mean_normalized.tsv.gz", sep="\t", index_col="gene_id")
gmean = pd.DataFrame({g: tmean[t].mean(axis=1) for g, t in GROUP_TISSUES.items()})
top_group = gmean.idxmax(axis=1)


def tissue_specific(universe, grp):
    """The tissue-specific rule on any row set: (tested rows, pass the contrast, and the group is highest)."""
    r = contrast(f"{grp}_vs_restgroups", res_t).reindex(universe).dropna(subset=["padj"])
    passed = r.index[(r["padj"] < PADJ) & (r["log2FoldChange"] >= SPEC_LFC)]
    return r, passed, passed[top_group.reindex(passed).eq(grp).to_numpy()]


spec_res, spec_ids, spec_drop = {}, {}, {}
for g, (runs, grp) in SPEC_GROUPS.items():
    universe = smorf.index[comp_tok.map(lambda s: bool(s & set(runs)))]
    spec_res[g], passed, highest = tissue_specific(universe, grp)
    r = spec_res[g].reindex(universe)
    keep = highest
    if grp == "Brain":
        keep = highest[~smorf["host_gene"].reindex(highest).isin(PITUITARY).to_numpy()]
    spec_ids[g] = keep
    spec_drop[g] = (len(passed) - len(highest), len(highest) - len(keep))
    print(f"  {g:7s} ({grp}): {len(r):,} Comprehensive, {len(spec_res[g]):,} tested, {len(passed):,} pass the "
          f"contrast, {len(keep):,} tissue-specific ({len(passed) - len(highest):,} not highest, "
          f"{len(highest) - len(keep)} pituitary-hosted)")
# C's comparison set (checks: code/tables/sex_effect_checks.py): GENCODE protein-coding genes picked by the same
# muscle-specific rule, so the smORFs' sex x time pattern can be read against canonical muscle-enriched genes
pc_res, pc_passed, pc_ids = tissue_specific(annot.index[annot["gene_type"] == "protein_coding"],
                                            SPEC_GROUPS["muscle"][1])
print(f"  muscle-specific protein-coding genes: {len(pc_res):,} tested, {len(pc_passed):,} pass the contrast, "
      f"{len(pc_ids):,} muscle-specific")

# Exercise-hit flags: carryover that tracks exercise group in kidney (perirenal fat in every RW
# library) and lung (liver, heart): a smORF >= 10x higher in that tissue than in its own is flagged and kept out of
# the highlighted examples. Hypothalamus is instead adjusted (choroid plexus covariate, deseq_Hypothal_adj/).
CONTAM_FOLD = 10
# Exercise cells flagged as artefact (flagged, not excluded). Their results stay in
# every panel and table; only the S6 / S7 examples are not chosen from them, so no example illustrates an
# artefact: cortex and cerebellum F / ZT16 (group-wide dissection shift), kidney and lung M / ZT4 (shared batch
# shift). The kidney / lung F / ZT4 clock shift may be biological (wheel running shifts the clock): eligible.
FLAG_CELLS = {("Cortex", ("F", "ZT16")), ("Cerebel", ("F", "ZT16")), ("Kid", ("M", "ZT4")), ("Lung", ("M", "ZT4")),
              ("inguinWAT", ("M", "ZT4"))}    # iWAT M/ZT4: cell-wide shift (397 at padj < 0.2, 9 at < 0.05)
CONTAM = {"Kid": ["BrownAdip", "inguinWAT", "epididWAT"], "Lung": ["Liver", "Heart"]}
contam_flag = {b: tmean[src].max(axis=1) >= CONTAM_FOLD * tmean[b].clip(lower=0.5) for b, src in CONTAM.items()}

musc = smorf.loc[spec_ids["muscle"]].copy()
allorfs = pd.read_csv(rp.CATALOG / "orfs.csv",
                      usecols=["pan_id", "tissue", "orf_set", "is_smorf", "chrom", "start", "end", "aa_length",
                               "general_smorf_type", "comprehensive_in", "gene_id", "host_gene_name",
                               "blastoff_gene", "aa_seq"], dtype={"is_smorf": str, "gene_id": str})
gst = allorfs[allorfs["pan_id"].isin(musc.index)].groupby("pan_id")["general_smorf_type"].agg(set)
assert (gst.map(len) == 1).all(), "pan_id with more than one general_smorf_type"
musc["group"] = gst.map(lambda x: next(iter(x))).reindex(musc.index)
assert musc["group"].isin(ARCH).all(), sorted(set(musc["group"]) - set(ARCH))
print(f"Muscle-specific Unreviewed smORFs: {len(musc):,}")
VOL_IDS = {g: list(musc.index[musc["group"] == g]) for g in ARCH}
# I-K's pool: every Unreviewed smORF Comprehensive in muscle (not only the muscle-specific)
musc_all = smorf[comp_tok.map(lambda s: "muscle" in s)]

CELLS = [(s, t) for s in SEXES for t in TIMES]          # M/ZT4, M/ZT16, F/ZT4, F/ZT16
tis_cell = {}                                           # B: each bulk tissue's own exercise DESeq2
for _, b, _ in B_PANELS:
    d_ = f"deseq_{b}_adj" if b in CARRYOVER_ADJ else f"deseq_{b}"
    r_ = res if b == "Quad" else pd.read_csv(rp.BULK / d_ / "results.tsv.gz", sep="\t")
    tis_cell[b] = {(s, z): contrast(f"Exercise_{SEX_WORD[s]}_{z}", r_) for s, z in CELLS}
cell_res = tis_cell["Quad"]

# ── Figure S6 examples: one tissue-specific lncRNA / uORF / dORF per tissue ──
# candidates: tissue-specific, non-overlapping lncRNA / uORF / dORF types, ATG start, >= S6_MIN_AA aa, Primary in the
# tissue's Ribo-seq; ranked by their best RW vs Sed padj in that tissue's bulk (adipose: all 3 depots).
# The top S6_SHORT_N per tissue get tracks (code/analysis/smorf_cartoons.py --save-job); the pick is the best-ranked
# whose Ribo-seq passes Figure 5's quality rule in one of the tissue's runs, and whose uORF / dORF host
# transcript carries an annotated CDS.
S6_EX = [("heart", ["Heart"], ["heart"]), ("liver", ["Liver"], ["liver"]), ("kidney", ["Kid"], ["kidney"]),
         ("lung", ["Lung"], ["lung"]), ("brain", ["Cortex", "Cerebel", "Hypothal"], ["brain"]),
         ("adipose", ["BrownAdip", "inguinWAT", "epididWAT"], ["bat", "beige", "wat"])]
EX_TYPES = {"lncRNA", "uORF", "uaORF", "dORF", "daORF"}
HOST_CDS_TYPES = {"uORF", "uaORF", "dORF", "daORF"}
S6_SHORT_N = 25                                         # 10 left lung without an example once M / ZT4 was out
S6_MIN_AA = 10                                          # no 3-6 aa ORFs as examples
MIN_COV, MIN_INFRAME = 0.5, 0.6                         # as figure5.py
S6_SHORTLIST = rp.fig_data("figureS6") / "figureS6_shortlist.tsv"
S6_TRACKS = rp.fig_data("figureS6") / "figureS6_tracks.pkl"
aa_seq = allorfs.drop_duplicates("pan_id").set_index("pan_id")["aa_seq"]
prim_tok = smorf["primary_in"].fillna("").str.split(",").map(set)
s5_rank = {}
for g, bulks, runs in S6_EX:
    ids = pd.Index(spec_ids[g])
    flagged = np.zeros(len(ids), bool)
    for b_ in bulks:
        if b_ in contam_flag:
            flagged |= contam_flag[b_].reindex(ids).fillna(False).to_numpy()
    ok = ids[~flagged & smorf.loc[ids, "smorf_type"].isin(EX_TYPES).to_numpy()
             & prim_tok.reindex(ids).map(lambda v: bool(v & set(runs))).to_numpy()
             & aa_seq.reindex(ids).fillna("").str.startswith("M").to_numpy()
             & (aa_seq.reindex(ids).fillna("").str.len() >= S6_MIN_AA).to_numpy()]
    rows = [r.reindex(ok)[["log2FoldChange", "padj"]].dropna().assign(bulk=b, cell=f"{c[0]} / {c[1]}")
            for b in bulks for c, r in tis_cell[b].items() if (b, c) not in FLAG_CELLS]
    d = pd.concat(rows).rename_axis("pan_id").reset_index()
    s5_rank[g] = d.sort_values("padj").drop_duplicates("pan_id").reset_index(drop=True)
    print(f"  S6 {g}: {len(ok)} candidates (of {len(ids)} tissue-specific); best padj "
          f"{s5_rank[g]['padj'].min():.1e}" if len(s5_rank[g]) else f"  S6 {g}: no candidate")
S6_SHORTLIST.write_text("\n".join(sorted({p for g in s5_rank for p in s5_rank[g]["pan_id"].head(S6_SHORT_N)})) + "\n")
s5_jobs = {}
if S6_TRACKS.exists():
    s5_jobs = sc.load_tracks(S6_TRACKS)


def ribo_quality(job, runs):
    """Best of `runs`: (run, codon coverage, in-frame share) inside the smORF (figure5.py's rule)."""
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


s5_pick = {}
for g, bulks, runs in S6_EX:
    for row in s5_rank[g].head(S6_SHORT_N).itertuples():
        job = s5_jobs.get(row.pan_id)
        if job is None:
            continue
        if smorf.at[row.pan_id, "smorf_type"] in HOST_CDS_TYPES and (job["host"] is None or not job["host"]["cds"]):
            continue
        run, cov, inf = ribo_quality(job, runs)
        if cov >= MIN_COV and inf >= MIN_INFRAME:
            s5_pick[g] = dict(pan=row.pan_id, bulk=row.bulk, cell=row.cell, padj=row.padj, lfc=row.log2FoldChange,
                              run=run, cov=cov, inf=inf, rank=row.Index + 1)
            break
    print(f"  S6 {g} pick: {s5_pick.get(g)}")

# ── I-K picks ────────────────────────────────────────────────────────────────
tc = pd.read_csv(FIG2 / "figure2_tau_clusters.tsv", sep="\t", index_col="gene_id",
                 usecols=["gene_id", "tau_cluster", "Tau", "tau_driver"])
tau = pd.read_csv(FIG2 / "tau_scores.tsv", sep="\t", index_col="gene_id", usecols=["gene_id"] + RNA_COLS)
means = tau.loc[tc.index, RNA_COLS].groupby(tc["tau_cluster"]).mean()
champ, used = {}, set()
for tis in CHAMPIONS:
    col = f"log2RPKM_{tis}"
    others = [c for c in RNA_COLS if c != col]
    cand = means.drop(index=list(used))
    fold = cand[col] / (cand[others].max(axis=1) + 0.01)
    champ[tis] = int(fold.idxmax())
    used.add(champ[tis])
MUSCLE_CLUSTER = champ["Muscle"]
print(f"Muscle tau cluster (figure2 numbering): {MUSCLE_CLUSTER}")

main = {c: contrast(c) for _, c, _ in EX_PANELS}
in_cluster = musc_all.index.isin(tc.index[tc["tau_cluster"] == MUSCLE_CLUSTER])
# pins stay even if a recluster moves them out of the muscle cluster (by choice); auto picks don't
pool = musc_all[(musc_all["smorf_type"] == "lncRNA") & (in_cluster | musc_all.index.isin(list(PINNED.values())))].copy()
pool["in_muscle_cluster"] = pool.index.isin(musc_all.index[in_cluster])
pool = pool.join(tc[["Tau", "tau_driver"]])
for c in main:
    pool[f"{c}_log2FC"] = main[c]["log2FoldChange"].reindex(pool.index)
    pool[f"{c}_padj"] = main[c]["padj"].reindex(pool.index)
pool["baseMean"] = main["Exercise_main"]["baseMean"].reindex(pool.index)
pool.sort_values("Exercise_main_padj").to_csv(CANDIDATES, sep="\t")
print(f"I-K pool (lncRNA, muscle cluster, Comprehensive in muscle): {int(pool['in_muscle_cluster'].sum())}"
      f" + pinned outside it: {', '.join(pool.index[~pool['in_muscle_cluster']]) or 'none'}")

picks, hosts = {}, set()
auto = pool[(pool["tau_driver"] == "Muscle") & pool["in_muscle_cluster"]]   # Tau > 0.9 driven by muscle
for _, c, _ in EX_PANELS:
    if c in PINNED:
        assert PINNED[c] in pool.index, (c, PINNED[c])
        picks[c] = PINNED[c]
        hosts.add(pool.at[PINNED[c], "host_gene"])
        print(f"  {c}: pinned {PINNED[c]} (tau_driver {pool.at[PINNED[c], 'tau_driver']}, "
              f"in muscle cluster: {pool.at[PINNED[c], 'in_muscle_cluster']})")
        continue
    d = auto[(auto[f"{c}_padj"] < PADJ) & ~auto.index.isin(list(picks.values()))].sort_values(f"{c}_padj")
    d = d[~d["host_gene"].fillna(d.index.to_series()).isin(hosts)]
    picks[c] = d.index[0] if len(d) else None
    if len(d):
        hosts.add(d["host_gene"].iloc[0] if isinstance(d["host_gene"].iloc[0], str) and d["host_gene"].iloc[0]
                  else d.index[0])
    print(f"  {c}: {len(d)} eligible, pick {picks[c]}")
pd.Series([p for p in picks.values() if p]).to_csv(PICKS, index=False, header=False)

orfs = allorfs[allorfs["pan_id"].isin([p for p in picks.values() if p])]
orfs = (orfs.assign(_m=orfs["tissue"] != "muscle").sort_values(["pan_id", "_m"])
        .drop_duplicates("pan_id").set_index("pan_id"))


def coord(p):
    r = orfs.loc[p]
    return f"{r['chrom']}:{int(r['start']) + 1}-{int(r['end'])}"


# volcano axis limits (defined here, not under drawing)
def volcano_lims(*id_sets, cres):
    """Axis limits (|log2 FC|, -log10 padj) over every cell of one or more row sets: 99.5th percentiles."""
    d = [r.reindex(pd.Index(ids)).dropna(subset=["padj"]) for ids in id_sets for r in cres.values()]
    allfc = np.concatenate([v["log2FoldChange"].to_numpy() for v in d])
    ally = np.concatenate([-np.log10(v["padj"].to_numpy()) for v in d])
    xl = max(1.0, np.ceil(np.nanpercentile(np.abs(allfc), 99.5))) if allfc.size else 1.0
    yl = max(2.0, np.ceil(np.nanpercentile(ally, 99.5) * 1.05)) if ally.size else 2.0
    return xl, yl


def cell_counts(ids, cres, lims):
    """volcano_grid's per-cell stats without drawing: (plotted, up, down, up < PADJ2, down < PADJ2, clipped)."""
    xl, yl = lims
    out = {}
    for k, r in cres.items():
        v = r.reindex(pd.Index(ids)).dropna(subset=["padj"])
        sig, sig2, upw = v["padj"] < PADJ, v["padj"] < PADJ2, v["log2FoldChange"] > 0
        out[k] = (len(v), int((sig & upw).sum()), int((sig & ~upw).sum()), int((sig2 & upw).sum()),
                  int((sig2 & ~upw).sum()),
                  int(((v["log2FoldChange"].abs() > xl) | (-np.log10(v["padj"]) > yl)).sum()))
    return out


# ── drawing ──────────────────────────────────────────────────────────────────
plt.rcParams.update({"font.family": "Arial", "font.size": T_TXT, "axes.linewidth": LW,
                     "xtick.major.width": LW, "ytick.major.width": LW, "xtick.major.size": 2,
                     "ytick.major.size": 2, "xtick.labelsize": T_TXT, "ytick.labelsize": T_TXT,
                     "xtick.major.pad": 1.5, "ytick.major.pad": 1.5, "pdf.fonttype": 42,
                     "text.color": TXT, "axes.labelcolor": TXT, "xtick.color": TXT, "ytick.color": TXT})
fig = plt.figure(figsize=(W, H))


def iax(x, y, w, h, f=None):
    f = f or fig
    fw, fh = f.get_size_inches()
    return f.add_axes([x / fw, 1 - (y + h) / fh, w / fw, h / fh])


def ftext(f, x, y, s, **kw):
    fw, fh = f.get_size_inches()
    return f.text(x / fw, 1 - y / fh, s, **kw)


def tag(x, y, letter, f=None):
    ftext(f or fig, x, y, letter, fontsize=T_TAG, fontweight="bold", va="top", ha="left", color=TXT)


# A: schematic. Bulk RNA-seq design -> tissue-specific -> RW vs Sed -> MetaMEx (icons as Figure 1 A)
from matplotlib.colors import LinearSegmentedColormap, to_rgba  # noqa: E402
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch  # noqa: E402

x0, y0 = 0.0, ROW_Y[0]
tag(x0, y0, "A")
SW_, SH_ = A_W - 0.12, ROW_H[0] - 0.06
sa = iax(x0, y0 + 0.17, SW_, SH_)                         # below tag A and the card top
sa.set_axis_off()
sa.set_xlim(0, SW_)
sa.set_ylim(SH_, 0)                                     # inches, y down
BX, BW_ = 0.08, SW_ - 0.16                              # inside the schematic card


def sbox(top, h, lines):
    sa.add_patch(FancyBboxPatch((BX, top), BW_, h, boxstyle="round,pad=0,rounding_size=0.03",
                                fc="white", ec=TXT, lw=0.8))
    lh = 0.105
    for k, ln in enumerate(lines):
        sa.text(BX + BW_ / 2, top + h / 2 + (k - (len(lines) - 1) / 2) * lh, ln, fontsize=T_TXT,
                ha="center", va="center")
    return top + h


def sarrow(y_a, y_b):
    sa.add_patch(FancyArrowPatch((BX + BW_ / 2, y_a), (BX + BW_ / 2, y_b), arrowstyle="-|>", mutation_scale=6,
                                 lw=0.8, color=TXT, shrinkA=0, shrinkB=0))


def wheel(x, y, r=0.05):
    sa.add_patch(Ellipse((x, y), 2 * r, 2 * r, fc="none", ec=TXT, lw=0.6))
    sa.plot([x - 0.7 * r, x + 0.7 * r], [y + 0.7 * r, y - 0.7 * r], color=TXT, lw=0.5)
    sa.plot([x, x - 0.6 * r, x + 0.6 * r], [y, y + 1.15 * r, y + 1.15 * r], color=TXT, lw=0.6)


def clock(x, y, r=0.05):
    sa.add_patch(Ellipse((x, y), 2 * r, 2 * r, fc="white", ec=TXT, lw=0.8))
    sa.plot([x, x], [y, y - 0.7 * r], color=TXT, lw=0.6)
    sa.plot([x, x + 0.5 * r], [y, y], color=TXT, lw=0.6)


# box 1: bulk RNA-seq + the design icons
b1, h1, gap_, hb_ = 0.0, 0.72, 0.06, 0.24
sa.add_patch(FancyBboxPatch((BX, b1), BW_, h1, boxstyle="round,pad=0,rounding_size=0.03", fc="white", ec=TXT,
                            lw=0.8))
sa.text(BX + BW_ / 2, b1 + 0.09, f"Bulk RNA-seq, {len(B_PANELS)} tissues", fontsize=T_TXT, ha="center", va="center")
iy = b1 + 0.23
ix = BX + 0.08
wheel(ix, iy)
sa.text(ix + 0.08, iy, "RW / Sed", fontsize=T_TXT, ha="left", va="center")
clock(ix + 0.57, iy)
sa.text(ix + 0.65, iy, "ZT4 / ZT16", fontsize=T_TXT, ha="left", va="center")
iy2 = b1 + 0.38
sa.text(ix - 0.03, iy2, "♂", fontsize=T_TTL, ha="center", va="center", color="#5aa0d0")
sa.text(ix + 0.05, iy2, "♀", fontsize=T_TTL, ha="center", va="center", color="#f08090")
sa.text(ix + 0.13, iy2, "M / F;  n = 3 per group", fontsize=T_TXT, ha="left", va="center")
# muscle in Figure 4 is quadriceps, in the bulk RNA and the Ribo-seq
sa.text(BX + BW_ / 2, b1 + 0.575, "Muscle = quadriceps\n(RNA-seq and Ribo-seq)", fontsize=T_TXT, ha="center",
        va="center", linespacing=1.15)
sarrow(b1 + h1, b1 + h1 + gap_)
b2 = sbox(b1 + h1 + gap_, hb_, ["Tissue-specific smORFs", "vs the other tissues"])
sarrow(b2, b2 + gap_)
b3 = sbox(b2 + gap_, hb_, ["RW vs Sed", "within each sex and ZT"])
sarrow(b3, b3 + gap_)
b4 = sbox(b3 + gap_, hb_, ["Muscle checked against", "MetaMEx training genes"])
# A on the grey schematic card (all figures); the tag stays left of it
ct.schematic_card(fig, x0, y0 + 0.12, SW_, b4 + 0.10)


# volcano grids: one 2x2 RW vs Sed grid per gene set (B), tissue (Figure S6) or muscle architecture (D-I)
def volcano_grid(letter, title, ids, cres, x0, y0, h, f=None, tint=None, gw=None, lims=None, lm=0.30, rm=0.13,
                 top=0.32, ylab=True, sexlab=True, counts=False, labels=None):
    """2 x 2 RW vs Sed volcanoes (rows M, F; columns ZT4, ZT16). lims = shared (xl, yl); ylab False drops the
    y label and tick labels (a grid right of another on the same y scale); counts writes n up / n down at
    padj < PADJ in each volcano's top corners, above the points; labels = {row id: name} marked and named in
    every volcano, stacked down the left edge with leader lines, top point first (B)."""
    f, gw = f or fig, gw or GRID
    ids = pd.Index(ids)
    if letter:
        tag(x0, y0, letter, f)
    if title:
        ftext(f, x0 + 0.17, y0, title, fontsize=T_TTL, va="top", ha="left", color=TXT)
    gap, rgap = 0.06, 0.06
    mw = (gw - lm - rm - gap - 0.04) / 2
    mh = (h - top - rgap - 0.27) / 2
    d = {k: r.reindex(ids).dropna(subset=["padj"]) for k, r in cres.items()}
    xl, yl = lims or volcano_lims(ids, cres=cres)
    ytop = yl * (1.3 if counts else 1.04)                # headroom for the counts
    stats = {}
    for i, (s, t) in enumerate(CELLS):
        r, c = divmod(i, 2)
        a = iax(x0 + lm + c * (mw + gap), y0 + top + r * (mh + rgap), mw, mh, f)
        if tint:
            a.set_facecolor(to_rgba(tint, TINT_ALPHA))
        v = d[(s, t)]
        fc = v["log2FoldChange"].clip(-xl, xl)
        y = (-np.log10(v["padj"])).clip(upper=yl)
        sig, sig2 = v["padj"] < PADJ, v["padj"] < PADJ2
        upw = v["log2FoldChange"] > 0
        col = np.where(sig, np.where(upw, UP, DOWN), np.where(sig2, np.where(upw, UP2, DOWN2), NS))
        o = np.argsort(sig.to_numpy() * 2 + sig2.to_numpy(), kind="stable")   # stronger tier on top
        a.scatter(fc.to_numpy()[o], y.to_numpy()[o], s=1.8, c=col[o], linewidths=0, zorder=3)
        lab = sorted(((g, nm) for g, nm in (labels or {}).items() if g in v.index), key=lambda q: -y[q[0]])
        for (g, nm), ly in zip(lab, np.linspace(0.80, 0.14, len(lab)) * ytop if len(lab) > 1 else [0.5 * ytop]):
            k = v.index.get_loc(g)
            a.scatter(fc[g], y[g], s=7, c=[col[k]], edgecolors=TXT, linewidths=0.5, zorder=5)
            a.annotate(nm, (fc[g], y[g]), xytext=(-xl * 1.0, ly), textcoords="data", fontsize=T_TXT,
                       style="italic", ha="left", va="center", color=TXT, zorder=6,
                       bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.85),
                       arrowprops=dict(arrowstyle="-", lw=0.4, color=TXT, shrinkA=0.5, shrinkB=2,
                                       relpos=(1, 0.5)))
        a.axhline(-np.log10(PADJ), color=TXT, lw=0.5, ls=(0, (2, 1.5)), zorder=2)
        a.axhline(-np.log10(PADJ2), color="#7f7f7f", lw=0.5, ls=(0, (0.6, 1.2)), zorder=2)
        a.axvline(0, color="#7f7f7f", lw=0.5, ls=(0, (2, 1.5)), zorder=2)
        a.set_xlim(-xl * 1.05, xl * 1.05)
        a.set_ylim(0, ytop)
        if not r:
            a.set_title(t, fontsize=T_TXT, pad=1.5)
        yt = matplotlib.ticker.MaxNLocator(nbins=3, integer=True).tick_values(0, yl * 1.04)
        a.set_yticks(yt[(yt >= 0) & (yt <= yl * 1.04)])      # no tick in the counts' headroom
        if c or not ylab:
            a.set_yticklabels([])
        if c and sexlab:
            a.text(1.04, 0.5, s, transform=a.transAxes, fontsize=T_TXT, ha="left", va="center")
        xt = max(q for q in (0.5, 1, 2, 3, 4, 5, 6, 8, 10) if q <= 0.75 * xl)   # 3 ticks, clear of the edges
        a.set_xticks([-xt, 0, xt])
        a.set_xticklabels([] if not r else [f"{-xt:g}".replace("-", "−"), "0", f"{xt:g}"])
        n_up, n_dn = int((sig & upw).sum()), int((sig & ~upw).sum())
        if counts:
            a.text(0.04, 0.97, f"{n_dn:,}", transform=a.transAxes, fontsize=T_TXT, ha="left", va="top", color=DOWN)
            a.text(0.96, 0.97, f"{n_up:,}", transform=a.transAxes, fontsize=T_TXT, ha="right", va="top", color=UP)
        stats[(s, t)] = (len(v), n_up, n_dn, int((sig2 & upw).sum()), int((sig2 & ~upw).sum()),
                         int(((v["log2FoldChange"].abs() > xl) | (-np.log10(v["padj"]) > yl)).sum()))
    ftext(f, x0 + lm + mw + gap / 2, y0 + h - 0.03, "log$_2$ FC (RW / Sed)", fontsize=T_TXT, ha="center",
          va="bottom")
    if ylab:
        ftext(f, x0 + 0.02, y0 + top + mh + rgap / 2, "−log$_{10}$ padj", fontsize=T_TXT, rotation=90, ha="left",
              va="center")
    return stats


def dot(c, lab):
    return Line2D([], [], ls="", marker="o", ms=3, mfc=c, mec="none", label=lab)


def key_strip(f, y, note=None):
    """One-line volcano key at y (inches from the top)."""
    fw, fh = f.get_size_inches()
    t = ftext(f, 0.17, y, "RW vs Sed:", fontsize=T_TXT, va="center", ha="left", color=TXT)
    x = t.get_window_extent(f.canvas.get_renderer()).x1 / f.dpi + 0.08
    vleg = [dot(UP, f"Up, padj < {PADJ:g}"), dot(UP2, f"< {PADJ2:g}"), dot(DOWN, f"Down, padj < {PADJ:g}"),
            dot(DOWN2, f"< {PADJ2:g}"), dot(NS, "n.s.")]
    f.legend(handles=vleg, loc="center left", bbox_to_anchor=(x / fw, 1 - y / fh), ncol=5, frameon=False,
             fontsize=T_TXT, handletextpad=0.1, columnspacing=0.9, borderaxespad=0, borderpad=0)
    if note:
        ftext(f, fw - 0.1, y, note, fontsize=T_TXT, va="center", ha="right", color=TXT)


# C: MetaMEx endurance-training genes (code/analysis/metamex_meta.py) in our quad cells; rule fixed on MetaMEx
# alone: FDR < 0.01 in >= 10 of the 14 WT endurance contrasts, 5 largest up / down
LFC_CMAP = LinearSegmentedColormap.from_list("updown", [DOWN, "white", UP])
LFC_CAP = 1.0
gname = annot[annot["gene_type"] != "smORF"].reset_index().drop_duplicates("gene_name").set_index("gene_name")["gene_id"]
meta = pd.read_csv(DATA / "metamex" / "mouse_training_meta.tsv", sep="\t")
robust = meta[(meta["FDR"] < 0.01) & (meta["k"] >= 10)]
EX_GENES = pd.concat([robust[robust["logFC"] > 0].nlargest(5, "logFC"),
                      robust[robust["logFC"] < 0].nsmallest(5, "logFC")])
# agreement: every MetaMEx FDR < 0.05 gene against our quad LFCs
msig = meta[meta["FDR"] < 0.05].assign(gene_id=lambda m: m["symbol"].map(gname)).dropna(subset=["gene_id"])
conc = {}
for cname, r in [("Exercise_main", contrast("Exercise_main"))] + [(f"Exercise_{SEX_WORD[s]}_{t}", cell_res[(s, t)])
                                                                  for s, t in CELLS]:
    j = msig.join(r[["log2FoldChange"]], on="gene_id").dropna(subset=["log2FoldChange"])
    conc[cname] = (len(j), j["logFC"].corr(j["log2FoldChange"], method="spearman"),
                   float((np.sign(j["logFC"]) == np.sign(j["log2FoldChange"])).mean()))
print("MetaMEx concordance (n, Spearman, sign agreement):", {k: (n, round(rho, 3), round(sg, 3))
                                                            for k, (n, rho, sg) in conc.items()})


def lfc_heat(a, z, star, xlabels, ylabels):
    a.pcolormesh(np.clip(z, -LFC_CAP, LFC_CAP), cmap=LFC_CMAP, vmin=-LFC_CAP, vmax=LFC_CAP,
                 edgecolors="white", linewidth=0.5)
    a.set_xlim(0, z.shape[1])
    a.set_ylim(z.shape[0], 0)
    for (i, j), s in np.ndenumerate(star):
        if s:
            a.text(j + 0.5, i + 0.62, s, ha="center", va="center", fontsize=T_TXT, color=TXT)
    a.set_xticks(np.arange(z.shape[1]) + 0.5)
    a.set_xticklabels(xlabels, rotation=90, fontsize=T_TXT)
    a.set_yticks(np.arange(z.shape[0]) + 0.5)
    a.set_yticklabels(ylabels, fontsize=T_TXT, style="italic")
    a.tick_params(length=0, pad=1.5)
    for sp in a.spines.values():
        sp.set_linewidth(LW)


x0, y0 = W - C_W, ROW_Y[0]                                # C: right of B's volcanoes
tag(x0, y0, "C")
fig.text((x0 + 0.17) / W, 1 - y0 / H, "Training genes (MetaMEx)", fontsize=T_TTL, va="top", ha="left")
fig.text((x0 + 0.17) / W, 1 - (y0 + 0.14) / H, f"Quad RW vs Sed; ρ over\n{conc['Exercise_main'][0]:,} "
         f"MetaMEx genes", fontsize=T_TXT, va="top", ha="left", linespacing=1.1)
ze = np.full((len(EX_GENES), len(CELLS) + 1), np.nan)
se_ = np.full(ze.shape, "", dtype=object)
for i, sym in enumerate(EX_GENES["symbol"]):
    for j, c in enumerate(CELLS):
        r = cell_res[c]
        if sym in gname.index and gname[sym] in r.index and pd.notna(r.at[gname[sym], "padj"]):
            ze[i, j] = r.at[gname[sym], "log2FoldChange"]
            p_ = r.at[gname[sym], "padj"]
            se_[i, j] = "*" if p_ < PADJ else ("·" if p_ < PADJ2 else "")
    ze[i, -1] = EX_GENES["logFC"].iloc[i]
CWb, RHb = 0.16, 0.085
hx, hy = x0 + 0.53, y0 + 0.52
a = iax(hx, hy, CWb * ze.shape[1], RHb * len(EX_GENES))
lfc_heat(a, ze, se_, [f"{s} {t}" for s, t in CELLS] + ["MetaMEx"], list(EX_GENES["symbol"]))
a.axvline(len(CELLS), color="black", lw=1.0)
for j, (s, t) in enumerate(CELLS):                        # per-cell agreement with MetaMEx
    a.text(j + 0.5, -0.25, f"{conc[f'Exercise_{SEX_WORD[s]}_{t}'][1]:.2f}".replace("0.", ".", 1), ha="center", va="bottom",
           fontsize=T_TXT, color=TXT)
a.text(-0.15, -0.25, "ρ", ha="right", va="bottom", fontsize=T_TXT, color=TXT)
cb = iax(hx + CWb * ze.shape[1] + 0.13, hy + 0.3, 0.07, 0.45)
cb.imshow(np.linspace(LFC_CAP, -LFC_CAP, 100)[:, None], aspect="auto", cmap=LFC_CMAP, vmin=-LFC_CAP,
          vmax=LFC_CAP, extent=(0, 1, -LFC_CAP, LFC_CAP))
cb.set_xticks([])
cb.yaxis.tick_right()
cb.set_yticks([-1, 0, 1])
cb.set_yticklabels(["≤−1", "0", "≥1"])
cb.tick_params(labelsize=T_TXT, length=2, width=LW, pad=1)
for sp in cb.spines.values():
    sp.set_linewidth(LW)
cb.set_title("log$_2$ FC", fontsize=T_TXT, pad=3, color=TXT)

# B (checks: code/tables/sex_effect_checks.py): the protein-coding genes picked by the smORFs'
# muscle-specific rule, same quad RW vs Sed contrasts, so D-I's sex x time pattern reads against canonical
# muscle-enriched genes. The fast-fibre genes behind the female drop are labelled in every cell. The muscle-specific
# smORFs are no longer drawn as one grid beside them (D-I split them by architecture); their counts are still
# computed for the statistics file and Figure S6's table.
FAST_FIBRE = ["Myh4", "Actn3", "Pvalb", "Mylpf", "Tnnt3"]
_pc = annot[annot["gene_type"] == "protein_coding"]
ff_ids = {g: _pc.at[g, "gene_name"] for g in _pc.index[_pc["gene_name"].isin(FAST_FIBRE)]}
assert len(ff_ids) == len(FAST_FIBRE) and set(ff_ids) <= set(pc_ids), ff_ids
tis_stats = {}
b_lims = volcano_lims(pc_ids, cres=cell_res)
pc_stats = volcano_grid("B", f"Muscle-specific protein-coding genes, Quad (n = {len(pc_ids):,})", pc_ids, cell_res,
                        A_W, ROW_Y[0], ROW_H[0], gw=W - A_W - C_W, lims=b_lims, counts=True, labels=ff_ids)
sm_lims = volcano_lims(spec_ids["muscle"], cres=cell_res)
tis_stats["Quad"] = cell_counts(spec_ids["muscle"], cell_res, sm_lims)
key_strip(fig, ROW_Y[0] + ROW_H[0] + KEY_H / 2, "TrEMBL+: reads shared with the host CDS (-O)")
volc_stats = {}
for i, (letter, grp) in enumerate(VOLC_PANELS):
    r_, c_ = divmod(i, 3)
    mark = "+" if grp == "TrEMBL" else ""              # counts shared with the host CDS (key note)
    name = grp if grp == "TrEMBL" else grp.lower()
    volc_stats[grp] = volcano_grid(letter, f"Muscle {name}{mark} smORFs (n = {len(VOL_IDS[grp]):,})",
                                   VOL_IDS[grp], cell_res, c_ * GRID, ROW_Y[1 + r_], ROW_H[1 + r_])



# I-K: normalized counts box plot, quadriceps Ribo-seq below
jobs = {}
if TRACKS.exists():
    jobs = sc.load_tracks(TRACKS)
FONTS = {"end": T_TXT, "tick": T_TXT, "label": T_TXT, "legend": T_TXT, "caption": T_TXT,
         "header": T_TTL, "header_right": T_TXT}
FS, GUT, TRACK_H = 0.6, 0.62, 0.54
BOX_Y, BOX_H = 0.56, 0.60
renderer = fig.canvas.get_renderer()


def box_panel(a, p, nm=None, smp=None, ylabel="Normalized counts"):
    nm = norm if nm is None else nm
    smp = samples if smp is None else smp
    v = nm.loc[p]
    pos, ticks, labs = 0.0, [], []
    for ti, t in enumerate(TIMES):
        for s in SEXES:
            for g in GROUPS:
                y = v[smp.index[(smp["Time"] == t) & (smp["Sex"] == s) & (smp["Group"] == g)]]
                a.boxplot([y.to_numpy()], positions=[pos], widths=0.62, patch_artist=True, showfliers=False,
                          boxprops=dict(facecolor=GROUP_FILL[g], edgecolor=TXT, lw=0.5),
                          medianprops=dict(color="white" if g == "RW" else TXT, lw=0.8),
                          whiskerprops=dict(color=TXT, lw=0.5), capprops=dict(color=TXT, lw=0.5))
                jit = np.linspace(-0.12, 0.12, len(y))
                a.scatter(pos + jit, y, s=5, marker=SEX_MARK[s], facecolors="white", edgecolors=TXT,
                          linewidths=0.5, zorder=4)
                pos += 1
            ticks.append(pos - 1.5)
            labs.append(s)
            pos += 0.4
        if ti == 0:
            a.axvline(pos - 0.2, color="#7f7f7f", lw=0.5)
        pos += 0.4
    a.set_xticks(ticks)
    a.set_xticklabels(labs)
    a.set_xlim(-0.7, pos - 0.7)
    a.set_ylim(0, None)
    a.set_ylabel(ylabel, labelpad=1)
    a.locator_params(axis="y", nbins=4)
    for side in ("top", "right"):
        a.spines[side].set_visible(False)
    for ti, t in enumerate(TIMES):
        a.text((ti + 0.5) / 2, 1.0, t, transform=a.transAxes, fontsize=T_TXT, ha="center", va="bottom")


for i, (letter, c, word) in enumerate(EX_PANELS):
    x0, y0 = i * EXW, ROW_Y[3]
    p = picks[c]
    tag(x0, y0, letter)
    if p is None:
        fig.text((x0 + EXW / 2) / W, 1 - (y0 + 0.6) / H, f"No muscle lncRNA smORF at padj < {PADJ} ({word})",
                 fontsize=T_TXT, ha="center")
        continue
    gene = annot.at[p, "host_gene"] if isinstance(annot.at[p, "host_gene"], str) else p
    gene = jobs[p]["r"]["gene_label"] if p in jobs else gene
    t1 = fig.text((x0 + 0.17) / W, 1 - y0 / H, gene, fontsize=T_TTL, style="italic", va="top", ha="left")
    gx = t1.get_window_extent(renderer).x1 / fig.dpi
    fig.text((gx + 0.04) / W, 1 - y0 / H, f"{int(orfs.at[p, 'aa_length'])} aa", fontsize=T_TTL,
             va="top", ha="left")
    pa = pool.loc[p]
    st = ", ".join(f"{w.lower()} {pa[f'{cc}_padj']:.1e}" for _, cc, w in EX_PANELS if pa[f"{cc}_padj"] < PADJ)
    fig.text((x0 + 0.17) / W, 1 - (y0 + 0.13) / H, coord(p), fontsize=T_TXT, va="top", ha="left")
    fig.text((x0 + 0.17) / W, 1 - (y0 + 0.24) / H, f"{word} effect; padj {st}", fontsize=T_TXT,
             va="top", ha="left")
    a = iax(x0 + 0.42, y0 + BOX_Y, EXW - 0.5, BOX_H)
    box_panel(a, p)
    ty = y0 + BOX_Y + BOX_H + 0.2
    if p in jobs:
        job = jobs[p]
        sc.draw_panel(fig, (x0 + 0.04, H - ty - TRACK_H, EXW - 0.08, TRACK_H), job["r"], job["host"],
                      job["blocks"], job["segs"], job["counts"], labels={"muscle": "Quad\nRibo-seq"}, ink=TXT,
                      muted=TXT, fs=FS, fonts=FONTS, gutter=GUT, t_row="fill", true_row=False, header=False,
                      tissues=["muscle"], legend=False, caption=False, min_share=0.5, scale_smorf=True,
                      zero_tick=False)
    else:
        fig.text((x0 + EXW / 2) / W, 1 - (ty + TRACK_H / 2) / H, "run code/analysis/smorf_cartoons.py --save-job",
                 fontsize=T_TXT, ha="center", va="center")

# I-K bottom line: box fill (Sed / RW), then the Ribo-seq track key
from matplotlib.patches import Patch  # noqa: E402
bleg = fig.legend(handles=[Patch(fc=GROUP_FILL[g], ec=TXT, lw=0.5) for g in GROUPS], labels=GROUPS,
                  loc="lower left", bbox_to_anchor=(0.15 / W, 0.01 / H), ncol=2, frameon=False,
                  fontsize=T_TXT, handlelength=1.4, handleheight=0.7, handletextpad=0.4,
                  columnspacing=1.0, borderaxespad=0, borderpad=0)
leg_x = bleg.get_window_extent(renderer).x1 / fig.dpi + 0.3
if jobs:
    _h, _l = sc.key_items(tissues=["muscle"])
    fig.legend(handles=_h, labels=_l, handler_map=sc.KEY_HANDLER,
               loc="lower left", bbox_to_anchor=(leg_x / W, 0.01 / H), ncol=len(_h), frameon=False,
               fontsize=T_TXT, handlelength=1.4, handleheight=0.7, handletextpad=0.4,
               columnspacing=1.0, borderaxespad=0, borderpad=0)
    fig.text((W - 0.1) / W, 0.01 / H, "Ribo-seq: P-sites/nt per million CDS P-sites; y max = 95th "
             "pct of the smORF", fontsize=T_TXT, ha="right", va="bottom", color=TXT)


# ── Figures S6 and S7: the other tissues (volcanoes as C) and one example each ─────────────────
# S6 = the single-tissue groups (heart, liver, kidney, lung); S7 = brain (3 regions) and adipose (3 depots),
# each a row of grids over one example. s5_example / supp_key draw on the module-level
# figS and HS, rebound for each figure.
S6_VH, S6_EH, S6_AH = 1.6, 1.95, 2.08                 # volcano rows, example row, multi-region example row
BULK_DIR = {"Quad": "deseq_quad"} | {b: f"deseq_{b}_adj" if b in CARRYOVER_ADJ else f"deseq_{b}"
                                      for _, b, _ in B_PANELS if b != "Quad"}
DEPOT = {"BrownAdip": "BAT", "inguinWAT": "iWAT", "epididWAT": "eWAT", "Heart": "heart", "Liver": "liver",
         "Cortex": "cortex", "Cerebel": "cerebellum", "Hypothal": "hypothalamus", "Kid": "kidney", "Lung": "lung"}
RIBO_LAB = {"heart": "Heart\nRibo-seq", "liver": "Liver\nRibo-seq", "brain": "Brain\nRibo-seq",
            "kidney": "Kidney\nRibo-seq", "lung": "Lung\nRibo-seq",
            "bat": "BAT cells", "beige": "Beige cells", "wat": "WAT cells"}   # adipose: cultured adipocytes,
                                                                            # not the depots of the boxes above
first = allorfs.drop_duplicates("pan_id").set_index("pan_id")


def bulk_norm(b, p):
    d = rp.BULK / BULK_DIR[b]
    n = pd.read_csv(d / "normalized_counts.tsv.gz", sep="\t", index_col="gene_id")
    smp = pd.read_csv(d / "samples.tsv", sep="\t", index_col="sample")
    return n.loc[[p]], smp


def s5_example(letter, g, x0, y0, w, box_bulks, track_h):
    pk = s5_pick.get(g)
    tag(x0, y0, letter, figS)
    if pk is None:
        ftext(figS, x0 + w / 2, y0 + 0.6, "run code/analysis/smorf_cartoons.py --save-job", fontsize=T_TXT, ha="center")
        return
    p, job = pk["pan"], s5_jobs[pk["pan"]]
    r0 = first.loc[p]
    t1 = ftext(figS, x0 + 0.17, y0, job["r"]["gene_label"], fontsize=T_TTL, style="italic", va="top", ha="left")
    gx = t1.get_window_extent(figS.canvas.get_renderer()).x1 / figS.dpi
    ftext(figS, gx + 0.04, y0, f"{smorf.at[p, 'smorf_type']}, {int(r0['aa_length'])} aa", fontsize=T_TTL,
          va="top", ha="left")
    ftext(figS, x0 + 0.17, y0 + 0.13, f"{r0['chrom']}:{int(r0['start']) + 1}-{int(r0['end'])}", fontsize=T_TXT,
          va="top", ha="left")
    where = f"{DEPOT[pk['bulk']]} " if len(box_bulks) > 1 else ""
    ftext(figS, x0 + 0.17, y0 + 0.24, f"RW vs Sed, {where}{pk['cell']}: log$_2$ FC {pk['lfc']:+.2f}, "
          f"padj {pk['padj']:.1e}", fontsize=T_TXT, va="top", ha="left")
    bw = w / len(box_bulks)
    for k, b in enumerate(box_bulks):
        nm, smp = bulk_norm(b, p)
        a = iax(x0 + k * bw + 0.42, y0 + BOX_Y, bw - 0.5, BOX_H, figS)
        box_panel(a, p, nm, smp, ylabel="Normalized counts" if k == 0 else "")
        if len(box_bulks) > 1:
            a.text(0.0, 1.17, DEPOT[b], transform=a.transAxes, fontsize=T_TXT, ha="left", va="bottom")
    ty = y0 + BOX_Y + BOX_H + 0.2
    runs = [rr for gg, _, rr in S6_EX if gg == g][0]
    sc.draw_panel(figS, (x0 + 0.04, HS - ty - track_h, w - 0.08, track_h), job["r"], job["host"], job["blocks"],
                  job["segs"], job["counts"], labels={t: RIBO_LAB[t] for t in runs}, ink=TXT, muted=TXT, fs=FS,
                  fonts=FONTS, gutter=GUT + (0.2 if "bat" in runs else 0.0), t_row="fill", true_row=False, header=False, tissues=runs, legend=False,
                  caption=False, min_share=0.5, scale_smorf=True, zero_tick=False)




def supp_key_volcano(key_y):
    """Key for a supplement of volcano grids only (no Ribo-seq tracks): the point tiers alone."""
    key_strip(figS, key_y + 0.08)


def supp_key(key_y, runs):
    key_strip(figS, key_y + 0.08)
    ftext(figS, 0.17, key_y + 0.22, "Ribo-seq: P-sites/nt per million CDS P-sites; y max = 95th pct of the "
          "smORF, taller bars clipped", fontsize=T_TXT, va="center", ha="left", color=TXT)
    sleg = figS.legend(handles=[Patch(fc=GROUP_FILL[g], ec=TXT, lw=0.5) for g in GROUPS], labels=GROUPS,
                       loc="lower left", bbox_to_anchor=(0.15 / W, 0.01 / HS), ncol=2, frameon=False,
                       fontsize=T_TXT, handlelength=1.4, handleheight=0.7, handletextpad=0.4,
                       columnspacing=1.0, borderaxespad=0, borderpad=0)
    sx = sleg.get_window_extent(figS.canvas.get_renderer()).x1 / figS.dpi + 0.3
    _h, _l = sc.key_items(tissues=runs)
    figS.legend(handles=_h, labels=_l, handler_map=sc.KEY_HANDLER, loc="lower left",
                bbox_to_anchor=(sx / W, 0.01 / HS), ncol=len(_h), frameon=False, fontsize=T_TXT, handlelength=1.4,
                handleheight=0.7, handletextpad=0.4, columnspacing=0.8, borderaxespad=0, borderpad=0)


def grid(letter, g, b, title, x0, y0):
    tis_stats[b] = volcano_grid(letter, f"{title} (n = {len(spec_ids[g]):,})", spec_ids[g], tis_cell[b],
                                x0, y0, S6_VH, f=figS, tint=TINT[b])


# S6: all ten tissue grids, three per row, in the Figure 1 tissue order.
# The last row holds one grid, so the key sits just under it rather than a row's depth below.
S6_ROWS = -(-len(S6_PANELS) // 3)                      # ceil: 4 rows for 10 grids
SY = [0.02 + r * S6_VH for r in range(S6_ROWS)]
HS = SY[-1] + S6_VH + 0.45
figS = plt.figure(figsize=(W, HS))
for i, (letter, g, b, title) in enumerate(S6_PANELS):
    r_, c_ = divmod(i, 3)
    grid(letter, g, b, title, c_ * GRID, SY[r_])
supp_key_volcano(SY[-1] + S6_VH)
figS6 = figS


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
    print(f"wrote {out}.pdf / .tif / .png")


save(fig, OUT)
save(figS6, S6DIR / "figureS6")


# ---- figure4_statistics.md ----------------------------------------------------------
def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


sig_counts = []
for nm in res["contrast"].unique():
    r = contrast(nm)
    ok = r["padj"] < PADJ
    sig_counts.append([nm, f"{int(ok.sum()):,}", f"{int(ok[r.index.isin(musc_all.index)].sum()):,}"])
L = ["# Figure 4 statistics", "",
     f"_Generated by code/figures/figure4.py on {pd.Timestamp.now():%Y-%m-%d %H:%M}._", "",
     "## DESeq2 (code/analysis/deseq_quad.R)", "",
     "24 quadriceps libraries, 3 per sex x group x time. Design ~ Sex * Group * Time (references "
     "M, Sed, ZT16), rows with total count >= 5, fitType local, poscounts size factors on GENCODE "
     "genes only (smORF rows share reads with their host gene under featureCounts -O). Main effects "
     "are equal-cell-weighted (1, 0.5, 0.5, 0.25).", "",
     md_table(["Contrast", "padj < 0.05, all rows", "muscle-Comprehensive smORFs"], sig_counts), "",
     "## C: MetaMEx training genes (code/analysis/metamex_meta.py)", "",
     "MetaMEx (Pillon et al. 2020) mouse training statistics, random-effects meta-analysis of the 14 wild-type "
     "endurance contrasts (treadmill, wheel, swim); results/figures/figure4/data/metamex/. Genes: meta FDR < 0.01 and measured in >= 10 "
     "of the 14 contrasts, the 5 largest increases and decreases (rule fixed on MetaMEx alone). Agreement: Spearman rho "
     "between the meta logFC and our quad log2 FC over every MetaMEx FDR < 0.05 gene we tested.", "",
     md_table(["Gene", "MetaMEx log2 FC", "MetaMEx FDR", "Contrasts"],
              [[g.symbol, f"{g.logFC:+.2f}", f"{g.FDR:.1e}", g.k] for g in EX_GENES.itertuples()]), "",
     md_table(["Quad contrast", "Genes", "Spearman rho", "Same direction"],
              [[k, f"{n:,}", f"{rho:.2f}", f"{100 * sg:.0f}%"] for k, (n, rho, sg) in conc.items()]), "",
     "## Figure 4 D-I and Figure S6: tissue-specific smORFs, exercise (code/analysis/deseq_tissues.R, deseq_quad.R <Tissue>)", "",
     "Groups (Ribo-seq runs -> bulk): heart Heart, muscle Quad, liver Liver, kidney Kid, lung Lung, "
     "brain (C57BL/6 brain, GSE94982) -> Cortex, Cerebel and Hypothal, adipose = the BAT, beige and WAT runs "
     "pooled (cultured adipocytes) -> BrownAdip, inguinWAT and epididWAT; the brain regions and the depots are "
     "each averaged as one group. "
     f"QC exclusions (results/bulk_rnaseq/excluded_libraries.tsv, applied to every model here): "
     f"{'; '.join(f'{r.sample} ({r.reason})' for r in EXCL.itertuples())}. "
     f"Tissue-specific: Unreviewed smORFs Comprehensive in any of the group's Ribo-seq runs, DESeq2 over the "
     f"{len(pd.read_csv(DESEQ_T / 'samples.tsv', sep=chr(9))):,} libraries "
     f"of the {len(B_PANELS)} bulk tissues (~ Sex + Group + Time + Tissue), the group's effect minus the "
     f"mean of the other groups, padj < {PADJ} and log2 FC >= {SPEC_LFC:g}. Exercise: each bulk tissue's own DESeq2, "
     f"~ Sex * Group * Time as for the quad (24 libraries, 3 per cell, minus exclusions); the adipose depots add two "
     f"dissection-carryover covariates (z-scored log2 CPM of skeletal-muscle and lymph-node marker genes; "
     f"deseq_<Tissue>_adj/) and hypothalamus a choroid-plexus covariate (Ttr, Kl, Folr1, Kcnj13; "
     f"deseq_Hypothal_adj/). RW vs Sed within each sex x "
     f"time cell. Points outside the axes are drawn at the edge (Clipped).", "",
     "Tissue-specific also requires the group's mean (mean of its tissues' mean normalized counts) to be the "
     "highest of the 7 groups, and brain drops smORFs hosted by pituitary hormone genes "
     f"({', '.join(sorted(PITUITARY))}). Group contrasts: no Cook's filtering.", "",
     md_table(["Group", "Ribo-seq runs", "Comprehensive, tested", "Pass contrast", "Not highest group",
               "Pituitary-hosted", "Tissue-specific"],
              [[g, ", ".join(runs), f"{len(spec_res[g]):,}", f"{len(spec_ids[g]) + sum(spec_drop[g]):,}",
                f"{spec_drop[g][0]:,}", f"{spec_drop[g][1]:,}", f"{len(spec_ids[g]):,}"]
               for g, (runs, _) in SPEC_GROUPS.items()]), "",
     f"Exercise-hit flags (kept out of the highlighted examples): kidney hits >= {CONTAM_FOLD}x higher in an adipose "
     f"depot (perirenal fat in every RW kidney library), lung hits >= {CONTAM_FOLD}x higher in liver or heart. "
     "Tissue-specific smORFs flagged: "
     + "; ".join(f"{b} {int(contam_flag[b].reindex(spec_ids[g]).fillna(False).sum())} of {len(spec_ids[g])}"
                 for g, (_, b) in (("kidney", (None, "Kid")), ("lung", (None, "Lung")))) + ". "
     "ENSMUSG00000095041 rises with running in most tissues and is treated as a cohort marker, not exercise.", "",
     md_table(["Grid", "Bulk", "Cell", "Plotted", f"Up < {PADJ:g}", f"Down < {PADJ:g}", f"Up < {PADJ2:g}",
               f"Down < {PADJ2:g}", "Clipped"],
              [[title, b, f"{c[0]} / {c[1]}", f"{n:,}", up, dn, up2, dn2, cl] for _, b, title in B_PANELS
               for c, (n, up, dn, up2, dn2, cl) in tis_stats[b].items()]), "",
     "## B: muscle-specific protein-coding genes (smORF counts for comparison, not drawn as one grid)", "",
     f"Genes: GENCODE protein_coding rows of the same deseq_tissues model, the same rule (Quad_vs_restgroups padj < "
     f"{PADJ}, log2 FC >= {SPEC_LFC:g}, Quad the highest of the 7 group means): {len(pc_res):,} tested, "
     f"{len(pc_passed):,} pass the contrast, {len(pc_ids):,} muscle-specific. Same quad RW vs Sed contrasts; "
     f"axes |log2 FC| <= {b_lims[0]:g}, -log10 padj <= {b_lims[1]:g} (99.5th percentiles; smORF Clipped against "
     f"their own {sm_lims[0]:g} / {sm_lims[1]:g}). The numbers in each volcano are n up / n down at padj < "
     f"{PADJ:g}. Labelled: the fast-fibre genes behind the female drop, {', '.join(FAST_FIBRE)}.", "",
     md_table(["Gene"] + [f"{s} / {t}" for s, t in CELLS],
              [[nm] + [f"{cell_res[c].at[g, 'log2FoldChange']:+.2f} ({cell_res[c].at[g, 'padj']:.1e})"
                       for c in CELLS] for g, nm in ff_ids.items()]), "",
     md_table(["Set", "Rows", "Cell", "Plotted", f"Up < {PADJ:g}", f"Down < {PADJ:g}", "% up of significant",
               f"Up < {PADJ2:g}", f"Down < {PADJ2:g}", "Clipped"],
              [[nm, f"{len(ids):,}", f"{c[0]} / {c[1]}", f"{n:,}", up, dn,
                f"{100 * up / (up + dn):.0f}%" if up + dn else "", up2, dn2, cl]
               for (nm, ids), st in zip([("smORFs", spec_ids["muscle"]), ("Protein-coding genes", pc_ids)],
                                        [tis_stats["Quad"], pc_stats])
               for c, (n, up, dn, up2, dn2, cl) in st.items()]), "",
     "## D-I: exercise volcanoes of the muscle-specific smORFs", "",
     f"Muscle-specific Unreviewed smORFs: {len(musc):,}, by general_smorf_type (Figure 1E). "
     f"Quadriceps DESeq2 (code/analysis/deseq_quad.R): RW vs Sed within each sex x time cell; plotted = non-NA "
     f"padj. Points outside the axes are drawn at the edge (Clipped).", ""]
rows = []
for letter, grp in VOLC_PANELS:
    for (s, t), (n, up, dn, up2, dn2, clip) in volc_stats[grp].items():
        rows.append([letter, grp, f"{len(VOL_IDS[grp]):,}", f"{s} / {t}", f"{n:,}", up, dn, up2, dn2, clip])
L += [md_table(["Panel", "Architecture", "Rows", "Cell", "Plotted", f"Up < {PADJ:g}", f"Down < {PADJ:g}",
                f"Up < {PADJ2:g}", f"Down < {PADJ2:g}", "Clipped"], rows), "",
      f"Two tiers: padj < {PADJ:g} (full colour) and {PADJ:g} <= padj < {PADJ2:g} (50% tint, exploratory); "
      f"the {PADJ2:g} columns count every row below {PADJ2:g}, both tiers together.", "",
      "## J-L: muscle lncRNA examples", "",
      f"Pool: lncRNA smORFs Comprehensive in muscle in the Muscle tau cluster (figure2 cluster "
      f"{MUSCLE_CLUSTER}): {int(pool['in_muscle_cluster'].sum())}; with tau_driver Muscle: {len(auto)}. "
      f"Pinned outside the cluster (kept by choice): "
      f"{', '.join(pool.index[~pool['in_muscle_cluster']]) or 'none'}. Automatic pick: the lowest "
      f"padj for that main effect among the Muscle-driven, one per host gene. Pinned by hand "
      f"(PINNED): {', '.join(f'{c} {p}' for c, p in PINNED.items())}. "
      f"All candidates: results/figures/figure4/data/figure4_example_candidates.tsv.", ""]
rows = []
for letter, c, word in EX_PANELS:
    p = picks[c]
    if p is None:
        rows.append([letter, word, "none"] + [""] * 6)
        continue
    pa = pool.loc[p]
    rows.append([letter, word, p, annot.at[p, "host_gene"] if isinstance(annot.at[p, "host_gene"], str) else "",
                 f"{pa['Tau']:.3f} ({pa['tau_driver']})", f"{pa['baseMean']:.0f}"]
                + [f"{pa[f'{cc}_log2FC']:.2f} / {pa[f'{cc}_padj']:.2e}" for _, cc, _ in EX_PANELS])
L += [md_table(["Panel", "Effect", "pan_id", "Host", "Tau", "baseMean", "Exercise LFC / padj",
                "Sex LFC / padj", "Time LFC / padj"], rows), ""]
L += ["## Figure S6 D-F, H: example smORFs", "",
      f"Per tissue: tissue-specific Unreviewed smORFs of type {', '.join(sorted(EX_TYPES))}, ATG start, "
      f">= {S6_MIN_AA} aa, Primary in the tissue's Ribo-seq; ranked by their lowest RW vs Sed padj in that tissue's "
      f"bulk cells (adipose: all three depots); the top {S6_SHORT_N} get tracks (code/analysis/smorf_cartoons.py --save-job, "
      f"results/figures/figureS6/data/figureS6_shortlist.tsv). Pick: the best-ranked whose Ribo-seq passes in one of the tissue's "
      f"runs (>= {MIN_COV:.0%} of codons with an in-frame P-site, >= {MIN_INFRAME:.0%} of P-sites in frame; "
      f"figure5.py's rule) and whose uORF / dORF host carries an annotated CDS.", "",
      md_table(["Tissue", "smORF", "Type", "aa", "Rank", "Best cell", "log2 FC", "padj", "Ribo run",
                "Codon coverage", "In frame"],
               [[g, pk["pan"], smorf.at[pk["pan"], "smorf_type"], int(first.at[pk["pan"], "aa_length"]), pk["rank"],
                 f"{pk['bulk']} {pk['cell']}", f"{pk['lfc']:+.2f}", f"{pk['padj']:.1e}", pk["run"],
                 f"{pk['cov']:.2f}", f"{pk['inf']:.2f}"] for g, pk in s5_pick.items()]), ""]
(FIGDIR / "figure4_statistics.md").write_text("\n".join(L))
print("wrote results/figures/figure4/figure4_statistics.md")
