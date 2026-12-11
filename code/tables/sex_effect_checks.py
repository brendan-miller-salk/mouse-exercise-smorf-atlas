#!/usr/bin/env python3
"""Is the sex-dependent exercise response of muscle smORFs (Figure 4C) smORF-specific?

1. Reproduce Figure 4C's per-cell up/down counts (figure4.py's rule).
2. Canonical comparison: protein-coding GENCODE genes, muscle-specific by the same deseq_tissues rule
   (Quad_vs_restgroups padj < 0.05, LFC >= 1, Quad the highest group mean); plus a tau variant
   (figure2's Muscle tau cluster) for both smORFs and genes.
3. Fibre-type genes per cell.
4. smORF minus host-gene LFC for muscle-specific smORFs whose host is a counted gene.

Reads only synced data (results/bulk_rnaseq/, results/figures/figure2/data/). Writes to
code/tables/outputs/sex_effect_checks/.
    python code/tables/sex_effect_checks.py     (from the project root)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, wilcoxon

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

ROOT = rp.ROOT
BF = rp.BULK
FIG2 = rp.fig_data("figure2")
OUT = rp.TABLES / "outputs" / "sex_effect_checks"
OUT.mkdir(parents=True, exist_ok=True)
PADJ, SPEC_LFC = 0.05, 1.0
CELLS = [("M", "ZT4"), ("M", "ZT16"), ("F", "ZT4"), ("F", "ZT16")]
SW = {"M": "Male", "F": "Female"}
CNAME = {c: f"Exercise_{SW[c[0]]}_{c[1]}" for c in CELLS}

annot = pd.read_csv(BF / "gene_annotation.tsv", sep="\t", index_col="gene_id", dtype=str)
res = pd.read_csv(BF / "deseq_quad" / "results.tsv.gz", sep="\t")
cell = {c: res[res["contrast"] == CNAME[c]].set_index("gene_id") for c in CELLS}
assert all(len(v) for v in cell.values())
rt = pd.read_csv(BF / "deseq_tissues" / "results.tsv.gz", sep="\t")
quad_spec = rt[rt["contrast"] == "Quad_vs_restgroups"].set_index("gene_id")
tmean = pd.read_csv(BF / "deseq_tissues" / "tissue_mean_normalized.tsv.gz", sep="\t", index_col="gene_id")
GT = {"Heart": ["Heart"], "Quad": ["Quad"], "Liver": ["Liver"], "Brain": ["Cortex", "Cerebel", "Hypothal"],
      "Kidney": ["Kid"], "Lung": ["Lung"], "Adipose": ["BrownAdip", "inguinWAT", "epididWAT"]}
top = pd.DataFrame({g: tmean[t].mean(axis=1) for g, t in GT.items()}).idxmax(axis=1)

smorf = annot[annot["gene_type"] == "smORF"]
pc = annot[annot["gene_type"] == "protein_coding"]
comp_musc = smorf.index[smorf["comprehensive_in"].fillna("").str.split(",").map(lambda s: "muscle" in s)]


def spec(universe):
    r = quad_spec.reindex(universe).dropna(subset=["padj"])
    p = r.index[(r["padj"] < PADJ) & (r["log2FoldChange"] >= SPEC_LFC)]
    return p[top.reindex(p).eq("Quad").to_numpy()]


sets = {"smORF (Fig 3C)": spec(comp_musc), "protein-coding gene": spec(pc.index)}

# tau variant: figure2's Muscle tau cluster (champion recomputed exactly as figure4.py does)
RNA = ["Cortex", "Cerebel", "Hypothal", "Pituitary", "Adrenal", "Heart", "Lung", "Liver", "Kidney",
       "BrownAdip", "epididWAT", "inguinWAT", "Muscle", "Tendon"]
RC = [f"log2RPKM_{c}" for c in RNA]
tc = pd.read_csv(FIG2 / "figure2_tau_clusters.tsv", sep="\t", index_col="gene_id",
                 usecols=["gene_id", "tau_cluster", "row_class"])
tau = pd.read_csv(FIG2 / "tau_scores.tsv", sep="\t", index_col="gene_id", usecols=["gene_id"] + RC)
means = tau.loc[tc.index, RC].groupby(tc["tau_cluster"]).mean()
used = set()
for tis in ["Muscle", "Heart", "BrownAdip", "inguinWAT", "Liver"]:
    col = f"log2RPKM_{tis}"
    cand = means.drop(index=list(used))
    k = int((cand[col] / (cand[[c for c in RC if c != col]].max(axis=1) + 0.01)).idxmax())
    used.add(k)
    if tis == "Muscle":
        MC = k
mc = tc.index[tc["tau_cluster"] == MC]
sets["smORF, tau cluster"] = mc.intersection(comp_musc)
sets["protein-coding, tau cluster"] = mc.intersection(pc.index)
sets["all protein-coding (background)"] = pc.index


def count(ids, c):
    r = cell[c].reindex(ids).dropna(subset=["padj"])
    s = r["padj"] < PADJ
    up, dn = int((s & (r["log2FoldChange"] > 0)).sum()), int((s & (r["log2FoldChange"] < 0)).sum())
    return dict(tested=len(r), up=up, down=dn, frac_up=up / (up + dn) if up + dn else np.nan,
                median_lfc=float(r["log2FoldChange"].median()),
                frac_lfc_pos=float((r["log2FoldChange"] > 0).mean()))


rows = []
for nm, ids in sets.items():
    for c in CELLS:
        rows.append(dict(set=nm, n=len(ids), cell=f"{c[0]}/{c[1]}", **count(ids, c)))
counts = pd.DataFrame(rows)
# smORFs with vs without a counted host (Fig 3C set)
host_id = pc.reset_index().drop_duplicates("gene_name", keep=False).set_index("gene_name")["gene_id"]
s3c = smorf.loc[sets["smORF (Fig 3C)"]]
hmap = s3c["host_gene"].map(host_id)
for nm, ids in [("smORF 3C, counted host", hmap.dropna().index), ("smORF 3C, no counted host", hmap[hmap.isna()].index)]:
    for c in CELLS:
        rows.append(dict(set=nm, n=len(ids), cell=f"{c[0]}/{c[1]}", **count(ids, c)))
counts = pd.DataFrame(rows)
counts.to_csv(OUT / "sex_effect_counts.tsv", sep="\t", index=False, float_format="%.3f")
print(f"Muscle tau cluster {MC}")
print(counts.to_string())

# Fibre-type genes
FIB = ["Myh4", "Actn3", "Pvalb", "Mylpf", "Tnnt3", "Myh1", "Myh2", "Myh7"]
gid = pc.reset_index().drop_duplicates("gene_name").set_index("gene_name")["gene_id"]
fib = []
for g in FIB:
    d = dict(gene=g)
    for c in CELLS:
        r = cell[c].loc[gid[g]]
        d[f"{c[0]}/{c[1]} LFC"], d[f"{c[0]}/{c[1]} padj"] = r["log2FoldChange"], r["padj"]
    fib.append(d)
fib = pd.DataFrame(fib)
fib.to_csv(OUT / "fibre_type_genes.tsv", sep="\t", index=False, float_format="%.3g")
print(fib.to_string())

# smORF minus host
rows, summ = [], []
h = hmap.dropna()
for c in CELLS:
    r = cell[c]
    d = pd.DataFrame({"pan_id": h.index, "host_gene": s3c.loc[h.index, "host_gene"].to_numpy(),
                      "host_id": h.to_numpy(), "smorf_type": s3c.loc[h.index, "smorf_type"].to_numpy(),
                      "cell": f"{c[0]}/{c[1]}"})
    d["lfc_smorf"] = r["log2FoldChange"].reindex(d["pan_id"]).to_numpy()
    d["padj_smorf"] = r["padj"].reindex(d["pan_id"]).to_numpy()
    d["lfc_host"] = r["log2FoldChange"].reindex(d["host_id"]).to_numpy()
    d["padj_host"] = r["padj"].reindex(d["host_id"]).to_numpy()
    d = d.dropna(subset=["lfc_smorf", "lfc_host", "padj_smorf"])   # tested smORFs (as Fig 3C), host LFC present
    d["diff"] = d["lfc_smorf"] - d["lfc_host"]
    rows.append(d)
    nz = d["diff"][d["diff"] != 0]
    pos, neg = int((nz > 0).sum()), int((nz < 0).sum())
    hc = d.groupby("host_id")["diff"].median()                  # one value per host (uORFs share hosts)
    hp, hn = int((hc > 0).sum()), int((hc < 0).sum())
    sig = d[d["padj_smorf"] < PADJ]
    summ.append(dict(cell=f"{c[0]}/{c[1]}", n=len(d), n_hosts=d["host_id"].nunique(),
                     smorf_lfc_pos=int((d["lfc_smorf"] > 0).sum()), smorf_lfc_neg=int((d["lfc_smorf"] < 0).sum()),
                     median_lfc_smorf=d["lfc_smorf"].median(), median_lfc_host=d["lfc_host"].median(),
                     rho_smorf_host=d["lfc_smorf"].corr(d["lfc_host"], method="spearman"),
                     median_diff=nz.median(), diff_pos=pos, diff_neg=neg,
                     wilcoxon_p=wilcoxon(nz).pvalue, sign_p=binomtest(pos, pos + neg).pvalue,
                     host_level_pos=hp, host_level_neg=hn, host_level_sign_p=binomtest(hp, hp + hn).pvalue,
                     sig_smorf=len(sig), sig_smorf_up=int((sig["lfc_smorf"] > 0).sum()),
                     sig_diff_pos=int((sig["diff"] > 0).sum()), sig_diff_neg=int((sig["diff"] < 0).sum())))
smh = pd.concat(rows)
smh.to_csv(OUT / "smorf_minus_host.tsv", sep="\t", index=False, float_format="%.4g")
summ = pd.DataFrame(summ)
summ.to_csv(OUT / "smorf_minus_host_summary.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.precision", 3)
print(summ[["cell", "wilcoxon_p", "sign_p", "host_level_sign_p"]].to_string(float_format="%.2e"))
print(summ.T.to_string())
# by type (uORF family vs the rest), median diff per cell
smh["fam"] = np.where(smh["smorf_type"].str.startswith("u"), "upstream", np.where(
    smh["smorf_type"] == "TrEMBL", "TrEMBL", "other"))
print(smh.groupby(["fam", "cell"])["diff"].agg(["size", "median", lambda x: (x > 0).mean()]).unstack(0).to_string())
print(smh.groupby(["fam", "cell"])[["lfc_smorf", "lfc_host"]].median().unstack(0).to_string())
