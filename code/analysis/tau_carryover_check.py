"""Is a Figure 2 champion cluster tissue biology or dissection carryover?

Two checks on the tau > 0.9 rows of results/figures/figure2/data/tau_scores.tsv whose highest tissue is the depot
(cluster-free, so figure2.py can read the result), each recomputing tau with that tissue's mean taken
from libraries that lack the carryover (other tissues unchanged):

  iWAT: the inguinal fat pad holds the inguinal lymph node (and, in
    females, mammary gland 4); a few
    libraries were dissected without it. Lymph score per library = log2(mean CPM + 1) of the
    deseq_quad.R lymph markers. LN- libraries = lymph score > LN_GAP below the iWAT median.
    Per row: Spearman r with the lymph score across iWAT libraries, and tau with iWAT = LN- mean.
  eWAT: male "epididymal" WAT sits on the epididymis, testis and near the seminal
    vesicle; the female depot is periovarian. Per row: tau with eWAT = female-only and male-only
    means, the male/female ratio in eWAT vs the other two fat depots (sex dimorphism shared by all
    fat is not carryover), and Spearman r with each reproductive-tract score in male eWAT.

A row keeps its call when the clean-library tau is still > TAU_MIN with the same driver.
code/figures/figure2.py drops the iWAT rows called lymph node and/or mammary (iwat_lymph.tsv `call`)
before clustering; the eWAT check changes nothing (5 male-tract genes, no smORF).
CPM as code/analysis/tau.py (library size = GENCODE read pairs; excluded_libraries.tsv dropped).

  python code/analysis/tau_carryover_check.py        -> results/figures/figure2/data/carryover/
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

ROOT = rp.ROOT
sys.path.insert(0, str(rp.SCRIPTS))
from tau import (ANNOT, COUNTS, EXCLUDED, TISSUES, calculate_tau, collapse_tissue,  # noqa: E402
                 get_tau_driver)

TAU = rp.fig_data("figure2") / "tau_scores.tsv"
OUT = rp.fig_data("figure2") / "carryover"
TAU_MIN = 0.9
LN_GAP = 2.0           # log2 units below the iWAT median lymph score = lymph node absent
LN_FRAC = 0.5          # LN- / all-library iWAT CPM below this = lymph node
SEX_LFC = 2.0          # |log2 M/F| in eWAT for a sex-limited row (other fat < half of it)

MARKERS = {
    "lymph": ["Ptprc", "Cd19", "Cd79a", "Ms4a1", "Cd3e", "Cd3g", "Ccl21a", "Cd52"],   # deseq_quad.R
    "seminal_vesicle": ["Svs3a", "Svs3b", "Svs4", "Svs5", "Svs6", "Pate4"],
    "epididymis": ["Crisp1", "Lcn5", "Lcn8", "Rnase10", "Adam7", "Spag11b"],
    "testis": ["Prm1", "Prm2", "Tnp1"],
    "ovary_oviduct": ["Ovgp1", "Inha", "Zp3", "Foxl2"],
    "mammary": ["Krt8", "Krt18", "Elf5", "Csn3"],
    "adipocyte": ["Adipoq", "Lep", "Plin1", "Cidec", "Fabp4"],                         # control
}
MALE_TRACT = ["seminal_vesicle", "epididymis", "testis"]


def spearman(x, Y):
    """Spearman r of vector x with each row of Y (libraries in columns); NaN for constant rows."""
    rx = pd.Series(x).rank().to_numpy()
    rY = Y.rank(axis=1).to_numpy()
    rx = (rx - rx.mean()) / rx.std()
    sd = rY.std(axis=1, keepdims=True)
    rY = (rY - rY.mean(axis=1, keepdims=True)) / np.where(sd > 0, sd, np.nan)
    return pd.Series((rY * rx).mean(axis=1), index=Y.index)


def retau(mean_cpm, tissue, clean):
    """tau and driver with `tissue`'s mean replaced by `clean` (Series over rows)."""
    m = mean_cpm.copy()
    m[tissue] = clean
    return m.apply(calculate_tau, axis=1), m.apply(get_tau_driver, axis=1)


def main():
    OUT.mkdir(exist_ok=True)
    annot = pd.read_csv(ANNOT, sep="\t", dtype=str).set_index("gene_id")
    counts = pd.read_csv(COUNTS, sep="\t", index_col=0).astype(np.int32)
    counts = counts.drop(columns=list(pd.read_csv(EXCLUDED, sep="\t")["sample"]))
    is_smorf = annot["gene_type"] == "smORF"
    cpm = counts.div(counts.loc[~is_smorf.to_numpy()].sum(axis=0).astype(float), axis=1) * 1e6
    lib = pd.DataFrame({"tissue": [collapse_tissue(c.split("_")[0]) for c in cpm.columns],
                        "sex": [c.split("_")[1] for c in cpm.columns]}, index=cpm.columns)
    mean_cpm = cpm.T.groupby(lib["tissue"]).mean().T[TISSUES]
    log_cpm = np.log2(cpm + 1)

    # per-library marker scores (GENCODE rows)
    gen = annot.loc[~is_smorf]
    scores = {}
    for name, genes in MARKERS.items():
        ids = gen.index[gen["gene_name"].isin(genes)]
        absent = sorted(set(genes) - set(gen.loc[ids, "gene_name"]))
        if absent:
            print(f"{name}: not in annotation: {', '.join(absent)}")
        scores[name] = np.log2(cpm.loc[ids].mean(axis=0) + 1)
    scores = pd.DataFrame(scores)
    adip = lib.index[lib["tissue"].isin(["BrownAdip", "epididWAT", "inguinWAT"])]
    lib.join(scores).loc[adip].sort_values(["tissue", "sex"]).to_csv(
        OUT / "library_scores.tsv", sep="\t", float_format="%.3g")

    cl = pd.read_csv(TAU, sep="\t", index_col="gene_id", usecols=["gene_id", "gene_type", "gene_name",
                                                                  "host_gene", "smorf_type", "Tau", "tau_driver"])
    cl = cl[cl["Tau"] > TAU_MIN]
    cl["kind"] = np.where(cl["gene_type"] == "smORF", "smORF", "GENCODE")
    stats = (rp.fig_dir("figure2") / "figure2_statistics.md").read_text()
    shown = {r.split("|")[1].strip() for r in stats.splitlines() if r.startswith("| pan_")}

    def summary(df, call, title):
        print(f"\n{title}")
        print(pd.crosstab(df["kind"], df[call], margins=True).to_string())
        sh = df[df.index.isin(shown)]
        if len(sh):
            print("shown in Figure 2:")
            print(sh[["gene_name", "host_gene", "smorf_type", call]].to_string())

    # ── iWAT: lymph node ────────────────────────────────────────────────────────
    iw = lib.index[lib["tissue"] == "inguinWAT"]
    ln = scores.loc[iw, "lymph"]
    ln_neg = ln.index[ln < ln.median() - LN_GAP]
    iwf = iw[lib.loc[iw, "sex"] == "F"]
    print("iWAT mammary score median by sex: "
          + ", ".join(f"{k} {v:.2f}" for k, v in scores.loc[iw, "mammary"].groupby(lib.loc[iw, "sex"]).median().items()))
    print("iWAT lymph score (log2 marker CPM + 1):")
    print(ln.sort_values().round(2).to_string())
    print(f"LN- libraries ({len(ln_neg)}): {', '.join(ln_neg)}")
    if len(ln_neg) < 2:
        raise SystemExit("fewer than 2 LN- iWAT libraries; adjust LN_GAP")
    print("adipocyte score vs lymph score in iWAT, Spearman r = "
          f"{spearman(ln.to_numpy(), scores.loc[iw, ['adipocyte']].T).iloc[0]:.2f}")

    rows = cl.index[cl["tau_driver"] == "inguinWAT"]
    t, d = retau(mean_cpm.loc[rows], "inguinWAT", cpm.loc[rows, ln_neg].mean(axis=1))
    r8 = cl.loc[rows, ["gene_type", "gene_name", "host_gene", "smorf_type", "kind", "Tau", "tau_driver"]].copy()
    r8["r_lymph"] = spearman(ln.to_numpy(), log_cpm.loc[rows, iw])
    r8["iWAT_cpm_all"] = mean_cpm.loc[rows, "inguinWAT"]
    r8["iWAT_cpm_LNneg"] = cpm.loc[rows, ln_neg].mean(axis=1)
    r8["LNneg_fraction"] = r8["iWAT_cpm_LNneg"] / r8["iWAT_cpm_all"]
    r8["Tau_LNneg"], r8["driver_LNneg"] = t, d
    # the female inguinal pad also holds mammary gland 4: female-limited in iWAT but not other fat
    for tis, tag in (("inguinWAT", "iWAT"), ("epididWAT", "eWAT"), ("BrownAdip", "BAT")):
        li = lib.index[lib["tissue"] == tis]
        f = cpm.loc[rows, li[lib.loc[li, "sex"] == "F"]].mean(axis=1)
        m = cpm.loc[rows, li[lib.loc[li, "sex"] == "M"]].mean(axis=1)
        r8[f"log2FM_{tag}"] = np.log2((f + 0.5) / (m + 0.5))
    r8["r_mammary_F"] = spearman(scores.loc[iwf, "mammary"].to_numpy(), log_cpm.loc[rows, iwf])
    # strictest adipose-only iWAT: male, LN- libraries
    clean = ln_neg[lib.loc[ln_neg, "sex"] == "M"]
    r8["Tau_clean"], r8["driver_clean"] = retau(mean_cpm.loc[rows], "inguinWAT", cpm.loc[rows, clean].mean(axis=1))
    keep = (r8["Tau_LNneg"] > TAU_MIN) & (r8["driver_LNneg"] == r8["tau_driver"])
    lymph = (r8["LNneg_fraction"] < LN_FRAC) | (r8["r_lymph"] > 0.5)
    mamm = (r8["log2FM_iWAT"] > SEX_LFC) & (r8[["log2FM_eWAT", "log2FM_BAT"]] < SEX_LFC / 2).all(axis=1)
    r8["call"] = np.select([keep & ~mamm, lymph & mamm, lymph, mamm],
                           ["kept without LN", "lymph node + mammary", "lymph node", "mammary"], "lost, other")
    r8["kept_clean"] = (r8["Tau_clean"] > TAU_MIN) & (r8["driver_clean"] == r8["tau_driver"])
    print(f"male LN- iWAT libraries (adipose-only reference): {', '.join(clean)}")
    r8.sort_values("iWAT_cpm_all", ascending=False).to_csv(OUT / "iwat_lymph.tsv", sep="\t", float_format="%.4g")
    summary(r8, "call", "tau > 0.9 rows with iWAT highest:")
    c8 = r8
    print("still tau > 0.9 (same driver) from male LN- iWAT only:")
    print(pd.crosstab(c8["kind"], c8["kept_clean"], margins=True).to_string())
    print(c8[c8["kept_clean"]].nlargest(20, "iWAT_cpm_all")[["gene_name", "kind", "iWAT_cpm_all", "Tau_clean"]]
          .round(2).to_string())
    print("top-expressed iWAT-highest protein-coding genes:")
    print(r8[r8["gene_type"] == "protein_coding"]
          .nlargest(15, "iWAT_cpm_all")[["gene_name", "r_lymph", "LNneg_fraction", "log2FM_iWAT",
                                         "Tau_LNneg", "kept_clean", "call"]].round(3).to_string())

    # ── eWAT: sex, reproductive tract ───────────────────────────────────────────
    ew = lib.index[lib["tissue"] == "epididWAT"]
    ewm, ewf = ew[lib.loc[ew, "sex"] == "M"], ew[lib.loc[ew, "sex"] == "F"]
    print("\neWAT reproductive-tract scores, median by sex (log2 marker CPM + 1):")
    print(lib.join(scores).loc[ew].groupby("sex")[MALE_TRACT + ["ovary_oviduct", "adipocyte"]].median()
          .round(2).to_string())

    rows = cl.index[cl["tau_driver"] == "epididWAT"]
    r7 = cl.loc[rows, ["gene_type", "gene_name", "host_gene", "smorf_type", "kind", "Tau", "tau_driver"]].copy()
    r7["eWAT_cpm_M"] = cpm.loc[rows, ewm].mean(axis=1)
    r7["eWAT_cpm_F"] = cpm.loc[rows, ewf].mean(axis=1)
    r7["log2MF_eWAT"] = np.log2((r7["eWAT_cpm_M"] + 0.5) / (r7["eWAT_cpm_F"] + 0.5))
    for tis, tag in (("inguinWAT", "iWAT"), ("BrownAdip", "BAT")):
        li = lib.index[lib["tissue"] == tis]
        m = cpm.loc[rows, li[lib.loc[li, "sex"] == "M"]].mean(axis=1)
        f = cpm.loc[rows, li[lib.loc[li, "sex"] == "F"]].mean(axis=1)
        r7[f"log2MF_{tag}"] = np.log2((m + 0.5) / (f + 0.5))
    for s in MALE_TRACT:
        r7[f"r_{s}_M"] = spearman(scores.loc[ewm, s].to_numpy(), log_cpm.loc[rows, ewm])
    r7["r_ovary_oviduct_F"] = spearman(scores.loc[ewf, "ovary_oviduct"].to_numpy(), log_cpm.loc[rows, ewf])
    r7["Tau_F"], r7["driver_F"] = retau(mean_cpm.loc[rows], "epididWAT", r7["eWAT_cpm_F"])
    r7["Tau_M"], r7["driver_M"] = retau(mean_cpm.loc[rows], "epididWAT", r7["eWAT_cpm_M"])
    rmax = r7[[f"r_{s}_M" for s in MALE_TRACT]]
    r7["best_male_tract"] = rmax.idxmax(axis=1).str[2:-2]
    # sex-limited in eWAT only = the reproductive tract next to the depot; in every fat = dimorphism
    other = r7[["log2MF_iWAT", "log2MF_BAT"]]
    r7["call"] = np.select(
        [(r7["log2MF_eWAT"] > SEX_LFC) & (other < SEX_LFC / 2).all(axis=1),
         (r7["log2MF_eWAT"] < -SEX_LFC) & (other > -SEX_LFC / 2).all(axis=1),
         r7["log2MF_eWAT"].abs() > SEX_LFC],
        ["male tract", "female tract", "sex-biased in all fat"], "both sexes")
    r7["kept_F"] = (r7["Tau_F"] > TAU_MIN) & (r7["driver_F"] == r7["tau_driver"])
    r7["kept_M"] = (r7["Tau_M"] > TAU_MIN) & (r7["driver_M"] == r7["tau_driver"])
    r7.sort_values("eWAT_cpm_M", ascending=False).to_csv(OUT / "ewat_sex.tsv", sep="\t", float_format="%.4g")
    summary(r7, "call", "tau > 0.9 rows with eWAT highest:")
    c7 = r7
    print("tau > 0.9 with the original driver from one sex's eWAT alone:")
    print(pd.crosstab(c7["call"], [c7["kept_F"], c7["kept_M"]]).to_string())
    print("sex-limited rows:")
    print(c7[c7["call"] != "both sexes"].sort_values("log2MF_eWAT")
          [["gene_name", "kind", "eWAT_cpm_M", "eWAT_cpm_F", "log2MF_eWAT", "log2MF_iWAT", "log2MF_BAT",
            "best_male_tract", "call"]].round(2).to_string())
    print("top-expressed eWAT-highest protein-coding genes:")
    print(r7[r7["gene_type"] == "protein_coding"]
          .assign(cpm=lambda x: (x["eWAT_cpm_M"] + x["eWAT_cpm_F"]) / 2).nlargest(20, "cpm")
          [["gene_name", "eWAT_cpm_M", "eWAT_cpm_F", "log2MF_eWAT", "log2MF_iWAT", "kept_F", "kept_M",
            "call"]].round(2).to_string())
    print(f"\nwrote {OUT}/library_scores.tsv, iwat_lymph.tsv, ewat_sex.tsv")


if __name__ == "__main__":
    main()
