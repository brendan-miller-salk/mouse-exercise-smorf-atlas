"""Shared data for the conservation panels: Figure 1F-H and Figure S3 (Primary smORFs only).

DIAMOND calls per species from each run's results/annotations/diamond.tsv, the other species' ORF around the
match from results/conservation/diamond_start/<tissue>.tsv, ORBL scores from results/conservation/orbl/orbl_scores.tsv.
One row per pan_id (rep: Unreviewed, rv: Reviewed), read from its Primary row in the first run (rp.RUNS order).
Import with `from conservation_data import *`.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = rp.ROOT
COL_COMP = "#a4c8ff"     # Comprehensive (figure1.py)
COL_PRIM = "#3d5a8a"     # Primary

RUNS = dict(rp.RUNS)
SPECIES = ["rat", "human", "cow", "chicken", "zebrafish"]          # nearest to farthest
LABEL = {"mouse": "Mouse", "rat": "Rat", "human": "Human", "cow": "Cow", "chicken": "Chicken",
         "zebrafish": "Zebrafish"}
# divergence from mouse, million years (TimeTree 5 adjusted times; checked 2026-11-16)
MYA = {"rat": 13, "human": 84, "cow": 89, "chicken": 319, "zebrafish": 435}
SETS = [("comp", "Comprehensive only", COL_COMP), ("prim", "Primary", COL_PRIM)]

# ── data ──────────────────────────────────────────────────────────────────────────
orfs = pd.read_csv(rp.CATALOG / "orfs.csv", low_memory=False,
                   usecols=["pan_id", "tissue", "orf_id", "orf_set", "is_smorf", "blastoff_class",
                            "general_smorf_type", "shortstop_class"])
orfs = orfs[orfs.is_smorf.astype(str).eq("True") & orfs.orf_set.isin(["primary", "comprehensive"])]
orfs = orfs[orfs.blastoff_class.ne("sp_identical")]
order = {t: i for i, t in enumerate(RUNS)}
orfs = orfs.assign(_p=orfs.orf_set.ne("primary"), _o=orfs.tissue.map(order))
rep = orfs.sort_values(["pan_id", "_p", "_o"]).drop_duplicates("pan_id")
rep["set"] = np.where(rep._p, "comp", "prim")
rep = rep[rep.set.eq("prim")]          # Primary only

calls = []
for t, run in RUNS.items():
    d = pd.read_csv(rp.run_results(run) / "annotations" / "diamond.tsv", sep="\t",
                    usecols=["orf_id"] + [f"diamond_{s}_call" for s in SPECIES])
    calls.append(d.assign(tissue=t))
calls = pd.concat(calls).rename(columns={f"diamond_{s}_call": s for s in SPECIES})
# the same protein can be called differently in two runs (rare: search space differs); count them
allc = orfs[["pan_id", "tissue", "orf_id"]].merge(calls, on=["tissue", "orf_id"])
n_disagree = int((allc.groupby("pan_id")[SPECIES].nunique() > 1).any(axis=1).sum())
rep = rep.merge(calls, on=["tissue", "orf_id"], how="left")
if rep[SPECIES].isna().any().any():
    raise SystemExit(f"{rep[SPECIES].isna().any(axis=1).sum()} smORFs missing from diamond.tsv")

N = {k: int((rep.set == k).sum()) for k, _, _ in SETS}
tab = {(k, s): rep.loc[rep.set == k, s].value_counts().reindex(
    ["conserved", "not_conserved", "untestable"], fill_value=0) for k, _, _ in SETS for s in SPECIES}


def deepest(row):
    hit = [s for s in SPECIES if row[s] == "conserved"]
    return hit[-1] if hit else "none"


rep["deepest"] = rep.apply(deepest, axis=1)
STRATA = ["none"] + SPECIES
strat = {k: rep.loc[rep.set == k, "deepest"].value_counts().reindex(STRATA, fill_value=0) for k, _, _ in SETS}
# smORFs untestable in every species: they can only land in "none"
all_unt = {k: int((rep.loc[rep.set == k, SPECIES] == "untestable").all(axis=1).sum()) for k, _, _ in SETS}


# ── ORBL, Reviewed control, the other species' ORF ──
COL_DIA, COL_ORBL = "#6b6b6b", "#2e8b74"
V_HI, Q_HI = 0.5, 0.9                  # ORBLq > 0.9: Deutsch et al. 2026 (10% expected by chance)
ARCH_ROWS = ["Upstream", "Internal", "Isoform", "Downstream", "Non-coding", "TrEMBL"]

orbl = pd.read_csv(rp.CONSERVATION / "orbl" / "orbl_scores.tsv", sep="\t",
                   usecols=["pan_id", "start_codon", "biotype", "orblv_mm39", "orblq_hg38", "orblv_hg38",
                            "lifted_hg38", "hg38_biotype"])
rep = rep.merge(orbl, on="pan_id", how="left")
if rep.orblv_mm39.isna().all():
    raise SystemExit("orbl_scores.tsv has no mm39 ORBLv: run code/conservation/orbl/summarize.py after both ORBL runs")
rep["dia_any"] = rep[SPECIES].eq("conserved").any(axis=1)
rep["dia_untestable"] = rep[SPECIES].eq("untestable").all(axis=1)
rep["orbl_v"] = rep.orblv_mm39 >= V_HI
rep["orbl_q"] = rep.orblq_hg38 > Q_HI
rep["orbl_untestable"] = rep.orblv_mm39.isna()          # non-ATG start (ORBL scores ATG only), or NA from ORBL
rep["common"] = rep.start_codon.eq("ATG") & rep.orblv_mm39.notna() & rep["human"].ne("untestable")
rep["dia_h"] = rep["human"].eq("conserved")
rep["both"] = rep.dia_h & rep.orbl_v


def orbl_flags(d):
    """ORBL rows, human test first: lifted to hg38 (exon lengths may change, as in Deutsch et al.); still an intact ORF there
    (ORBL scored it on hg38); constrained (ORBLq > 0.9); not testable (no mm39 ORBLv)."""
    return d.assign(h_lift=d.lifted_hg38.eq(True), h_orf=d.orblv_hg38.notna(), orbl_q=d.orblq_hg38 > Q_HI,
                    orbl_v=d.orblv_mm39 >= V_HI, o_unt=d.orblv_mm39.isna(),
                    q_ok=d.orblv_mm39.notna() & d.biotype.ne("mixed"))


rep = orbl_flags(rep)
cm = rep[rep.common]
NB = {k: int((cm.set == k).sum()) for k, _, _ in SETS}

# Reviewed (Swiss-Prot-identical) smORFs as a positive control: same picking as rep, same calls
rv = pd.read_csv(rp.CATALOG / "orfs.csv", low_memory=False,
                 usecols=["pan_id", "tissue", "orf_id", "orf_set", "is_smorf", "blastoff_class", "shortstop_class"])
rv = rv[rv.is_smorf.astype(str).eq("True") & rv.orf_set.isin(["primary", "comprehensive"])
        & rv.blastoff_class.eq("sp_identical")]
rv = rv.assign(_p=rv.orf_set.ne("primary"), _o=rv.tissue.map(order)).sort_values(["pan_id", "_p", "_o"]) \
    .drop_duplicates("pan_id").merge(calls, on=["tissue", "orf_id"], how="left").merge(orbl, on="pan_id", how="left")
rv = rv[~rv._p]                         # Primary only
N_RV = len(rv)
rv_a = {s: int(rv[s].eq("conserved").sum()) for s in SPECIES}
rv_a["untestable"] = int(rv[SPECIES].eq("untestable").all(axis=1).sum())
rv_cm = rv[rv.start_codon.eq("ATG") & rv.orblv_mm39.notna() & rv["human"].ne("untestable")]
NB_RV = len(rv_cm)
rv_b = {"dia_h": int(rv_cm["human"].eq("conserved").sum()), "orbl_v": int((rv_cm.orblv_mm39 >= V_HI).sum()),
        "orbl_q": None if rv_cm.orblq_hg38.isna().all() else int((rv_cm.orblq_hg38 > Q_HI).sum())}

# E: the other species' ORF around DIAMOND's match (results/conservation/diamond_start). Same start = an
# ATG at the smORF's residue 1 with no earlier in-frame ATG after the upstream stop, and no stop inside the match;
# identical ORF = same start and the stop where the smORF's is. Matched = D's call, AUG-start smORFs only.
DS = rp.CONSERVATION / "diamond_start"
ds = pd.concat(pd.read_csv(DS / f"{t}.tsv", sep="\t",
                           usecols=["orf_id", "species", "passes", "stops_in_match", "atg_shift", "open3",
                                    "stop_shift", "codon", "stops_r1", "stop1_shift"],
                           dtype={"codon": str}).assign(tissue=t) for t in RUNS)
ds["same_start"] = ds.stops_in_match.eq(0) & ds.atg_shift.eq(0)
ds["identical"] = ds.same_start & ds.open3.eq(0) & ds.stop_shift.eq(0)
ds["no_orf"] = ds.stops_in_match.gt(0) | ds.atg_shift.isna()          # stop inside the match, or no ATG before a stop
ds["diff_start"] = ~ds.no_orf & ds.atg_shift.ne(0)                    # an ATG ORF, starting upstream or downstream
COL_SAME, COL_IDENT = "#76c0a9", "#2e8b74"


def orf_levels(g):
    """{species: (matched, same start, identical ORF)} for AUG-start rows of g, matched = D's DIAMOND call;
    plus the number of matched smORFs whose start_met.py best hit does not pass (should be 0)."""
    g = g[g.start_codon.eq("ATG")]
    out, n_off = {}, 0
    for s in SPECIES:
        x = g.loc[g[s].eq("conserved"), ["tissue", "orf_id"]].merge(
            ds[ds.species.eq(s)], on=["tissue", "orf_id"], how="left")
        n_off += int(x.passes.ne(1).sum())
        out[s] = (len(x), int(x.same_start.eq(True).sum()), int(x.identical.eq(True).sum()))
    return out, n_off


e_lv, e_off = orf_levels(rep)
e_rv, e_rv_off = orf_levels(rv)



TYPES = ["uORF", "uoORF", "intORF", "dORF", "lncRNA-ORF"]           # ORBL biotypes among our smORFs (B)
TYPE_LABEL = {"uORF": "uORF", "uoORF": "uoORF", "intORF": "iORF", "doORF": "doORF", "dORF": "dORF",
              "lncRNA-ORF": "lncRNA ORF"}     # iORF in both panels (Deutsch et al. write intORF)
# Deutsch et al. 2026 Fig. 4c: human ncORFs with placental-mammal ORBLq > 0.9 / ncORFs of the type, their order
DEUTSCH = {"uORF": (1335, 2915), "uoORF": (243, 622), "intORF": (231, 743), "doORF": (12, 64), "dORF": (79, 460),
           "lncRNA-ORF": (311, 2012)}
# their colours, read off Fig. 4c; B uses the same colour for the same type
COL_TYPE = {"uORF": "#1d7a3b", "uoORF": "#3b2a8f", "intORF": "#e08214", "doORF": "#3aa39a", "dORF": "#9b9a2e",
            "lncRNA-ORF": "#7b1d4b"}


def otype(col):
    """ORBL biotype without the frame (+1, +2, +both): the ORF types of Deutsch et al. Fig. 4c; else ''."""
    t = col.fillna("").str.split(";").str[0].str.replace(r"\+(1|2|both)$", "", regex=True)
    return t.where(t.isin(TYPES), "")


rv = orbl_flags(rv)
rep["otype"] = otype(rep.biotype)              # mm39 type (statistics: % constrained of all AUG smORFs of the type)
rep["otype_h"] = otype(rep.hg38_biotype)       # hg38 type, the one ORBLq was computed against: B
rep["aug"] = rep.start_codon.eq("ATG")
rep["q_def"] = rep.orblq_hg38.notna()
rv["aug"] = rv.start_codon.eq("ATG")
rv["q_def"] = rv.orblq_hg38.notna()
aug = rep[rep.aug]
N_AUG, N_AUG_RV = len(aug), int(rv.aug.sum())

COL_DIFF, COL_NOORF = "#bfe2d6", "#e3c9a8"         # teal shades = an ORF is there; tan = no ORF
LEVELS = [("ident", "Identical ORF", COL_IDENT), ("same", "Same start, different stop", COL_SAME),
          ("diff", "Different start", COL_DIFF)]
# 'noorf' (a stop codon inside the match, or no AUG before a stop) is counted but not drawn


def aug_levels(g):
    """Per species {level: n} for the AUG-start rows of g (matched = the DIAMOND call), plus 'untestable'."""
    g = g[g.start_codon.eq("ATG")]
    v = {}
    for s in SPECIES:
        x = g.loc[g[s].eq("conserved"), ["tissue", "orf_id"]].merge(
            ds[ds.species.eq(s)], on=["tissue", "orf_id"], how="left")
        m, ss, idn = len(x), int(x.same_start.eq(True).sum()), int(x.identical.eq(True).sum())
        dfs = int(x.diff_start.eq(True).sum())
        v[s] = {"ident": idn, "same": ss - idn, "diff": dfs, "noorf": m - ss - dfs}
        assert v[s]["noorf"] == int(x.no_orf.eq(True).sum()), (s, "levels do not add up")
    v["untestable"] = int(g[SPECIES].eq("untestable").all(axis=1).sum())
    return v, len(g)


def nonaug_levels(g):
    """As aug_levels for the non-AUG rows of g (K): same start = the smORF's own start codon at
    residue 1 in the other species and no stop between it and the match; the ORF is read from that codon, with no
    AUG; identical = same start and the first stop after the match where the smORF's is; no ORF = a stop inside
    the match."""
    g = g[g.start_codon.notna() & g.start_codon.ne("ATG")]
    v = {}
    for s in SPECIES:
        x = g.loc[g[s].eq("conserved"), ["tissue", "orf_id", "start_codon"]].merge(
            ds[ds.species.eq(s)], on=["tissue", "orf_id"], how="left")
        noorf = x.stops_in_match.gt(0)
        same = ~noorf & x.codon.eq(x.start_codon) & x.stops_r1.eq(0)
        ident = same & x.stop1_shift.eq(0)
        v[s] = {"ident": int(ident.sum()), "same": int((same & ~ident).sum()),
                "diff": int((~noorf & ~same).sum()), "noorf": int(noorf.sum())}
    v["untestable"] = int(g[SPECIES].eq("untestable").all(axis=1).sum())
    return v, len(g)


