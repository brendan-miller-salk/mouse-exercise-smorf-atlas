#!/usr/bin/env python3
"""Shared start Met: of the AUG-start smORFs DIAMOND calls conserved in a species, how often does the other species'
transcript carry ATG at the smORF's residue 1?

    PYTHONNOUSERSITE=1 $PY code/conservation/diamond_start/summarize.py      (project root)

One smORF per pan_id, picked as in Figure S3 (Primary before Comprehensive, then run order). Unreviewed smORFs and the
Reviewed (Swiss-Prot-identical) control are reported separately. Reads <run>.tsv from start_met.py, orfs.csv and
results/conservation/orbl/orbl_scores.tsv (start codon). Prints tables; writes summary.tsv.
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

HERE = rp.CONSERVATION / "diamond_start"
SPECIES = ["rat", "human", "cow", "chicken", "zebrafish"]

orfs = pd.read_csv(rp.CATALOG / "orfs.csv", low_memory=False,
                   usecols=["pan_id", "tissue", "orf_id", "orf_set", "is_smorf", "blastoff_class", "general_smorf_type"])
orfs = orfs[orfs.is_smorf.astype(str).eq("True") & orfs.orf_set.isin(["primary", "comprehensive"])]
order = {t: i for i, t in enumerate(rp.RUNS)}
rep = (orfs.assign(_p=orfs.orf_set.ne("primary"), _o=orfs.tissue.map(order))
       .sort_values(["pan_id", "_p", "_o"]).drop_duplicates("pan_id"))
rep["group"] = rep.blastoff_class.eq("sp_identical").map({True: "Reviewed", False: "Unreviewed"})
start = pd.read_csv(rp.CONSERVATION / "orbl" / "orbl_scores.tsv", sep="\t", usecols=["pan_id", "start_codon"])
rep = rep.merge(start, on="pan_id", how="left")

hits = pd.concat(pd.read_csv(HERE / f"{t}.tsv", sep="\t", dtype={"codon": str, "aa": str}).assign(tissue=t)
                 for t in rp.RUNS if (HERE / f"{t}.tsv").exists())
d = rep.merge(hits, on=["tissue", "orf_id"])
d = d[d.passes.eq(1) & d.start_codon.eq("ATG")].copy()
d["aligned"] = d.sstart.eq(1)
d["met_aligned"] = d.aligned & d.aa.eq("M")
d["met_any"] = d.aa.eq("M")                         # aligned, or extrapolated upstream without gaps
d["route"] = d.in_ortholog.map({1: "in host ortholog", 0: "elsewhere"})


def pct(n, N):
    return f"{n:,}/{N:,} ({100 * n / N:.0f}%)" if N else "-"


def table(g, by):
    rows = []
    for key, x in g.groupby(by, sort=False, observed=True):
        a = x[x.aligned]
        rows.append({**dict(zip(by if isinstance(by, list) else [by], key if isinstance(key, tuple) else [key])),
                     "conserved": len(x),
                     "residue 1 aligned": pct(len(a), len(x)),
                     "ATG where aligned": pct(int(a.met_aligned.sum()), len(a)),
                     "ATG at residue 1 (incl. extrapolated)": pct(int(x.met_any.sum()), len(x))})
    return pd.DataFrame(rows)


d["species"] = pd.Categorical(d.species, SPECIES, ordered=True)
d = d.sort_values(["group", "species"])
pd.set_option("display.width", 200, "display.max_columns", 20)
out = []
for grp in ["Unreviewed", "Reviewed"]:
    g = d[d.group.eq(grp)]
    t = table(g, "species")
    print(f"\n== {grp}, AUG start, DIAMOND conserved: by species ==\n{t.to_string(index=False)}")
    out.append(t.assign(group=grp, split="species"))
g = d[d.group.eq("Unreviewed") & d.species.eq("human")]
for by in ["general_smorf_type", "route"]:
    t = table(g, by)
    print(f"\n== Unreviewed, human: by {by} ==\n{t.to_string(index=False)}")
    out.append(t.assign(group="Unreviewed human", split=by))
a = g[g.aligned & ~g.met_aligned]
print("\n== Unreviewed, human, residue 1 aligned but not ATG: top codons ==")
print(a.codon.value_counts().head(10).to_string())

# the other species' ORF around the match (start_met.orf_context)
START_ORDER = ["same start", "starts upstream", "starts downstream", "no ATG, transcript 5' end open",
               "no ATG before a stop", "stop inside match"]
STOP_ORDER = ["same stop", "stops earlier", "stops later", "no stop (transcript 3' end)", "-"]


def start_class(r):
    if r.stops_in_match > 0:
        return "stop inside match"
    if pd.isna(r.atg_shift):
        return "no ATG, transcript 5' end open" if r.open5 == 1 else "no ATG before a stop"
    return "same start" if r.atg_shift == 0 else "starts upstream" if r.atg_shift < 0 else "starts downstream"


def stop_class(r):
    if pd.isna(r.atg_shift) or r.stops_in_match > 0:
        return "-"
    if r.open3 == 1:
        return "no stop (transcript 3' end)"
    return "same stop" if r.stop_shift == 0 else "stops earlier" if r.stop_shift < 0 else "stops later"


if "atg_shift" in d:
    d["start_cls"] = d.apply(start_class, axis=1)
    d["stop_cls"] = d.apply(stop_class, axis=1)
    for grp in ["Unreviewed", "Reviewed"]:
        g = d[d.group.eq(grp)]
        t = pd.crosstab(g.species, g.start_cls, normalize="index").reindex(columns=START_ORDER, fill_value=0)
        t = (100 * t).round(0).astype(int).assign(n=g.species.value_counts())
        print(f"\n== {grp}: the other species' start (% of conserved AUG smORFs) ==\n{t.to_string()}")
        out.append(t.reset_index().assign(group=grp, split="start class (%)"))
        s = (g.start_cls.eq("same start") & g.stop_cls.eq("same stop")).groupby(g.species, observed=True).mean()
        print(f"   same start AND same stop (identical ORF): "
              + ", ".join(f"{k} {100 * v:.0f}%" for k, v in s.items()))
    g = d[d.group.eq("Unreviewed") & d.species.eq("human")]
    t = pd.crosstab(g.start_cls, g.stop_cls).reindex(index=START_ORDER, columns=STOP_ORDER, fill_value=0)
    print(f"\n== Unreviewed, human: start x stop (counts) ==\n{t.to_string()}")
    for c, lab in [("starts upstream", "upstream"), ("starts downstream", "downstream")]:
        x = g[g.start_cls.eq(c)].atg_shift.abs()
        print(f"   {lab} shift, codons: median {x.median():.0f}, IQR {x.quantile(.25):.0f}-{x.quantile(.75):.0f}")
    x = g[g.start_cls.eq("starts downstream")].orf_cov
    print(f"   starts downstream: median share of the match inside the ATG ORF {x.median():.2f}")
    t = pd.crosstab(g.general_smorf_type, g.start_cls, normalize="index").reindex(columns=START_ORDER, fill_value=0)
    t = (100 * t).round(0).astype(int).assign(n=g.general_smorf_type.value_counts())
    print(f"\n== Unreviewed, human: start by ORF type (%) ==\n{t.to_string()}")
    out.append(t.reset_index().assign(group="Unreviewed human", split="start class by type (%)"))
pd.concat(out).to_csv(HERE / "summary.tsv", sep="\t", index=False)
print(f"\nwrote {HERE / 'summary.tsv'}")
