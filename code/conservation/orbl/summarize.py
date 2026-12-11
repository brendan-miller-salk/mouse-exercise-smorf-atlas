#!/usr/bin/env python3
"""Merge the two ORBL runs into one table per smORF and print the summary.

    python3 code/conservation/orbl/summarize.py        (project root; needs pandas)

Reads results/conservation/orbl/{mm39,hg38}/orbl.tsv, inputs/catalog.tsv and code/atlas/data/smorfs.csv.gz (the 27,088 catalog
smORFs; the atlas's hidden plasma rows are dropped). Writes results/conservation/orbl/orbl_scores.tsv:
  orblv_mm39 (+ atg/stop/frame components)   mm39_35_placental, 30 placental mammals, every ATG-start smORF
  orblv_hg38, orblq_hg38                     hg38_120mammals_placental, smORFs lifted to hg38 with exons intact;
                                             ORBLq only for ORBL biotypes; X+both = max over the +1 and +2 lines
  scored_mm39 / lifted_hg38                  whether the smORF was sent to each run
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402
D = rp.CONSERVATION / "orbl"
HI_V, HI_Q = 0.5, 0.9           # reported cut-offs: ORBLv >= 0.5 "conserved"; ORBLq > 0.9 as Deutsch et al. 2026 (10% by chance)


def num(s):
    return pd.to_numeric(s, errors="coerce")


def main():
    cat = pd.read_csv(D / "inputs/catalog.tsv", sep="\t")
    atlas = pd.read_csv(rp.ATLAS / "data" / "smorfs.csv.gz", low_memory=False)
    atlas = atlas[atlas.status != "Excluded, plasma peptide"].set_index("pan_id")
    mm = pd.read_csv(D / "mm39/orbl.tsv", sep="\t")
    mm = mm.assign(orblv_mm39=num(mm.ORBLv), atg_mm39=num(mm.ATGRelBL), stop_mm39=num(mm.StopRelBL),
                   frame_mm39=num(mm.FrameRelBL)).set_index("pan_id")
    hg = pd.read_csv(D / "hg38/orbl.tsv", sep="\t")
    hg = hg.assign(orblv_hg38=num(hg.ORBLv), orblq_hg38=num(hg.ORBLq)).groupby("pan_id").agg(
        orblv_hg38=("orblv_hg38", "max"), orblq_hg38=("orblq_hg38", "max"), hg38_biotype=("BiotypeWithFS", ";".join))
    t = cat.set_index("pan_id")[["smorf_type", "start_codon", "codons", "biotype"]]
    t = t.join(mm[["orblv_mm39", "atg_mm39", "stop_mm39", "frame_mm39"]]).join(hg)
    t["scored_mm39"] = t.start_codon.eq("ATG")
    t["lifted_hg38"] = t.index.isin(hg.index)
    a = atlas.reindex(t.index)
    t["set"] = a["set"]
    t["primary"] = a["status"].eq("Unreviewed, Primary")
    t["diamond_human"] = a["diamond_species"].fillna("").str.contains("human")
    t["diamond_n_species"] = a["diamond_n_species"]
    t["exercise_sig_in"] = a["exercise_sig_in"].fillna("")
    t.reset_index().to_csv(D / "orbl_scores.tsv", sep="\t", index=False, float_format="%.4g")

    s = t[t.scored_mm39]
    print(f"catalog {len(t):,}; ATG-start scored on mm39 {len(s):,}; ORBLv NA {s.orblv_mm39.isna().sum():,}")
    print(f"lifted to hg38 {t.lifted_hg38.sum():,}; ORBLv NA there {t.loc[t.lifted_hg38, 'orblv_hg38'].isna().sum():,}; "
          f"ORBLq available {t.orblq_hg38.notna().sum():,}")

    def block(g):
        v, q = g.orblv_mm39, g.orblq_hg38
        return pd.Series({"n": len(g), "median ORBLv mm39": v.median(), f"ORBLv>={HI_V}": int((v >= HI_V).sum()),
                          "pct of scored": round(100 * (v.dropna() >= HI_V).mean(), 1), "ORBLq n": int(q.notna().sum()),
                          f"ORBLq>{HI_Q}": int((q > HI_Q).sum())})
    grp = s.assign(group=s["set"].where(s["set"].eq("Reviewed"), s.smorf_type))
    print("\nBy type (ATG-start):")
    print(grp.groupby("group").apply(block).sort_values("n", ascending=False).to_string(float_format="%.3g"))
    u = s[s["set"].eq("Unreviewed")]
    print("\nUnreviewed, Primary vs Comprehensive-only:")
    print(u.groupby("primary").apply(block).to_string(float_format="%.3g"))
    print("\nUnreviewed, DIAMOND human hit (peptide-level) vs ORBLv (ORF-level):")
    us = u[u.orblv_mm39.notna()]
    print(pd.crosstab(us.diamond_human, us.orblv_mm39 >= HI_V, margins=True).to_string())
    ex = u[u.exercise_sig_in.ne("")]
    print(f"\nUnreviewed ATG-start exercise-responsive (padj < 0.05 in any tissue): {len(ex):,}; "
          f"ORBLv >= {HI_V}: {(ex.orblv_mm39 >= HI_V).sum():,}; ORBLq > {HI_Q}: {(ex.orblq_hg38 > HI_Q).sum():,}; "
          f"both: {((ex.orblv_mm39 >= HI_V) & (ex.orblq_hg38 > HI_Q)).sum():,}")
    print(f"  vs not exercise-responsive: ORBLv >= {HI_V} in "
          f"{100 * (u[u.exercise_sig_in.eq('')].orblv_mm39.dropna() >= HI_V).mean():.1f}% of not-responsive vs "
          f"{100 * (ex.orblv_mm39.dropna() >= HI_V).mean():.1f}% of responsive")


if __name__ == "__main__":
    main()
