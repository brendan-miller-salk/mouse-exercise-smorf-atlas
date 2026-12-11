"""Cross-dataset sharing of Primary smORFs: exact structure (pan_id) vs stop codon.

Run on the cluster from the repo root (reads results/catalog/orfs.csv):
  python code/tables/stop_codon_sharing.py --out results/supplementary_tables/inputs/   (Table S3c-d inputs)

Stop locus = (chrom, strand, genomic end of the stop codon). The scoring BED12 that defines pan_id includes the
stop (checked below: exon-chain length == 3*aa_length + 3), so the stop's outer edge is the BED end on + and the
BED start on -. That is exactly orfs.csv's `isoform_group` (checked below), which is used as the key.

Writes stop_codon_sharing.tsv (summary) and stop_codon_pairwise.tsv into --out.
"""
import argparse
import itertools
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

DS = ["heart", "liver", "muscle", "brain", "kidney", "lung", "beige", "wat", "bat"]
SOURCE = {"brain": "GSE94982", "kidney": "GSE94982", "lung": "GSE94982",
          "beige": "PRJNA812862", "wat": "PRJNA812862", "bat": "PRJNA812862"}

ap = argparse.ArgumentParser()
ap.add_argument("--combined", default=str(rp.CATALOG))
ap.add_argument("--out", required=True)
args = ap.parse_args()
out = Path(args.out)
out.mkdir(parents=True, exist_ok=True)

d = pd.read_csv(Path(args.combined) / "orfs.csv", low_memory=False,
                usecols=["pan_id", "tissue", "orf_set", "is_smorf", "chrom", "start", "end", "strand",
                         "isoform_group", "aa_length"])
assert d.groupby(["pan_id", "tissue"]).size().max() == 1
d["is_smorf"] = d.is_smorf.astype(str) == "True"

# --- stop locus: verify isoform_group == stop codon outer edge from the BED12 chain --------------------------
keys = pd.read_csv(Path(args.combined) / "pan_id_keys.tsv", sep="\t")
ex = keys.exons.str.split(",")
keys["chain_len"] = ex.apply(lambda xs: sum(int(b) - int(a) for a, b in (x.split("-") for x in xs)))
keys["stop_edge"] = [int(x[-1].split("-")[1]) if s == "+" else int(x[0].split("-")[0])
                     for x, s in zip(ex, keys.strand)]
keys["stop_key"] = keys.chrom + ":" + keys.strand + ":" + keys.stop_edge.astype(str)
u = d.drop_duplicates("pan_id").merge(keys[["pan_id", "chain_len", "stop_key"]], on="pan_id")
n_stop_incl = int((u.chain_len == 3 * u.aa_length + 3).sum())
n_key_match = int((u.stop_key == u.isoform_group).sum())
print(f"check: chain == 3*aa+3 for {n_stop_incl:,}/{len(u):,} pan_ids; isoform_group == derived stop for "
      f"{n_key_match:,}/{len(u):,}")
d["stop"] = d.pan_id.map(dict(zip(keys.pan_id, keys.stop_key)))

prim = d[d.orf_set == "primary"]
comp_only = d[d.orf_set == "comprehensive"]          # Comprehensive but not Primary
called = d                                           # any caller call (incl. excluded)
ps = prim[prim.is_smorf]


def sets(df, key):
    return df.groupby(key).tissue.agg(frozenset)


rows = []
pair_rows = []


def summarise(level, key, unit_sets, note=""):
    n = len(unit_sets)
    k = unit_sets.apply(len)
    rows.append(dict(level=level, unit=key, n_units=n, n_single=int((k == 1).sum()),
                     pct_single=round(100 * (k == 1).mean(), 1), n_all_nine=int((k == 9).sum()),
                     n_combinations=unit_sets.nunique(), median_datasets=float(k.median()), note=note))
    for a, b in itertools.combinations(DS, 2):
        na = int(unit_sets.apply(lambda s: a in s).sum())
        nb = int(unit_sets.apply(lambda s: b in s).sum())
        nab = int(unit_sets.apply(lambda s: a in s and b in s).sum())
        only = int(unit_sets.apply(lambda s: s == frozenset({a, b})).sum())
        pair_rows.append(dict(level=level, a=a, b=b, n_a=na, n_b=nb, n_both=nab, n_only_this_pair=only,
                              jaccard=round(nab / (na + nb - nab), 4) if na + nb - nab else 0,
                              overlap_of_smaller=round(nab / min(na, nb), 4) if min(na, nb) else 0,
                              same_source=SOURCE.get(a, a) == SOURCE.get(b, b)))


# 1. exact structure
ex_sets = sets(ps, "pan_id")
summarise("exact", "pan_id", ex_sets, "Primary smORF pan_ids; datasets where that exact structure is Primary")

# 2. stop codon, smORF-only loci and any-length loci
st_sets = sets(ps, "stop")
summarise("stop", "stop locus", st_sets, "loci of Primary smORFs; datasets where a Primary smORF ends there")
# datasets where ANY Primary ORF (any length) ends at a Primary-smORF stop
st_any = sets(prim[prim.stop.isin(st_sets.index)], "stop")
summarise("stop_anylen", "stop locus", st_any,
          "same loci; datasets where a Primary ORF of any length ends there")

# --- single-dataset exact smORFs vs other datasets ------------------------------------------------------------
single = ex_sets[ex_sets.apply(len) == 1].apply(lambda s: next(iter(s)))   # pan_id -> its one Primary dataset
pan_stop = dict(zip(keys.pan_id, keys.stop_key))
sd = pd.DataFrame({"pan_id": single.index, "ds": single.values})
sd["stop"] = sd.pan_id.map(pan_stop)


def other(df_sets, key_col):
    return [bool(s - {t}) if isinstance(s, frozenset) else False
            for s, t in zip(sd[key_col].map(df_sets), sd.ds)]


prim_stop_smorf = sets(ps, "stop")
prim_stop_any = sets(prim, "stop")
comp_stop_any = sets(pd.concat([prim, comp_only]), "stop")
comp_stop_smorf = sets(pd.concat([prim, comp_only]).query("is_smorf"), "stop")
comp_only_pan = sets(comp_only, "pan_id")
comp_only_stop = sets(comp_only, "stop")
called_pan = sets(called, "pan_id")
called_stop = sets(called, "stop")
sd["stop_primary_elsewhere_smorf"] = other(prim_stop_smorf, "stop")
sd["stop_primary_elsewhere_anylen"] = other(prim_stop_any, "stop")
sd["stop_comprehensive_elsewhere_anylen"] = other(comp_stop_any, "stop")
sd["stop_comprehensive_elsewhere_smorf"] = other(comp_stop_smorf, "stop")
sd["self_comprehensive_elsewhere"] = other(comp_only_pan, "pan_id")
sd["stop_comp_not_primary_elsewhere"] = other(comp_only_stop, "stop")
sd["self_called_elsewhere"] = other(called_pan, "pan_id")
sd["stop_called_elsewhere"] = other(called_stop, "stop")
n1 = len(sd)
for c, txt in [("stop_primary_elsewhere_smorf", "shares stop with a smORF Primary in another dataset (B's 2,079)"),
               ("stop_primary_elsewhere_anylen", "shares stop with an ORF (any length) Primary in another dataset "),
               ("stop_comprehensive_elsewhere_anylen", "shares stop with an ORF Comprehensive or Primary in another dataset (B's 4,044)"),
               ("stop_comprehensive_elsewhere_smorf", "shares stop with a smORF Comprehensive or Primary in another dataset"),
               ("self_comprehensive_elsewhere", "same pan_id is Comprehensive (not Primary) in another dataset (B's 1,896)"),
               ("self_called_elsewhere", "same pan_id is a caller call (any orf_set, incl. excluded) in another dataset"),
               ("stop_called_elsewhere", "stop locus has any caller call in another dataset")]:
    rows.append(dict(level="exact_single", unit="pan_id", n_units=n1, n_single=int(sd[c].sum()),
                     pct_single=round(100 * sd[c].mean(), 1), note=f"{c}: {txt}"))

# stop-level single loci: Comprehensive (not Primary) elsewhere
st_single = st_sets[st_sets.apply(len) == 1]
cs = [bool(comp_only_stop.get(k, frozenset()) - s) for k, s in st_single.items()]
ca = [bool(called_stop.get(k, frozenset()) - s) for k, s in st_single.items()]
rows.append(dict(level="stop_single", unit="stop locus", n_units=len(st_single), n_single=int(sum(cs)),
                 pct_single=round(100 * sum(cs) / len(st_single), 1),
                 note="single-dataset Primary-smORF stop loci with a Comprehensive-not-Primary ORF ending there in another dataset"))
rows.append(dict(level="stop_single", unit="stop locus", n_units=len(st_single), n_single=int(sum(ca)),
                 pct_single=round(100 * sum(ca) / len(st_single), 1),
                 note="single-dataset Primary-smORF stop loci with any caller call ending there in another dataset"))
# single at both levels (exact-single pan_ids whose stop locus is also single-dataset)
both = int((~sd.stop_primary_elsewhere_smorf).sum())
rows.append(dict(level="exact_single", unit="pan_id", n_units=n1, n_single=both, pct_single=round(100 * both / n1, 1),
                 note="exact-single pan_ids whose stop locus is also single-dataset (smORF loci)"))
# per dataset: exact vs stop single-dataset counts
for t in DS:
    e = int((single == t).sum())
    s = int(st_single.apply(lambda x: t in x).sum())
    rows.append(dict(level="per_dataset", unit=t, n_units=int(ex_sets.apply(lambda x: t in x).sum()), n_single=e,
                     pct_single=round(100 * e / max(1, int(ex_sets.apply(lambda x: t in x).sum())), 1),
                     note=f"exact: Primary smORF pan_ids in {t} / single-dataset; stop-level single loci = {s} of "
                          f"{int(st_sets.apply(lambda x: t in x).sum())}"))

pd.DataFrame(rows).to_csv(out / "stop_codon_sharing.tsv", sep="\t", index=False)
pd.DataFrame(pair_rows).to_csv(out / "stop_codon_pairwise.tsv", sep="\t", index=False)
pd.set_option("display.width", 250, "display.max_colwidth", 120, "display.max_rows", 200)
print(pd.DataFrame(rows).to_string())
pw = pd.DataFrame(pair_rows)
for lv in ["exact", "stop"]:
    print(pw[pw.level == lv].sort_values("jaccard", ascending=False).head(8).to_string())
    print(pw[pw.level == lv].sort_values("n_only_this_pair", ascending=False).head(8).to_string())
