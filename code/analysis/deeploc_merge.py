#!/usr/bin/env python3
"""results/localization/deeploc/runs/<model>/chunk_NNN/results_*.csv -> results/localization/deeploc_smorfs.csv

One row per Comprehensive smORF (pan_id), the two DeepLoc 2.1 models side by side.
  pan_id, set, seq_id, aa_length     from results/localization/deeploc/input/seq_map.tsv
  below_training_length              aa_length < 40: shorter than every protein DeepLoc 2.x
                                     was trained on (Swissprot_Train_Validation_dataset.csv,
                                     28,303 proteins, 40-34,350 aa; only 16 are < 50 aa)
  in_deeploc_training                the exact sequence is in that training set, so DeepLoc
                                     has seen its curated label (deeploc_training_seq_md5.txt)
  smorf_type ... primary_in          context from results/catalog/orfs.csv
  <model>_localizations              DeepLoc's multi-label call, '|'-separated. When no
                                     class passes its threshold DeepLoc still reports the
                                     closest one, so this is never empty.
  <model>_signals                    sorting signals behind the call ('' = none)
  <model>_membrane_types             '|'-separated, same rule as localizations
  <model>_p_<class>                  the 10 location and 4 membrane-type probabilities
  models_agree                       fast and accurate localizations are the same set
model: fast = ESM1b, accurate = ProtT5. A model with no runs/ folder is left out. Each
chunk must have exactly one results file with one row per input sequence.
"""
import glob
import hashlib
import os
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

D = str(rp.LOCALIZATION / "deeploc")
OUT = str(rp.LOCALIZATION / "deeploc_smorfs.csv")
ORFS = str(rp.CATALOG / "orfs.csv")
CONTEXT = ["pan_id", "smorf_type", "blastoff_class", "blastoff_acc", "host_gene_name",
           "comprehensive_in", "primary_in"]
LOCS = ["Cytoplasm", "Nucleus", "Extracellular", "Cell membrane", "Mitochondrion", "Plastid",
        "Endoplasmic reticulum", "Lysosome/Vacuole", "Golgi apparatus", "Peroxisome"]
MEMS = ["Peripheral", "Transmembrane", "Lipid anchor", "Soluble"]
MIN_TRAIN_AA = 40  # shortest protein in DeepLoc 2.0/2.1's training set


def slug(name):
    return re.sub(r"[ /]+", "_", name.lower())


def fasta_ids(path):
    with open(path) as fh:
        return [line[1:].split()[0] for line in fh if line.startswith(">")]


def training_seq_ids():
    """seq_ids whose sequence is in DeepLoc's training set (input records are 2 lines)."""
    with open(f"{D}/deeploc_training_seq_md5.txt") as fh:
        train = {line.strip() for line in fh if not line.startswith("#")}
    with open(f"{D}/input/unique_seqs.fasta") as fh:
        lines = fh.read().split()
    return {sid[1:] for sid, seq in zip(lines[::2], lines[1::2])
            if hashlib.md5(seq.encode()).hexdigest() in train}


def read_model(model, need):
    """Every run folder's results (the 16 chunks, then any update runs). A chunk folder must
    have exactly one results file matching its input; a sequence predicted twice must agree."""
    parts = []
    for fa in sorted(glob.glob(f"{D}/input/chunks/chunk_*.fasta")):
        name = os.path.basename(fa).removesuffix(".fasta")
        res = glob.glob(f"{D}/runs/{model}/{name}/results_*.csv")
        if len(res) != 1:
            raise SystemExit(f"{model} {name}: {len(res)} results files, expected 1")
        df = pd.read_csv(res[0], dtype={"Signals": str}, keep_default_na=False)
        ids = fasta_ids(fa)
        if df.Protein_ID.duplicated().any() or set(df.Protein_ID) != set(ids):
            raise SystemExit(f"{model} {name}: results do not match the {len(ids)} inputs")
        parts.append(df)
    for res in sorted(glob.glob(f"{D}/runs/{model}/update_*/results_*.csv")):
        parts.append(pd.read_csv(res, dtype={"Signals": str}, keep_default_na=False))
    df = pd.concat(parts, ignore_index=True)
    dup = df[df.Protein_ID.duplicated(keep=False)]
    if len(dup) and (dup.groupby("Protein_ID").nunique() > 1).any().any():
        raise SystemExit(f"{model}: a sequence was predicted twice with different results")
    df = df.drop_duplicates("Protein_ID")
    missing = set(need) - set(df.Protein_ID)
    if missing:
        raise SystemExit(f"{model}: {len(missing)} sequences have no prediction (run a DeepLoc 2.1 update)")
    df = df[df.Protein_ID.isin(set(need))]
    probs = df[LOCS + MEMS].apply(pd.to_numeric)
    if probs.isna().any().any() or ((probs < 0) | (probs > 1)).any().any():
        raise SystemExit(f"{model}: probability outside [0, 1]")
    if (df.Localizations == "").any():
        raise SystemExit(f"{model}: empty Localizations")
    df = df.rename(columns={"Protein_ID": "seq_id", "Localizations": "localizations",
                            "Signals": "signals", "Membrane types": "membrane_types"})
    df = df.rename(columns={c: f"p_{slug(c)}" for c in LOCS + MEMS})
    print(f"{model}: {len(df)} sequences")
    return df.set_index("seq_id").add_prefix(f"{model}_")


def main():
    seq_map = pd.read_csv(f"{D}/input/seq_map.tsv", sep="\t")
    seq_map["below_training_length"] = seq_map.aa_length < MIN_TRAIN_AA
    seq_map["in_deeploc_training"] = seq_map.seq_id.isin(training_seq_ids())
    models = [m for m in ("fast", "accurate") if os.path.isdir(f"{D}/runs/{m}")]
    if not models:
        raise SystemExit(f"no {D}/runs/<model> folders yet")
    out = seq_map
    for m in models:
        out = out.merge(read_model(m, seq_map["seq_id"].unique()), left_on="seq_id", right_index=True, how="left",
                        validate="m:1")
        if out[f"{m}_localizations"].isna().any():
            raise SystemExit(f"{m}: some seq_ids have no prediction")
    if len(models) == 2:
        out["models_agree"] = [set(a.split("|")) == set(b.split("|")) for a, b in
                               zip(out.fast_localizations, out.accurate_localizations)]

    ctx = pd.read_csv(ORFS, usecols=CONTEXT, low_memory=False).drop_duplicates("pan_id")
    out = out.merge(ctx, on="pan_id", how="left", validate="1:1")
    if out.smorf_type.isna().any():
        raise SystemExit("pan_id missing from orfs.csv: rerun deeploc_prepare.py after "
                         "combine_results.py")
    lead = (["pan_id", "set", "seq_id", "aa_length", "below_training_length",
             "in_deeploc_training"] + CONTEXT[1:])
    out = out[lead + [c for c in out.columns if c not in lead]]
    out.to_csv(OUT, index=False)
    print(f"wrote {OUT}: {len(out)} rows x {out.shape[1]} columns")

    bins = pd.cut(out.aa_length, [0, 19, 39, 99, 150], labels=["<20", "20-39", "40-99", "100-150"])
    for m in models:
        calls = out[[f"{m}_localizations"]].assign(set=out.set, len=bins)
        calls = calls.assign(loc=calls[f"{m}_localizations"].str.split("|")).explode("loc")
        print(f"\n{m}: ORFs with each location (multi-label), by set and length")
        print(pd.crosstab(calls["loc"], [calls.set, calls.len]).to_string())
    if len(models) == 2:
        print("\nfast and accurate agree:", out.groupby("set").models_agree.mean().round(3).to_dict())


if __name__ == "__main__":
    main()
