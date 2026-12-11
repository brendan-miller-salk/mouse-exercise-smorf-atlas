#!/usr/bin/env python
"""Merge every run's deliverables into one results/ directory.

    python code/analysis/combine_results.py [--out results/catalog]

ORFs are matched across runs by exact structure (chrom, strand, exon chain from
scoring/orf_candidates.bed12) and given one pan_id. orf_ids are per-run, so
heart orf_00000001 and liver orf_00000001 are unrelated; pan_id is the only
cross-tissue key.

Writes to <out>/:
  orfs.csv       one row per ORF per tissue: pan_id, tissue, the run's orf_id,
                 tissues / comprehensive_in / primary_in, then the run's columns
  counts.tsv     all samples side by side; counted smORFs keyed by pan_id; NA =
                 that tissue never counted the ORF (not 0 reads). length_nt is
                 per tissue: the counted part depends on each run's fitted flank
  samples.tsv    sample -> tissue
  {reviewed,unreviewed}_smorfs.{gtf,nuc,pep}
                 union across tissues, one record per pan_id; orf_set is replaced
                 by comprehensive_in / primary_in (it differs between tissues)
"""
import argparse
import shutil
import time
import csv
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

ROOT = rp.ROOT
# label -> run directory, in output order
TISSUES = {t: rp.RUNS[t] for t in ("heart", "liver", "muscle", "brain", "kidney", "lung", "beige", "wat", "bat")}
SETS = ("reviewed_smorfs", "unreviewed_smorfs")
GTF_SOURCE = "smORF_catalog"      # column 2 of the combined GTFs, whatever the per-run files say


def orf_keys(bed12):
    """orf_id -> (chrom, start, end, strand, exon chain) from a BED12."""
    keys = {}
    with open(bed12) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            start = int(f[1])
            sizes = [int(x) for x in f[10].rstrip(",").split(",")]
            offs = [int(x) for x in f[11].rstrip(",").split(",")]
            chain = tuple((start + o, start + o + s) for o, s in zip(offs, sizes))
            keys[f[3]] = (f[0], start, int(f[2]), f[5], chain)
    return keys


def read_fasta(path):
    recs, rid = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                rid = line[1:].split(" ", 1)[0]
                recs[rid] = [line, []]
            elif line:
                recs[rid][1].append(line)
    return {k: (h, "".join(s)) for k, (h, s) in recs.items()}


def gtf_attr(line, key):
    tag = f'{key} "'
    i = line.index(tag) + len(tag)
    return line[i:line.index('"', i)]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default=str(rp.CATALOG))
    ap.add_argument("--allow-renumber", action="store_true",
                    help="permit a combine that changes existing pan_ids (new/changed runs). Without it the script "
                         "stops before writing anything if any pan_id would change.")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(exist_ok=True)
    res = {t: rp.run_results(d) for t, d in TISSUES.items()}

    # --- pan_id: one per distinct ORF structure -------------------------------
    keys = {t: orf_keys(res[t] / "scoring" / "orf_candidates.bed12") for t in TISSUES}
    for t, k in keys.items():
        if len(set(k.values())) != len(k):
            sys.exit(f"{t}: two orf_ids share one structure; pan_id would be ambiguous")
    distinct = sorted({k for kt in keys.values() for k in kt.values()})
    width = len(str(len(distinct)))
    pan_of_key = {k: f"pan_{i:0{width}d}" for i, k in enumerate(distinct, 1)}
    pan = {t: {o: pan_of_key[k] for o, k in keys[t].items()} for t in TISSUES}

    # --- GATE: pan_id renumbering (2026-11-18) ----------------------------------
    # Every figure pick, PINNED dict, frozen cluster file and track cache is keyed by pan_id.
    # A combine whose catalogue differs from the last one renumbers pan_ids, silently re-pointing all of them at
    # other ORFs. So: if pan_id_keys.tsv exists and the new numbering differs in ANY pan_id, stop before writing
    # anything unless --allow-renumber was given; with it, archive the old keys first.
    key_line = {pan_of_key[k]: f"{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t" + ",".join(f"{a}-{b}" for a, b in k[4])
                for k in distinct}
    old_path = out / "pan_id_keys.tsv"
    if old_path.exists():
        old = {}
        with open(old_path) as fh:
            next(fh)
            for line in fh:
                p_, rest = line.rstrip("\n").split("\t", 1)
                old[p_] = rest
        moved = sum(1 for p_, v in old.items() if key_line.get(p_) != v)
        added = sum(1 for p_ in key_line if p_ not in old)
        if moved or added:
            msg = (f"pan_ids would change: {moved:,} of {len(old):,} existing pan_ids now name a different ORF "
                   f"or vanish, {added:,} new pan_ids.")
            if not args.allow_renumber:
                sys.exit("REFUSED (nothing written): " + msg + "\nEvery pan_id-keyed file (figure picks, PINNED, "
                         "frozen clusters, track caches, atlas) would point at other ORFs. If the runs "
                         "really changed, rerun with --allow-renumber, then remap: code/analysis/remap_pan_ids.py --old "
                         "<archived keys> --new results/catalog/pan_id_keys.tsv --scan / --rewrite.")
            hist = out / "pan_id_history"
            hist.mkdir(exist_ok=True)
            arch = hist / f"pan_id_keys_{time.strftime('%Y-%m-%d_%H%M%S')}.tsv"
            shutil.copyfile(old_path, arch)
            print(f"--allow-renumber: {msg}\nold keys archived to {arch}\nNEXT: python code/analysis/remap_pan_ids.py "
                  f"--old {arch} --new {old_path} --scan, then --rewrite; rebuild every track cache.", flush=True)
        else:
            print(f"pan_ids unchanged ({len(old):,}): safe to overwrite", flush=True)

    # pan_id -> structure, so pan_ids pinned anywhere can be remapped after a recombine renumbers them
    # (code/analysis/remap_pan_ids.py)
    with open(out / "pan_id_keys.tsv", "w") as fh:
        fh.write("pan_id\tchrom\tstart\tend\tstrand\texons\n")
        for k in distinct:
            fh.write(f"{pan_of_key[k]}\t{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t"
                     + ",".join(f"{a}-{b}" for a, b in k[4]) + "\n")

    # --- orfs.csv -------------------------------------------------------------
    # Columns are those every run has, in the first run's order. A run annotated by a newer tool
    # version can carry extra columns (brain, 2026-11-17: ShortStop v1.2.0's shortstop_sam_*); those
    # are dropped with a note rather than left blank for the other runs.
    heads = {t: list(pd.read_csv(res[t] / "orfs.csv", nrows=0).columns) for t in TISSUES}
    first = next(iter(TISSUES))
    cols = [c for c in heads[first] if all(c in h for h in heads.values())]
    for t, h in heads.items():
        if extra := [c for c in h if c not in cols]:
            print(f"{t}: dropping orfs.csv columns not in every run: {', '.join(extra)}", file=sys.stderr)
    frames = []
    for t in TISSUES:
        df = pd.read_csv(res[t] / "orfs.csv", dtype=str, keep_default_na=False)[cols]
        missing = set(df["orf_id"]) - set(pan[t])
        if missing:
            sys.exit(f"{t}: {len(missing)} orfs.csv ids not in orf_candidates.bed12")
        df.insert(0, "tissue", t)
        df.insert(0, "pan_id", df["orf_id"].map(pan[t]))
        frames.append(df)
    orfs = pd.concat(frames, ignore_index=True)
    order = {t: i for i, t in enumerate(TISSUES)}

    def tissue_list(mask):
        g = orfs[mask].groupby("pan_id")["tissue"]
        return g.agg(lambda s: ",".join(sorted(s, key=order.get)))

    comp = orfs["orf_set"].isin(["primary", "comprehensive"])
    per_pan = {
        "tissues": tissue_list(orfs["pan_id"].notna()),
        "comprehensive_in": tissue_list(comp),
        "primary_in": tissue_list(orfs["orf_set"] == "primary"),
    }
    if "above_cds_median" in orfs:     # workflow flag on Primary smORFs
        per_pan["above_cds_median_in"] = tissue_list(orfs["above_cds_median"] == "True")
    for i, (name, s) in enumerate(per_pan.items()):
        orfs.insert(3 + i, name, orfs["pan_id"].map(s).fillna(""))
    orfs["_t"] = orfs["tissue"].map(order)
    orfs = orfs.sort_values(["pan_id", "_t"]).drop(columns="_t")
    orfs.to_csv(out / "orfs.csv", index=False, quoting=csv.QUOTE_MINIMAL)

    # --- counts.tsv -----------------------------------------------------------
    raw_cols, rpkm_cols, parts = [], [], []
    for t in TISSUES:
        c = pd.read_csv(res[t] / "counts.tsv", sep="\t", dtype=str, keep_default_na=False)
        novel = c["feature_type"].isin(["unreviewed_smorf", "novel_smorf"])
        unk = set(c.loc[novel, "feature_id"]) - set(pan[t])
        if unk:
            sys.exit(f"{t}: {len(unk)} counted smORFs not in orf_candidates.bed12")
        c.loc[novel, "feature_id"] = c.loc[novel, "feature_id"].map(pan[t])
        samples = [x for x in c.columns[3:] if not x.startswith("rpkm_")]
        clash = set(samples) & set(raw_cols)
        if clash:
            sys.exit(f"{t}: sample names already used by another tissue: {sorted(clash)}")
        raw_cols += samples
        rpkm_cols += [f"rpkm_{s}" for s in samples]
        parts.append(c.set_index(["feature_id", "feature_type"]))
    # A smORF's counted nt = ORF minus canonical CDS widened by the run's fitted
    # flank, so one pan_id can have a different length_nt in each tissue.
    len_cols = [f"length_nt_{t}" for t in TISSUES]
    lengths = pd.concat([p["length_nt"].rename(c) for c, p in zip(len_cols, parts)], axis=1)
    canon = lengths[lengths.index.get_level_values("feature_type") == "canonical"]
    bad = canon.apply(lambda r: r.dropna().nunique() > 1, axis=1)
    if bad.any():
        sys.exit(f"{bad.sum()} canonical genes have different length_nt across tissues, "
                 f"e.g. {bad[bad].index[0]}")
    counts = pd.concat([lengths] + [p.drop(columns="length_nt") for p in parts], axis=1)
    counts = counts[len_cols + raw_cols + rpkm_cols].reset_index()
    counts["_c"] = counts["feature_type"] != "canonical"
    counts = counts.sort_values(["_c", "feature_id"]).drop(columns="_c")
    counts.to_csv(out / "counts.tsv", sep="\t", index=False, na_rep="NA")

    with open(out / "samples.tsv", "w") as fh:
        fh.write("sample\ttissue\n")
        for t, p in zip(TISSUES, parts):
            for s in (x for x in p.columns[1:] if not x.startswith("rpkm_")):
                fh.write(f"{s}\t{t}\n")

    # --- gtf / nuc / pep ------------------------------------------------------
    set_of_pan = {}
    for name in SETS:
        gtf = defaultdict(dict)                     # pan_id -> tissue -> lines
        seqs = {"nuc": defaultdict(dict), "pep": defaultdict(dict)}
        for t in TISSUES:
            with open(res[t] / f"{name}.gtf") as fh:
                for line in fh:
                    if line.startswith("#") or not line.strip():
                        continue
                    p = pan[t][gtf_attr(line, "transcript_id")]
                    gtf[p].setdefault(t, []).append(line.rstrip("\n"))
            for ext in seqs:
                for oid, rec in read_fasta(res[t] / f"{name}.{ext}").items():
                    seqs[ext][pan[t][oid]][t] = rec
        for p in gtf:
            if set_of_pan.setdefault(p, name) != name:
                sys.exit(f"{p} is in both reviewed and unreviewed sets")

        with open(out / f"{name}.gtf", "w") as fh:
            for p in sorted(gtf):
                ts = sorted(gtf[p], key=order.get)
                strip = lambda ls: [l.split("\t", 8)[:8] + [_drop_ids(l)] for l in ls]
                ref = strip(gtf[p][ts[0]])
                for t in ts[1:]:
                    if strip(gtf[p][t]) != ref:
                        sys.exit(f"{p}: {name}.gtf records differ between {ts[0]} and {t}")
                prim = per_pan["primary_in"].get(p, "")
                for f in ref:
                    attrs = (f'gene_id "{p}"; transcript_id "{p}"; {f[8]} '
                             f'comprehensive_in "{",".join(ts)}"; primary_in "{prim}";')
                    fh.write("\t".join([f[0], GTF_SOURCE] + f[2:8] + [attrs]) + "\n")
        for ext, recs in seqs.items():
            if set(recs) != set(gtf):
                sys.exit(f"{name}.{ext} and {name}.gtf cover different ORFs")
            with open(out / f"{name}.{ext}", "w") as fh:
                for p in sorted(recs):
                    ts = sorted(recs[p], key=order.get)
                    head, seq = recs[p][ts[0]]
                    if any(recs[p][t][1] != seq for t in ts[1:]):
                        sys.exit(f"{p}: {name}.{ext} sequence differs across tissues")
                    rest = [w for w in head.split(" ")[1:] if not w.startswith("orf_set=")]
                    prim = per_pan["primary_in"].get(p, "") or "-"
                    tag = [f"comprehensive_in={','.join(ts)}", f"primary_in={prim}"]
                    fh.write(" ".join([f">{p}"] + rest[:-1] + tag + rest[-1:]) + "\n")
                    for i in range(0, len(seq), 60):
                        fh.write(seq[i:i + 60] + "\n")

    # BED12 companions of the GTFs (pan_id_keys.tsv is written above)
    sys.path.insert(0, str(rp.SCRIPTS))
    from catalog_to_bed import write_catalogue_beds
    write_catalogue_beds(out)

    n_multi = (orfs.groupby("pan_id")["tissue"].nunique() > 1).sum()
    print(f"{len(distinct):,} distinct ORFs ({n_multi:,} in >1 tissue), "
          f"{len(orfs):,} orfs.csv rows, {len(counts):,} count rows x "
          f"{len(raw_cols)} samples -> {out}")


def _drop_ids(line):
    """GTF attributes minus gene_id, transcript_id and orf_set (tissue-specific)."""
    attrs = line.rstrip("\n").split("\t", 8)[8].strip().rstrip(";").split(";")
    keep = [a.strip() for a in attrs
            if a.strip().split(" ", 1)[0] not in ("gene_id", "transcript_id", "orf_set")]
    return " ".join(a + ";" for a in keep)


if __name__ == "__main__":
    main()
