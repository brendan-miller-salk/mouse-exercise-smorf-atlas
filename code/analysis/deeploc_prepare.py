#!/usr/bin/env python3
"""results/catalog/{reviewed,unreviewed}_smorfs.pep -> DeepLoc 2.1 inputs.

The Comprehensive smORF set (23,836 pan_ids) has fewer distinct proteins than ORFs, and
DeepLoc's output depends only on the sequence, so each distinct sequence is predicted once.

  results/localization/deeploc/input/seq_map.tsv         pan_id, set (reviewed/unreviewed), seq_id,
                                                 aa_length
  results/localization/deeploc/input/unique_seqs.fasta   one record per seq_id
  results/localization/deeploc/input/chunks/chunk_NNN.fasta
                                                 the same records split into --n-chunks
                                                 files of near-equal total length
  results/localization/deeploc/input/calibration.fasta   --n-calib random records, for timing

  --update: after the catalogue changes, keep the existing chunks and runs, and write only
  results/localization/deeploc/input/update.fasta: sequences either model has not predicted yet
  (a DeepLoc 2.1 update runs it; deeploc_merge.py reads every run folder).

seq_id is 's' + the first 16 hex of md5(sequence). It survives a rerun of
combine_results.py, which renumbers pan_ids. Sequences are literal (non-AUG starts are
not changed to Met), as in aa_seq.
"""
import argparse
import glob
import hashlib
import os
import random
import sys
from pathlib import Path

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

PEP = {"reviewed": str(rp.CATALOG / "reviewed_smorfs.pep"),
       "unreviewed": str(rp.CATALOG / "unreviewed_smorfs.pep")}
OUT = str(rp.LOCALIZATION / "deeploc" / "input")


def read_pep(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            elif line:
                seq.append(line)
    if name:
        yield name, "".join(seq)


def write_fasta(path, records):
    with open(path, "w") as fh:
        for sid, seq in records:
            fh.write(f">{sid}\n{seq}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-chunks", type=int, default=16)
    ap.add_argument("--n-calib", type=int, default=200)
    ap.add_argument("--update", action="store_true", help="write only update.fasta (unpredicted sequences)")
    args = ap.parse_args()

    rows, seqs = [], {}
    for set_name, path in PEP.items():
        for pan_id, seq in read_pep(path):
            if set(seq) - set("ACDEFGHIKLMNPQRSTVWY"):
                raise SystemExit(f"{pan_id}: non-standard residue in {seq}")
            sid = "s" + hashlib.md5(seq.encode()).hexdigest()[:16]
            if seqs.setdefault(sid, seq) != seq:
                raise SystemExit(f"md5 prefix collision for {sid}")
            rows.append((pan_id, set_name, sid, len(seq)))
    if len({r[0] for r in rows}) != len(rows):
        raise SystemExit("a pan_id appears twice across the .pep files")

    if args.update:
        with open(f"{OUT}/seq_map.tsv", "w") as fh:
            fh.write("pan_id\tset\tseq_id\taa_length\n")
            for r in sorted(rows):
                fh.write("\t".join(map(str, r)) + "\n")
        write_fasta(f"{OUT}/unique_seqs.fasta", sorted(seqs.items()))
        done = None
        for model in ("fast", "accurate"):
            ids = set()
            for f in glob.glob(f"{rp.LOCALIZATION}/deeploc/runs/{model}/*/results_*.csv"):
                with open(f) as fh:
                    ids |= {line.split(",", 1)[0] for line in fh if not line.startswith("Protein_ID")}
            done = ids if done is None else done & ids
        new = sorted((s, q) for s, q in seqs.items() if s not in done)
        write_fasta(f"{OUT}/update.fasta", new)
        print(f"{len(rows)} pan_ids -> {len(seqs)} distinct sequences; {len(new)} not yet predicted by "
              f"both models -> {OUT}/update.fasta")
        return

    os.makedirs(f"{OUT}/chunks", exist_ok=True)
    for old in glob.glob(f"{OUT}/chunks/chunk_*.fasta"):  # a rerun may use fewer chunks
        os.remove(old)
    with open(f"{OUT}/seq_map.tsv", "w") as fh:
        fh.write("pan_id\tset\tseq_id\taa_length\n")
        for r in sorted(rows):
            fh.write("\t".join(map(str, r)) + "\n")
    write_fasta(f"{OUT}/unique_seqs.fasta", sorted(seqs.items()))

    # Longest first onto the lightest chunk; cost ~ tokens (sequence + BOS/EOS).
    chunks = [[] for _ in range(args.n_chunks)]
    load = [0] * args.n_chunks
    for sid, seq in sorted(seqs.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        i = load.index(min(load))
        chunks[i].append((sid, seq))
        load[i] += len(seq) + 2
    for i, recs in enumerate(chunks):
        write_fasta(f"{OUT}/chunks/chunk_{i:03d}.fasta", recs)

    calib = random.Random(1).sample(sorted(seqs.items()), args.n_calib)
    write_fasta(f"{OUT}/calibration.fasta", calib)

    n_rev = sum(r[1] == "reviewed" for r in rows)
    print(f"{len(rows)} pan_ids ({n_rev} reviewed) -> {len(seqs)} distinct sequences")
    print(f"{args.n_chunks} chunks of {min(map(len, chunks))}-{max(map(len, chunks))} "
          f"sequences, {min(load)}-{max(load)} tokens")
    print(f"calibration: {args.n_calib} sequences, "
          f"{sum(len(s) for _, s in calib) / args.n_calib:.1f} aa mean")


if __name__ == "__main__":
    main()
