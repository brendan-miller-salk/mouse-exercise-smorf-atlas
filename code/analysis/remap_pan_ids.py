#!/usr/bin/env python3
"""Translate pan_ids between two combines by ORF structure (chrom, start, end, strand, exon chain).

combine_results.py renumbers every pan_id whenever any run's catalogue changes, and writes
results/catalog/pan_id_keys.tsv (pan_id -> structure) each time; keep a dated copy in
results/catalog/pan_id_history/ before a recombine. This script maps old -> new by structure:

    python code/analysis/remap_pan_ids.py --old OLD_KEYS.tsv --new results/catalog/pan_id_keys.tsv \
        [--scan FILE ...] [--rewrite FILE ...]

Always writes <dir of --old>/map_<old stem>_to_<new stem>.tsv (old_pan_id, new_pan_id; blank = that structure
is gone). --scan lists, per file, the pan_ids it mentions and what they map to (nothing is changed).
--rewrite replaces each mapped pan_id in place (whole-word, all at once, so no chain swaps); the original
is kept as FILE.pre_remap. A pan_id whose structure is gone is left as is and reported; exit 2 if any.
"""
import argparse
import re
import shutil
import sys
from pathlib import Path

PAN = re.compile(r"\bpan_\d+\b")


def load(path):
    out = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            p, chrom, s, e, strand, exons = line.rstrip("\n").split("\t")
            out[p] = (chrom, s, e, strand, exons)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--old", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--scan", nargs="*", default=[])
    ap.add_argument("--rewrite", nargs="*", default=[])
    a = ap.parse_args()
    old, new = load(a.old), load(a.new)
    by_key = {k: p for p, k in new.items()}
    mapping = {p: by_key.get(k, "") for p, k in old.items()}
    kept = sum(1 for v in mapping.values() if v)
    out = Path(a.old).parent / f"map_{Path(a.old).stem}_to_{Path(a.new).stem}.tsv"
    with open(out, "w") as fh:
        fh.write("old_pan_id\tnew_pan_id\n")
        fh.writelines(f"{p}\t{q}\n" for p, q in mapping.items())
    print(f"{len(old):,} old pan_ids: {kept:,} found in the new combine, {len(old) - kept:,} gone; "
          f"new combine has {len(new):,}. Map: {out}")
    gone_any = False
    for f in a.scan + a.rewrite:
        text = Path(f).read_text()
        ids = sorted(set(PAN.findall(text)))
        gone = [p for p in ids if not mapping.get(p)]
        changed = [p for p in ids if mapping.get(p) and mapping[p] != p]
        print(f"{f}: {len(ids)} pan_ids, {len(changed)} renumbered, {len(gone)} gone"
              + (f" ({', '.join(gone[:8])}{' ...' if len(gone) > 8 else ''})" if gone else ""))
        gone_any |= bool(gone)
        if f in a.rewrite and changed:
            shutil.copyfile(f, f + ".pre_remap")
            Path(f).write_text(PAN.sub(lambda m: mapping.get(m.group(0)) or m.group(0), text))
    sys.exit(2 if gone_any else 0)


if __name__ == "__main__":
    main()
