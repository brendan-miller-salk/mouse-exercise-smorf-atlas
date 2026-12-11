#!/usr/bin/env python3
"""Lift the ATG-start smORFs from mm39 to hg38 for ORBLq (ORBL's untranslated-ORF backgrounds exist only for hg38).

    $ORBL_VENV/bin/python code/conservation/orbl/lift_hg38.py CHAIN      (project root; CHAIN = mm39ToHg38.over.chain.gz)

Each exon's two ends are lifted separately. An ORF is kept if every end maps to exactly one place, all on one
chromosome and strand, with the exon order preserved; exon lengths may change (indels), as in Deutsch et al. 2026,
whose ORBL counts an ORF as intact whatever its length. ORBL itself then checks that the human sequence is an ORF
(ATG start, stop at the end, length a multiple of 3, no in-frame stop) and returns NA if not. (Until 2026-12-08 every
exon's length had to be unchanged, which dropped 22% of Reviewed smORFs for in-frame indels alone.) Biotype 'X+both' becomes two lines,
X+1 and X+2. Writes results/conservation/orbl/inputs/hg38.in: coords<TAB>strand<TAB>biotype<TAB>pan_id<TAB>smorf_type.
"""
import csv
import sys
from pathlib import Path

from pyliftover import LiftOver

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402
IN = rp.CONSERVATION / "orbl" / "inputs" / "catalog.tsv"
OUT = rp.CONSERVATION / "orbl" / "inputs" / "hg38.in"


def lift_blocks(lo, chrom, strand, coords):
    blocks = [tuple(int(x) for x in c.split(":")[1].split("-")) for c in coords.split("+")]
    out = []
    for a, b in blocks:
        ra = lo.convert_coordinate(chrom, a - 1, strand)
        rb = lo.convert_coordinate(chrom, b - 1, strand)
        if not ra or not rb or len(ra) != 1 or len(rb) != 1:
            return None
        (ca, pa, sa, _), (cb, pb, sb, _) = ra[0], rb[0]
        if ca != cb or sa != sb:
            return None
        out.append((ca, sa, min(pa, pb) + 1, max(pa, pb) + 1))
    if len({(c, s) for c, s, _, _ in out}) != 1:
        return None
    c, s = out[0][0], out[0][1]
    iv = [(x, y) for _, _, x, y in out]
    flipped = s != strand
    order = iv[::-1] if flipped else iv                  # genomic order in hg38
    if any(order[i][1] >= order[i + 1][0] for i in range(len(order) - 1)):
        return None
    return c, s, "+".join(f"{c}:{x}-{y}" for x, y in order)


def main():
    lo = LiftOver(sys.argv[1])
    n = kept = 0
    with open(IN) as fh, open(OUT, "w") as fo:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["start_codon"] != "ATG":
                continue
            n += 1
            res = lift_blocks(lo, r["chrom"], r["strand"], r["coords"])
            if not res:
                continue
            kept += 1
            c, s, coords = res
            bts = [r["biotype"].replace("+both", "+1"), r["biotype"].replace("+both", "+2")] \
                if r["biotype"].endswith("+both") else [r["biotype"]]
            for bt in bts:
                fo.write(f"{coords}\t{s}\t{bt}\t{r['pan_id']}\t{r['smorf_type']}\n")
    print(f"{kept} of {n} ATG-start smORFs lifted to hg38 -> {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
