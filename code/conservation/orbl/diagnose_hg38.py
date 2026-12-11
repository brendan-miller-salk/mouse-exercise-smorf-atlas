#!/usr/bin/env python3
"""Why each ATG-start smORF did or did not get an ORBLq: liftover step by step, then the human sequence itself.

    $T/orbl_venv/bin/python code/conservation/orbl/diagnose_hg38.py CHAIN MM39_FA HG38_FA      (project root)

Liftover reasons follow lift_hg38.py's rules, first failure wins; an exon whose length changed (net indel) is reported
as such but is lifted and sent to ORBL, as lift_hg38.py does since 2026-12-08. For lifted smORFs the spliced hg38
sequence is read and checked: length a multiple of 3, ATG start, stop codon at the end, no in-frame stop before it. The mouse sequence is checked the same way, as a control on the coordinates. ORBL's own
components (ATGRelBL, StopRelBL, FrameRelBL) come from hg38/orbl.tsv. Writes results/conservation/orbl/hg38_diagnosis.tsv
and prints the tallies for the ORBLq-eligible set (Unreviewed, ATG start, ORBL biotype not mixed).
"""
import csv
import sys
from collections import Counter
from pathlib import Path

from pyliftover import LiftOver

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402
D = rp.CONSERVATION / "orbl"
STOPS = {"TAA", "TAG", "TGA"}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


class Fasta:
    """Minimal indexed FASTA reader (.fai next to the file)."""

    def __init__(self, path):
        self.fh = open(path, "rb")
        self.idx = {}
        with open(f"{path}.fai") as f:
            for line in f:
                name, length, off, lb, lw = line.split("\t")[:5]
                self.idx[name] = (int(length), int(off), int(lb), int(lw))

    def fetch(self, chrom, start1, end1):
        """1-based inclusive."""
        if chrom not in self.idx:
            return None
        length, off, lb, lw = self.idx[chrom]
        out = []
        for p0 in (start1 - 1, end1):                     # byte positions of start and end
            out.append(off + (p0 // lb) * lw + p0 % lb)
        self.fh.seek(out[0])
        return self.fh.read(out[1] - out[0]).decode().replace("\n", "").replace("\r", "").upper()


def blocks_of(coords):
    return [(c.split(":")[0], *(int(x) for x in c.split(":")[1].split("-"))) for c in coords.split("+")]


def spliced(fa, blocks, strand):
    """blocks in genomic order, 1-based inclusive; returns the transcript-strand sequence."""
    parts = [fa.fetch(c, a, b) for c, a, b in blocks]
    if any(p is None for p in parts):
        return None
    s = "".join(parts)
    return s.translate(COMP)[::-1] if strand == "-" else s


def orf_check(seq):
    if seq is None:
        return "contig not in FASTA"
    if "N" in seq:
        return "N in sequence"
    if len(seq) % 3:
        return "length not a multiple of 3"
    cod = [seq[i:i + 3] for i in range(0, len(seq), 3)]
    bad = []
    if cod[0] != "ATG":
        bad.append("start not ATG")
    if cod[-1] not in STOPS:
        bad.append("no stop at end")
    if any(c in STOPS for c in cod[:-1]):
        bad.append("in-frame stop inside")
    return "; ".join(bad) or "intact ORF"


def lift_reason(lo, chrom, strand, coords):
    """lift_hg38.py's rules, returning (hg38 blocks in genomic order, strand) or (None, reason)."""
    out, delta = [], 0
    for _, a, b in blocks_of(coords):
        ra = lo.convert_coordinate(chrom, a - 1, strand)
        rb = lo.convert_coordinate(chrom, b - 1, strand)
        if not ra or not rb:
            return None, "exon end not in human (unmapped)"
        if len(ra) != 1 or len(rb) != 1:
            return None, "exon end maps to >1 place"
        (ca, pa, sa, _), (cb, pb, sb, _) = ra[0], rb[0]
        if ca != cb or sa != sb:
            return None, "exon ends split (chrom/strand)"
        delta += abs(pb - pa) - (b - a)                  # net indel inside this exon, human minus mouse
        out.append((ca, sa, min(pa, pb) + 1, max(pa, pb) + 1))
    if len({(c, s) for c, s, _, _ in out}) != 1:
        return None, "exons on different chrom/strand"
    c, s = out[0][0], out[0][1]
    iv = [(x, y) for _, _, x, y in out]
    order = iv[::-1] if s != strand else iv
    if any(order[i][1] >= order[i + 1][0] for i in range(len(order) - 1)):
        return None, "exon order changed"
    res = ([(c, x, y) for x, y in order], s)
    if delta:
        return res, f"exon length changed (net indel {'multiple of 3' if delta % 3 == 0 else 'frameshift'})"
    return res, "lifted"


def main():
    lo = LiftOver(sys.argv[1])
    mm, hg = Fasta(sys.argv[2]), Fasta(sys.argv[3])
    orbl = {}
    with open(D / "hg38/orbl.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            orbl.setdefault(r["pan_id"], r)               # '+both' lines share ORBLv; keep the first
    rows = []
    with open(D / "inputs/catalog.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["start_codon"] != "ATG":
                continue
            mb = blocks_of(r["coords"])
            mouse = orf_check(spliced(mm, sorted(mb, key=lambda t: t[1]), r["strand"]))
            res, reason = lift_reason(lo, r["chrom"], r["strand"], r["coords"])
            human = orf_check(spliced(hg, res[0], res[1])) if res else ""
            o = orbl.get(r["pan_id"], {})
            rows.append({"pan_id": r["pan_id"], "smorf_type": r["smorf_type"], "biotype": r["biotype"],
                         "reviewed": r["blastoff_class"] == "sp_identical", "codons": r["codons"],
                         "mouse_orf": mouse, "lift": reason, "human_orf": human,
                         "orblv": o.get("ORBLv", ""), "orblq": o.get("ORBLq", ""),
                         "atg_relbl": o.get("ATGRelBL", ""), "stop_relbl": o.get("StopRelBL", ""),
                         "frame_relbl": o.get("FrameRelBL", "")})
    with open(D / "hg38_diagnosis.tsv", "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    el = [r for r in rows if not r["reviewed"] and r["biotype"] != "mixed"]
    print(f"ATG-start smORFs {len(rows):,}; ORBLq-eligible (Unreviewed, biotype not mixed) {len(el):,}")
    print("\nMouse ORF check (control on coordinates), eligible:")
    for k, v in Counter(r["mouse_orf"] for r in el).most_common():
        print(f"  {v:6,}  {k}")
    print("\nLiftover, eligible:")
    for k, v in Counter(r["lift"] for r in el).most_common():
        print(f"  {v:6,}  {k}")
    print("\nIndel cases: human sequence between the lifted exon ends (sent to ORBL since 2026-12-08):")
    for k, v in sorted(Counter((r["lift"], r["human_orf"]) for r in el if r["lift"].startswith("exon length")).items(),
                       key=lambda kv: -kv[1]):
        print(f"  {v:6,}  {k[0]:50s} {k[1]}")
    li = [r for r in el if r["lift"] == "lifted"]
    print(f"\nLifted ({len(li):,}): human sequence check x ORBL outcome")
    tab = Counter((r["human_orf"], "ORBLq" if r["orblq"] not in ("", "NA") else
                   ("ORBLv only" if r["orblv"] not in ("", "NA") else "no score")) for r in li)
    for (h, o), v in sorted(tab.items(), key=lambda kv: -kv[1]):
        print(f"  {v:6,}  {h:40s}  {o}")
    ns = [r for r in li if r["orblv"] in ("", "NA")]
    print(f"\nNo ORBL score ({len(ns):,}), ORBL's missing components:")
    for k, v in Counter(", ".join(n for n, c in (("ATG", "atg_relbl"), ("stop", "stop_relbl"),
                                                 ("frame", "frame_relbl")) if r[c] in ("", "NA")) or "none"
                        for r in ns).most_common():
        print(f"  {v:6,}  missing: {k}")
    print("\nLiftover by biotype family (eligible), lifted / total:")
    fam = Counter()
    tot = Counter()
    for r in el:
        f = r["biotype"].split("+")[0]
        tot[f] += 1
        fam[f] += r["lift"] == "lifted"
    for f in sorted(tot, key=lambda x: -tot[x]):
        print(f"  {f:12s} {fam[f]:6,} / {tot[f]:6,}  ({100 * fam[f] / tot[f]:.0f}%)")


if __name__ == "__main__":
    main()
