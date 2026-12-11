#!/usr/bin/env python3
"""Build ORBL inputs from the catalog: one line per ATG-start smORF, mm39 coordinates, plus its ORBL biotype.

    python3 code/conservation/orbl/make_input.py            (project root)

Writes results/conservation/orbl/inputs/:
  mm39.in        coords<TAB>strand<TAB>pan_id<TAB>smorf_type<TAB>biotype   (ORBLv on mm39_35_placental)
  catalog.tsv    every smORF: pan_id, smorf_type, start codon, codons, orf_set flags, biotype, frameshift note

ORBL input is 1-based inclusive exons joined by '+', start codon through stop codon (the catalog BED12 includes the
stop). ORBL scores only ATG starts (anything else returns NA), so non-ATG smORFs are listed in catalog.tsv but not
sent. Biotype (ORBL's names, docs/ncORF_Biotypes.pdf) is used only for ORBLq on hg38: uORF, dORF, lncRNA-ORF, and
uoORF / doORF / intORF with the frameshift (+1 or +2) against the overlapping Ensembl 110 CDS. A ribosome in the CDS
frame skips k nt to reach the ORF frame, k = (CDS phase - ORF phase) mod 3 at any shared nucleotide. When
overlapping CDS isoforms disagree (k = 1 and 2), the biotype is 'both' and the hg38 step scores both. Every other
type is 'mixed' (ORBLv only; ORBLq NA by ORBL's design).
"""
import bisect
import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402
BED = rp.ATLAS / "data" / "downloads" / "smorfs.bed.gz"
NUC = rp.ATLAS / "data" / "downloads" / "smorfs.nuc.gz"
ORFS = rp.CATALOG / "orfs.csv"
GTF = rp.ENSEMBL_GTF
OUT = rp.CONSERVATION / "orbl" / "inputs"

DIRECT = {"uORF": "uORF", "dORF": "dORF", "lncRNA": "lncRNA-ORF"}
SHIFTED = {"uoORF": "uoORF", "doORF": "doORF", "iORF": "intORF"}


def bed_orfs():
    for line in gzip.open(BED, "rt"):
        f = line.rstrip("\n").split("\t")
        chrom, s, strand, name = f[0], int(f[1]), f[5], f[3]
        sizes = [int(x) for x in f[10].rstrip(",").split(",")]
        starts = [int(x) for x in f[11].rstrip(",").split(",")]
        blocks = [(s + b + 1, s + b + z) for b, z in zip(starts, sizes)]      # 1-based inclusive, genomic order
        yield name, chrom, strand, blocks


def phase_map(blocks, strand):
    """Return f(pos) -> offset from the first coding nucleotide (5'->3'), or None if pos is outside."""
    order = blocks if strand == "+" else blocks[::-1]
    cum, segs = 0, []
    for a, b in order:
        segs.append((a, b, cum))
        cum += b - a + 1

    def f(p):
        for a, b, c in segs:
            if a <= p <= b:
                return c + (p - a if strand == "+" else b - p)
        return None
    return f


def load_cds():
    tx = defaultdict(list)
    meta = {}
    with open(GTF) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if f[2] != "CDS":
                continue
            tid = f[8].split('transcript_id "', 1)[1].split('"', 1)[0]
            tx[tid].append((int(f[3]), int(f[4])))
            meta[tid] = (f[0], f[6])
    index = defaultdict(list)            # (chrom, strand) -> sorted [(start, end, tid)] per CDS segment
    for tid, segs in tx.items():
        segs.sort()
        c, st = meta[tid]
        for a, b in segs:
            index[(c, st)].append((a, b, tid))
    for k in index:
        index[k].sort()
    starts = {k: [s[0] for s in v] for k, v in index.items()}
    return tx, meta, index, starts


def frameshifts(chrom, strand, blocks, cds):
    tx, meta, index, starts = cds
    segs, st = index.get((chrom, strand), []), starts.get((chrom, strand), [])
    orf_f = phase_map(blocks, strand)
    ks = set()
    for a, b in blocks:
        i = bisect.bisect_right(st, b)
        for j in range(max(0, i - 2000), i):           # CDS segments starting at or before b; 2000 covers long genes
            ca, cb, tid = segs[j]
            if cb < a:
                continue
            p = max(a, ca)                              # a shared nucleotide
            cds_f = phase_map(tx[tid], strand)
            o, c = orf_f(p), cds_f(p)
            if o is not None and c is not None:
                ks.add((c - o) % 3)
    return ks


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    start_codon = {}
    name = None
    for line in gzip.open(NUC, "rt"):
        if line.startswith(">"):
            name = line[1:].split()[0]
        elif name and name not in start_codon:
            start_codon[name] = line[:3].upper()
    info = {}
    with open(ORFS, newline="") as fh:
        for r in csv.DictReader(fh):
            if r["pan_id"] not in info:
                info[r["pan_id"]] = (r["smorf_type"], bool(r["primary_in"].strip()), r["blastoff_class"])
    cds = load_cds()
    n_sent = 0
    with open(OUT / "mm39.in", "w") as fin, open(OUT / "catalog.tsv", "w") as fcat:
        fcat.write("pan_id\tchrom\tstrand\tcoords\tsmorf_type\tstart_codon\tcodons\tprimary\tblastoff_class\tbiotype\tframeshifts\n")
        for pid, chrom, strand, blocks in bed_orfs():
            stype, primary, boc = info[pid]
            coords = "+".join(f"{chrom}:{a}-{b}" for a, b in blocks)
            codons = sum(b - a + 1 for a, b in blocks) // 3
            ks = ""
            if stype in DIRECT:
                bt = DIRECT[stype]
            elif stype in SHIFTED:
                k = frameshifts(chrom, strand, blocks, cds) - {0}
                ks = ",".join(str(x) for x in sorted(k))
                bt = f"{SHIFTED[stype]}+{k.pop()}" if len(k) == 1 else (f"{SHIFTED[stype]}+both" if k else "mixed")
            else:
                bt = "mixed"
            sc = start_codon.get(pid, "NNN")
            fcat.write(f"{pid}\t{chrom}\t{strand}\t{coords}\t{stype}\t{sc}\t{codons}\t{int(primary)}\t{boc}\t{bt}\t{ks}\n")
            if sc == "ATG":
                fin.write(f"{coords}\t{strand}\t{pid}\t{stype}\t{bt}\n")
                n_sent += 1
    print(f"{len(info)} smORFs in orfs.csv; {n_sent} ATG-start written to {OUT / 'mm39.in'}", file=sys.stderr)


if __name__ == "__main__":
    main()
