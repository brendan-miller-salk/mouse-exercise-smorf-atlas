#!/usr/bin/env python3
"""BED12 companions of the catalogue GTFs: one record per pan_id, GRCm39, 0-based half-open, stop codon included.

  python code/analysis/catalog_to_bed.py            results/catalog/{reviewed,unreviewed}_smorfs.bed
                                                (pan_ids from the matching .gtf; exon chains from pan_id_keys.tsv;
                                                called by code/analysis/combine_results.py after it writes those files)
  python code/analysis/catalog_to_bed.py --atlas    code/atlas/data/downloads/smorfs.bed.gz from code/atlas/data/downloads/smorfs.gtf.gz
                                                (called by code/atlas/build/build_atlas_data.py; the atlas GTF also holds
                                                the plasma-peptide extras, which are excluded from the catalogue)

Columns: chrom, start, end, name (pan_id), score 0, strand, thickStart = start, thickEnd = end, itemRgb,
blockCount, blockSizes, blockStarts. itemRgb: Reviewed (exact Swiss-Prot match) black, Unreviewed blue,
excluded extras grey. Every record is checked against its GTF span (GTF start == BED start + 1).
"""
import argparse
import gzip
import re
import sys
from pathlib import Path

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

ROOT = rp.ROOT
GTF_SOURCE = "smORF_catalog"      # column 2 of every GTF this project publishes
RGB = {"reviewed": "0,0,0", "unreviewed": "60,60,180", "excluded": "150,150,150"}


def read_keys(path):
    """pan_id -> (chrom, strand, [(start0, end), ...]) from pan_id_keys.tsv (BED-style coordinates)."""
    out = {}
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(head)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            ex = [tuple(int(x) for x in e.split("-")) for e in f[ix["exons"]].split(",")]
            out[f[ix["pan_id"]]] = (f[ix["chrom"]], f[ix["strand"]], sorted(ex))
    return out


def gtf_transcripts(path):
    """[(pan_id, chrom, strand, start1, end, attrs)] for the transcript rows of a (gzipped or plain) GTF."""
    op = gzip.open if str(path).endswith(".gz") else open
    rows = []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "transcript":
                continue
            attrs = dict(re.findall(r'(\S+) "([^"]*)"', f[8]))
            rows.append((attrs["transcript_id"], f[0], f[6], int(f[3]), int(f[4]), attrs))
    return rows


def bed12_line(chrom, strand, exons0, name, rgb):
    start, end = exons0[0][0], exons0[-1][1]
    sizes = ",".join(str(e - s) for s, e in exons0)
    offs = ",".join(str(s - start) for s, _ in exons0)
    return "\t".join([chrom, str(start), str(end), name, "0", strand, str(start), str(end), rgb,
                      str(len(exons0)), sizes, offs])


def records(transcripts, keys, which):
    """BED12 lines for the GTF's transcripts, in GTF order, checked against the exon chains."""
    for pan, chrom, strand, s1, e, attrs in transcripts:
        if pan not in keys:
            sys.exit(f"{pan}: in the GTF but not in pan_id_keys.tsv")
        kchrom, kstrand, ex = keys[pan]
        if (kchrom, kstrand, ex[0][0] + 1, ex[-1][1]) != (chrom, strand, s1, e):
            sys.exit(f"{pan}: GTF span {chrom}:{s1}-{e}({strand}) != pan_id_keys {kchrom}:{ex[0][0] + 1}-{ex[-1][1]}({kstrand})")
        if callable(which):
            w = which(attrs)
        else:
            w = which
        yield bed12_line(chrom, strand, ex, pan, RGB[w])


def write_catalogue_beds(comb_dir):
    comb_dir = Path(comb_dir)
    keys = read_keys(comb_dir / "pan_id_keys.tsv")
    for name in ("reviewed_smorfs", "unreviewed_smorfs"):
        which = name.split("_")[0]
        lines = list(records(gtf_transcripts(comb_dir / f"{name}.gtf"), keys, which))
        (comb_dir / f"{name}.bed").write_text("".join(l + "\n" for l in lines))
        print(f"{name}.bed: {len(lines):,} records")


def write_atlas_bed(out_gz, gtf_gz, keys_tsv):
    keys = read_keys(keys_tsv)

    def which(attrs):
        if attrs.get("orf_set") == "excluded":
            return "excluded"
        return "reviewed" if attrs.get("blastoff_class") == "sp_identical" else "unreviewed"

    lines = list(records(gtf_transcripts(gtf_gz), keys, which))
    with gzip.open(out_gz, "wt") as out:
        out.write("".join(l + "\n" for l in lines))
    print(f"{out_gz}: {len(lines):,} records")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--combined", default=str(rp.CATALOG))
    ap.add_argument("--atlas", action="store_true", help="write code/atlas/data/downloads/smorfs.bed.gz instead")
    a = ap.parse_args()
    if a.atlas:
        d = rp.ATLAS / "data" / "downloads"
        write_atlas_bed(d / "smorfs.bed.gz", d / "smorfs.gtf.gz", Path(a.combined) / "pan_id_keys.tsv")
    else:
        write_catalogue_beds(a.combined)
