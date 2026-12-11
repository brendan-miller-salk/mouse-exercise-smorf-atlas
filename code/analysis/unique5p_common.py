"""Shared helpers for the 5'-terminal-base uniqueness check (unique5p_*.py, code/analysis/unique5p_scope.py).

Question: how many Comprehensive / Primary calls rest on uniquely mapped reads that are unique only
because of their 5'-terminal base(s) (Ribo-seq reads carry an untemplated or misread 5' nt in
14-25% of reads). Test: realign each currently unique read
with 1 and 2 nt removed from its 5' end, with the workflow's STAR index and arguments; a read whose
trimmed copy maps to more than one locus is artifact-dependent.

Three workflow rules use uniquely mapped reads (MAPQ 255 = NH 1), and are re-derived here exactly:
  R1 psORF rule (join_annotations.exclude_unique): psORFs need >= unique_min_inframe_psites in-frame
     unique P-sites in nucleotides no annotated CDS reads in their frame
     (score_orfs: unshared_inframe_psites_unique).
  R2 RPKM gate (final_outputs.exclude_low_counts): counted Unreviewed smORFs need pooled unique RPKM
     > min_unique_rpkm on their count_annotation.gtf rows (featureCounts -O -t CDS -g gene_id -s 1,
     no -M: unique reads, sense strand, >= 1 nt of an aligned section on a row).
  R3 above_cds_median (final_outputs.flag_above_cds_median): Primary smORFs, one-sided Poisson of
     in-frame unique P-sites on body codons (free body codons for non-Reviewed ORFs touching a CDS),
     BH over the run's Primary smORFs.
P-sites follow plastid's VariableFivePrimeMapFactory: read_length = len(read.positions); offset from
the kept file (other lengths skipped); P-site = positions[offset] (+), positions[len - offset - 1] (-).
"""
from __future__ import annotations

import pickle
import re
import sys
from pathlib import Path

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402
from repo_paths import ORF_WORKFLOW_SCRIPTS  # noqa: E402

PROJ = rp.ROOT          # the project root
# tag -> (run dir under PROJ, tissue label in results/catalog/orfs.csv)
RUNS = {t: rp.RUNS[t] for t in ("heart", "liver", "muscle", "brain", "beige", "wat", "bat")}
VARIANTS = ("orig", "t1", "t2")
METRICS = ("uinf_own", "body_inf", "free_body_inf", "count_reads")


def run_dir(tag: str) -> Path:
    return rp.run_dir(RUNS[tag])


def config_value(tag: str, key: str, default=None):
    """One scalar from the run's config.yaml (no YAML dependency; comments stripped)."""
    pat = re.compile(rf"^{re.escape(key)}:\s*(.*?)\s*(#.*)?$")
    for line in open(run_dir(tag) / "config.yaml"):
        m = pat.match(line.rstrip("\n"))
        if m:
            v = m.group(1).strip().strip('"').strip("'")
            return v
    return default


def samples(tag: str) -> list[str]:
    rows = [l.rstrip("\n").split("\t") for l in open(run_dir(tag) / "samples.tsv") if l.strip()]
    return [r[0] for r in rows[1:]]


def kept_offsets(tag: str, sample: str) -> dict[int, int]:
    out = {}
    with open(rp.run_results(RUNS[tag]) / f"psites/offsets/{sample}_p_offsets.kept.txt") as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 2 and f[0].isdigit():
                out[int(f[0])] = int(f[1])
    return out


def bam_path(tag: str, sample: str) -> Path:
    return rp.run_results(RUNS[tag]) / f"align/{sample}.genome.sorted.bam"


def import_workflow_score_orfs():
    """The workflow's own score_orfs (CdsMask, parse_bed12), imported read-only, no bytecode written."""
    sys.dont_write_bytecode = True
    if str(ORF_WORKFLOW_SCRIPTS) not in sys.path:
        sys.path.insert(0, str(ORF_WORKFLOW_SCRIPTS))
    import score_orfs  # noqa: E402
    return score_orfs


def load_scope(path):
    with open(path, "rb") as fh:
        return pickle.load(fh)


def sections(read):
    """featureCounts-style aligned sections: M/=/X and D extend a section, N splits, I/S/H skip."""
    out, pos, start = [], read.reference_start, None
    for op, n in read.cigartuples:
        if op in (0, 7, 8, 2):          # M = X D
            if start is None:
                start = pos
            pos += n
        elif op == 3:                   # N
            if start is not None:
                out.append((start, pos))
                start = None
            pos += n
    if start is not None:
        out.append((start, pos))
    return out


def psite(read, off: dict[int, int]):
    """plastid VariableFivePrimeMapFactory P-site (0-based genomic) or None."""
    pos = read.get_reference_positions()
    L = len(pos)
    o = off.get(L)
    if o is None or o >= L:
        return None
    return pos[L - o - 1] if read.is_reverse else pos[o]


def contrib_from(p, secs, orf) -> tuple[int, int, int, int]:
    """(uinf_own, body_inf, free_body_inf, count_reads) a read with P-site p and aligned sections
    secs adds to one ORF."""
    a = b = c = d = 0
    if p is not None:
        a = p in orf["own_inf"]
        b = p in orf["body_inf"]
        c = p in orf["free_body_inf"]
    segs = orf["count_segs"]
    if segs:
        for s, e in secs:
            for cs, ce in segs:
                if s < ce and cs < e:
                    d = 1
                    break
            if d:
                break
    return int(a), int(b), int(c), int(d)


def contributions(read, orf, off) -> tuple[int, int, int, int]:
    """The same for one read and one ORF."""
    return contrib_from(psite(read, off), sections(read), orf)


def clusters(orfs):
    """Scope ORFs grouped by strand-specific overlapping spans: reads are fetched once per cluster
    (isoform groups at highly expressed loci otherwise re-read the same reads per ORF)."""
    by = {}
    for o in orfs:
        by.setdefault((o["chrom"], o["strand"]), []).append(o)
    out = []
    for (chrom, strand), lst in by.items():
        lst.sort(key=lambda o: o["lo"])
        cur = None
        for o in lst:
            if cur and o["lo"] < cur["hi"]:
                cur["orfs"].append(o)
                cur["hi"] = max(cur["hi"], o["hi"])
            else:
                cur = dict(chrom=chrom, strand=strand, lo=o["lo"], hi=o["hi"], orfs=[o])
                out.append(cur)
    return out


def iter_cluster(bam, cl, off):
    """(read, [(orf, contributions)]) for each unique sense read in a cluster that adds to an ORF."""
    for r in bam.fetch(cl["chrom"], cl["lo"], cl["hi"]):
        if not is_unique_sense(r, cl["strand"]):
            continue
        rs, re_ = r.reference_start, r.reference_end
        hits = []
        p = secs = None
        for o in cl["orfs"]:
            if rs >= o["hi"] or re_ <= o["lo"]:      # the per-ORF fetch would not return it
                continue
            if secs is None:
                p, secs = psite(r, off), sections(r)
            c = contrib_from(p, secs, o)
            if any(c):
                hits.append((o, c))
        if hits:
            yield r, hits


def is_unique_sense(read, strand: str) -> bool:
    return (not read.is_unmapped and not read.is_secondary and not read.is_supplementary
            and read.mapping_quality == 255 and read.is_reverse == (strand == "-"))


def read_key(read) -> str:
    """Name that carries the original locus: name~chrom~strand~3'-end (0-based, inclusive)."""
    if read.is_reverse:
        return f"{read.query_name}~{read.reference_name}~-~{read.reference_start}"
    return f"{read.query_name}~{read.reference_name}~+~{read.reference_end - 1}"
