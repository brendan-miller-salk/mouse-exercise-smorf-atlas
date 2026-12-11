#!/usr/bin/env python3
"""Is the smORF's start methionine shared in the other species?

For each ORF and species, DIAMOND's best hit as the pipeline picks it (diamond_classify.best_hits: a hit that
passes E and coverage, else the top bitscore; a hit inside the host gene's ortholog is judged on its ortholog E),
then the codon on that species' transcript aligned to the smORF's residue 1.

    $PY code/conservation/diamond_start/start_met.py TISSUE        (project root; one run per call)

Per ORF with a hit, per species: passes (the call is 'conserved'), in_ortholog, sstart (1 = the alignment
starts at the smORF's residue 1), res1 (the smORF's residue 1), and the transcript codon at residue 1 with its amino
acid. position = 'aligned' when sstart = 1; else 'extrapolated', where residue 1 would sit if the alignment ran on
upstream without gaps (blank codon if that runs off the transcript). blastx query = transcript, forward frames
only, so qstart is the 1-based transcript position of the codon aligned to sstart.

The other species' ORF around the match (the hit's frame; DIAMOND runs with --min-orf 1 and no frameshift mode, so
it neither needs nor checks an ORF there):
  stops_in_match  in-frame stop codons inside the matched stretch (qstart..qend)
  open5           1 = no in-frame stop upstream of the match before the transcript's 5' end (start may lie beyond)
  atg_shift       codons from residue 1's position to the first ATG after the upstream stop, in the stretch open at
                  the match start; 0 = same start, < 0 = starts upstream (N-terminal extension), > 0 = downstream.
                  Blank = no ATG before the next stop.
  open3           1 = no in-frame stop after that ATG before the transcript's 3' end
  ortho_aa        length of that ATG ORF in amino acids (blank if no ATG or open3)
  stop_shift      codons from the smORF's expected stop (extrapolated from the match end, qend + 3*(slen - send))
                  to the ORF's stop; 0 = same stop
  orf_cov         fraction of the matched stretch inside that ATG ORF
  stops_r1        in-frame stops between residue 1's codon and the match start (blank if residue 1 is off the
                  transcript); for non-AUG smORFs, 0 = the frame is open from the smORF's start codon to the match
  stop1_shift     codons from the smORF's expected stop to the first in-frame stop at or after the match start,
                  whatever the start codon (blank if it runs off the 3' end); 0 = same stop
Residue-1 and stop positions assume no alignment gaps outside the match.
Writes results/conservation/diamond_start/<tissue>.tsv.
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

sys.path.insert(0, str(rp.ORF_WORKFLOW_SCRIPTS))
import diamond_classify as dc  # noqa: E402

BASES = "TCAG"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate(BASES) for j, b in enumerate(BASES)
         for k, c in enumerate(BASES)}
STOPS = {"TAA", "TAG", "TGA"}


def orf_context(t, ms, me, p0, stop_exp):
    """The ATG ORF around a match on transcript t (0-based; match = t[ms:me], in frame ms % 3)."""
    n_stop = sum(t[i:i + 3] in STOPS for i in range(ms, me - 2, 3))
    i = ms - 3
    while i >= 0 and t[i:i + 3] not in STOPS:
        i -= 3
    open5, j = i < 0, i + 3                              # j: first codon of the stretch open at the match start
    while j + 3 <= len(t) and t[j:j + 3] != "ATG" and t[j:j + 3] not in STOPS:
        j += 3
    s1 = ms
    while s1 + 3 <= len(t) and t[s1:s1 + 3] not in STOPS:
        s1 += 3
    r = {"stops_in_match": n_stop, "open5": int(open5), "atg_shift": "", "open3": "", "ortho_aa": "",
         "stop_shift": "", "orf_cov": "",
         "stops_r1": sum(t[i:i + 3] in STOPS for i in range(p0, ms, 3)) if p0 >= 0 else "",
         "stop1_shift": (s1 - stop_exp) // 3 if s1 + 3 <= len(t) else ""}
    if t[j:j + 3] != "ATG":
        return r
    k = j + 3
    while k + 3 <= len(t) and t[k:k + 3] not in STOPS:
        k += 3
    open3 = k + 3 > len(t)
    r.update(atg_shift=(j - p0) // 3, open3=int(open3),
             orf_cov=f"{max(0, min(me, k) - max(ms, j)) / (me - ms):.3f}")
    if not open3:
        r.update(ortho_aa=(k - j) // 3, stop_shift=(k - stop_exp) // 3)
    return r


def config_blocks(path):
    """The two species blocks and the two cut-offs of a run's config.yaml (no PyYAML in the score env)."""
    out, block = {"diamond_species": {}, "diamond_orthologs": {}}, None
    ev, cov = 1e-3, 0.5
    for line in open(path):
        if re.match(r"^(diamond_species|diamond_orthologs):\s*$", line):
            block = line.split(":")[0]
            continue
        m = re.match(r"^\s+([a-z0-9_]+):\s*(\S+)", line)
        if block and m:
            out[block][m.group(1)] = m.group(2)
            continue
        block = None
        if line.startswith("diamond_evalue:"):
            ev = float(line.split(":", 1)[1].split("#")[0])
        if line.startswith("diamond_min_cov:"):
            cov = float(line.split(":", 1)[1].split("#")[0])
    return out["diamond_species"], out["diamond_orthologs"], ev, cov


def read_seqs(path, wanted):
    seqs, cur = {}, None
    with dc._open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                tid = line[1:].split()[0]
                cur = tid if tid in wanted else None
                if cur:
                    seqs[cur] = []
            elif cur:
                seqs[cur].append(line.strip())
    return {k: "".join(v).upper() for k, v in seqs.items()}


def main():
    tissue = sys.argv[1]
    res = rp.run_results(tissue)
    species, orth_paths, evalue_max, min_cov = config_blocks(rp.run_dir(tissue) / "config.yaml")
    dm = res / "annotations/diamond"
    prot = dc.read_proteins(str(dm / "orfs.faa"))
    ann = res / "annotations/annotator.tsv"
    hosts = dc.host_genes(str(res / "catalogue/cohort.catalogue.tsv"), str(ann) if ann.exists() else None)
    orfs = [line.split("\t")[3] for line in open(res / "scoring/orf_candidates.bed12") if line.strip()]
    out = rp.CONSERVATION / "diamond_start" / f"{tissue}.tsv"
    with open(out, "w") as fo:
        CTX = ["stops_in_match", "open5", "atg_shift", "open3", "ortho_aa", "stop_shift", "orf_cov", "stops_r1",
               "stop1_shift"]
        fo.write("\t".join(["orf_id", "species", "passes", "in_ortholog", "sstart", "send", "slen", "res1",
                            "codon", "aa", "position"] + CTX) + "\n")
        for sp, fasta in species.items():
            meta, gene_nt, letters = dc.read_transcripts(fasta)
            orth = dc.read_orthologs(orth_paths[sp]) if sp in orth_paths else {}
            orth_of = {}
            for o in orfs:                                   # as diamond_classify.main
                genes = set().union(*(orth.get(g, set()) for g in hosts.get(o, ())))
                genes &= gene_nt.keys()
                if genes:
                    orth_of[o] = (genes, sum(gene_nt[g] for g in genes) / 3)
            best = dc.best_hits(str(dm / f"{sp}.tsv.gz"), meta, letters, orth_of, evalue_max, min_cov)
            seqs = read_seqs(fasta, {h["qseqid"] for _, _, h in best.values()})
            n = n_m = 0
            for o, (ok, _, h) in best.items():
                if o not in prot:
                    continue
                s1, qs = int(h["sstart"]), int(h["qstart"])
                p0 = qs - 1 - 3 * (s1 - 1)                   # 0-based start of residue 1's codon
                t = seqs.get(h["qseqid"], "")
                codon = t[p0:p0 + 3] if p0 >= 0 and p0 + 3 <= len(t) else ""
                aa = CODON.get(codon, "") if codon else ""
                qe, se, sl = int(h["qend"]), int(h["send"]), int(h["slen"])
                ctx = orf_context(t, qs - 1, qe, p0, qe + 3 * (sl - se)) if t else {}
                fo.write(f"{o}\t{sp}\t{int(ok)}\t{int(h['E_orth'] is not None)}\t{s1}\t{se}\t{sl}\t"
                         f"{prot[o][:1]}\t{codon}\t{aa}\t{'aligned' if s1 == 1 else 'extrapolated'}\t"
                         + "\t".join(str(ctx.get(c, "")) for c in CTX) + "\n")
                if ok:
                    n += 1
                    n_m += aa == "M"
            print(f"{tissue} {sp}: {n:,} conserved; Met at residue 1's position in {n_m:,}", file=sys.stderr)
    print(f"wrote {out}", file=sys.stderr)


if __name__ == "__main__":
    main()
