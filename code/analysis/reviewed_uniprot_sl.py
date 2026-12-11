#!/usr/bin/env python3
"""UniProtKB subcellular location for the Reviewed smORFs -> results/localization/reviewed/reviewed_uniprot_sl.csv

One row per Reviewed ORF in results/localization/reviewed/reviewed_smorfs_ids.tsv (1,190 pan_ids since the 9-dataset combine, built by code/analysis/reviewed_smorfs_ids.py;
uniprot_acc is the accession whose sequence the ORF matches exactly).
  annotation_score         UniProt's 1-5 completeness score of the entry (5 = best characterized)
  sl_scope                 which SUBCELLULAR LOCATION statements apply to the ORF:
                           entry      entry-level ones (the ORF is the displayed isoform)
                           isoform    ones for the ORF's own, non-displayed isoform
                           inherited  a non-displayed isoform with none of its own: the
                                      entry-level ones, which describe the displayed isoform
                           none       no statement applies
  uniprot_subcellular_location   those locations, '; '-separated, evidence in brackets
  nucleus, secreted, mitochondrion, endoplasmic_reticulum
                           an applicable location is that UniProt term or a term under it in
                           UniProt's location vocabulary (is-a / part-of: Nucleolus counts as
                           nucleus, Mitochondrion matrix as mitochondrion). 'Chromosome' is
                           not under Nucleus there, so it doesn't count. endoplasmic_reticulum
                           also takes Sarcoplasmic reticulum, which the vocabulary keeps apart
                           (Mrln and Strit1 are SR-only).
  <compartment>_evidence   best evidence behind it: experimental (ECO:0000269), similarity
                           (ECO:0000250), curator (ECO:0000305), author (ECO:0000303),
                           sequence analysis (ECO:0000255/0000256/0000259), unspecified
Downloads are kept in results/localization/reviewed/uniprot_raw/ and reused unless --refresh, so
reruns stay on the same UniProt release (in the file names).
"""
import argparse
import glob
import json
import os
import re
import sys
import urllib.request
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

OUT = str(rp.LOCALIZATION / "reviewed")
RAW = f"{OUT}/uniprot_raw"
REST = "https://rest.uniprot.org"
COMPARTMENTS = {"nucleus": ["Nucleus"], "secreted": ["Secreted"], "mitochondrion": ["Mitochondrion"],
                "endoplasmic_reticulum": ["Endoplasmic reticulum", "Sarcoplasmic reticulum"]}
EVIDENCE = {"ECO:0000269": "experimental", "ECO:0000250": "similarity",
            "ECO:0000305": "curator", "ECO:0000303": "author",
            "ECO:0000255": "sequence analysis", "ECO:0000256": "sequence analysis",
            "ECO:0000259": "sequence analysis"}
RANK = ["experimental", "similarity", "curator", "author", "sequence analysis", "unspecified"]


def get(url):
    with urllib.request.urlopen(url, timeout=300) as r:
        return r.headers.get("X-UniProt-Release"), json.load(r)


def fetch(accessions):
    """Entries (SL + isoform comments) and the location vocabulary, cached in RAW."""
    os.makedirs(RAW, exist_ok=True)
    entries, release = [], None
    for i in range(0, len(accessions), 400):
        release, page = get(f"{REST}/uniprotkb/accessions?accessions="
                            f"{','.join(accessions[i:i + 400])}&format=json&fields=accession,"
                            "gene_primary,annotation_score,cc_subcellular_location,cc_alternative_products")
        entries += page["results"]
    _, vocab = get(f"{REST}/locations/stream?query=*&format=json")
    for name, obj in (("entries", entries), ("locations", vocab["results"])):
        with open(f"{RAW}/uniprot_{release}_{name}.json", "w") as fh:
            json.dump(obj, fh)
    print(f"fetched UniProt {release}: {len(entries)} entries, "
          f"{len(vocab['results'])} location terms")


def load():
    files = sorted(glob.glob(f"{RAW}/uniprot_*_entries.json"))
    if not files:
        return None
    release = re.fullmatch(r"uniprot_(.+)_entries\.json", os.path.basename(files[-1]))[1]
    entries = json.load(open(files[-1]))
    vocab = json.load(open(f"{RAW}/uniprot_{release}_locations.json"))
    return release, {e["primaryAccession"]: e for e in entries}, vocab


def descendants(vocab, name):
    """SL ids of the term called `name` and every term under it (is-a or part-of)."""
    children = {}
    for t in vocab:
        for parent in (t.get("isA") or []) + (t.get("partOf") or []):
            children.setdefault(parent["id"], []).append(t["id"])
    root = next(t["id"] for t in vocab if t["name"] == name)
    out, todo = set(), [root]
    while todo:
        sl = todo.pop()
        if sl not in out:
            out.add(sl)
            todo += children.get(sl, [])
    return out


def statements(entry, acc):
    """(scope, [location dicts]) of the SL statements that apply to sequence `acc`."""
    comments = entry.get("comments", [])
    sl = [c for c in comments if c["commentType"] == "SUBCELLULAR LOCATION"]
    isoforms = {}  # isoform name -> (ids, displayed)
    for c in comments:
        if c["commentType"] == "ALTERNATIVE PRODUCTS":
            for iso in c.get("isoforms", []):
                isoforms[iso["name"]["value"]] = (iso.get("isoformIds", []),
                                                  iso.get("isoformSequenceStatus") == "Displayed")
    if "-" not in acc:  # the canonical accession is the displayed isoform's sequence
        mine = next((n for n, (_, disp) in isoforms.items() if disp), None)
        displayed = True
    else:
        mine = next((n for n, (ids, _) in isoforms.items() if acc in ids), None)
        displayed = mine is None or isoforms[mine][1]

    def scope_of(c):  # None = whole entry; else the isoform names the statement is about
        mol = c.get("molecule")
        names = re.findall(r"isoform ([^\s,]+)", mol or "", flags=re.I)
        return names if names and all(n in isoforms for n in names) else None

    entry_level = [c for c in sl if scope_of(c) is None]  # includes chain-scoped ones
    own = [c for c in sl if scope_of(c) and mine in scope_of(c)]
    if displayed:
        use, scope = entry_level + own, "entry"
    elif own:
        use, scope = own, "isoform"
    else:
        use, scope = entry_level, "inherited"
    locs = [l["location"] for c in use for l in c.get("subcellularLocations", [])]
    return (scope if locs else "none"), locs


def rank(tier):
    return RANK.index(tier) if tier in RANK else len(RANK)


def evidence(loc):
    tiers = [EVIDENCE.get(e.get("evidenceCode"), e.get("evidenceCode"))
             for e in loc.get("evidences", [])] or ["unspecified"]
    return min(tiers, key=rank)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refresh", action="store_true", help="re-download from UniProt")
    args = ap.parse_args()
    ids = pd.read_csv(f"{OUT}/reviewed_smorfs_ids.tsv", sep="\t")
    if args.refresh or load() is None:
        fetch(sorted(ids.canonical_acc.unique()))
    release, entries, vocab = load()
    terms = {c: set().union(*(descendants(vocab, n) for n in names)) for c, names in COMPARTMENTS.items()}

    rows = []
    for r in ids.itertuples():
        entry = entries.get(r.canonical_acc)
        if entry is None:
            raise SystemExit(f"{r.canonical_acc} not returned by UniProt {release}")
        scope, locs = statements(entry, r.blastoff_acc)
        best = {}  # location -> best evidence, first-seen order (chains can repeat one)
        for l in locs:
            best[l["value"]] = min(best.get(l["value"], "unspecified"), evidence(l), key=rank)
        row = {"pan_id": r.pan_id, "uniprot_acc": r.blastoff_acc, "gene": r.blastoff_gene,
               "aa_length": r.aa_length, "is_primary": r.is_primary,
               "annotation_score": int(entry.get("annotationScore", 0)), "sl_scope": scope,
               "uniprot_subcellular_location": "; ".join(f"{v} ({e})" for v, e in best.items())}
        for c in COMPARTMENTS:
            hits = [evidence(l) for l in locs if l.get("id") in terms[c]]
            row[c] = bool(hits)
            row[f"{c}_evidence"] = min(hits, key=rank) if hits else ""
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT}/reviewed_uniprot_sl.csv", index=False)

    print(f"UniProt {release}: wrote {OUT}/reviewed_uniprot_sl.csv ({len(out)} ORFs, "
          f"{out.uniprot_acc.nunique()} accessions)")
    print(out.sl_scope.value_counts().to_string())
    for c in COMPARTMENTS:
        ev = out.loc[out[c], f"{c}_evidence"].value_counts().to_dict()
        print(f"{c}: {out[c].sum()} ORFs {ev}")
    other = sorted({e for x in out.uniprot_subcellular_location for e in
                    re.findall(r"\(([^)]+)\)", x)} - set(RANK))
    if other:
        print("evidence codes outside the tiers:", other)


if __name__ == "__main__":
    main()
