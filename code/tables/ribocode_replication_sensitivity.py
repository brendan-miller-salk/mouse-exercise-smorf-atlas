#!/usr/bin/env python3
"""RiboCode replication sensitivity: how many smORFs survive if a RiboCode-only call
must come from >= 2 libraries.

Why: the workflow runs RiboCode once per library (one BAM per config) and unions the calls
at raw pval_combined <= 0.05, while PRICE runs once per dataset on the pooled BAMs
(BH FDR 0.1).

Rule: an ORF keeps caller support if PRICE called it, or if RiboCode called it in
>= 2 libraries (catalogue `samples` = the RiboCode libraries; PRICE adds none).
First-order only: it does not rerun scoring, and a pooled RiboCode run could both
rescue ORFs no single library calls and keep some single-library calls.

Runs on the cluster from the project root (reads results/riboseq_runs/<run>/{orfs.csv,catalogue/,callers/}
and results/catalog/orfs.csv):
    python3 code/tables/ribocode_replication_sensitivity.py [--tsv OUT.tsv]
--tsv results/supplementary_tables/inputs/ribocode_sensitivity.tsv is the Table S3b input of build_supp_tables_standalone.py
"""
import argparse
import collections
import csv
import os
import sys
from pathlib import Path

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402

RUNS = ["heart", "liver", "muscle", "brain", "kidney", "lung",
        "adipose/beige", "adipose/wat", "adipose/bat"]
SETS = ("comprehensive", "primary")
COLS = ("n", "ribocode_only", "ribocode_1lib", "keep_ge2", "price")


def usable_ribocode_libraries(run):
    """Libraries whose RiboCode table is non-empty (an empty one = no periodic length)."""
    d = f"{rp.run_results(run)}/callers/ribocode/"
    return sorted(f[:-4] for f in os.listdir(d)
                  if f.endswith(".txt") and not f.endswith(("_collapsed.txt", "_pre_config.txt"))
                  and os.path.getsize(d + f) > 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tsv", help="also write the per-run table here")
    args = ap.parse_args()
    csv.field_size_limit(10**9)

    keep = {}       # (tissue, orf_id) -> (survives >=2-library rule, PRICE-supported)
    rows = []
    dominant = {}
    for run in RUNS:
        tissue = run.split("/")[-1]
        with open(rp.run_results(run) / "catalogue" / "cohort.catalogue.tsv") as fh:
            cat = {r["orf_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
        stats = {s: collections.Counter() for s in SETS}
        single = collections.Counter()
        with open(rp.run_results(run) / "orfs.csv") as fh:
            for o in csv.DictReader(fh):
                if o["is_smorf"] != "True" or o["orf_set"] not in SETS:
                    continue
                c = cat[o["orf_id"]]
                price = c["called_by_price"] == "1"
                k = len([x for x in c["samples"].split(",") if x]) if c["called_by_ribocode"] == "1" else 0
                survives = price or k >= 2
                keep[(tissue, o["orf_id"])] = (survives, price)
                for s in ["comprehensive"] + (["primary"] if o["orf_set"] == "primary" else []):
                    st = stats[s]
                    st["n"] += 1
                    st["ribocode_only"] += not price
                    st["ribocode_1lib"] += (not price and k == 1)
                    st["keep_ge2"] += survives
                    st["price"] += price
                if not price and k == 1:
                    single[c["samples"]] += 1
        dominant[run] = single.most_common(3)
        rows.append([run, len(usable_ribocode_libraries(run))]
                    + [stats[s][c] for s in SETS for c in COLS])

    header = ["run", "ribocode_libs"] + [f"{s}_{c}" for s in SETS for c in COLS]
    print("\t".join(header))
    for r in rows:
        print("\t".join(map(str, r)))
    if args.tsv:
        with open(args.tsv, "w") as fh:
            fh.write("\t".join(header) + "\n")
            fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)

    print("\nSingle-library RiboCode-only Comprehensive smORFs, top libraries:")
    for run, top in dominant.items():
        print(f"  {run}: {top}")

    # Combined catalogue: a pan_id stays in a set if any dataset still supports it.
    base = {s: set() for s in SETS}
    ge2 = {s: set() for s in SETS}
    pr = {s: set() for s in SETS}
    with open(rp.CATALOG / "orfs.csv") as fh:
        for r in csv.DictReader(fh):
            if r["is_smorf"] != "True" or r["orf_set"] not in SETS:
                continue
            survives, price = keep[(r["tissue"], r["orf_id"])]
            for s in ["comprehensive"] + (["primary"] if r["orf_set"] == "primary" else []):
                base[s].add(r["pan_id"])
                if survives:
                    ge2[s].add(r["pan_id"])
                if price:
                    pr[s].add(r["pan_id"])
    print("\nCombined (pan_id):")
    for s in SETS:
        b = len(base[s])
        print(f"  {s:13s} baseline {b:6d}   >=2 libraries {len(ge2[s]):6d} ({len(ge2[s]) / b:.1%})"
              f"   PRICE-supported {len(pr[s]):6d} ({len(pr[s]) / b:.1%})")


if __name__ == "__main__":
    main()
