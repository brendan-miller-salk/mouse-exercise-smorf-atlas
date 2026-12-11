"""S2 and S3 sheet builders (methods/QC tables), ported from build_supp_tables.py.

S2  Datasets, libraries and thresholds   -> S_dataset_thresholds, S_library_qc
S3  Criteria sensitivity and sharing     -> S_cds_sensitivity, S_ribocode_2lib,
                                            S_dataset_sharing, S_sharing_pairs
"""
import re
import sys
from pathlib import Path

import pandas as pd
from openpyxl.utils import get_column_letter

sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402
from supp_tables_style import (DESC, HEADFILL, INT, PCT, RATIO, SUB, THR, TITLE,  # noqa: E402
                               put, widths, write_header, write_title)

ORDER = ["heart", "muscle", "liver", "brain", "kidney", "lung", "bat", "beige", "wat"]
DISPLAY = dict(heart="Heart", muscle="Muscle (quadriceps)", liver="Liver", brain="Brain",
               kidney="Kidney", lung="Lung", bat="BAT", beige="Beige", wat="WAT")
SAME_STUDY = {frozenset(p): s for s, grp in [("GSE94982", ["brain", "kidney", "lung"]),
                                             ("PRJNA812862", ["bat", "beige", "wat"])]
              for p in [(a, b) for a in grp for b in grp if a < b]}
RUNDIR = dict(rp.RUNS)


def key(name):
    return re.split(r"[/_]", name)[-1].lower()


# ------------------------------------------------- S2a: datasets and thresholds
def sheet_dataset_thresholds(wb, totals, problems):
    LIB_NOTE = {
        "muscle": "Female libraries only",
        "liver": "A sixth library (479-31) was sequenced but excluded: no read length yielded a usable P-site offset",
        "beige": "PRICE-only calls (RiboCode found no read length with 3-nt periodicity in either library)",
    }
    ws = wb.create_sheet("S_dataset_thresholds")
    hdr = ["Dataset", "Libraries used (n)", "Libraries", "Calibration CDS (n)",
           "Calibration CDS with measurable drop-off (n)", "PIF threshold", "Uniformity threshold",
           "Drop-off threshold", "Comprehensive smORFs (n)", "Comprehensive: Reviewed (n)",
           "Comprehensive: Unreviewed (n)", "Primary smORFs (n)", "Primary: Reviewed (n)",
           "Primary: Unreviewed (n)", "Primary (%)", "Primary above CDS median (n)", "Note"]
    write_title(ws,
        "Table S2. Libraries, fitted translation-signature thresholds and smORF counts per Ribo-seq dataset",
        "Calibration CDS = the annotated CDS each dataset's thresholds are fitted on: the longest complete CDS per gene, "
        "stop codon included, with >= 100 pooled P-sites (all of the dataset's libraries). PIF (proportion of in-frame "
        "P-sites) and uniformity thresholds are the 5th percentile of the calibration CDS values; the drop-off threshold "
        "is their mean (over the CDS whose drop-off can be measured). Thresholds are fitted per dataset and are not "
        "comparable between datasets or with published values. Comprehensive = smORF (<= 150 aa) called by PRICE "
        "(BH FDR <= 0.1) or RiboCode (combined P <= 0.05 in at least one library) that passes the evidence filters; "
        "Primary = Comprehensive and PIF, uniformity and drop-off all at or above the dataset's thresholds. Reviewed = "
        "identical to a Swiss-Prot protein. Primary (%) is of the dataset's Comprehensive smORFs. The catalog row counts "
        "unique smORFs across datasets, so it is not the sum of the dataset rows.", len(hdr), 6)
    write_header(ws, 3, hdr, 56)
    r = 4
    put(ws, r, 1, "All datasets (catalog, unique smORFs)", bold=True)
    put(ws, r, 2, 27, INT, True)
    for col, v in [(9, totals["comprehensive"]), (10, totals["comprehensive_reviewed"]),
                   (11, totals["comprehensive"] - totals["comprehensive_reviewed"]),
                   (12, totals["primary"]), (13, totals["primary_reviewed"]),
                   (14, totals["primary"] - totals["primary_reviewed"]),
                   (16, totals["primary_above_cds_median"])]:
        put(ws, r, col, int(v), INT, True)
    put(ws, r, 15, f"=L{r}/I{r}", PCT, True)
    put(ws, r, 17, "Catalog totals, recomputed from results/catalog/orfs.csv", wrap=True)
    r += 1
    lib_total = 0
    for k in ORDER:
        d, res = rp.run_dir(k), rp.run_results(k)
        th = pd.read_csv(res / "scoring" / "thresholds.tsv", sep="\t").iloc[0]
        cal = pd.read_csv(res / "scoring" / "cds_calibration.tsv", sep="\t")
        well = cal[cal.psites_total >= th.min_psites]
        if len(well) != int(th.n_cds_used):
            problems.append(f"S2 {k}: calibration CDS {len(well)} != thresholds.tsv {int(th.n_cds_used)}")
        if well.dropoff.notna().sum() != int(th.n_cds_dropoff):
            problems.append(f"S2 {k}: measurable drop-off count disagrees with thresholds.tsv")
        sm = pd.read_csv(res / "summary.csv").set_index(["section", "item"])
        tot = sm.loc[("orfs", "smORFs (<= 150 aa)")]
        rev = sm.loc[("general type (smORFs)", "Reviewed")]
        above = sm.loc[("orfs", "smORFs above CDS median")]
        libs = pd.read_csv(d / "samples.tsv", sep="\t")["sample"].tolist()
        comp, comp_rev = int(tot.primary + tot.comprehensive), int(rev.primary + rev.comprehensive)
        prim, prim_rev = int(tot.primary), int(rev.primary)
        lib_total += len(libs)
        put(ws, r, 1, DISPLAY[k]); put(ws, r, 2, len(libs), INT)
        put(ws, r, 3, ", ".join(libs), wrap=True)
        put(ws, r, 4, int(th.n_cds_used), INT); put(ws, r, 5, int(th.n_cds_dropoff), INT)
        put(ws, r, 6, float(th.pif), THR); put(ws, r, 7, float(th.uniformity), THR)
        put(ws, r, 8, float(th.dropoff), THR)
        put(ws, r, 9, comp, INT); put(ws, r, 10, comp_rev, INT); put(ws, r, 11, comp - comp_rev, INT)
        put(ws, r, 12, prim, INT); put(ws, r, 13, prim_rev, INT); put(ws, r, 14, prim - prim_rev, INT)
        put(ws, r, 15, f"=L{r}/I{r}", PCT); put(ws, r, 16, int(above.primary), INT)
        put(ws, r, 17, LIB_NOTE.get(k, ""), wrap=True)
        r += 1
    put(ws, 4, 2, f"=SUM(B5:B{r - 1})", INT, True)
    widths(ws, [36, 10, 40, 12, 14, 11, 11, 11, 13, 13, 13, 12, 12, 12, 10, 12, 48])
    ws.freeze_panes = "B4"
    return r - 4, lib_total


# ----------------------------------------------------------- S2b: library QC
def sheet_library_qc(wb, src, problems):
    q = pd.read_csv(src / "library_qc.tsv", sep="\t")
    LIBCOLS = [
        ("Dataset", "dataset", None), ("Library", "library", None), ("Source", "source", None),
        ("Used in the run", "used", None),
        ("Input reads (n)", "input_reads", INT), ("3' adapter (how chosen)", "adapter", None),
        ("Adapter in first 1M reads (%)", "adapter_first1M_pct", "pct"),
        ("Reads with adapter trimmed (%)", "trim_adapter_reads_pct", "pct"),
        ("Reads after trimming, >= 20 nt (n)", "reads_after_trim", INT),
        ("rRNA removed (%)", "rrna_pct", "pct"), ("Reads after rRNA removal (n)", "reads_after_rrna", INT),
        ("STAR uniquely mapped (n)", "star_ref_unique_n", INT),
        ("STAR uniquely mapped (%)", "star_ref_unique_pct", "pct"),
        ("STAR multi-mapped (%)", "star_ref_multi_pct", "pct"),
        ("STAR hybrid index, uniquely mapped (%)", "star_hyb_unique_pct", "pct"),
        ("Strandedness", "strand_call", None),
        ("Sense-strand share of CDS reads (%)", "strand_sense_pct", "pct"),
        ("Uniquely mapped reads on annotated CDS, sense (n)", "cds_reads_sense", INT),
        ("Start-codon reads (n)", "start_codon_reads", INT),
        ("Dominant read length (nt)", "dominant_length", "0"),
        ("Kept read lengths (P-site offset, nt)", "kept_lengths", None),
        ("Reads in kept lengths (%)", "kept_share_pct", "pct"),
        ("Frame-0 share of kept reads (%)", "kept_frame0_pct", "pct"),
        ("Start-codon peak ratio", "start_peak_ratio", RATIO),
        ("Unique P-sites (n)", "unique_psites", INT),
        ("Unique P-sites in annotated CDS (n)", "unique_psites_cds", INT),
        ("Unique P-sites in annotated CDS (%)", "unique_psites_cds_pct", "pct"),
        ("Unique P-sites on chrM (%)", "unique_psites_chrM_pct", "pct"),
        ("RiboCode run", "ribocode_run", None),
        ("RiboCode periodic read lengths (predicted P-site, nt)", "ribocode_lengths", None),
        ("RiboCode ORFs called (n)", "ribocode_orfs", INT),
    ]
    WRAP = {"source", "adapter", "kept_lengths", "ribocode_run", "ribocode_lengths"}
    ws = wb.create_sheet("S_library_qc")
    hdr = [h for h, _, _ in LIBCOLS]
    write_title(ws,
        "Table S2 (continued). Ribo-seq library quality and read-length usability",
        "One row per Ribo-seq library used, and liver 479-31, which was sequenced but excluded because no read length "
        "yielded a usable P-site offset; its values come from an earlier run that lacked some later checks (blank "
        "cells). Reads: 3' adapter trimmed with Trim Galore "
        "(reads under 20 nt dropped), rRNA removed with SortMeRNA, then aligned with STAR to GRCm39 + Ensembl 110; this "
        "alignment gives the P-sites and PRICE's input. Uniquely and multi-mapped are % of reads entering STAR (multi-mapped "
        "includes reads mapping to too many loci). The hybrid index adds the novel transcripts and is RiboCode's input. "
        "Strandedness: uniquely mapped reads on annotated CDS counted on each strand. Read lengths were selected on reads "
        "near annotated start codons: a length is kept if it holds at least 1.5% "
        "of those reads, its P-site offset is 10-16 nt, and at least 45% of its P-sites in codons 3-15 fall in frame 0 "
        "(chance is 33%). Only kept lengths give P-sites, and every library was scored on its kept lengths. "
        "Start-codon peak ratio = P-sites per codon at the "
        "start codon over codons 11-19 (12 or more would mark a translation-initiation library). Unique P-sites come from "
        "uniquely mapped reads of kept lengths; in annotated CDS = inside an Ensembl CDS on the same strand; the chrM share "
        "is shown because mitochondrial reads are a large part of the heart libraries. RiboCode: read lengths its "
        "periodicity test accepts (frame 0 at least 65%, P < 0.001), with RiboCode's own P-site offset, which can differ "
        "from the selected offset by a multiple of 3 nt (same frame). When no length passes, RiboCode is skipped for that "
        "library. RiboCode ORFs = every ORF it called, any length, before the catalog filters.", len(hdr), 12)
    write_header(ws, 3, hdr, 70)
    r = 4
    for row in q.itertuples(index=False):
        row = row._asdict()
        for j, (_, col, fmt) in enumerate(LIBCOLS, 1):
            v = row[col]
            if pd.isna(v):
                continue
            if fmt == "pct":
                put(ws, r, j, float(v) / 100, PCT)
            elif fmt in (INT, "0"):
                put(ws, r, j, int(v), fmt)
            elif fmt:
                put(ws, r, j, float(v), fmt)
            else:
                put(ws, r, j, str(v), wrap=col in WRAP)
        r += 1
    widths(ws, [20, 18, 26, 8, 13, 24, 10, 10, 13, 9, 13, 13, 10, 10, 10, 10, 10, 13, 12, 9, 24, 10,
                10, 9, 13, 13, 10, 10, 22, 22, 11])
    ws.freeze_panes = "C4"
    ws.auto_filter.ref = f"A3:{get_column_letter(len(hdr))}{r - 1}"
    return len(q), int((q.used == "yes").sum())


# -------------------------------------------------------- S3a: CDS sensitivity
def sheet_cds_sensitivity(wb, src):
    cd = pd.read_csv(src / "cds_pass_rate.tsv", sep="\t")
    cd["k"] = cd["dataset"].map(key)
    cd = cd.set_index("k").loc[ORDER].reset_index()
    cols = [
        ("n_cds_wellcovered", "Well-covered annotated CDS (n)", INT),
        ("thr_pif", "PIF threshold", THR),
        ("thr_uniformity", "Uniformity threshold", THR),
        ("thr_dropoff", "Drop-off threshold", THR),
        ("primary_pass", "Primary: pass all three scores (%)", PCT),
        ("pif_pass", "PIF pass (%)", PCT),
        ("uniformity_pass", "Uniformity pass (%)", PCT),
        ("dropoff_pass", "Drop-off pass (%)", PCT),
        ("dropoff_unmeasurable", "Drop-off not measurable (%)", PCT),
        ("dropoff_pass_if_measurable", "Drop-off pass, measurable CDS only (%)", PCT),
        ("comprehensive_stop", "Comprehensive: caller ORF ends at the CDS stop (%)", PCT),
        ("comprehensive_exact", "Comprehensive: caller ORF has the exact CDS structure (%)", PCT),
        ("price_stop", "PRICE: same stop (%)", PCT),
        ("price_exact", "PRICE: exact structure (%)", PCT),
        ("ribocode_stop", "RiboCode: same stop (%)", PCT),
        ("ribocode_exact", "RiboCode: exact structure (%)", PCT),
        ("primary_and_comprehensive_stop", "Primary and Comprehensive (same stop) (%)", PCT),
        ("n_100_300", "CDS with 100-300 P-sites (n)", INT),
        ("primary_pass_100_300", "Primary, 100-300 P-sites (%)", PCT),
        ("comprehensive_stop_100_300", "Comprehensive (same stop), 100-300 P-sites (%)", PCT),
        ("n_300_1000", "CDS with 300-1,000 P-sites (n)", INT),
        ("primary_pass_300_1000", "Primary, 300-1,000 P-sites (%)", PCT),
        ("comprehensive_stop_300_1000", "Comprehensive (same stop), 300-1,000 P-sites (%)", PCT),
        ("n_1000_inf", "CDS with > 1,000 P-sites (n)", INT),
        ("primary_pass_1000_inf", "Primary, > 1,000 P-sites (%)", PCT),
        ("comprehensive_stop_1000_inf", "Comprehensive (same stop), > 1,000 P-sites (%)", PCT),
        ("n_cds_le150aa", "CDS <= 150 aa (n)", INT),
        ("primary_pass_le150aa", "Primary, CDS <= 150 aa (%)", PCT),
        ("comprehensive_stop_le150aa", "Comprehensive (same stop), CDS <= 150 aa (%)", PCT),
    ]
    ws = wb.create_sheet("S_cds_sensitivity")
    hdr = ["Dataset"] + [h for _, h, _ in cols]
    write_title(ws,
        "Table S3. Sensitivity of the Comprehensive and Primary criteria on well-covered annotated CDS, per dataset",
        "Well-covered annotated CDS = the CDS set each dataset's score thresholds are fitted on: the longest complete "
        "CDS per gene, stop codon included, with >= 100 pooled P-sites (all reads, all frames, all of the dataset's "
        "libraries). Primary = PIF, uniformity and drop-off each >= the dataset's fitted threshold; a score that cannot "
        "be measured counts as a fail. Drop-off is not measurable when there are no P-sites in the 15 nt on either side "
        "of the stop codon. Comprehensive = a caller ORF (PRICE at BH FDR <= 0.1, or RiboCode) ends at the CDS stop "
        "codon in the same frame; exact = same exon chain. PIF and uniformity pass about 95% by construction (their "
        "thresholds are the 5th percentile of this set) and the drop-off threshold is this set's mean, so this measures "
        "the cost of requiring all three scores, not an independent false-negative rate. PRICE mostly reports an "
        "N-terminally truncated start, so its exact-structure rate is low. Annotated CDS are long and well covered: "
        "these rates are an upper bound on smORF sensitivity. Beige is PRICE-only (RiboCode produced no calls).",
        len(hdr), 6)
    write_header(ws, 3, hdr, 70)
    r = 4
    rng = []
    for _, x in cd.iterrows():
        put(ws, r, 1, DISPLAY[x.k])
        for j, (c, _, fmt) in enumerate(cols, 2):
            v = x[c]
            put(ws, r, j, int(v) if fmt == INT else float(v), fmt)
        rng.append(float(x["primary_pass"]))
        r += 1
    widths(ws, [22] + [12] * len(cols))
    ws.freeze_panes = "B4"
    return r - 4, (min(rng), max(rng))


# ------------------------------------------------------ S3b: RiboCode 2-library
def sheet_ribocode_2lib(wb, src, totals):
    rc = pd.read_csv(src / "ribocode_sensitivity.tsv", sep="\t")
    rc["k"] = rc["run"].map(key)
    rc = rc.set_index("k").loc[ORDER].reset_index()
    ws = wb.create_sheet("S_ribocode_2lib")
    hdr = ["Dataset", "Libraries with RiboCode calls",
           "Comprehensive smORFs (n)", "Comprehensive: RiboCode-only (n)",
           "Comprehensive: RiboCode-only, one library (n)", "Comprehensive kept, rule applied (n)",
           "Comprehensive kept (%)", "Comprehensive PRICE-supported (n)", "Comprehensive PRICE-supported (%)",
           "Primary smORFs (n)", "Primary: RiboCode-only (n)",
           "Primary: RiboCode-only, one library (n)", "Primary kept, rule applied (n)",
           "Primary kept (%)", "Primary PRICE-supported (n)", "Primary PRICE-supported (%)", "Note"]
    write_title(ws,
        "Table S3 (continued). Sensitivity of the smORF catalog to requiring RiboCode-only calls to come from at "
        "least two libraries",
        "RiboCode was run on each library separately (raw combined p <= 0.05) and its calls were combined (union) "
        "across a dataset's libraries; PRICE was run once per dataset on all libraries pooled (BH FDR <= 0.1). "
        "The rule tested here drops smORFs whose only caller support is a RiboCode call from a single library. "
        "RiboCode-only = called by RiboCode but not by PRICE. Kept = smORFs left after the rule. PRICE-supported = "
        "smORFs called by PRICE (the worst case: every RiboCode-only call dropped). Catalog rows count unique smORFs "
        "(pan_id) across all datasets, so they are not the sum of the dataset rows. The rule changes no score or "
        "threshold (thresholds are fitted on annotated CDS). Percentages are of the Comprehensive or Primary total "
        "in the same row.", len(hdr), 5)
    write_header(ws, 3, hdr, 56)
    r = 4
    cat = (totals["comprehensive"], totals["ribocode_keep_comprehensive"], totals["price_comprehensive"],
           totals["primary"], totals["ribocode_keep_primary"], totals["price_primary"])
    put(ws, r, 1, "All datasets (catalog, unique smORFs)", bold=True)
    for col, v in zip((3, 6, 8, 10, 13, 15), cat):
        put(ws, r, col, int(v), INT, bold=True)
    for col, num, den in [(7, "F", "C"), (9, "H", "C"), (14, "M", "J"), (16, "O", "J")]:
        put(ws, r, col, f"={num}{r}/{den}{r}", PCT, bold=True)
    put(ws, r, 17, "Unique smORFs across datasets, recomputed from results/catalog/orfs.csv", wrap=True)
    r += 1
    notes = {
        "muscle": "Riboseq_F_Qua_08 is the only RiboCode support for 1,462 of the 1,547 single-library Comprehensive smORFs",
        "bat": "Rule not applicable (one library with RiboCode calls)",
        "wat": "Rule not applicable (one library with RiboCode calls)",
        "beige": "PRICE only: RiboCode produced no calls for either library",
    }
    for _, x in rc.iterrows():
        put(ws, r, 1, DISPLAY[x.k])
        put(ws, r, 2, int(x.ribocode_libs), INT)
        for col, c in [(3, "comprehensive_n"), (4, "comprehensive_ribocode_only"),
                       (5, "comprehensive_ribocode_1lib"), (6, "comprehensive_keep_ge2"),
                       (8, "comprehensive_price"), (10, "primary_n"), (11, "primary_ribocode_only"),
                       (12, "primary_ribocode_1lib"), (13, "primary_keep_ge2"), (15, "primary_price")]:
            put(ws, r, col, int(x[c]), INT)
        for col, num, den in [(7, "F", "C"), (9, "H", "C"), (14, "M", "J"), (16, "O", "J")]:
            put(ws, r, col, f"={num}{r}/{den}{r}", PCT)
        put(ws, r, 17, notes.get(x.k, ""), wrap=True)
        r += 1
    widths(ws, [36, 11] + [13] * 14 + [48])
    ws.freeze_panes = "B4"
    return r - 4


# ---------------------------------------------------------- S3c: dataset sharing
def sheet_dataset_sharing(wb, src, problems):
    sh = pd.read_csv(src / "stop_codon_sharing.tsv", sep="\t")
    ws = wb.create_sheet("S_dataset_sharing")
    hdr = ["Dataset", "Primary smORFs, exact structure (n)", "Primary in this dataset only (n)",
           "Primary in this dataset only (%)", "Primary smORF stop codons (n)",
           "Stop codon Primary in this dataset only (n)", "Stop codon Primary in this dataset only (%)"]
    write_title(ws,
        "Table S3 (continued). Sharing of Primary smORFs between datasets, matched by exact structure or by stop codon",
        "Exact structure = one pan_id (same chromosome, strand and exon chain); its datasets are those where that "
        "structure is Primary. Stop codon = (chromosome, strand, outer edge of the stop codon); its datasets are those "
        "where any Primary smORF ends there. smORFs ending at one stop codon share a reading frame but can differ in "
        "start codon or splicing, so a stop codon can merge a short protein with a longer one: the stop-codon level is "
        "an upper bound on sharing. Brain, kidney and lung come from one study (GSE94982) and BAT, beige and WAT from "
        "another (PRJNA812862). Datasets differ in library number (2-6) and Primary sensitivity, so single-dataset "
        "calls partly reflect detection depth, not only tissue restriction.", len(hdr), 5)
    write_header(ws, 3, hdr, 56)
    lvl = sh.set_index("level")
    ex, st = lvl.loc["exact"], lvl.loc["stop"]
    r = 4
    put(ws, r, 1, "All datasets (catalog)", bold=True)
    put(ws, r, 2, int(ex.n_units), INT, True); put(ws, r, 3, int(ex.n_single), INT, True)
    put(ws, r, 5, int(st.n_units), INT, True); put(ws, r, 6, int(st.n_single), INT, True)
    for col, n, d in [(4, "C", "B"), (7, "F", "E")]:
        put(ws, r, col, f"={n}{r}/{d}{r}", PCT, True)
    r += 1
    pdz = sh[sh.level == "per_dataset"].copy()
    pdz["k"] = pdz["unit"].map(key)
    pdz = pdz.set_index("k").loc[ORDER].reset_index()
    for _, x in pdz.iterrows():
        m = re.search(r"stop-level single loci = (\d+) of (\d+)", x.note)
        put(ws, r, 1, DISPLAY[x.k])
        put(ws, r, 2, int(x.n_units), INT); put(ws, r, 3, int(x.n_single), INT)
        put(ws, r, 5, int(m.group(2)), INT); put(ws, r, 6, int(m.group(1)), INT)
        for col, n, d in [(4, "C", "B"), (7, "F", "E")]:
            put(ws, r, col, f"={n}{r}/{d}{r}", PCT)
        r += 1
    n_main = r - 4

    r += 1
    ws.cell(r, 1, "Whole catalog, by matching level").font = SUB
    r += 1
    write_header(ws, r, ["Matching level", "Units (n)", "Single-dataset (n)", "Single-dataset (%)",
                         "In all nine datasets (n)", "Distinct dataset combinations (n)",
                         "Median datasets per unit"], 42)
    r += 1
    for code, label in [("exact", "Exact structure (pan_id)"), ("stop", "Stop codon"),
                        ("stop_anylen", "Stop codon (a Primary ORF of any length counts)")]:
        x = lvl.loc[code]
        put(ws, r, 1, label)
        put(ws, r, 2, int(x.n_units), INT); put(ws, r, 3, int(x.n_single), INT)
        put(ws, r, 4, f"=C{r}/B{r}", PCT)
        put(ws, r, 5, int(x.n_all_nine), INT); put(ws, r, 6, int(x.n_combinations), INT)
        put(ws, r, 7, float(x.median_datasets), "0")
        r += 1

    r += 1
    ws.cell(r, 1, "Single-dataset Primary smORFs: evidence in other datasets").font = SUB
    r += 1
    write_header(ws, r, ["Subset", "Of (n)", "Count (n)", "Count (%)"], 30)
    r += 1
    labels = {
        "stop_primary_elsewhere_smorf": "Exact single-dataset smORFs whose stop codon a Primary smORF uses in another dataset",
        "stop_primary_elsewhere_anylen": "Same, counting Primary ORFs of any length",
        "stop_comprehensive_elsewhere_smorf": "Exact single-dataset smORFs whose stop codon a Comprehensive or Primary smORF uses in another dataset",
        "stop_comprehensive_elsewhere_anylen": "Same, counting Comprehensive or Primary ORFs of any length",
        "self_comprehensive_elsewhere": "Exact single-dataset smORFs that are Comprehensive (not Primary) in another dataset",
        "self_called_elsewhere": "Exact single-dataset smORFs called by a caller in another dataset (any set, including excluded)",
        "stop_called_elsewhere": "Exact single-dataset smORFs whose stop codon has any caller call in another dataset",
        "exact-single pan_ids whose stop locus": "Exact single-dataset smORFs whose stop codon is also single-dataset",
        "with a Comprehensive-not-Primary": "Single-dataset stop codons where a Comprehensive (not Primary) ORF ends in another dataset",
        "with any caller call": "Single-dataset stop codons where any caller call ends in another dataset",
    }
    order = ["stop_primary_elsewhere_smorf", "stop_primary_elsewhere_anylen",
             "stop_comprehensive_elsewhere_smorf", "stop_comprehensive_elsewhere_anylen",
             "self_comprehensive_elsewhere", "self_called_elsewhere", "stop_called_elsewhere",
             "exact-single pan_ids whose stop locus", "with a Comprehensive-not-Primary",
             "with any caller call"]
    bd = sh[sh.level.isin(["exact_single", "stop_single"])]
    for tag in order:
        hit = bd[bd.note.str.contains(tag, regex=False)]
        if len(hit) != 1:
            problems.append(f"S3 sharing: {len(hit)} rows match '{tag}' (expected 1)")
            continue
        x = hit.iloc[0]
        put(ws, r, 1, labels[tag], wrap=True)
        put(ws, r, 2, int(x.n_units), INT); put(ws, r, 3, int(x.n_single), INT)
        put(ws, r, 4, f"=C{r}/B{r}", PCT)
        ws.row_dimensions[r].height = 27
        r += 1
    widths(ws, [52, 14, 14, 14, 14, 14, 14])
    ws.freeze_panes = "B4"
    return n_main, dict(exact_units=int(ex.n_units), exact_single=int(ex.n_single),
                        stop_units=int(st.n_units), stop_single=int(st.n_single))


# -------------------------------------------------------------- S3d: pairs
def sheet_sharing_pairs(wb, src, problems):
    pw = pd.read_csv(src / "stop_codon_pairwise.tsv", sep="\t")
    rank = {k: i for i, k in enumerate(ORDER)}
    lvl_rank = {"exact": 0, "stop": 1, "stop_anylen": 2}
    rows = []
    for _, x in pw.iterrows():
        a, b, na, nb = x.a, x.b, x.n_a, x.n_b
        if rank[a] > rank[b]:
            a, b, na, nb = b, a, nb, na
        if abs(x.n_both / (na + nb - x.n_both) - x.jaccard) >= 6e-4:
            problems.append(f"S3 pairs: Jaccard mismatch for {a}/{b} at {x.level}")
        if abs(x.n_both / min(na, nb) - x.overlap_of_smaller) >= 6e-5:
            problems.append(f"S3 pairs: overlap mismatch for {a}/{b} at {x.level}")
        same = SAME_STUDY.get(frozenset((a, b)))
        if bool(same) != bool(x.same_source):
            problems.append(f"S3 pairs: same-study flag disagrees for {a}/{b}")
        rows.append((lvl_rank[x.level], rank[a], rank[b], x.level, a, b, na, nb,
                     x.n_both, x.n_only_this_pair, same))
    rows.sort()
    ws = wb.create_sheet("S_sharing_pairs")
    hdr = ["Matching level", "Dataset A", "Dataset B", "Primary in A (n)", "Primary in B (n)",
           "Primary in both (n)", "Primary in this pair only (n)", "Jaccard index",
           "Shared, % of smaller dataset", "Same study"]
    write_title(ws,
        "Table S3 (continued). Pairwise sharing of Primary smORFs between datasets",
        "Units are Primary smORFs: exact structures (pan_id) at the exact level, stop codons at the stop-codon levels "
        "(at 'stop codon, any length' a stop counts for a dataset when a Primary ORF of any length ends there). "
        "Primary in this pair only = Primary in both datasets of the pair and in no other dataset. Jaccard index = "
        "shared / (A + B - shared). Same study = both datasets come from one study (GSE94982: brain, kidney, lung; "
        "PRJNA812862: BAT, beige, WAT); such pairs share protocol and depth, which inflates their overlap. The "
        "stop-codon levels are an upper bound on sharing.", len(hdr), 4)
    write_header(ws, 3, hdr, 42)
    LV = {"exact": "Exact structure", "stop": "Stop codon", "stop_anylen": "Stop codon, any length"}
    r = 4
    for _, _, _, lv, a, b, na, nb, both, only, same in rows:
        put(ws, r, 1, LV[lv]); put(ws, r, 2, DISPLAY[a]); put(ws, r, 3, DISPLAY[b])
        put(ws, r, 4, int(na), INT); put(ws, r, 5, int(nb), INT); put(ws, r, 6, int(both), INT)
        put(ws, r, 7, int(only), INT)
        put(ws, r, 8, f"=F{r}/(D{r}+E{r}-F{r})", THR)
        put(ws, r, 9, f"=F{r}/MIN(D{r},E{r})", PCT)
        put(ws, r, 10, f"Yes ({same})" if same else "No")
        r += 1
    widths(ws, [22, 20, 20, 12, 12, 12, 13, 10, 13, 20])
    ws.freeze_panes = "D4"
    ws.auto_filter.ref = f"A3:J{r - 1}"
    return r - 4
