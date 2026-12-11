# The catalog: all nine runs combined

The nine runs of the ORF-calling workflow merged into one set of files by `code/analysis/combine_results.py` from each
run's `results/riboseq_runs/<dataset>/`. Runs: heart, liver, muscle, brain, kidney, lung (tissue; brain, kidney and lung from GSE94982) and beige, wat, bat (`adipose/<x>`: primary adipocytes cultured from PRJNA812862, not tissue).

## The catalog files (in this folder)

| File | What it is |
|---|---|
| `mouse_exercise_smorfs.GRCm39.gtf.gz` | one transcript per smORF (`gene_id` = `transcript_id` = `pan_id`) with exon, CDS, start- and stop-codon rows; attributes: `gene_name` (host gene), `isoform_group`, `smorf_type`, `blastoff_class`, `comprehensive_in`, `primary_in` |
| `mouse_exercise_smorfs.GRCm39.bed12.gz` | the same structures as BED12 (0-based, stop codon included, name = `pan_id`) |
| `mouse_exercise_smorfs.nucleotide.fasta.gz` | CDS nucleotide sequence, stop codon included; the header carries the coordinates and the attributes above |
| `mouse_exercise_smorfs.protein.fasta.gz` | protein sequence; near-cognate starts keep their literal first residue |

27,088 records, one per Comprehensive smORF. The 24 smORFs excluded in every dataset that carry a plasma peptide
(Table S6) are not in these files. The same files are the GitHub release
`catalogue-v1` and the atlas downloads.

## The combined tables (data bundle)

These are in the Zenodo data bundle, part `catalog` (`./download_data.sh catalog` puts them here):

| File | What it is |
|---|---|
| `orfs.csv` | one row per ORF per run: each run's `orfs.csv` stacked, rows unchanged (165,525 ORF structures; 27,088 Comprehensive smORFs) |
| `pan_id_keys.tsv` | `pan_id` -> chrom, strand, exon chain (BED-style, 0-based half-open, stop codon included) |
| `counts.tsv` | every Ribo-seq library's counts side by side (uniquely mapped reads): canonical genes, then counted smORFs keyed by `pan_id` |
| `samples.tsv` | library -> run (27 libraries); in this tree |
| `reviewed_smorfs` / `unreviewed_smorfs` `.gtf` / `.bed` / `.nuc` / `.pep` | Comprehensive smORFs, one record per `pan_id`. Reviewed = exact Swiss-Prot match (1,190); Unreviewed = everything else (25,898). The BED12 is written by `code/analysis/catalog_to_bed.py` |
| `pan_id_history/` | the `pan_id` maps between catalog builds (`code/analysis/remap_pan_ids.py`) |

## pan_id

Use `pan_id` to follow one ORF across the nine runs.

- **`orf_id` belongs to one run.** Each run numbers its own ORFs from `orf_00000001`, so heart's `orf_00000001` and
  liver's `orf_00000001` are different ORFs.
- **`pan_id` is shared by all runs.** Two runs' ORFs get the same `pan_id` only if they are the same ORF: same
  chromosome, same strand, same exons. The atlas and Table S1 list smORFs by `pan_id`, and `counts.tsv` uses it too.
- **How pan_ids are numbered.** Every candidate ORF of the nine runs, smORF or not, is put in genome order and
  numbered `pan_000001` onward. Chromosomes are in alphabetical order, so the unplaced scaffolds come first.
- **When the numbers change.** Rerunning with new filters keeps every `pan_id`. Rerunning with a different set of
  candidate ORFs renumbers them; `pan_id_history/` maps old numbers to new ones.

## Columns added to orfs.csv

| Column | Meaning |
|---|---|
| `pan_id` | cross-run ORF id |
| `tissue` | the run this row comes from |
| `orf_id` | that run's id (for its subfolders) |
| `tissues` | runs whose candidate set has this ORF |
| `comprehensive_in` | runs where it is Comprehensive (`orf_set` primary or comprehensive) |
| `primary_in` | runs where it is Primary |
| `above_cds_median_in` | runs where it is a Primary smORF above the run's median annotated CDS |

All other columns are per run and mean what each run's `results/riboseq_runs/<dataset>/README.md` says. `ppm` is scaled within each
run, so it is not comparable across runs.

## counts.tsv

- `NA` means that run never counted the feature: it was not a counted smORF there. It does not mean 0 reads.
- `length_nt_<run>`: a smORF's counted part is the ORF minus its stop, minus every Ensembl CDS (all isoforms)
  widened by the run's fitted flanks, so it can differ between runs. Canonical genes have the same length in every run.
- `rpkm_<sample>` is each run's own value.

## gtf / bed / nuc / pep

`gene_id` and `transcript_id` are the `pan_id`; there are no `gene` rows. Each run's `orf_set` is replaced by
`comprehensive_in` and `primary_in`, because it differs between runs. Structure, sequence, `smorf_type` and
`blastoff_class` were checked to be identical in every run that has the ORF. `.pep` keeps the literal first
residue of near-cognate starts (44% of Unreviewed); `.nuc` includes the stop. The BED12 name is the `pan_id`;
itemRgb is black for Reviewed and blue for Unreviewed.
