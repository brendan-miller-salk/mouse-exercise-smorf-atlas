# Ribo-seq ORFs: adipose/bat

| File | What it is |
|---|---|
| `summary.csv` | counts per set and ORF type, and the fitted thresholds |
| `scoring/thresholds.tsv` | the PIF, uniformity and drop-off thresholds fitted on this dataset's annotated CDS |
| `scoring/cds_calibration.tsv` | the annotated-CDS score distributions the thresholds come from |
| `counting/` | the flanks around annotated CDS left out of smORF counting, fitted on this dataset (`flank_fit.tsv`, `flank_profile.tsv`, `flank_metagene.png`) |
| `psites/` | the P-site offset of each library and read length (`offsets/*_p_offsets.png`, `.txt`; `.kept.txt` = the read lengths kept) and the per-library P-site check (`psite_report.tsv`) |
| `qc/strand_report.tsv` | the strandedness check of each library |
| `orfs.csv`, `annotations/diamond.tsv`, `scoring/orf_candidates.bed12`, `catalogue/` | data bundle part `riboseq_runs` (`./download_data.sh riboseq_runs`): one row per ORF (columns below), DIAMOND hits behind the conservation calls, every candidate ORF as BED12, and the workflow's merged ORF list |

Alignments, per-step files and this run's own smORF GTF, FASTA and counts are not deposited. The nine runs
combined are in `results/catalog/`; rerunning the workflow with `config/riboseq_runs/adipose/bat/` regenerates the rest.

## Counts

| | Primary | Comprehensive | All ORFs |
|---|---:|---:|---:|
| ORFs | 12,712 | 20,353 | 61,904 |
| smORFs (<= 150 aa) | 1,973 | 3,819 | 16,344 |

Comprehensive = called by RiboCode (p <= 0.05) or PRICE (Benjamini-Hochberg FDR <= 0.1) and not excluded by the evidence rules (`orf_set`). Primary = Comprehensive and PIF, uniformity and drop-off at or above this dataset's thresholds (5th percentile of annotated CDS for PIF and uniformity, the CDS mean for drop-off).

Above CDS median: 619 Primary smORFs whose in-frame ribosome density (uniquely mapped reads, codons between start and stop) is significantly above this dataset's median annotated CDS (`above_cds_median`).


## Columns of orfs.csv

| Column | Meaning |
|---|---|
| `orf_id` | ORF identifier |
| `ucsc` | UCSC genome-browser link, opens on the ORF (blank for scaffolds) |
| `chrom` | chromosome |
| `start` | start, 0-based (BED) |
| `end` | end, half-open (BED) |
| `strand` | strand |
| `isoform_group` | the ORF's 3' end after the stop codon, chrom:strand:position (BED): ORFs with the same value share the stop, i.e. are start or splice variants of one ORF. Each distinct structure is its own row (catalogue_merge: exact) |
| `host_gene_name` | gene the ORF sits in |
| `gene_id` | Ensembl gene id |
| `orf_set` | primary: Comprehensive and passes all three scores. comprehensive: caller-supported and not excluded, fails a score. excluded: too few in-frame P-sites in the sequence it doesn't share with an annotated CDS (unshared_min_inframe_psites), a psORF with fewer than 5 unique in-frame P-sites on at least 3 codons, no sequence outside annotated CDS unless its protein is identical to a Swiss-Prot or TrEMBL entry (require_unshared_sequence), an Unreviewed smORF not identical to a TrEMBL entry whose pooled RPKM there is not above min_unique_rpkm (unique_rpkm), an excluded type such as Trunc-Iso (exclude_types), or an excluded chromosome such as chrM (exclude_chroms); reason in failed. not_supported: in neither set |
| `smorf_type` | ORF type: the Annotator's call, relabeled from the UniProt match (annotated_CDS; Trunc-Iso: shorter, no residues of its own; N-Iso / C-Iso / NC-Iso: own residues at that end; Ins-Iso / Del-Iso: same ends, an extra / skipped internal segment; TrEMBL: identical to a TrEMBL protein). annotated_CDS / TrEMBL only when the protein is exactly that sequence; near-identical and other hits keep the Annotator's type |
| `general_smorf_type` | smorf_type grouped by transcript architecture: Upstream (uORF, uoORF, uaORF, uaoORF, udORF), Internal (iORF, riORF), Isoform (*-Iso), Downstream (dORF, doORF, daORF, daoORF), Non-coding (lncRNA, intergenic, psORF, aORF, eORF, UA, not_annotated_*), Reviewed (annotated_CDS), TrEMBL |
| `is_smorf` | True if 150 aa or shorter |
| `aa_length` | protein length, aa |
| `callers` | which ORF callers found it: PRICE, RiboCode, joined by + |
| `price_p` | PRICE p-value (blank if PRICE did not call it) |
| `ppm` | P-sites per million, scaled so the column sums to 1e6 |
| `pif` | proportion of P-sites in frame |
| `uniformity` | share of covered codons whose in-frame share of P-sites exceeds one third |
| `dropoff` | in-frame P-sites in the 15 nt before the stop over those in the 15 nt before plus the 15 nt after (blank if not measurable) |
| `unshared_nt` | nt of the ORF that no annotated CDS (any Ensembl transcript) reads in the same frame; sequence a CDS covers in another frame is the ORF's own (unshared_frame: aware) |
| `unshared_psites` | pooled P-sites in those nt |
| `unshared_inframe_psites` | pooled P-sites in those nt, in the ORF's frame: its own evidence |
| `psites_unique` | pooled P-sites from uniquely mapped reads (STAR MAPQ 255) in the ORF |
| `ppm_unique` | ppm from uniquely mapped reads only (column sums to 1e6) |
| `unshared_inframe_psites_unique` | unshared_inframe_psites from uniquely mapped reads only; a pseudogene's parent-gene reads drop out |
| `unshared_inframe_positions_unique` | distinct in-frame codons of that sequence with at least one unique P-site (unique_min_positions) |
| `unique_reads` | featureCounts reads in the part no flanked annotated CDS reaches (any frame), summed over libraries (unreviewed smORFs only; blank if not counted) |
| `unique_rpkm` | pooled RPKM of those reads: unique_reads per kb of that part per million reads assigned in counts.tsv, all libraries pooled (blank if not counted or no such part) |
| `above_cds_median` | Primary smORFs only: True if its in-frame P-site density from uniquely mapped reads, over the codons between start and stop, is above this dataset's median annotated CDS (one-sided negative binomial, over-dispersion from annotated CDS codons; BH FDR < cds_median_fdr). Reviewed and ORFs no annotated CDS touches use all those codons; other ORFs only the codons no annotated CDS touches in any frame (none: False). Blank if not a Primary smORF |
| `cds_median_density_ratio` | that density over the CDS median (1 = typical annotated CDS) |
| `cds_median_fdr` | BH FDR of the above-CDS-median test |
| `failed` | scores below threshold; 'dropoff n/a' = too few reads at the stop to measure; 'excluded: ...' = why the ORF is out of Comprehensive and Primary |
| `blastoff_class` | UniProt match: sp_/tr_ + identical (the protein is exactly that sequence), near_identical (>= blastoff_min_pident end to end, not exact), N_truncated, C_truncated, internal, N_/C_/NC_extended, insertion, deletion, partial, homolog; or novel (no Swiss-Prot or TrEMBL hit; the paper's "UniProt-absent" for AUG-start Primary smORFs) |
| `blastoff_acc` | matched UniProt accession |
| `blastoff_gene` | matched UniProt gene |
| `shortstop_class` | ShortStop class: sam_secreted, sam_intracellular, prisms; or not_scored_length / not_scored_non_AUG / not_scored_sequence. Model is human-trained |
| `shortstop_probability` | ShortStop's probability for its class (blank if not scored) |
| `shortstop_sam_consensus` | highest SAM-Consensus level reached: SAM-Consensus-100 (all 100 ShortStop consensus models vote SAM), -90 (>= 90), -50 (more than 50), or none; nested (blank if not scored). Figure 1G's SAM-C50 counts at least 50 of 100 models (`shortstop_sam_consensus_percentage`) |
| `shortstop_sam_consensus_percentage` | share of the 100 consensus models voting SAM (blank if not scored) |
| `diamond_n_species` | species with a DIAMOND hit, not filtered for an ORF across the match as in Figure 1F (`results/conservation/diamond_start/`): best forward-frame DIAMOND blastx hit covering >= diamond_min_cov of it at tblastn E <= diamond_evalue, against the whole transcriptome or the host gene's orthologs |
| `diamond_species` | those species, in diamond_species order; per-species call, gene, identity, coverage and E-values are in the full table |
| `diamond_n_untestable` | species where even a perfect match could not reach diamond_evalue (too short for the search space): absence there is not evidence |
| `aa_seq` | protein sequence |
