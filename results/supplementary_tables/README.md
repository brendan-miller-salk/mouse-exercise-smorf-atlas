# Supplementary tables S1-S6

Every .xlsx sheet has the same layout: a title in row 1, a description of the sheet in row 2, column headers in row 3.

| Table | File(s) | What it is | Rows |
|---|---|---|---:|
| S1 | `Table_S1_smORF_catalog.xlsx`, `.csv` | every Comprehensive smORF, one row per smORF per dataset | 50,464 |
| S2 | `Table_S2_datasets_and_thresholds.xlsx` (2 sheets) | per dataset: libraries, fitted score thresholds, smORF counts; per library: read and P-site QC | 38 |
| S3 | `Table_S3_criteria_sensitivity_and_sharing.xlsx` (4 sheets) | how often well-covered annotated CDS meet the criteria; a two-library RiboCode rule; sharing of Primary smORFs between datasets | 137 |
| S4 | `Table_S4_tissue_specificity_clusters.xlsx`, `.csv` | smORF and gene transcripts restricted to few tissues in bulk RNA-seq (tau > 0.9), in 9 k-means clusters | 8,089 |
| S5 | `Table_S5_exercise_differential_expression.xlsx`, `.csv` | DESeq2 results for quadriceps smORF transcripts: wheel running, sex, time of day | 93,708 |
| S6 | `Table_S6_plasma_riboseq_overlap.xlsx` (2 sheets); `Table_S6_plasma_riboseq_overlap_peptides.csv`, `Table_S6_plasma_riboseq_overlap_short_orfs.csv` | the 110 reported plasma peptides absent from UniProt and whether each lies in a smORF (24 do); detection only | 141 |

- S2 and S3 are formatted multi-sheet workbooks only. They have no .csv, and therefore no checksum in `MANIFEST.csv`.
- The S1 .xlsx leaves out `aa_seq` (Excel truncates long text). The protein sequences are in the .csv.
- `MANIFEST.csv` has one line per table: file names, rows (summed over sheets), columns, the first 12 hex digits of
  the .csv's SHA-256 (for S6, of `Table_S6_plasma_riboseq_overlap_short_orfs.csv`) and the build time.
  `shasum -a 256 <file>` checks a copy against it.

All six are written by `code/tables/build_supp_tables_standalone.py` (S6 through `code/tables/build_plasma_overlap_table.py`).
It recomputes every count from the source tables and compares it with the number stated in the paper (its `VERIFY`
block); any mismatch is listed and the build exits with status 1. The plasma proteomics input of S6 is not yet public;
without it the script keeps the shipped S6 files.

## Sets

Sets are assigned per dataset. A smORF (150 aa or shorter) can be Primary in one dataset and only Comprehensive in another.

- **Comprehensive**: called by RiboCode (P <= 0.05 in at least one library) or by PRICE (Benjamini-Hochberg FDR <= 0.1
  on the dataset's pooled libraries), and passing the evidence rules (enough in-frame P-sites on sequence of its own,
  outside annotated CDS; full list under `orf_set` in `results/riboseq_runs/<dataset>/README.md`). Calls that fail
  them are excluded and are not in Table S1. 27,088 smORFs (unique `pan_id`).
- **Primary**: Comprehensive, and all three translation scores (PIF, uniformity, drop-off) at or above the dataset's
  thresholds. Thresholds are fitted per dataset on its well-covered annotated CDS: the 5th percentile for PIF and
  uniformity, the mean for drop-off (values in Table S2). They are not comparable between datasets. 12,180 smORFs are
  Primary in at least one dataset.
- **Reviewed**: the protein is exactly a Swiss-Prot sequence (`blastoff_class` `sp_identical`; `smorf_type`
  `annotated_CDS`; `general_smorf_type` `Reviewed`). 1,190 smORFs, 1,057 of them Primary.
- **Unreviewed**: all others, including exact TrEMBL matches (`TrEMBL`), partial matches and UniProt-absent smORFs.

## Table S1 columns

Coordinates are GRCm39 (Ensembl 110 = GENCODE vM33). Columns not explained here mean what
`results/riboseq_runs/<dataset>/README.md` says (adipocyte datasets: `results/riboseq_runs/adipose/<bat|beige|wat>/`).

| Column | Meaning |
|---|---|
| `pan_id` | catalog ID of one exact ORF structure (chromosome, strand, exon chain), the same in every dataset; see `results/catalog/README.md` |
| `dataset` | Ribo-seq dataset of this row: Heart, Muscle (quadriceps), Liver, Brain, Kidney, Lung (tissue), or BAT, Beige, WAT (cultured adipocytes) |
| `orf_set` | `primary`: Primary in this dataset. `comprehensive`: Comprehensive here, but fails at least one score |
| `chrom` | chromosome or unplaced scaffold (`GL*`, `JH*`, `MU*`; kept) |
| `start` | ORF start, 0-based (BED style) |
| `end` | ORF end, half-open (BED style). The span includes the stop codon. Exons of spliced ORFs: `results/catalog/pan_id_keys.tsv` |
| `strand` | `+` or `-` |
| `host_gene_name` | gene the smORF sits in (blank: intergenic) |
| `gene_id` | Ensembl gene ID, or `MSTRG.*` for a gene of the StringTie novel-transcript assembly |
| `smorf_type` | position on the host transcript: `uORF` (5' UTR), `uoORF` (overlaps the CDS start), `dORF` (3' UTR), `doORF` (overlaps the CDS end), `iORF` (in a CDS, other frame), `riORF` (retained intron), `N-Iso` / `C-Iso` / `NC-Iso` (isoform with own residues at the N end, C end or both), `psORF` (pseudogene), `aORF` (antisense), `lncRNA`, `intergenic`; `annotated_CDS` = Reviewed; `TrEMBL` = exact TrEMBL match. Other codes: see the dataset README |
| `general_smorf_type` | `smorf_type` grouped: Upstream, Internal, Isoform, Downstream, Non-coding, Reviewed, TrEMBL |
| `aa_length` | protein length (amino acids) |
| `callers` | ORF callers that found it in this dataset: `PRICE`, `RiboCode` or `PRICE+RiboCode` |
| `price_p` | PRICE p-value (blank: RiboCode only). Calls were kept at Benjamini-Hochberg FDR <= 0.1 |
| `ppm` | P-sites per million, scaled to sum to 1e6 over all ORFs of the dataset. Compare within one dataset only |
| `pif` | proportion of the ORF's P-sites in its reading frame (0-1) |
| `uniformity` | share of covered codons whose in-frame share of P-sites exceeds one third (0-1) |
| `dropoff` | in-frame P-sites before versus after the stop codon (0-1; higher = sharper drop). Blank: too few P-sites near the stop to measure |
| `unique_reads` | uniquely mapped Ribo-seq reads on the smORF's own part (outside every annotated CDS widened by the dataset's fitted flanks), summed over libraries. Blank for Reviewed smORFs and exact TrEMBL matches (not counted) |
| `unique_rpkm` | the same reads as RPKM, libraries pooled. Other Unreviewed smORFs need more than 5 to be Comprehensive |
| `above_cds_median` | Primary rows only (blank otherwise). `True`: in-frame P-site density from uniquely mapped reads, over the codons between start and stop, is significantly above the dataset's median annotated CDS (one-sided negative binomial test, BH FDR < 0.05). smORFs overlapping an annotated CDS use only codons no CDS touches; with none, `False` |
| `cds_median_fdr` | BH FDR of that test (blank: not tested) |
| `blastoff_class` | best UniProt match: `sp_` (Swiss-Prot) or `tr_` (TrEMBL), then the kind: `identical` (exactly that protein), `near_identical`, `N_truncated`, `C_truncated`, `N_extended`, `C_extended`, `NC_extended`, `internal`, `insertion`, `deletion`, `partial`, `homolog`. `novel`: no match |
| `blastoff_acc` | matched UniProt accession (blank: no UniProt match) |
| `blastoff_gene` | matched UniProt gene name (blank: no UniProt match, or the entry has none) |
| `shortstop_class` | ShortStop prediction (human-trained model): `sam_secreted` / `sam_intracellular` (Swiss-Prot-like microprotein), `prisms` (below the SAM call). Not scored: `not_scored_non_AUG` (near-cognate start), `not_scored_length` (under 9 aa), `not_scored_sequence` |
| `shortstop_probability` | ShortStop's probability for its class (blank: not scored) |
| `diamond_n_species` | number of 5 species (human, rat, cow, chicken, zebrafish) with an Ensembl transcript that encodes the protein (DIAMOND hit covering >= 50% of it, E <= 1e-3) |
| `aa_seq` | protein sequence (.csv only). Near-cognate starts keep their literal first residue, not M |

## Tables S4 and S5

- S4 `gene_id`: `pan_*` rows (`is_smORF` True) are Unreviewed Comprehensive smORFs; Reviewed smORFs are counted as
  their GENCODE gene. `tau` (0 = even, 1 = one tissue) uses mean CPM over 14 tissues, the nine skeletal muscles pooled
  as `Muscle` and the three tendons as `Tendon`; `tau_driver` is the highest of them. `log2RPKM_<tissue>` = log2(mean RPKM + 1);
  `log2RPKM_muscle_<name>` are the single muscles. `comprehensive_in` / `primary_in` list the Ribo-seq datasets.
- S5 `contrast`: Exercise = wheel running (RW) versus sedentary (Sed), Sex = female versus male, Time = ZT4 versus
  ZT16. A positive `log2FoldChange` is higher in RW, female or ZT4. `*_main` averages the other two factors with equal
  weight; names such as `Exercise_Female_ZT16` are one sex and time; `*_Interaction` are DESeq2 interaction terms.
  `padj` was adjusted over every feature in the model (genes and smORFs); `significant` = `padj` < 0.05.
  `orf_set` is the set in the quadriceps Ribo-seq dataset.
