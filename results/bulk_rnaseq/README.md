# Bulk RNA-seq: counts and DESeq2

Bulk RNA-seq of 24 mouse tissues from male (M) and female (F) mice that were sedentary (Sed) or had voluntary wheel
running (RW), collected at ZT4 or ZT16, with 2-3 mice per sex x group x time cell. 569 libraries were counted with
featureCounts on GENCODE vM33 plus the 25,898 Unreviewed smORFs of the catalog (combined GTF built by
`code/analysis/append_smorfs_to_gencode.py`; per-library counts merged by `code/analysis/merge_featureCounts.py`):
CDS features only (`-t CDS`), reverse strand (`-s 2`), uniquely aligned reads, each read pair counted once, and `-O`,
which counts a read over a smORF for its host gene as well. For that reason DESeq2 size factors use GENCODE rows only.

**Library names** are `<Tissue>_<Sex>_<Group>_<Time>_S<n>`: `Adrenal_F_RW_ZT16_S5` is adrenal, female, running wheel,
ZT16, library S5. Tissue codes: Adrenal (adrenal gland), BF (biceps femoris), BrownAdip (brown adipose tissue, BAT),
Cerebel (cerebellum), Cortex, Dia (diaphragm), EDL (extensor digitorum longus), EDLTen (EDL tendon), epididWAT
(epididymal white adipose tissue, eWAT), Gas (gastrocnemius), GasTen (gastrocnemius tendon), Heart, Hypothal
(hypothalamus), inguinWAT (inguinal white adipose tissue, iWAT), Kid (kidney), Liver, Lung, Pituitary, Quad
(quadriceps), SM (semimembranosus), ST (semitendinosus), Sol (soleus), TA (tibialis anterior), TATen (TA tendon).
Each tissue has 24 libraries, except Adrenal (20) and BF, SM and TATen (23 each).

## Files

"Bundle" = the Zenodo data bundle, part `bulk_rnaseq` (`./download_data.sh bulk_rnaseq`; listed in `results/DATA_MANIFEST.tsv`).

| File | Where | Columns |
|---|---|---|
| `counts.tsv` | bundle | `gene_id`, then read pairs per library (all 569, excluded libraries included). 48,076 rows: 22,178 GENCODE genes with a CDS, 25,898 smORFs |
| `gene_annotation.tsv` | here | `gene_id` (GENCODE gene, or the smORF's `pan_id`; see `results/catalog/README.md`), `length` (CDS nt counted), `gene_type` (GENCODE type, or `smORF`), `gene_name` (for smORFs: the host gene, else the `pan_id`); smORFs only: `host_gene`, `smorf_type`, `blastoff_class` (UniProt match; `novel` = none), `comprehensive_in` and `primary_in` (Ribo-seq runs, comma-separated) |
| `summary.tsv` | here | `Status` (featureCounts category: `Assigned`, `Unassigned_MultiMapping`, `Unassigned_NoFeatures`, ...), then read pairs per library |
| `excluded_libraries.tsv` | here | `sample`, `reason`. Three libraries left out of every DESeq2 fit and of the tissue-specificity (tau) scores: two labeled female with Y-chromosome expression, one with pancreatic carryover |
| `deseq_*/samples.tsv` | here | `sample`, `Sex`, `Group`, `Time` (`deseq_tissues` adds `Tissue`; `_adj` folders add their covariates), `size_factor` |
| `deseq_*/pca_scores.tsv`, `pca_var.tsv` | here | scores: the sample columns with `PC1`-`PC5`; var: `pc`, `var_explained` (fraction), `n_rows` (rows used). No figure reads them |
| `deseq_*/results.tsv.gz` | bundle | one row per gene x contrast: `gene_id`, `contrast`, `baseMean`, `log2FoldChange`, `lfcSE`, `pvalue`, `padj` (BH); `deseq_tissues` adds `log2FoldChange_shrunk` |
| `deseq_*/normalized_counts.tsv.gz` | bundle | `gene_id`, then DESeq2 normalized counts per library (not in `deseq_tissues`) |
| `deseq_tissues/tissue_mean_normalized.tsv.gz` | bundle | `gene_id`, then the mean normalized count of each of the 11 tissues |

## DESeq2 fits

**One tissue** (`code/analysis/deseq_quad.R [Tissue [covariates]]`): design `~ Sex * Group * Time` (references M, Sed,
ZT16), rows with >= 5 reads in total. 19 contrasts: `Exercise_main`, `Time_main`, `Sex_main` (averaged over the other
two factors with equal cell weights); the four interaction terms; `Exercise_<Male|Female>_<ZT4|ZT16>` (RW vs Sed in one
sex x time cell, the volcano plots); `Time_<Male|Female>_<Sed|RW>` (ZT4 vs ZT16); `Sex_<Sed|RW>_<ZT4|ZT16>` (F vs M).
Positive `log2FoldChange` = higher in RW, ZT4 or F. PCA: rows with `Exercise_main` padj < 0.05 (none if fewer than 5).

**`_adj`** adds covariates for tissue carried over at dissection, each the z-scored log2(mean CPM + 1) of its markers:
`muscle` (Acta1, Ckm, Myh4, Myl1, Mylpf, Tnnt3, Tnni2, Tnnc2, Atp2a1, Pvalb) and `lymph` (Ptprc, Cd19, Cd79a, Ms4a1,
Cd3e, Cd3g, Ccl21a, Cd52) for the adipose depots (`deseq_quad.R BrownAdip muscle,lymph`); `choroid` (choroid plexus:
Ttr, Kl, Folr1, Kcnj13) for hypothalamus (`deseq_quad.R Hypothal choroid`). These fits also need >= 10 reads in >= 3 libraries.

**Across tissues** (`code/analysis/deseq_tissues.R`): the 11 tissues matched to a Ribo-seq run (Quad-muscle, Heart,
Liver, Kid-kidney, Lung, Cortex/Cerebel/Hypothal-brain, BrownAdip, inguinWAT and epididWAT-adipose), design
`~ Sex + Group + Time + Tissue`. Contrasts: `<Tissue>_vs_rest` (vs the mean of the other 10); `<Group>_vs_restgroups`
for 7 groups (Heart, Quad, Liver, Kidney, Lung, Brain = 3 regions, Adipose = 3 depots; vs the mean of the other 6; no
Cook's filtering; the only rows with `log2FoldChange_shrunk`); every pair `<A>_vs_<B>`. The figures call a smORF
tissue-specific at `<Group>_vs_restgroups` padj < 0.05, log2 FC >= 1 and the highest group mean. PCA: the 2,000 most
variable GENCODE genes.

| Folder | Tissue (libraries) | Fit | Used in |
|---|---|---|---|
| `deseq_quad` | quadriceps (24) | one tissue | Figure 4 B-L, Figures 5 and S7, Table S5, atlas |
| `deseq_Heart`, `deseq_Liver`, `deseq_Kid`, `deseq_Lung` | heart (24), liver (23), kidney (24), lung (24) | one tissue | Figure S6, atlas |
| `deseq_Cortex`, `deseq_Cerebel` | cortex (24), cerebellum (24) | one tissue | Figure S6, atlas |
| `deseq_Hypothal_adj` | hypothalamus (24) | one tissue + `choroid` | Figure S6, atlas |
| `deseq_Hypothal` | hypothalamus (24) | one tissue, no covariates | not used in a figure |
| `deseq_BrownAdip_adj`, `deseq_epididWAT_adj` | BAT (24), eWAT (24) | one tissue + `muscle`, `lymph` | Figure S6, atlas |
| `deseq_inguinWAT_adj` | iWAT (22) | one tissue + `muscle`, `lymph`; no PCA (fewer than 5 rows) | Figure S6, atlas |
| `deseq_tissues` | the 11 matched tissues (261) | across tissues | Figure 4 B and D-I, Figure S6 (which genes and smORFs are tissue-specific), atlas |

The script behind each figure and table is in `PROVENANCE.md`.
