# Results

| Folder | What | Where the large files are |
|---|---|---|
| `results/catalog/` | the smORF catalog as GTF, BED12 and FASTA (`mouse_exercise_smorfs.*`), and the nine runs combined: every ORF in every dataset, cross-dataset `pan_id` keys, Ribo-seq counts (see its README) | the combined tables: part `catalog` |
| `results/riboseq_runs/<dataset>/` | each run's `summary.csv`, fitted thresholds (`scoring/thresholds.tsv`), CDS calibration, a README defining every column of its `orfs.csv`, and QC: the counting flanks fitted around annotated CDS (`counting/flank_metagene.png`, `flank_fit.tsv`), the P-site offsets of each library (`psites/offsets/`, `psites/psite_report.tsv`) and strandedness (`qc/strand_report.tsv`) | `orfs.csv`, the DIAMOND table and the candidate BED12: part `riboseq_runs` |
| `results/bulk_rnaseq/` | gene annotation, excluded libraries, the DESeq2 sample sheets and PCA | counts and every DESeq2 result: part `bulk_rnaseq` |
| `results/localization/` | DeepLoc 2.1 predictions and UniProt subcellular locations | DeepLoc's per-chunk output: part `localization_raw` |
| `results/conservation/` | ORBL scores of every smORF (`orbl/orbl_scores.tsv`) and the start-Met check summary (`diamond_start/summary.tsv`); scripts and README in `code/conservation/` | the start-Met check per run and the raw ORBL output: part `conservation` |
| `results/novel_smorf_db/` | protein FASTA of the smORFs not in UniProt, for searching mass-spectrometry data (not used in the paper; see its README) | |
| `results/novel_transcripts/` (created by `./download_data.sh novel_transcripts`) | the StringTie assembly of the 569 bulk RNA-seq libraries, the ORF-calling workflow's `novel_gtf` input | `ms_stringtie_novel.gtf`: part `novel_transcripts` |
| `results/figures/<figure>/` | the figure as published (pdf, png; Figure 5 png only, its PDF with the micrographs is over GitHub's file size limit), its legend, `_statistics.md` (every number drawn) and `data/` (its derived inputs) | the Ribo-seq track caches: part `figure_caches` |
| `results/supplementary_tables/` | Tables S1-S6 (.xlsx and .csv), a column key, `MANIFEST.csv` (rows, columns, sha256, build time) and `inputs/` (the Table S2-S3 inputs computed on the cluster) | |

File names keep the ORF-calling workflow's spelling where it wrote them (`catalogue/` in each run folder).

`results/DATA_MANIFEST.tsv` lists every file of the data bundle with its part, size, md5 and what needs it;
`./download_data.sh <part>` fetches a part into place and checks it.
