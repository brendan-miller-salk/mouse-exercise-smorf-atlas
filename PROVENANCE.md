# Scripts and inputs for each figure and table

Each figure script writes `<figure>_statistics.md` into `results/figures/<figure>/`, listing each number it drew
(Figures S5 and S6 are in Figure 2's and Figure 4's files). The tables below give each figure's and table's script,
inputs and the upstream step that made them. Paths are relative to the repository root;
`<dataset>` is one of the nine runs (`heart`, `liver`, `muscle`, `brain`, `kidney`, `lung`, `adipose/bat`,
`adipose/beige`, `adipose/wat`). "Bundle" means the Zenodo data bundle (`./download_data.sh`, files listed in
`results/DATA_MANIFEST.tsv`); everything else is in this tree. Scripts run from the root with
`PYTHONNOUSERSITE=1 python <script>` in the `environment.yml` environment unless noted.

## Figures

| Figure | Script | Inputs | Produced upstream by |
|---|---|---|---|
| 1 A-I | `code/figures/figure1.py`; F-H through `code/figures/conservation_data.py` | `results/riboseq_runs/<dataset>/{summary.csv,scoring/thresholds.tsv}`, `config/riboseq_runs/<dataset>/config.yaml`; `results/catalog/{orfs.csv,samples.tsv,counts.tsv}` (bundle: catalog); `results/bulk_rnaseq/counts.tsv` (library count; bundle: bulk_rnaseq); F-H: `results/riboseq_runs/<dataset>/annotations/diamond.tsv` (bundle: riboseq_runs), `results/conservation/diamond_start/` (bundle: conservation), `results/conservation/orbl/orbl_scores.tsv`; `results/figures/figure1/data/figure1_tracks.pkl` (bundle: figure_caches) | the workflow (per dataset; DIAMOND, ShortStop); `code/analysis/combine_results.py`; `code/conservation/diamond_start/`, `code/conservation/orbl/`; `code/analysis/smorf_cartoons.py --save-job` (tracks) |
| 2 A-J, S5 | `code/figures/figure2.py` | `results/figures/figure2/data/{tau_scores,ribo_density}.tsv`, `carryover/iwat_lymph.tsv`, `figure2_clusters_frozen{,_linkage}.tsv`, `kmeans_elbow.tsv`; `figure2_tracks.pkl` (bundle); `results/catalog/orfs.csv` (bundle) | `code/analysis/tau.py`, `tau_carryover_check.py`, `ribo_density.py`, `smorf_cartoons.py --save-job` (tracks) |
| 3 A-E | `code/figures/figure3.py` (runs Figure 2's analysis section first) | Figure 2's inputs; `results/figures/figure3/data/{genome_chrom_sizes,genome_genes}.tsv`; `figure3_tracks.pkl` (bundle) | `code/analysis/figure3_genome_data.py` (needs the references), `smorf_cartoons.py --save-job` (tracks) |
| 4 A-L, S6 A-F | `code/figures/figure4.py` | `results/bulk_rnaseq/deseq_quad/`, `deseq_tissues/`, `deseq_<Tissue>[_adj]/` (bundle: bulk_rnaseq), `results/bulk_rnaseq/{gene_annotation,excluded_libraries}.tsv`; `results/figures/figure2/data/{tau_scores,figure2_tau_clusters}.tsv`; `results/figures/figure4/data/metamex/mouse_training_meta.tsv` and `figure4_tracks.pkl` (bundle: figure_caches); `results/catalog/orfs.csv` | `code/analysis/deseq_quad.R` (once per tissue), `deseq_tissues.R`, `metamex_meta.py`, `smorf_cartoons.py --save-job` (tracks) |
| 5 A-D, S7 A-C | `code/figures/figure5.py` | `results/bulk_rnaseq/deseq_quad/`, `gene_annotation.tsv`; `results/localization/deeploc_smorfs.csv`, `results/localization/reviewed/reviewed_uniprot_sl.csv`; `results/figures/figure5/data/figure5_construct_tracks.pkl` (bundle); `results/catalog/orfs.csv` | `code/analysis/deeploc_*.py` with DeepLoc 2.1, `reviewed_smorfs_ids.py`, `reviewed_uniprot_sl.py`, `smorf_cartoons.py --save-job` (tracks). The micrographs were placed in Illustrator; the code draws placeholders |
| S1 A-D | `code/figures/figureS1.py` | `results/riboseq_runs/<dataset>/scoring/{thresholds,cds_calibration}.tsv`; `orfs.csv`; `figureS1_tracks.pkl` (bundle) | the workflow; `code/analysis/smorf_cartoons.py --save-job` (tracks) |
| S2 A-G | `code/figures/figureS2.py` | `orfs.csv`; `results/figures/figureS2/data/start_codons.tsv` (rebuilt from `results/riboseq_runs/<dataset>/scoring/orf_candidates.bed12` and the genome only when stale); `figureS2_tracks.pkl` (bundle); the picks of Figures 3-5 | `code/analysis/smorf_cartoons.py --save-job` (tracks) |
| S3 A-H | `code/figures/figureS3.py`, through `code/figures/conservation_data.py` | `orfs.csv`; `results/riboseq_runs/<dataset>/annotations/diamond.tsv` (bundle: riboseq_runs); `results/conservation/diamond_start/` (bundle: conservation); H: `results/conservation/orbl/orbl_scores.tsv` | the workflow (DIAMOND); `code/conservation/diamond_start/`, `code/conservation/orbl/` |
| S4 | `code/figures/figureS4.py` | `orfs.csv` | the workflow (ShortStop) |

Shared code: `code/figures/cell_typography.py` (Cell layout, fonts) and `code/analysis/smorf_cartoons.py` (the
transcript and Ribo-seq track drawings; its `--save-job` mode writes the track caches on the cluster).

## Supplementary tables (`code/tables/build_supp_tables_standalone.py`)

| Table | Inputs | Produced by |
|---|---|---|
| S1 smORF catalog | `results/catalog/orfs.csv` | `code/analysis/combine_results.py` |
| S2 datasets, libraries, thresholds | `config/riboseq_runs/<dataset>/samples.tsv`; `results/riboseq_runs/<dataset>/{summary.csv,scoring/thresholds.tsv,scoring/cds_calibration.tsv}`; `results/supplementary_tables/inputs/library_qc.tsv` | `code/tables/library_qc_table.py` (cluster; reads the runs' logs and the workflow's P-site check) |
| S3 criteria sensitivity and sharing | `results/supplementary_tables/inputs/{cds_pass_rate,ribocode_sensitivity,stop_codon_sharing,stop_codon_pairwise}.tsv` | `code/tables/cds_pass_rate.py`, `ribocode_replication_sensitivity.py`, `stop_codon_sharing.py` (cluster; the first two read the runs' catalog and caller outputs, bundle: riboseq_runs) |
| S4 tissue-specificity clusters | `results/figures/figure2/data/{figure2_clusters_frozen,tau_scores}.tsv` | `code/figures/figure2.py`, `code/analysis/tau.py` |
| S5 quadriceps differential expression | `results/bulk_rnaseq/deseq_quad/results.tsv.gz` (bundle); `orfs.csv` | `code/analysis/deseq_quad.R` |
| S6 plasma peptides in smORFs | the plasma proteomics peptide and product tables (not yet public); `orfs.csv` | `code/tables/build_plasma_overlap_table.py`; the plasma tables were extracted by `code/atlas/build/seer_extract.py` |

The builder's `VERIFY` block holds the numbers stated in the paper and fails the build on any mismatch;
`results/supplementary_tables/MANIFEST.csv` records each table's rows, columns, sha256 and build time.

## The catalog and its upstream steps

| Step | Script | Reads | Writes |
|---|---|---|---|
| Novel transcripts (bulk RNA-seq alignment and assembly) | `code/analysis/novel_transcripts.sh` (STAR 2.7.6a, StringTie 2.1.6 per library and `--merge`; keeps the 137,079 assembled transcripts that match no GENCODE transcript; gffcompare 0.12.6 class codes) | the 569 bulk RNA-seq libraries, GRCm39, GENCODE vM33 | the STAR BAMs; `ms_stringtie.gtf`; `results/novel_transcripts/ms_stringtie_novel.gtf` |
| ORF calling, scoring, annotation (one run per dataset) | the deposited workflow (`config/README.md`), from `config/riboseq_runs/<dataset>/{config.yaml,samples.tsv}` | FASTQs (`config/datasets.tsv`), references, `results/novel_transcripts/ms_stringtie_novel.gtf` (bundle: novel_transcripts) | `results/riboseq_runs/<dataset>/` |
| Combine the nine runs, assign `pan_id` | `code/analysis/combine_results.py` | every run's `orfs.csv`, `counts.tsv`, GTF, FASTA and `scoring/orf_candidates.bed12` | `results/catalog/`, incl. BED12 via `code/analysis/catalog_to_bed.py` |
| Keep pan_ids fixed when the catalog is rebuilt | `code/analysis/remap_pan_ids.py` | the archived pan_id keys | the pan_ids named in figure scripts |
| Hybrid GTF for bulk counting | `code/analysis/append_smorfs_to_gencode.py` | GENCODE vM33 + `unreviewed_smorfs.gtf` | `results/catalog/gencode.vM33.primary_assembly.with_unreviewed_smorfs.gtf.gz` (regenerated, not shipped) |
| Bulk RNA-seq counting (569 libraries) | featureCounts, Subread 2.0.8 (`-p --countReadPairs -s 2 -O -t CDS`; uniquely mapped read pairs only; one task per BAM), then `code/analysis/merge_featureCounts.py` | the hybrid GTF, STAR BAMs | `results/bulk_rnaseq/{counts,gene_annotation,summary,completeness}.tsv` |
| Realigned BAMs | STAR, with the original settings (step 2 of `code/analysis/novel_transcripts.sh`) | the FASTQs of 24 libraries whose BAMs were damaged in storage | their BAMs |
| DESeq2 | `code/analysis/deseq_quad.R` (quadriceps and, with arguments, each other tissue), `deseq_tissues.R` | `counts.tsv`, `excluded_libraries.tsv` | `results/bulk_rnaseq/deseq_*/` |
| Tissue specificity | `code/analysis/tau.py`, `tau_carryover_check.py` | `counts.tsv` | `results/figures/figure2/data/tau_scores.tsv`, `carryover/` |
| Cross-tissue Ribo-seq density | `code/analysis/ribo_density.py` | each run's `psites/`, `orfs.csv` | `results/figures/figure2/data/ribo_density.tsv` |
| MetaMEx meta-analysis | `code/analysis/metamex_meta.py` | `results/figures/figure4/data/metamex/stats_mouse_training.tsv.gz` (bundle; `SOURCE.txt` names the MetaMEx commit) | `mouse_training_meta.tsv` |
| Localization | `code/analysis/deeploc_prepare.py`, DeepLoc 2.1 (the paper uses the Accurate model; the Fast model was also run, `results/localization/README.md`), `deeploc_merge.py`; `reviewed_smorfs_ids.py`, `reviewed_uniprot_sl.py` | `orfs.csv`; DeepLoc 2.1; UniProt REST | `results/localization/` |
| Protein FASTA of smORFs not in UniProt (not used in the paper) | `code/analysis/build_novel_smorf_db.py` | `orfs.csv` | `results/novel_smorf_db/` |

## Atlas (`code/atlas/`)

`code/atlas/build/build_atlas_data.py` (cluster; see `code/atlas/build/README.md`) assembles `code/atlas/data/`
from `results/catalog/` (orfs.csv, pan_id_keys.tsv, GTF/FASTA, the cartoons and `profiles.npz` drawn by
`code/analysis/smorf_cartoons.py`), `results/figures/figureS2/data/start_codons.tsv`,
`results/figures/figure2/data/{tau_scores,figure2_tau_clusters,ribo_density}.tsv`, `results/localization/`,
`results/bulk_rnaseq/deseq_*/results.tsv.gz` and the plasma proteomics tables (not yet public), and refuses inputs
older than the catalog. The cartoon PNGs and the Ribo-seq frame tracks (bigWig, a UCSC track hub) are in the
Hugging Face dataset.

## Supporting analyses

`code/analysis/spike_check.py` (checks whether a smORF's unique-read P-sites sit on one position),
`code/analysis/unique5p_*.py` (reads made unique only by their 5' base; realigns with
the workflow's STAR settings), `code/tables/sex_effect_checks.py`, `compare_rerun.py`, `primary_counts_quad.py`.
These run on the cluster against the runs' alignments and import the workflow's own scoring code
(`ORF_WORKFLOW_DIR`).

`code/tables/ribocode_metaplots_diag.py` explains why RiboCode's read-length step (metaplots) passed no read length
in five libraries (STAR Methods, ORF calling). It repeats metaplots' counting and frame test, counting all
alignments, one per read, or reads aligned to a single transcript, inside the RiboCode 1.2.15 container, on
alignments from a rerun of the workflow. Its results for those five and three control libraries are
`results/supplementary_tables/inputs/ribocode_metaplots_diag.tsv`.
