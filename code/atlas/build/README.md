# Building the atlas data

`build_atlas_data.py` writes `code/atlas/data/`, everything the Streamlit app reads, from the catalog and the
derived tables. Run it from the repository root:

```bash
PYTHONNOUSERSITE=1 python code/atlas/build/build_atlas_data.py   # -> code/atlas/data/; --no-cartoons skips the cartoons
cd code/atlas && python ./scripts/smoke_test.py                  # headless: the main page, a facet, an entry page
cd code/atlas && ./scripts/launch_local.sh                       # the app on localhost
```

## Inputs

The build checks every input's `pan_id` set against the catalog and stops on any disagreement.

- `results/catalog/`: the catalog (data bundle part `catalog`).
- `results/figures/figureS2/data/start_codons.tsv`; `results/figures/figure2/data/{tau_scores,figure2_tau_clusters,ribo_density}.tsv`.
- `results/localization/deeploc_smorfs.csv`, `results/localization/reviewed/reviewed_uniprot_sl.csv`.
- `results/bulk_rnaseq/deseq_*/results.tsv.gz` (data bundle part `bulk_rnaseq`).
- The smORF cartoons and per-run P-site profiles from `code/analysis/smorf_cartoons.py` (and
  `smorf_cartoons.py --pan` for the excluded smORFs that hold a plasma peptide). They need the
  runs' alignments; the rendered cartoons are in the
  [Hugging Face dataset](https://huggingface.co/datasets/brmiller/mouse-exercise-smorf-atlas).
- Plasma proteomics: the plasma tables are not yet public. The built `plasma.parquet` ships in
  `code/atlas/data/`, but the build cannot be rerun from this tree until they are
  deposited; the peptides found in smORFs are Table S6.

The UCSC links in the atlas open the Ribo-seq track hub
(`https://huggingface.co/datasets/brmiller/mouse-exercise-smorf-atlas/resolve/main/ribo_tracks/hub.txt`).

## Files written to `code/atlas/data/`

| File | Content |
|---|---|
| `smorfs.csv.gz` | one row per Comprehensive smORF, plus the excluded smORFs that hold a plasma peptide (`set_level` Excluded); per run, whole-ORF and own-sequence Ribo-seq P-sites and RPKM; mean bulk CPM per tissue; `tau` and `tau_cluster` (Figure 2B) |
| `per_tissue_scores.parquet`, `.csv.gz` | per-run scores, long format (`pan_id`, `tissue`, ...); the app reads the parquet, the download is the CSV |
| `expression.parquet` | bulk log2CPM/log2RPKM per tissue and tau, keyed by `expr_key` (`pan_id`, or the Ensembl gene for Reviewed) |
| `deseq.parquet` | DESeq2 main effects and sex × time exercise contrasts per dataset, plus tissue-vs-rest |
| `localization.parquet` | DeepLoc 2.1 Accurate probabilities and UniProt location flags |
| `plasma.parquet` | one row per smORF × plasma peptide inside it (I = L), with its detection evidence (tier, q, PSMs supporting detection) |
| `profiles.parquet` | per-run P-site counts along each smORF ± flank; `profile_norm.tsv` holds each run's CDS P-site total |
| `downloads/` | the catalog as GTF, BED12, protein and nucleotide FASTA (Reviewed + Unreviewed) |
| `BUILD_INFO.json` | counts, input times, the Figure 2 cluster labels in order |
