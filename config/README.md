# Run configurations

This folder holds how each Ribo-seq dataset was run, not the workflow itself. The workflow's code is deposited
separately at Zenodo, at the exact version used (commit 335c92a; [10.5281/zenodo.25070375](https://doi.org/10.5281/zenodo.25070375),
the files open on publication). No figure or table needs it.

| Path | What |
|---|---|
| `config/datasets.tsv` | the 28 sequenced Ribo-seq libraries (27 used): dataset, accession, used or excluded, and why |
| `config/riboseq_runs/<dataset>/config.yaml` | the configuration the dataset was run with |
| `config/riboseq_runs/<dataset>/samples.tsv` | its libraries and FASTQ files |

Each run's outputs are in `results/riboseq_runs/<dataset>/`, the folder of the same name.

## The workflow

One Snakemake workflow processed each of the nine datasets: adapter trimming, rRNA removal, STAR alignment,
P-site calling, ORF calling with PRICE and RiboCode, evidence filters, translation-signature scoring (PIF,
uniformity and drop-off, with thresholds fitted per dataset on its annotated CDS), ORF typing, UniProt and
ShortStop annotation, DIAMOND conservation and Ribo-seq frame tracks. The paper's STAR Methods describe each step.

## Rerunning a dataset

Paths in the configurations are placeholders:

| Placeholder | Set it to |
|---|---|
| `$REFS` | the reference directory built by the deposited workflow's `refs/fetch_references.sh` (GRCm39, Ensembl 110, UniProt, the conservation sets) |
| `$REPO` | this repository's checkout; `novel_gtf` is `results/novel_transcripts/ms_stringtie_novel.gtf` (data bundle part `novel_transcripts`) |
| `$FASTQ` | the folder holding the FASTQs, laid out as the `fastq` column of `config/datasets.tsv` |

Then unzip the workflow deposit and point it at `config/riboseq_runs/<dataset>/config.yaml`. `outdir: results`
writes the run's outputs next to its configuration, not over the deposited `results/riboseq_runs/<dataset>/`.
