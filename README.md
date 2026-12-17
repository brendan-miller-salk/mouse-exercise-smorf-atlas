# Multi-tissue smORF catalog of exercise responsiveness: code and data

[![Atlas](https://img.shields.io/badge/HF-Mouse%20Exercise%20smORF%20Atlas-yellow?logo=huggingface)](https://huggingface.co/spaces/brmiller/mouse-exercise-smorf-atlas)
[![UCSC](https://img.shields.io/badge/UCSC-Ribo--seq%20track%20hub%20(mm39)-green)](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&hubUrl=https://huggingface.co/datasets/brmiller/mouse-exercise-smorf-atlas/resolve/main/ribo_tracks/hub.txt&position=chr3:100110029-100114327)
[![Data](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25070346-blue)](https://doi.org/10.5281/zenodo.25070346)
[![Workflow](https://img.shields.io/badge/DOI%20(workflow)-10.5281%2Fzenodo.25070375-blue)](https://doi.org/10.5281/zenodo.25070375)

Code and data for Miller and Pai et al., **"A multi-tissue smORF catalog of exercise responsiveness"**, under peer review.

The catalog holds smORFs (up to 150 amino acids) called from nine mouse Ribo-seq datasets: six tissues and three
adipocyte types. Bulk RNA-seq of 24 tissues adds each smORF's tissue specificity and exercise response.

| Set | Rule | Reviewed | Unreviewed | Total |
|---|---|--:|--:|--:|
| Comprehensive | Called by RiboCode, or by PRICE at FDR 0.1, in at least one dataset, with at least 5 in-frame P-sites on sequence of its own (no annotated CDS reads it in the same frame), and the other evidence filters (STAR Methods) | 1,190 | 25,898 | **27,088** |
| Primary | Comprehensive, and passes all three translation scores in at least one dataset, each against that dataset's annotated CDSs: in-frame P-site fraction (PIF) and uniformity ≥ the CDS 5th percentile, drop-off after the stop codon ≥ the CDS mean | 1,057 | 11,123 | **12,180** |

Reviewed: identical to a Swiss-Prot protein. Unreviewed: all others, TrEMBL matches included.

## Get the catalog

- **Browse:** the [Mouse Exercise smORF Atlas](https://huggingface.co/spaces/brmiller/mouse-exercise-smorf-atlas).
- **Download:** GTF, BED12 and FASTA on GRCm39 in [`results/catalog/`](results/catalog/) or the
  [releases](https://github.com/brendan-miller-salk/mouse-exercise-smorf-atlas/releases).
- **Ribo-seq tracks:** the UCSC [track hub](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&hubUrl=https://huggingface.co/datasets/brmiller/mouse-exercise-smorf-atlas/resolve/main/ribo_tracks/hub.txt&position=chr3:100110029-100114327).
- **Scores per dataset:** Table S1 in [`results/supplementary_tables/`](results/supplementary_tables/).
- **How it was processed:** the library list and each Ribo-seq run's configuration in [`config/`](config/).

## Contents

| Folder | What |
|---|---|
| [`code/`](code/) | the scripts behind every figure, table and the atlas |
| [`results/`](results/) | the catalog, each run's summary, bulk RNA-seq results, the figures and Tables S1-S6 |
| [`config/`](config/) | the library list and each Ribo-seq run's configuration |

Each folder's README says more. [PROVENANCE.md](PROVENANCE.md) maps every figure panel and table to its script.

## Reproduce a figure

```bash
git clone https://github.com/brendan-miller-salk/mouse-exercise-smorf-atlas.git && cd mouse-exercise-smorf-atlas
conda env create -f environment.yml && conda activate smorf-atlas
./download_data.sh catalog figure_caches      # run it bare to list every data part
python code/figures/figure2.py
```

## Data

| Dataset | Libraries | Source | Accession |
|---|---|---|---|
| heart | 6 (left ventricle) | van Heesch et al. 2019 | ENA ERP111489 (PRJEB29208) |
| muscle (quadriceps) | 4 | this study | GEO GSE338210 |
| liver | 5 | this study | GEO GSE338210 |
| brain, kidney, lung | 2 each | Wang et al. 2021 | GEO GSE94982 |
| brown, beige, white adipocytes | 2 each (primary cultures) | Martinez et al. 2023 | PRJNA812862 (GEO GSE197909) |
| bulk RNA-seq | 569 (24 tissues) | Maier et al. 2026 | GEO GSE344069 |

## Citation and license

Code: MIT ([LICENSE](LICENSE)). The Zenodo data record (catalog, tables and data bundle): CC BY 4.0. Cite the paper ([CITATION.cff](CITATION.cff)) and the Zenodo data record ([10.5281/zenodo.25070346](https://doi.org/10.5281/zenodo.25070346)).
