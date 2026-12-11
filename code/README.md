# Code

Every script runs from the repository root and finds its files through `code/repo_paths.py`: one table of this
repository's folders, plus environment variables for what lives outside it (the genome references, the
ORF-calling workflow, the raw data).

| Folder | What | Runs on |
|---|---|---|
| `code/figures/` | one drawing script per figure (`figure1.py` ... `figureS4.py`; `conservation_data.py` loads the data of Figures 1F-H and S3; Figures S5, S6 and S7 are drawn by `figure2.py`, `figure4.py` and `figure5.py`) and `cell_typography.py` (Cell layout and fonts) | any computer |
| `code/tables/` | `build_supp_tables_standalone.py` (Tables S1-S6; checks the counts the paper states for these tables), the scripts that compute its inputs (`results/supplementary_tables/inputs/`), and supporting analyses | any computer (tables), cluster (supporting analyses) |
| `code/analysis/` | everything between the runs and the figures: combining the nine runs, bulk RNA-seq counting and DESeq2 (`deseq2.yml` is its R environment), tissue specificity, Ribo-seq density, MetaMEx, DeepLoc, the Ribo-seq track caches, the unique-read checks | mostly cluster |
| `code/atlas/` | the Mouse Exercise smORF Atlas: the Streamlit app, its data build (`build/`) and the built data (`data/`) | any computer, or the Hugging Face Space |

Figures with Ribo-seq tracks are drawn in two passes: the figure script writes the smORFs it picked,
`code/analysis/smorf_cartoons.py --save-job` caches their P-site tracks from the runs' alignments, and the script
draws them. The caches are the data bundle's `figure_caches` part, which is why the drawing pass runs without the
alignments. Steps marked "cluster" ran as batch jobs on a compute cluster; the jobs called the scripts named here.

## Running

- **Environments:** `environment.yml` (Python, everything but DESeq2), `code/analysis/deseq2.yml` (DESeq2),
  `code/atlas/requirements.txt` (the atlas app).
- **Data:** one Zenodo record, about 1 GB to download (3.1 GB unpacked), in parts. `./download_data.sh <part>`
  fetches a part and checks it against `results/DATA_MANIFEST.tsv`.
- **Figures:** each script writes `results/figures/<figure>/`, including `_statistics.md` with every number it
  drew. The committed copies are the ones the paper was made from, so a rerun can be diffed against them.
- **Tables S1-S6:** `./download_data.sh catalog bulk_rnaseq`, then
  `PYTHONNOUSERSITE=1 python code/tables/build_supp_tables_standalone.py`.
  It stops if any number stated in the paper no longer reproduces.
- **Fonts:** the figures use Arial, which is not redistributed. Put `Arial*.ttf` in `code/analysis/fonts/`, or
  matplotlib falls back to its default font.
