# Figures

One drawing script per figure. Each writes into `results/figures/<figure>/`: the figure (`.pdf` and `.png` are
committed; the `.tif` the scripts also write is not), `<figure>_statistics.md` (every number it drew) and `data/`
(its derived inputs and Ribo-seq track caches). The legend is `<figure>_legend.md` there (Figures 1-5: the manuscript's text). Figure 5 has a `.png`
only: its PDF with the micrographs is over GitHub's file size limit.

| Figure | Script | Notes |
|---|---|---|
| 1 | `figure1.py` | F-H read `conservation_data.py` (shared with S3) |
| 2, S5 | `figure2.py` | tissue specificity from `code/analysis/tau.py`, cross-tissue Ribo-seq density from `ribo_density.py` |
| 3 | `figure3.py` | reuses Figure 2's clusters |
| 4, S6 | `figure4.py` | MetaMEx from `code/analysis/metamex_meta.py` |
| 5, S7 | `figure5.py` | the 21 constructs and their immunofluorescence results are its `CONSTRUCTS` table; the micrographs were placed in Illustrator, the script draws grey placeholders |
| S1 | `figureS1.py` | what the three translation scores reject |
| S2 | `figureS2.py` | start codons and lengths (`data/start_codons.tsv`, one row per smORF) |
| S3 | `figureS3.py` | conservation (DIAMOND by subtype, ORBL), data from `conservation_data.py` |
| S4 | `figureS4.py` | ShortStop calls by smORF type |

`cell_typography.py` holds the Cell Press layout and fonts.

Run from the repository root in the `environment.yml` environment, e.g.
`PYTHONNOUSERSITE=1 python code/figures/figure4.py`. Figures 1-5, S1 and S2 show Ribo-seq tracks from caches
made on the cluster by `code/analysis/smorf_cartoons.py --save-job` (data bundle part `figure_caches`); without
them the scripts draw placeholders.
