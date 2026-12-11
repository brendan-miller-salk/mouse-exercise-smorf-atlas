# Mouse Exercise smORF Atlas

**[Open the interactive atlas](https://huggingface.co/spaces/brmiller/mouse-exercise-smorf-atlas)**

Small open reading frames (smORFs, ≤ 150 aa) called from mouse ribosome profiling in
nine runs: heart, liver, skeletal muscle, brain, kidney, lung, and cultured beige, white and brown
adipocytes. Each smORF has one page with its translation evidence per run, an
interactive Ribo-seq P-site profile, a gene cartoon, bulk RNA-seq expression across 24
tissues (sex, exercise and time of day), localization, homology and sequence.

Search any gene, `pan_id`, UniProt accession or peptide; stack filters in the sidebar;
export the result as `.csv` or `.fasta`. Links open the UCSC Genome Browser on mm39
with the per-run frame tracks.

## What is in a row

- **Reviewed**: identical to a Swiss-Prot entry (an annotated CDS ≤ 150 aa).
  **Unreviewed**: everything else, TrEMBL matches included.
- **Comprehensive**: called by RiboCode, or PRICE at BH FDR ≤ 0.1, in a run, and passes that run's evidence
  filters (in-frame P-sites on sequence of its own, an RPKM floor for Unreviewed smORFs; see the Methods).
  **Primary**: also passes the PIF, uniformity and drop-off thresholds fitted on that
  run's annotated CDSs. **Above CDS median**: in-frame unique P-site density
  significantly above the run's median CDS (BH FDR < 0.05).
- Per-run scores (`ppm`, PIF, uniformity, drop-off) are fitted or scaled within each run
  and are shown per run on the entry page, not compared across runs.
- **Ribo-seq per tissue**, in all nine runs whether or not a run called the smORF: P-sites
  on the whole ORF (every read, libraries pooled) and their density (P-sites per kb per million
  annotated-CDS P-sites), which compare across runs; and the own-sequence values of
  Figure 2 (in-frame unique-read P-sites on sequence no annotated CDS reads in that frame;
  Reviewed smORFs and exact TrEMBL matches have no own sequence: Figure 2 counts them as 0,
  the atlas shows their whole-ORF values).
- **Bulk RNA-seq**: mean CPM in each tissue, tau over 14 tissues, the tissue with the
  highest expression, and the Figure 2 cluster (k-means of the tau > 0.9 rows). Reviewed
  smORFs use their gene's values.
- **Plasma proteomics**: peptides absent from UniProt found in mouse plasma (Seer nanoparticles,
  DIA mass spectrometry, same exercise design), shown where one lies inside the smORF (I = L).
  Detection only; no plasma abundance is shown. 24 smORFs
  excluded in every run (too little Ribo-seq signal on their own sequence, mostly pseudogene
  ORFs) are kept only because they hold such a peptide. They are not counted and not in the
  downloads; the table shows them under a plasma filter or a search.
- `pan_id` identifies one exact exon chain across runs. It stays the same when the catalog
  is rebuilt from the same candidate ORFs (new filters, new scores); a rebuild with different
  candidates renumbers it. `structure_key` (chromosome, strand, exon chain) never changes.

## Data

GRCm39 / GENCODE vM33 (Ensembl 110). smORFs called from the Ribo-seq with RiboCode and
PRICE; bulk RNA-seq counted with featureCounts on GENCODE vM33 plus the Unreviewed smORFs and
tested with DESeq2. DeepLoc 2.1 (Accurate, ≥ 40 aa) and UniProt subcellular location
(Reviewed, annotation score 5/5). Downloads under the table: the full table, smORF GTF,
protein and nucleotide FASTA, per-run scores.

The frame tracks and cartoons are hosted in the dataset
[brmiller/mouse-exercise-smorf-atlas](https://huggingface.co/datasets/brmiller/mouse-exercise-smorf-atlas).

## Run locally

```bash
pip install -r requirements.txt
streamlit run app.py          # http://localhost:8501
```

Data files in `data/` are built by `build/build_atlas_data.py` (see `build/README.md`).

## Citation

Manuscript in revision; citation to follow.
