# Figure S6 legend

**Figure S6. RW vs Sed RNA changes in tissue-specific smORFs of every Ribo-seq tissue outside skeletal muscle, related to Figure 4.**

**(A–D)** Volcano plots, as in Figure 4D–I, of tissue-specific smORFs of heart (A; n = 1,732), liver (B; n = 953), kidney (C; n = 1,847) and lung (D; n = 1,083), each tested in that tissue's bulk RNA-seq.

**(E)** Brain-specific smORFs (n = 3,641), tested in cortex, cerebellum and hypothalamus.

**(F)** Adipose-specific smORFs (n = 1,216; Comprehensive in the BAT, beige or WAT adipocyte dataset), tested in brown (BAT), inguinal white (iWAT) and gonadal white (eWAT) adipose tissue.

Tissue-specific smORFs are Unreviewed smORFs Comprehensive in that tissue's Ribo-seq whose RNA is highest in that tissue and at least twofold above the mean of the other six Ribo-seq tissue groups (padj < 0.05; brain and adipose averaged over their regions and depots). Each region and depot has its own DESeq2 model (~ Sex × Group × Time; n = 2–3 per group). The adipose models add skeletal-muscle and lymph-node marker covariates, and the hypothalamus model a choroid-plexus covariate. Adipose Ribo-seq comes from cultured adipocytes, and adipose RNA-seq from whole depots. Exercise effects are bulk RNA-seq counts over each smORF and report transcript abundance, not translation. Grid backgrounds, tissue colors of Figure 1; other encodings as in Figure 4.
