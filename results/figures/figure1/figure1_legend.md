# Figure 1 legend

**Figure 1. Ribo-seq of six mouse tissues and three adipocyte types defines Comprehensive and Primary smORFs**

**(A)** Workflow. Ribo-seq of six tissues and three primary adipocyte cultures was mapped to Ensembl 110 plus novel transcripts assembled from bulk RNA-seq of 24 tissues. ORFs called by RiboCode or PRICE that pass the evidence filters form the Comprehensive set; those that also pass all three translation-signature scores (PIF, uniformity and drop-off), with thresholds fitted per dataset on annotated CDS, form the Primary set. Unreviewed smORFs were classified with ShortStop **(G)** and tested for conservation with DIAMOND **(F)** and ORBL **(H)**.

**(B)** Principal component analysis (PCA) of Ribo-seq libraries, colored by tissue. The six heart libraries come from two sequencing runs.

**(C)** smORFs per dataset: candidates, Comprehensive (light blue), Primary (mid blue), and Primary with in-frame P-site density above the dataset’s median annotated CDS (dark blue; one-sided negative-binomial test, BH FDR < 0.05). Unique, each smORF counted once across datasets.

**(D)** UpSet plot of the datasets in which each smORF is Primary (the 15 largest of 399 combinations). Numbers above the bars, Primary smORFs in each combination.

**(E)** Primary smORFs by architecture relative to the host transcript (smORF, blue; UTR, thin gray; annotated CDS, thick black).

**(F)** Conservation of UniProt-absent smORFs (AUG start, no Swiss-Prot or TrEMBL match; n = 5,955) and Reviewed smORFs (n = 1,057) in five vertebrates: percentage with a DIAMOND match to a transcript that holds an ORF across the match (UniProt-absent count in parentheses). The “Mouse only” row shows smORFs that were long enough to test but matched in none of the five species. The “Too short” row shows smORFs that are too short for even an identical match to be significant in any species.

**(G)** Physicochemical similarity to known microproteins (ShortStop class) of AUG-start Primary smORFs by match to UniProt: Reviewed, identical to a TrEMBL protein, any other Swiss-Prot or TrEMBL match and UniProt-absent (the smORFs in **F** and **H**); counts in parentheses. Dark orange, SAM-C90 (at least 90 of ShortStop’s 100 SAM-Consensus models agree); dark and mid orange together, SAM-C50 (at least 50 agree); all orange, every SAM. Right, cumulative percentage of each group called SAM, SAM-C50 and SAM-C90. smORFs shorter than 9 aa are not scored. †Reviewed smORFs are represented in ShortStop’s training data.

**(H)** Mammalian ORF constraint (ORBLq > 0.9) of the UniProt-absent smORFs in **(F)** by ORF type (constrained of total in parentheses). ORFs not lifted over to hg38, or without an ORBLq, count as unconstrained (Figure S3H). Right, percentage of each type lifted over to hg38. Dashed line, 10% expected by chance.

**(I)** Two UniProt-absent smORFs: a SAM-C50 uoORF in Vgll3 (top) and a PRISM uORF in Asb2 (bottom). Under each gene name, the ShortStop class (for Vgll3, the SAM tier as in **G**; for Asb2, the fraction of the 100 SAM-Consensus models in agreement) and the ORBLq. Host transcript (upper row) and smORF (lower row, blue) with start (green) and stop (magenta) codons, above pooled Ribo-seq P-sites per dataset (in frame, tissue color; +1 and +2 frames, gray).

Counts are unique smORFs (one ORF structure across datasets) unless stated. smORF, ORF ≤ 150 aa; CDS, coding sequence; PIF, proportion of in-frame P-sites; BH, Benjamini-Hochberg; BAT, brown adipose tissue (bulk RNA-seq) or primary brown adipocytes (Ribo-seq); Beige and WAT, primary beige and white adipocytes (Ribo-seq); eWAT, gonadal white adipose tissue; iWAT, inguinal white adipose tissue; BF, biceps femoris; EDL, extensor digitorum longus; SM, semimembranosus; ST, semitendinosus; TA, tibialis anterior; SAM, Swiss-Prot analog microprotein; PRISM, physicochemically resembling in silico microprotein; ORBLq, ORF relative branch length quantile; uORF, upstream ORF; uoORF, upstream overlapping ORF; iORF, internal ORF; dORF, downstream ORF; lncRNA, long noncoding RNA.

See also Figures S1–S4.
