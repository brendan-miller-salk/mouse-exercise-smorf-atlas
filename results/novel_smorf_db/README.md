# Protein FASTA of Comprehensive smORFs not in UniProt

Protein sequences of Comprehensive smORFs that are not already in the mouse UniProt reference proteome
(UP000000589, release 2026_03, Swiss-Prot and TrEMBL), for searching mass-spectrometry data. Not used in the paper: its plasma search used UniProt plus translated
Ensembl and StringTie transcripts. Built by
`code/analysis/build_novel_smorf_db.py` from `results/catalog/orfs.csv`.

| File | Records | What is in it |
|---|---:|---|
| `smorfs_no_exact_uniprot_match.fasta` / `.csv` | 24,695 | every Comprehensive smORF whose protein is not exactly a UniProt sequence. Close hits stay in (partial, extended, truncated, near-identical, homologs: 2,200 records); `uniprot=` in the header says which |
| `smorfs_no_uniprot_hit.fasta` / `.csv` | 22,495 | the subset with no UniProt hit of any kind (`blastoff_class` novel; UniProt-absent, any start codon) |

How the counts relate to the catalog: of the 27,088 Comprehensive smORFs, 1,190 are exactly a Swiss-Prot protein
(Reviewed) and 1,203 exactly a TrEMBL protein. The other 24,695 are the first file. These are not the same as the
25,898 Unreviewed smORFs of `results/catalog/`, which include the exact TrEMBL matches.

One record per `pan_id`. Sequences are the literal translation, without the stop codon; near-cognate starts keep
their first residue (no methionine substitution). Identical proteins from different smORFs are kept as separate
records (24,350 and 22,153 distinct sequences).

FASTA header: `>pan_id type=<smorf_type> uniprot=<blastoff_class> len=<aa> loc=<chrom:start-end(strand)>
gene=<host gene> comprehensive_in=<datasets> primary_in=<datasets>`. The `.csv` has the same records with
coordinates, host gene, smORF type, UniProt match class and accession, and the datasets each smORF is found in.
