# Subcellular localization of the Comprehensive smORFs

DeepLoc 2.1 on all 27,088 Comprehensive smORFs (`results/catalog/{reviewed,unreviewed}_smorfs.pep`: 1,190 Reviewed
+ 25,898 Unreviewed; 26,633 distinct sequences), with both models; the paper uses the Accurate model only. For the
Reviewed set, UniProt's curated subcellular location is in `reviewed/` (last section). Figure 5 uses UniProt for
entries with annotation score 5/5 and DeepLoc Accurate for the rest, only for proteins of at least 40 aa.

| File | What it is |
|---|---|
| `deeploc_smorfs.csv` | one row per pan_id, both DeepLoc models side by side (columns below) |
| `deeploc/input/` | `seq_map.tsv` (pan_id to seq_id, 27,088 rows), `unique_seqs.fasta` (the 26,633 distinct sequences), `chunks/` (the job inputs) |
| `deeploc/runs/{fast,accurate}/chunk_NNN/` | DeepLoc's raw `results_*.csv` |
| `deeploc/setup/` | reference test and calibration runs (see Checks) |
| `deeploc/deeploc_training_seq_md5.txt` | md5 of the 28,303 sequences DeepLoc was trained on |
| `reviewed/reviewed_smorfs_ids.tsv` | Reviewed pan_id to its exact-match UniProt accession: 1,190 rows (1,063 entries; 124 non-displayed isoform accessions), from `code/analysis/reviewed_smorfs_ids.py` |

`deeploc/` is in the data bundle (part `localization_raw`).

## deeploc_smorfs.csv

| Column | Meaning |
|---|---|
| `seq_id` | `s` + md5 of the protein |
| `below_training_length` | `aa_length` < 40: shorter than every protein in DeepLoc's training set |
| `in_deeploc_training` | the exact sequence is in DeepLoc's training set, so it has seen the curated label |
| `smorf_type` ... `primary_in` | copied from `results/catalog/orfs.csv` |
| `<model>_localizations` | DeepLoc's multi-label call, `\|`-separated. Never empty: if no class passes its threshold, DeepLoc reports the closest one |
| `<model>_signals`, `<model>_membrane_types` | sorting signals behind the call (blank = none); membrane types |
| `<model>_p_<class>` | the 10 location and 4 membrane-type probabilities |
| `models_agree` | `fast` and `accurate` give the same set of locations |

`fast` = ESM1b. `accurate` = ProtT5-XL-UniRef50, which DeepLoc's authors recommend for quality; the paper uses it.

## How it was run

`code/analysis/deeploc_prepare.py` writes the inputs; DeepLoc 2.1 (CPU, torch 2.5.1) predicts each chunk with
each model on the cluster; `code/analysis/deeploc_merge.py` joins them. Sequences are the literal translation, as
in `aa_seq` (non-AUG starts are not changed to Met). Each distinct sequence is predicted once.

## Checks

- Fast reproduces the package's shipped `test.fasta` output exactly.
- Accurate: transformers 4.52 refuses ProtT5's `pytorch_model.bin` on torch 2.5.1 (CVE-2025-32434). The setup step
  checks the official file's sha256, saves its encoder as safetensors, and confirms all 196 tensors are identical.
  Accurate runs load that copy.
- Every chunk has exactly one prediction per input sequence.

## Caveats

- **Most of the set is shorter than anything DeepLoc was trained on.** Its training set (Swiss-Prot, 28,303
  proteins) runs from 40 to 34,350 aa; only 16 proteins are under 50 aa and 4% under 100 aa. 18,177 Unreviewed (70%)
  and 8 Reviewed ORFs, 67% of the set, are under 40 aa.
- **The two models disagree on short peptides.** They share at least one location for 45% of Unreviewed ORFs under
  20 aa, rising to 84% at 100-150 aa (93% for Reviewed). Exact agreement is 27% for Unreviewed and 64% for Reviewed.
  Under 20 aa, Accurate's calls are mostly Mitochondrion (49% of labels), then Extracellular, Nucleus and Cytoplasm
  (17-18% each); Fast's are mostly Cytoplasm (46%), Mitochondrion (28%) or Nucleus (19%). The paper uses no call under 40 aa.
- **Agreement with curated annotation is circular for 229 Reviewed ORFs** (and 1 Unreviewed; `in_deeploc_training`).
- Plastid calls (6 ORFs with Fast, 10 with Accurate) do not apply to mouse.

## reviewed/reviewed_uniprot_sl.csv

UniProtKB subcellular location (release 2026_04) for the 1,190 Reviewed ORFs (1,107 accessions of 1,063 entries;
542 ORFs, with 472 accessions of 449 entries, at annotation score 5/5), from `code/analysis/reviewed_uniprot_sl.py`.
The downloaded release is in `reviewed/uniprot_raw/` (data bundle), and reruns use it; `--refresh` re-downloads.

| Column | Meaning |
|---|---|
| `uniprot_acc` | the accession whose sequence the ORF matches exactly (124 are non-displayed isoforms) |
| `sl_scope` | which statements apply: `entry`, `isoform` (the isoform's own), `inherited` (a non-displayed isoform without its own, which gets the entry's), `none` |
| `uniprot_subcellular_location` | those locations, best evidence in brackets |
| `nucleus`, `secreted`, `mitochondrion`, `endoplasmic_reticulum` | a location is that UniProt term or one under it (Nucleolus counts as nucleus, Mitochondrion matrix as mitochondrion). `endoplasmic_reticulum` also takes Sarcoplasmic reticulum, which UniProt keeps apart (Mrln and Strit1 are SR-only) |
| `<compartment>_evidence` | best evidence: experimental (ECO:0000269), similarity (ECO:0000250, mostly from the human ortholog), curator (ECO:0000305), sequence analysis, unspecified (no ECO tag) |

All 1,190 Reviewed ORFs, any annotation score (Figure 5 uses only the 542 at score 5/5):

| | ORFs | experimental | similarity | other |
|---|---|---|---|---|
| nucleus | 345 | 86 | 184 | 75 |
| secreted | 173 | 43 | 60 | 70 |
| mitochondrion | 189 | 62 | 113 | 14 |
| endoplasmic_reticulum | 75 | 14 | 52 | 9 |

- 128 ORFs have no statement that applies (126 ORFs of 122 entries that have none; 2 isoforms whose entries only
  have statements for other isoforms), 20 of them at score 5/5. A False there means not annotated, not absent.
  `sl_scope`: entry 958, inherited 97 (60 at 5/5), isoform 7, none 128.
- Statements about processed chains (oxytocin, phoenixin, ...) count for the precursor ORF.
- UniProt doesn't put "Chromosome" under Nucleus; only Ska2 (kinetochore) has Chromosome without Nucleus.
