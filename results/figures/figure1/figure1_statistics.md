# Figure 1 statistics

Written by `code/figures/figure1.py` on 2026-12-10 from `results/catalog/` and each run's `results/`. smORF = <= 150 aa. Unique = one ORF structure (pan_id) across tissues. Counts are smORFs unless stated.

## A. Pipeline

- Bulk RNA-seq for the de novo transcriptome: 24 tissues, 569 libraries (sex x time of day x exercise): Cortex, Cerebellum, Hypothalamus, Pituitary, Adrenal, Heart, Lung, Liver, Kidney, BAT, eWAT, iWAT, BF, Diaphragm, EDL, Gastrocnemius, Quadriceps, SM, ST, Soleus, TA, EDL tendon, Gastrocnemius tendon, TA tendon.
- Ribo-seq: 27 libraries: Heart 6, Muscle 4, Liver 5, Brain 2, Kidney 2, Lung 2, BAT 2, Beige 2, WAT 2.
- ORF assembly: Ensembl 110 + novel transcripts, gffcompare classes u, i, j, k, o, m, n.
- Evidence filters (exclusion rules E1-E6, STAR Methods): (1) >= 5 in-frame P-sites in the ORF's own sequence, i.e. nt no annotated CDS reads in the ORF's frame (`unshared_min_inframe_psites`; sequence a CDS covers only in another frame counts as own); (2) psORFs: >= 5 of them from uniquely mapped reads, on >= 3 distinct codons; (3) Trunc-Iso excluded; (4) no own sequence excluded unless the protein is identical to a Swiss-Prot or TrEMBL entry; (5) chrM excluded; (6) Unreviewed smORFs not identical to a TrEMBL entry need pooled RPKM > 5 from uniquely mapped reads outside annotated CDS widened by fitted flanks (`min_unique_rpkm`). Every distinct ORF structure is its own row (start variants kept).
- Comprehensive smORFs (unique): 27,088.
- Primary smORFs (unique): 12,180 (45.0% of Comprehensive).
- At most 100 aa (Results): Comprehensive 24,944 of 27,088 (92.1%); Primary 10,822 of 12,180 (88.9%).

Translation-signature thresholds, fitted per run on annotated CDS (PIF and uniformity: 5th percentile; drop-off: CDS mean):

| Tissue | CDS used | PIF | Uniformity | Drop-off |
|---|---|---|---|---|
| Heart | 11,636 | 0.780 | 0.809 | 0.992 |
| Muscle | 12,424 | 0.533 | 0.625 | 0.968 |
| Liver | 10,355 | 0.530 | 0.565 | 0.962 |
| Brain | 12,999 | 0.617 | 0.646 | 0.982 |
| Kidney | 12,862 | 0.629 | 0.655 | 0.968 |
| Lung | 13,715 | 0.561 | 0.608 | 0.977 |
| BAT | 11,670 | 0.501 | 0.539 | 0.984 |
| Beige | 9,193 | 0.640 | 0.667 | 0.962 |
| WAT | 11,794 | 0.590 | 0.632 | 0.985 |

- Reviewed (protein exactly a Swiss-Prot sequence): 1,057 (8.7% of Primary).
- Unreviewed: 11,123 (91.3%): non-identical Swiss-Prot hit 856, TrEMBL hit 882 (of which 678 are exact TrEMBL sequences, the TrEMBL row in E), no UniProt match 9,385.

ShortStop, Unreviewed Primary smORFs (n = 11,123):

| Class | n | % of Unreviewed |
|---|---|---|
| SAMs (intracellular + secreted) | 933 | 8.4% |
|   intracellular | 859 | 7.7% |
|   secreted | 74 | 0.7% |
| PRISMs | 4,732 | 42.5% |
| Unscored (non-AUG / length) | 5,458 | 49.1% |
|   non-AUG start | 3,910 | 35.2% |
|   shorter than 9 aa | 1,548 | 13.9% |

DIAMOND: Unreviewed Primary smORFs called conserved in each species (a smORF can count in several), out of 11,123; the figure shows human:

| Species | n | % of Unreviewed |
|---|---|---|
| rat | 3,647 | 32.8% |
| human | 2,408 | 21.6% |
| cow | 1,887 | 17.0% |
| chicken | 1,113 | 10.0% |
| zebrafish | 995 | 8.9% |

## B. Ribo-seq PCA

featureCounts, 22,178 canonical genes counted in all 27 libraries; log2(CPM + 1), 2,000 most variable genes, centred per gene. PC1 43.2%, PC2 17.5%, PC3 15.1% of variance. Heart's 6 libraries are chunks of 2 sequencing runs, so they cluster tightly by construction.

| Library | Tissue | PC1 | PC2 |
|---|---|---|---|
| mm_heart_001_B_Ri | heart | -70.5 | -52.0 |
| mm_heart_002_B_Ri | heart | -71.0 | -51.9 |
| mm_heart_003_B_Ri | heart | -72.2 | -52.1 |
| mm_heart_004_S_Ri | heart | -63.2 | -50.4 |
| mm_heart_005_S_Ri | heart | -66.9 | -49.8 |
| mm_heart_006_S_Ri | heart | -44.1 | -57.8 |
| 479-33 | liver | 152.4 | -33.5 |
| 479-35 | liver | 154.8 | -36.0 |
| 479-43 | liver | 152.0 | -36.2 |
| 479-45 | liver | 150.4 | -33.1 |
| 479-47 | liver | 139.8 | -27.2 |
| Riboseq_F_Qua_05 | muscle | -85.1 | -37.0 |
| Riboseq_F_Qua_06 | muscle | -85.2 | -35.5 |
| Riboseq_F_Qua_07 | muscle | -83.2 | -38.0 |
| Riboseq_F_Qua_08 | muscle | -83.5 | -35.7 |
| brain_ribo_1 | brain | 3.3 | 17.9 |
| brain_ribo_2 | brain | 7.4 | 21.1 |
| kidney_ribo_1 | kidney | 43.5 | 21.7 |
| kidney_ribo_2 | kidney | 42.6 | 22.7 |
| lung_ribo_1 | lung | 0.6 | 31.2 |
| lung_ribo_2 | lung | -5.5 | 28.1 |
| beige_RPF1 | beige | -21.3 | 88.0 |
| beige_RPF2 | beige | -23.2 | 89.7 |
| WAT_RPF1 | wat | -24.8 | 84.4 |
| WAT_RPF2 | wat | -11.9 | 77.1 |
| BAT_RPF1 | bat | -27.3 | 73.0 |
| BAT_RPF2 | bat | -7.9 | 71.4 |

## C. smORFs per dataset

| Tissue | Candidate | Comprehensive | Primary | > CDS median |
|---|---|---|---|---|
| Heart | 26,858 | 8,238 | 3,049 | 1,037 |
| Muscle | 20,043 | 5,911 | 2,755 | 1,143 |
| Liver | 13,914 | 3,115 | 1,367 | 537 |
| Brain | 24,951 | 8,311 | 3,575 | 851 |
| Kidney | 27,528 | 9,546 | 3,464 | 955 |
| Lung | 23,638 | 6,705 | 2,955 | 969 |
| BAT | 16,344 | 3,819 | 1,973 | 619 |
| Beige | 4,142 | 1,389 | 795 | 322 |
| WAT | 14,203 | 3,430 | 1,800 | 568 |
| Unique | 74,922 | 27,088 | 12,180 | 3,527 |

Comprehensive = caller-supported and passes the evidence filters (includes Primary); Primary = Comprehensive that passes all three scores. Candidate = every catalogue smORF. > CDS median = Primary smORFs whose in-frame ribosome density (uniquely mapped reads, codons between start and stop; for Unreviewed smORFs overlapping an annotated CDS, only codons no CDS touches) is significantly above the tissue's median annotated CDS (one-sided negative-binomial test, BH FDR < 0.05; flag `above_cds_median` in orfs.csv). Unique: in at least one tissue.

| Tissue | CDS median density | CDS used |
|---|---|---|
| Heart | 0.03283 | 11,636 |
| Muscle | 0.02873 | 12,424 |
| Liver | 0.02311 | 10,355 |
| Brain | 0.04903 | 12,999 |
| Kidney | 0.03991 | 12,862 |
| Lung | 0.03957 | 13,715 |
| BAT | 0.04688 | 11,670 |
| Beige | 0.04556 | 9,193 |
| WAT | 0.03916 | 11,794 |

CDS median density: in-frame unique P-sites per body codon per million in-frame unique P-sites in annotated CDS (complete CDS, one per gene, >= 100 P-sites).

## D. Primary smORFs shared across tissues (UpSet)

399 distinct tissue sets. Top 15 shown; the other 384 sets hold 2,748 smORFs.

| Rank | Primary in | n | % of Primary |
|---|---|---|---|
| 1 | Brain | 1,938 | 15.9% |
| 2 | Kidney | 1,651 | 13.6% |
| 3 | Muscle | 1,230 | 10.1% |
| 4 | Heart | 1,155 | 9.5% |
| 5 | Lung | 1,078 | 8.9% |
| 6 | BAT | 529 | 4.3% |
| 7 | WAT | 474 | 3.9% |
| 8 | Liver | 410 | 3.4% |
| 9 | Beige | 202 | 1.7% |
| 10 | Heart, Muscle | 159 | 1.3% |
| 11 | Kidney, Lung | 140 | 1.1% |
| 12 | Brain, Lung | 133 | 1.1% |
| 13 | Brain, Kidney | 127 | 1.0% |
| 14 | Heart, Muscle, Liver, Brain, Kidney, Lung, BAT, WAT | 110 | 0.9% |
| 15 | Heart, Muscle, Liver, Brain, Kidney, Lung, BAT, Beige, WAT | 96 | 0.8% |

- Tissue-specific (one tissue only): 8,667; Primary in all 9: 96.

## E. Primary smORFs by architecture (`general_smorf_type`)

| Architecture | n | % of Primary | smorf_type |
|---|---|---|---|
| Upstream | 6,972 | 57.2% | uORF 5,835, uoORF 585, uaORF 460, uaoORF 91, udORF 1 |
| Internal | 386 | 3.2% | riORF 240, iORF 146 |
| Isoform | 433 | 3.6% | N-Iso 209, C-Iso 191, NC-Iso 29, Ins-Iso 4 |
| Downstream | 546 | 4.5% | dORF 458, daoORF 54, daORF 33, doORF 1 |
| Non-coding | 2,108 | 17.3% | lncRNA 1,164, intergenic 421, aORF 218, UA 147, psORF 110, eORF 46, not_annotated_scaffold 2 |
| Reviewed | 1,057 | 8.7% | annotated_CDS 1,057 |
| TrEMBL | 678 | 5.6% | TrEMBL 678 |
| Total | 12,180 | 100.0% |  |


## F. DIAMOND, UniProt-absent smORFs (AUG start, Primary, no Swiss-Prot or TrEMBL match: blastoff class 'novel') vs Reviewed (bars as drawn)

Data: code/figures/conservation_data.py (one row per pan_id, its Primary row in the first run). Matched = DIAMOND call conserved (e <= 1e-3, >= 50% coverage of the smORF protein) against the species' Ensembl 110 cDNA + ncRNA, with an ORF across the match (results/conservation/diamond_start: no stop inside the match, an ATG before the next stop). Mouse only = testable in >= 1 species and matched with an ORF in none. Too short = too short in all five species for even a perfect match to pass. Bars one colour (ShortStop is G); the per-class columns below are not drawn. Identical / same start / different start: Figure S3.

| Row | UniProt-absent, all (n = 5,955) | SAM (n = 267): % of n / rate in class | PRISM (n = 4,148): % of n / rate in class | < 9 aa (n = 1,540): % of n / rate in class | Reviewed (n = 1,057) |
|---|---|---|---|---|---|
| Mouse only | 48.4% | 2.7% / 60.7% | 44.3% / 63.5% | 1.4% / 5.6% | 0.1% |
| Rat | 19.6% | 1.2% / 25.8% | 18.4% / 26.4% | 0.0% / 0.0% | 96.4% |
| Human | 9.9% | 0.9% / 20.2% | 9.0% / 12.9% | 0.0% / 0.0% | 97.8% |
| Cow | 5.7% | 0.6% / 14.2% | 5.1% / 7.3% | 0.0% / 0.0% | 95.7% |
| Chicken | 1.0% | 0.1% / 2.6% | 0.8% / 1.2% | 0.0% / 0.0% | 85.9% |
| Zebrafish | 0.3% | 0.0% / 0.0% | 0.3% / 0.4% | 0.0% / 0.0% | 85.9% |
| Too short | 28.9% | 0.3% / 5.6% | 4.2% / 6.1% | 24.4% / 94.4% | 0.0% |

Long enough to test in at least one species: 4,235 of 5,955; matched in human 590 (13.9% of the testable; Discussion).

Reviewed by ShortStop class (in ShortStop's training data; dagger in G): SAM 1,009, PRISM 48, < 9 aa 0 of 1,057; matched per row by class: Mouse only SAM 0, PRISM 1, < 9 aa 0; Rat SAM 973, PRISM 46, < 9 aa 0; Human SAM 990, PRISM 44, < 9 aa 0; Cow SAM 967, PRISM 45, < 9 aa 0; Chicken SAM 872, PRISM 36, < 9 aa 0; Zebrafish SAM 877, PRISM 31, < 9 aa 0; Too short SAM 0, PRISM 0, < 9 aa 0.

Human, rate per class (legend of F): SAM 20.2% (n = 267), PRISM 12.9% (n = 4148); PRISM at the SAMs' length distribution 15.6% (PRISM rate per aa-length bin 8-15, 16-25, 26-40, 41-60, 61-150, weighted by the SAMs' share of each bin). Median length SAM 51 aa, PRISM 22 aa.

| Length (aa) | SAM n | SAM in human | PRISM n | PRISM in human |
|---|---|---|---|---|
| (8, 15] | 52 | 0.0% | 1195 | 0.8% |
| (15, 25] | 33 | 18.2% | 1169 | 11.6% |
| (25, 40] | 31 | 32.3% | 993 | 22.8% |
| (40, 60] | 40 | 30.0% | 515 | 21.4% |
| (60, 150] | 111 | 23.4% | 276 | 19.6% |

### SAM share by evolutionary distance (Results text; not drawn)

SAM + PRISM UniProt-absent smORFs testable in >= 1 species (n = 4,149). Depth = farthest species matched with an ORF (0 = mouse only; 1 rat, 2 human, 3 cow, 4 chicken, 5 zebrafish). Outcome = SAM (intracellular or secreted) vs PRISM.

| Species | Matched (SAM + PRISM) | SAM | SAM share |
|---|---|---|---|
| Rat | 1,166 | 69 | 5.9% |
| Human | 590 | 54 | 9.2% |
| Cow | 342 | 38 | 11.1% |
| Chicken | 57 | 7 | 12.3% |
| Zebrafish | 15 | 0 | 0.0% |

| Depth | n | SAM | SAM share |
|---|---|---|---|
| 0 (mouse only) | 2,798 | 162 | 5.8% |
| 1 (Rat) | 691 | 30 | 4.3% |
| 2 (Human) | 302 | 21 | 7.0% |
| 3 (Cow) | 298 | 32 | 10.7% |
| 4 (Chicken) | 45 | 7 | 15.6% |
| 5 (Zebrafish) | 15 | 0 | 0.0% |

- Cochran-Armitage trend test (depth scores 0-5, two-sided): z = 3.06, p = 0.0022.
- Logistic regression, SAM ~ depth: OR 1.19 per step (95% CI 1.06-1.33), Wald p = 0.0024.
- Adjusted for length, SAM ~ depth + log(aa length): depth OR 1.01 (95% CI 0.90-1.13), p = 0.87; log length OR 4.42, p = 2.7e-40.
- Logistic fit by maximum likelihood (scipy BFGS), Wald SEs from the observed information.

## G. ShortStop class by UniProt match, AUG-start Primary smORFs (bars as drawn)

One row per pan_id (conservation_data.py). Reviewed = sp_identical (in ShortStop's training data; dagger). TrEMBL identical = blastoff tr_identical. Other UniProt match = every other blastoff class (Swiss-Prot or TrEMBL partial, homolog, extended, truncated, internal, insertion, deletion, near-identical). UniProt-absent = F's set. SAM = sam_intracellular + sam_secreted; PRISM = prisms; < 9 aa = not_scored_length. Bar = 100% of the group; SAM shaded by tier (dark SAM-C90, mid SAM-C50 only, light SAM below 50 models). Right columns: cumulative % SAM, SAM-C50, SAM-C90. Tiers are nested: SAM-C50 = SAM call and >= 50 of the 100 SAM-Consensus models (orfs.csv shortstop_sam_consensus_percentage); SAM-C90 = >= 90. PRISM calls with >= 50 models stay PRISM.

| Group | n | SAM | SAM-C50 | SAM-C90 | SAM-C50 of SAM | SAM-C90 of SAM |
|---|---|---|---|---|---|---|
| Reviewed† | 1,057 | 1,009 (95.5%) | 1,005 (95.1%) | 978 (92.5%) | 99.6% | 96.9% |
| TrEMBL identical | 676 | 459 (67.9%) | 440 (65.1%) | 403 (59.6%) | 95.9% | 87.8% |
| Other UniProt match | 582 | 207 (35.6%) | 195 (33.5%) | 171 (29.4%) | 94.2% | 82.6% |
| UniProt-absent | 5,955 | 267 (4.5%) | 187 (3.1%) | 92 (1.5%) | 70.0% | 34.5% |

PRISM calls with >= 50 models (not drawn as SAM): Reviewed† 18; TrEMBL identical 34; Other UniProt match 16; UniProt-absent 26.

| Group | n | SAM | PRISM | < 9 aa |
|---|---|---|---|---|
| Reviewed† | 1,057 | 1,009 (95.5%) | 48 (4.5%) | 0 (0.0%) |
| TrEMBL identical | 676 | 459 (67.9%) | 217 (32.1%) | 0 (0.0%) |
| Other UniProt match | 582 | 207 (35.6%) | 367 (63.1%) | 8 (1.4%) |
| UniProt-absent | 5,955 | 267 (4.5%) | 4,148 (69.7%) | 1,540 (25.9%) |

Other UniProt match by blastoff class (n, SAM, PRISM, < 9 aa): sp_C_extended 2, 2, 0, 0; sp_C_truncated 8, 0, 7, 1; sp_N_extended 18, 16, 2, 0; sp_N_truncated 8, 5, 3, 0; sp_deletion 1, 1, 0, 0; sp_homolog 82, 34, 48, 0; sp_insertion 3, 3, 0, 0; sp_internal 37, 4, 28, 5; sp_near_identical 7, 7, 0, 0; sp_partial 306, 104, 202, 0; tr_C_extended 15, 8, 7, 0; tr_C_truncated 7, 2, 5, 0; tr_NC_extended 1, 1, 0, 0; tr_N_extended 8, 5, 3, 0; tr_N_truncated 1, 1, 0, 0; tr_homolog 11, 2, 9, 0; tr_insertion 1, 0, 1, 0; tr_internal 11, 1, 8, 2; tr_near_identical 2, 1, 1, 0; tr_partial 53, 10, 43, 0.

## H. ORBLq > 0.9 by ORF type, % of the UniProt-absent smORFs of the type (bars as drawn)

ORBL_tools v1.0.0 (Deutsch et al., Nature 2026; results/conservation/orbl/). ORBLq = quantile of the ORF's relative branch length on the 116 placental mammals of hg38_120mammals among untranslated human ORFs of the same type and length; > 0.9 is reached by 10% of them by chance (dashed line). smORFs not lifted to hg38, not an intact ORF there, or with no ORBLq count as not constrained. Type = mm39 ORBL type (uoORF and iORF only when out of frame with the CDS). The funnel to an ORBLq: Figure S3H.

H counts F's UniProt-absent smORFs. Bars one colour; the per-class columns are not drawn.

| Type | AUG-start smORFs | Lifted to hg38 (right column) | ORBLq > 0.9 | SAM: % of type / rate in class | PRISM: % of type / rate in class | < 9 aa: % of type / rate in class |
|---|---|---|---|---|---|---|
| uORF | 3,468 | 3,016 (87.0%) | 31.1% | 1.1% / 33.9% | 19.5% / 29.7% | 10.5% / 33.6% |
| uoORF | 324 | 281 (86.7%) | 26.9% | 1.9% / 28.6% | 23.5% / 25.9% | 1.5% / 50.0% |
| iORF | 17 | 15 (88.2%) | 17.6% | 0.0% / n/a | 17.6% / 17.6% | 0.0% / n/a |
| dORF | 260 | 203 (78.1%) | 5.0% | 0.4% / 6.2% | 3.5% / 4.9% | 1.2% / 4.8% |
| lncRNA ORF | 740 | 372 (50.3%) | 3.5% | 0.0% / 0.0% | 2.6% / 3.3% | 0.9% / 7.4% |

All five types, ORBLq > 0.9 per class (not drawn): SAM 45 of 225 (20.0%), PRISM 784 of 3,339 (23.5%), < 9 aa 378 of 1,245 (30.4%).

## I. Example smORFs

Tracks: P-sites per nt per million P-sites in annotated CDS, pooled per tissue; each panel's scale is the 95th percentile of the smORF's non-zero nt (taller bars clipped). 'not in catalogue' = no caller found this ORF structure in that tissue; drop-off n/a = too few reads around the stop to measure.

### Vgll3 uoORF, 72 aa (muscle, beige, BAT)

- pan_060576; chr16:65,612,304-65,612,522 (+); general type Upstream; UniProt novel; host transcript ENSMUST00000168064.3.
- Primary in: muscle,beige,bat. Panel scale: 0.4.
- Under the name: SAM-C50; ORBLq 0.96 (drawn; SAM tier as in G, or for a PRISM the share of the 100 SAM-Consensus models agreeing; SAM-Consensus 52 of 100). Human: identical (DIAMOND match with an ORF, level as in Figure S3; not drawn).

| Tissue | Set | ppm | PIF | Uniformity | Drop-off | Unique RPKM |
|---|---|---|---|---|---|---|
| Heart | not in catalogue |  |  |  |  |  |
| Muscle | primary | 1.56 | 0.892 | 0.769 | 1.000 | 9.2 |
| Liver | not in catalogue |  |  |  |  |  |
| Brain | not in catalogue |  |  |  |  |  |
| Kidney | excluded | 0.15 | 0.900 | 0.833 | n/a | 1.1 |
| Lung | excluded | 0.28 | 0.958 | 0.889 | n/a | 2.1 |
| BAT | primary | 6.33 | 0.552 | 0.718 | 1.000 | 29.7 |
| Beige | primary | 28.83 | 0.752 | 0.862 | 1.000 | 34.1 |
| WAT | comprehensive | 4.26 | 0.540 | 0.568 | 1.000 | 23.4 |

### Asb2 uORF, 38 aa (heart, muscle)

- pan_036064; chr12:103,322,009-103,322,125 (-); general type Upstream; UniProt novel; host transcript ENSMUST00000021617.14.
- Primary in: heart,muscle. Panel scale: 0.75.
- Under the name: PRISM 1.00; ORBLq 0.98 (drawn; SAM tier as in G, or for a PRISM the share of the 100 SAM-Consensus models agreeing; SAM-Consensus 0 of 100). Human: identical (DIAMOND match with an ORF, level as in Figure S3; not drawn).

| Tissue | Set | ppm | PIF | Uniformity | Drop-off | Unique RPKM |
|---|---|---|---|---|---|---|
| Heart | primary | 42.97 | 0.920 | 0.914 | 0.998 | 319.8 |
| Muscle | primary | 13.12 | 0.762 | 0.944 | 0.996 | 84.6 |
| Liver | not in catalogue |  |  |  |  |  |
| Brain | not in catalogue |  |  |  |  |  |
| Kidney | not in catalogue |  |  |  |  |  |
| Lung | not in catalogue |  |  |  |  |  |
| BAT | not in catalogue |  |  |  |  |  |
| Beige | not in catalogue |  |  |  |  |  |
| WAT | not in catalogue |  |  |  |  |  |

