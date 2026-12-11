# Figure S3 statistics

Written by `code/figures/figureS3.py`. Primary Unreviewed smORFs (not sp_identical; Primary in >= 1 tissue), counted once per pan_id across the 9 runs: n = 11,123, AUG start 7,213 (64.8%). UniProt-absent smORFs together, the Reviewed control, ShortStop and ORBLq by ORF type: Figure 1F-H (figure1_statistics.md).

DIAMOND (the pipeline's `diamond_classify.py`): each species' Ensembl 110 cDNA + ncRNA searched with the smORF protein; matched (conserved) = e <= 1e-3 and >= 50% coverage of the smORF protein; untestable = too short for even a perfect match to pass. Calls read from the pan_id's Primary row in the first run. pan_ids called differently in two runs: 3. The ORF there (results/conservation/diamond_start): DIAMOND's best hit as the pipeline picks it, then the hit transcript in the match's frame: nearest in-frame stop upstream of the match, first ATG after it, next in-frame stop after that ATG. Same start = that ATG at the smORF's residue 1 (extrapolated from the match start without gaps) and no stop codon inside the match; identical ORF = same start and the stop at the smORF's stop (extrapolated from the match end). Different start = an ATG ORF there, starting upstream or downstream. No ORF = a stop codon inside the match, or no ATG between the upstream stop and the next stop (counted here, not drawn). Matched smORFs whose start_met.py best hit does not pass (should be 0): 0.

G (non-AUG): same start = the smORF's own start codon (e.g. CTG) at residue 1 in the other species, with no stop between it and the match; identical ORF = same start and the first stop after the match at the smORF's stop; different start = the rest with an ORF across the match; no ORF = a stop codon inside the match.

Divergence from mouse (TimeTree 5 adjusted times, Mya): Rat 13, Human 84, Cow 89, Chicken 319, Zebrafish 435.

## A-G. DIAMOND per species (bars as drawn; green bar-label number = identical ORF)

| Panel | n | Species | Matched (% of n) | Matched with an ORF (bar label) | Identical ORF (% of matched) | Same start, different stop | Different start | No ORF (not drawn) |
|---|---|---|---|---|---|---|---|---|
| Upstream | 4,307 | Rat | 1,280 (29.7%) | 1,073 (24.9%) | 694 (54.2%) | 126 (9.8%) | 253 (19.8%) | 207 (16.2%) |
| Upstream | 4,307 | Human | 690 (16.0%) | 559 (13.0%) | 323 (46.8%) | 85 (12.3%) | 151 (21.9%) | 131 (19.0%) |
| Upstream | 4,307 | Cow | 398 (9.2%) | 326 (7.6%) | 176 (44.2%) | 42 (10.6%) | 108 (27.1%) | 72 (18.1%) |
| Upstream | 4,307 | Chicken | 73 (1.7%) | 57 (1.3%) | 21 (28.8%) | 6 (8.2%) | 30 (41.1%) | 16 (21.9%) |
| Upstream | 4,307 | Zebrafish | 30 (0.7%) | 21 (0.5%) | 4 (13.3%) | 2 (6.7%) | 15 (50.0%) | 9 (30.0%) |
| Upstream | 4,307 | Too short to test | 1,185 (27.5%) | 1,185 (27.5%) |  |  |  |  |
| Internal | 276 | Rat | 93 (33.7%) | 87 (31.5%) | 20 (21.5%) | 38 (40.9%) | 29 (31.2%) | 6 (6.5%) |
| Internal | 276 | Human | 81 (29.3%) | 79 (28.6%) | 20 (24.7%) | 29 (35.8%) | 30 (37.0%) | 2 (2.5%) |
| Internal | 276 | Cow | 66 (23.9%) | 65 (23.6%) | 7 (10.6%) | 24 (36.4%) | 34 (51.5%) | 1 (1.5%) |
| Internal | 276 | Chicken | 46 (16.7%) | 45 (16.3%) | 2 (4.3%) | 19 (41.3%) | 24 (52.2%) | 1 (2.2%) |
| Internal | 276 | Zebrafish | 43 (15.6%) | 41 (14.9%) | 0 (0.0%) | 15 (34.9%) | 26 (60.5%) | 2 (4.7%) |
| Internal | 276 | Too short to test | 60 (21.7%) | 60 (21.7%) |  |  |  |  |
| Isoform | 219 | Rat | 187 (85.4%) | 179 (81.7%) | 12 (6.4%) | 82 (43.9%) | 85 (45.5%) | 8 (4.3%) |
| Isoform | 219 | Human | 182 (83.1%) | 169 (77.2%) | 18 (9.9%) | 63 (34.6%) | 88 (48.4%) | 13 (7.1%) |
| Isoform | 219 | Cow | 173 (79.0%) | 167 (76.3%) | 5 (2.9%) | 74 (42.8%) | 88 (50.9%) | 6 (3.5%) |
| Isoform | 219 | Chicken | 141 (64.4%) | 138 (63.0%) | 2 (1.4%) | 41 (29.1%) | 95 (67.4%) | 3 (2.1%) |
| Isoform | 219 | Zebrafish | 144 (65.8%) | 141 (64.4%) | 1 (0.7%) | 37 (25.7%) | 103 (71.5%) | 3 (2.1%) |
| Isoform | 219 | Too short to test | 0 (0.0%) | 0 (0.0%) |  |  |  |  |
| Downstream | 332 | Rat | 132 (39.8%) | 81 (24.4%) | 21 (15.9%) | 6 (4.5%) | 54 (40.9%) | 51 (38.6%) |
| Downstream | 332 | Human | 57 (17.2%) | 34 (10.2%) | 6 (10.5%) | 4 (7.0%) | 24 (42.1%) | 23 (40.4%) |
| Downstream | 332 | Cow | 38 (11.4%) | 22 (6.6%) | 4 (10.5%) | 3 (7.9%) | 15 (39.5%) | 16 (42.1%) |
| Downstream | 332 | Chicken | 18 (5.4%) | 14 (4.2%) | 1 (5.6%) | 0 (0.0%) | 13 (72.2%) | 4 (22.2%) |
| Downstream | 332 | Zebrafish | 8 (2.4%) | 6 (1.8%) | 0 (0.0%) | 0 (0.0%) | 6 (75.0%) | 2 (25.0%) |
| Downstream | 332 | Too short to test | 66 (19.9%) | 66 (19.9%) |  |  |  |  |
| Non-coding | 1,403 | Rat | 152 (10.8%) | 125 (8.9%) | 31 (20.4%) | 26 (17.1%) | 68 (44.7%) | 27 (17.8%) |
| Non-coding | 1,403 | Human | 91 (6.5%) | 81 (5.8%) | 19 (20.9%) | 15 (16.5%) | 47 (51.6%) | 10 (11.0%) |
| Non-coding | 1,403 | Cow | 75 (5.3%) | 73 (5.2%) | 11 (14.7%) | 16 (21.3%) | 46 (61.3%) | 2 (2.7%) |
| Non-coding | 1,403 | Chicken | 58 (4.1%) | 57 (4.1%) | 6 (10.3%) | 13 (22.4%) | 38 (65.5%) | 1 (1.7%) |
| Non-coding | 1,403 | Zebrafish | 57 (4.1%) | 54 (3.8%) | 7 (12.3%) | 14 (24.6%) | 33 (57.9%) | 3 (5.3%) |
| Non-coding | 1,403 | Too short to test | 435 (31.0%) | 435 (31.0%) |  |  |  |  |
| TrEMBL | 676 | Rat | 655 (96.9%) | 647 (95.7%) | 209 (31.9%) | 236 (36.0%) | 202 (30.8%) | 8 (1.2%) |
| TrEMBL | 676 | Human | 657 (97.2%) | 632 (93.5%) | 207 (31.5%) | 220 (33.5%) | 205 (31.2%) | 25 (3.8%) |
| TrEMBL | 676 | Cow | 626 (92.6%) | 616 (91.1%) | 111 (17.7%) | 255 (40.7%) | 250 (39.9%) | 10 (1.6%) |
| TrEMBL | 676 | Chicken | 525 (77.7%) | 520 (76.9%) | 60 (11.4%) | 149 (28.4%) | 311 (59.2%) | 5 (1.0%) |
| TrEMBL | 676 | Zebrafish | 479 (70.9%) | 472 (69.8%) | 40 (8.4%) | 131 (27.3%) | 301 (62.8%) | 7 (1.5%) |
| TrEMBL | 676 | Too short to test | 0 (0.0%) | 0 (0.0%) |  |  |  |  |
| Non-AUG Unreviewed | 3,910 | Rat | 1,148 (29.4%) | 1,068 (27.3%) | 535 (46.6%) | 153 (13.3%) | 380 (33.1%) | 80 (7.0%) |
| Non-AUG Unreviewed | 3,910 | Human | 650 (16.6%) | 600 (15.3%) | 196 (30.2%) | 78 (12.0%) | 326 (50.2%) | 50 (7.7%) |
| Non-AUG Unreviewed | 3,910 | Cow | 511 (13.1%) | 481 (12.3%) | 126 (24.7%) | 55 (10.8%) | 300 (58.7%) | 30 (5.9%) |
| Non-AUG Unreviewed | 3,910 | Chicken | 252 (6.4%) | 239 (6.1%) | 11 (4.4%) | 28 (11.1%) | 200 (79.4%) | 13 (5.2%) |
| Non-AUG Unreviewed | 3,910 | Zebrafish | 234 (6.0%) | 222 (5.7%) | 5 (2.1%) | 15 (6.4%) | 202 (86.3%) | 12 (5.1%) |
| Non-AUG Unreviewed | 3,910 | Too short to test | 1,078 (27.6%) | 1,078 (27.6%) |  |  |  |  |

More detail: results/conservation/diamond_start/summary.tsv.

## H. ORBL funnel, AUG-start Unreviewed smORFs (bars as drawn)

ORBL_tools v1.0.0 (Deutsch et al., Nature 2026; code/conservation/orbl/README.md). Scores AUG starts only. Lifted to human = every exon end of the mm39 smORF lifted to hg38, one chromosome and strand, same order; exon lengths may change (code/conservation/orbl/lift_hg38.py). Intact ORF in human = ORBL scored it on hg38 (aligned AUG, stop, open frame in human). ORF type with an ORBLq = code/conservation/orbl/make_input.py maps smorf_type onto ORBL's types (uORF, dORF, lncRNA-ORF; uoORF/doORF/iORF only when out of frame with the overlapping CDS); every other type is 'mixed' and gets ORBLv only.

| Step | AUG-start Unreviewed (n = 7,213) |
|---|---|
| All | 7,213 (100.0%) |
| Lifted to human (hg38) | 5,732 (79.5%) |
| Intact ORF in human | 2,239 (31.0%) |
| ORF type with an ORBLq | 1,583 (21.9%) |
