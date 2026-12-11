# Figure S1 statistics

## A, B. Score distributions

Annotated CDS = the run's calibration set (`scoring/cds_calibration.tsv`, >= 100 P-sites); smORFs = the run's Comprehensive smORFs (Primary + Comprehensive only). Thresholds fitted per run: PIF and uniformity at the 5th percentile of CDS, drop-off at the CDS mean; a score passes at >= threshold. Drop-off n/a (not assessable) is left out of the histogram and fails.

| Run | CDS | smORFs | PIF | Uniformity | Drop-off | smORF drop-off n/a |
|---|---|---|---|---|---|---|
| Muscle (Quadriceps) | 12,424 | 5,911 | 0.533 | 0.625 | 0.968 | 1,007 |
| Brain | 12,999 | 8,311 | 0.617 | 0.646 | 0.982 | 710 |

Comprehensive-only smORFs per failure mode (all types):

| Failed | Muscle (Quadriceps) | Brain |
|---|---|---|
| dropoff | 586 | 1,056 |
| pif, uniformity, dropoff | 396 | 872 |
| dropoff n/a | 703 | 442 |
| pif, uniformity | 378 | 625 |
| uniformity | 332 | 412 |
| pif | 246 | 496 |
| pif, dropoff | 105 | 371 |
| uniformity, dropoff | 106 | 194 |
| pif, uniformity, dropoff n/a | 112 | 148 |
| uniformity, dropoff n/a | 109 | 65 |
| pif, dropoff n/a | 83 | 55 |

## C, D. Examples

Types uORF, dORF, lncRNA, intergenic; ATG start; >= 10 aa. Comprehensive only: ppm within the 75%-95% quantiles of the run's Primary candidates; exactly that failure; largest summed relative shortfall below threshold (drop-off n/a: deepest), preferring a type not yet used in the run. Primary partner: same run and type, the 3 with the smallest |log2 length ratio| + |log2 ppm ratio| get tracks; the closest whose track has >= 50% of codons with an in-frame P-site and >= 60% of P-sites in frame wins (figure4/5.py's rule).

| Run | Failure | Role | pan_id | Gene | Type | aa | ppm | PIF | Uniformity | Drop-off | Codon cov. | In frame | Primary in |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Muscle (Quadriceps) | PIF | fail | pan_118010 | Mlec | uORF | 15 | 18.97 | 0.35 | 0.64 | 1.00 | 0.69 | 0.35 | brain,lung,wat |
| Muscle (Quadriceps) | PIF | pass | pan_081892 | Ptpa | uORF | 16 | 18.72 | 0.69 | 0.69 | 1.00 | 0.71 | 0.69 | heart,muscle,kidney,lung |
| Muscle (Quadriceps) | Uniformity | fail | pan_125984 | 2310040G24Rik | lncRNA | 98 | 16.48 | 0.56 | 0.60 | 1.00 | 0.58 | 0.56 |  |
| Muscle (Quadriceps) | Uniformity | pass | pan_125983 | 2310040G24Rik | lncRNA | 90 | 14.23 | 0.69 | 0.77 | 1.00 | 0.56 | 0.68 | muscle |
| Muscle (Quadriceps) | Drop-off | fail | pan_063416 | Tmem204 | uORF | 24 | 9.29 | 0.79 | 0.80 | 0.00 | 0.52 | 0.79 |  |
| Muscle (Quadriceps) | Drop-off | pass | pan_074188 | Yif1a | uORF | 25 | 9.23 | 0.79 | 0.81 | 1.00 | 0.58 | 0.79 | heart,muscle,kidney |
| Muscle (Quadriceps) | Drop-off n/a | fail | pan_163925 | Morf4l2 | uORF | 33 | 19.60 | 0.93 | 0.77 | n/a | 0.41 | 0.93 | heart,liver,bat |
| Muscle (Quadriceps) | Drop-off n/a | pass | pan_123062 | Bpgm | uORF | 33 | 20.69 | 0.86 | 0.88 | 1.00 | 0.68 | 0.86 | heart,liver,muscle,kidney,bat |
| Muscle (Quadriceps) | All three | fail | pan_153593 | Cryab | uORF | 57 | 11.45 | 0.20 | 0.44 | 0.26 | 0.50 | 0.20 |  |
| Muscle (Quadriceps) | All three | pass | pan_066278 | Tnfrsf21 | uORF | 48 | 11.44 | 0.71 | 0.79 | 1.00 | 0.65 | 0.71 | heart,muscle,kidney |
| Brain | PIF | fail | pan_041762 | Mef2c | uORF | 112 | 8.65 | 0.21 | 0.69 | 1.00 | 0.20 | 0.21 |  |
| Brain | PIF | pass | pan_051984 | Slc45a4 | uORF | 88 | 8.23 | 0.79 | 0.82 | 1.00 | 0.38 | 0.79 | muscle,brain,kidney,lung,wat,bat |
| Brain | Uniformity | fail | pan_127355 | Brk1 | dORF | 24 | 8.32 | 0.72 | 0.57 | 1.00 | 0.40 | 0.73 | kidney |
| Brain | Uniformity | pass | pan_094049 | Smim43 | dORF | 25 | 11.15 | 0.81 | 0.85 | 1.00 | 0.65 | 0.81 | brain |
| Brain | Drop-off | fail | pan_003954 |  | intergenic | 15 | 8.51 | 0.89 | 1.00 | 0.00 | 0.38 | 0.89 | heart,muscle,kidney,lung,wat |
| Brain | Drop-off | pass | pan_055204 |  | intergenic | 12 | 10.70 | 0.82 | 0.88 | 1.00 | 0.62 | 0.82 | muscle,brain,kidney,lung |
| Brain | Drop-off n/a | fail | pan_069219 | Gm1976 | lncRNA | 65 | 17.16 | 0.75 | 0.78 | n/a | 0.48 | 0.75 |  |
| Brain | Drop-off n/a | pass | pan_001693 | Pantr1 | lncRNA | 65 | 19.95 | 0.67 | 0.72 | 1.00 | 0.67 | 0.67 | brain,kidney |
| Brain | All three | fail | pan_121361 | Bud31 | uORF | 31 | 11.54 | 0.30 | 0.38 | 0.06 | 0.38 | 0.30 |  |
| Brain | All three | pass | pan_063033 | Tbc1d24 | uORF | 33 | 10.94 | 0.70 | 0.71 | 1.00 | 0.53 | 0.70 | heart,brain,kidney,lung |
