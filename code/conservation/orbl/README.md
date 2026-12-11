# ORBL: conservation of the ORF itself

ORBL_tools v1.0.0 (Jungreis & Kellis; Deutsch et al., Nature 2026, doi:10.1038/s41586-026-10459-x). `$T` is the folder
holding `ORBL_tools/` (set `ORBL_DIR=$T/ORBL_tools` for `run_orbl.sh`), its Python venv `orbl_venv/` and the UCSC chain
`mm39ToHg38.over.chain.gz`. ORBL fetches each ORF's alignment from the Broad's CodAlignView server, one request per
ORF, so runs need internet.

- **ORBLv**: branch-length fraction of species with an intact orthologous ORF (aligned ATG, stop, open frame), 0-1.
- **ORBLq**: ORBLv's quantile among untranslated ORFs of the same biotype and length; 1 - ORBLq ~ p. hg38 only. Cut-off ORBLq > 0.9 (Deutsch et al. 2026; 10% of untranslated ORFs pass by chance).

| Step | Command (project root) | Output |
|---|---|---|
| inputs | `python3 code/conservation/orbl/make_input.py` | `inputs/mm39.in` (15,722 ATG-start smORFs), `inputs/catalog.tsv` (all 27,088, biotype + frameshift) |
| lift | `$T/orbl_venv/bin/python code/conservation/orbl/lift_hg38.py $T/mm39ToHg38.over.chain.gz` | `inputs/hg38.in` (12,286 smORFs; exon lengths may change, as in Deutsch et al. 2026) |
| run | `bash code/conservation/orbl/run_orbl.sh mm39_35_placental results/conservation/orbl/inputs/mm39.in results/conservation/orbl/mm39 --components --extraFields pan_id,smorf_type,biotype`; `bash code/conservation/orbl/run_orbl.sh hg38_120mammals_placental results/conservation/orbl/inputs/hg38.in results/conservation/orbl/hg38 --orblq --components --extraFields pan_id,smorf_type` (8 h each; serial) | `mm39/orbl.tsv` (ORBLv, `mm39_35_placental`), `hg38/orbl.tsv` (ORBLv + ORBLq, `hg38_120mammals_placental`) |
| merge | `python code/conservation/orbl/summarize.py` (needs pandas) | `orbl_scores.tsv` (one row per smORF) + printed summary |

Biotypes: uORF, dORF, lncRNA -> lncRNA-ORF; uoORF, doORF, iORF -> intORF
with the frameshift (+1/+2) against the overlapping Ensembl 110 CDS, both scored when CDS isoforms disagree (max
kept); all other types `mixed` (ORBLv only). Non-ATG starts are not scored (ORBL returns NA). Runs are resumable
(chunks of 500); pilot and full runs 2026-12-08: about 0.6-1.2 s per ORF on mm39, 1.3 s on hg38. `run_orbl.sh` times out a
call after 30 min (a server request once hung 2 h) and skips an ORF ORBL rejects with an AssertionError
(`hg38/skipped.tsv`; pan_056902, 2 nt in hg38), which then counts as not lifted.

Used by Figure S3 H-I (`code/figures/figureS3.py`).
