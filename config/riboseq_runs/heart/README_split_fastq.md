# ERP111489 mouse Ribo-seq: identifying the six libraries of van Heesch et al. (2019)

"Table S1" in this note is van Heesch et al. (2019)'s Table S1, which lists the libraries' barcodes and read
counts, not a table of this paper.

## Summary

The six mouse left-ventricle Ribo-seq runs in ENA (ERR3367791–ERR3367796) contain only two distinct files, and each file holds six libraries joined end to end. Three libraries in each file match Table S1 by both Illumina barcode and read count. The other three in each file have barcodes that do not appear in Table S1, so they are not the paper's samples. They are kept apart as "unassigned".

## 1. The ENA runs are duplicates

ENA records the files the submitters originally uploaded. Within each site, the three uploads have different names but identical content:

| Runs | Submitted filenames | Submitted MD5 | Bytes |
|---|---|---|---|
| ERR3367791, 92, 93 | `mm_heart_00{1,2,3}_Ri_raw.fastq.gz` | `80afc1c1234dbc7ad9d77f5f9882cfaf` | 11,380,322,612 |
| ERR3367794, 95, 96 | `mm_heart_00{4,5,6}_Ri_raw.fastq.gz` | `2003e2bc45fc06dc1726458f68d6e452` | 11,087,993,769 |

The FASTQs that ENA serves differ only in the `@ERR…` prefix of each read name, which ENA adds. Sequences, qualities and read order are identical. The matching mRNA-seq runs for the same mice are distinct and are not affected.

## 2. Each file is six libraries in sequence

Illumina read names record flowcell and lane (`SN541:311:C7EU1ACXX:<lane>:…`). Scanning each file end to end shows the lane number repeating 2→3→4→5 six times, all on flowcell C7EU1ACXX. Each 2→5 run is one library, and a drop back to lane 2 marks the start of the next. The six blocks add up exactly to the file's read count, and none of them repeats another (the first 1 M reads never reappear).

## 3. Identifying each block

**Barcode.** The ENA FASTQs contain read 1 only. Reads whose fragment is ≤ 11 nt run through the whole adapter and into the index:

```
[footprint][AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC][INDEX 6 nt]
```

Tallying those 6 nt over the first 2 M reads of each block gives one dominant barcode per block (2,300–7,600 supporting reads in the S file; 39–1,280 from 200 k reads in the B file), with no competing barcode.

**Mapping to Table S1.** Table S1 lists indexes as A001, A002, and so on. Reading "A00n" as TruSeq index n gives the expected sequences. For the Singapore samples, CAGATC, GATCAG and GGCTAC were predicted before scanning, and all three were found.

**Read count.** Each matched block is 0.4–1.4% larger than its Table S1 count, always in the same direction. This offset is consistent with Table S1 counting reads after some filtering.

| Table S1 sample | Index | Barcode | Source run, block | Reads in file | Block reads | Table S1 reads | Δ |
|---|---|---|---|---|---|---|---|
| mm_heart_001_B | A001 | ATCACG | ERR3367792, 4 | 169,497,156–223,752,532 | 54,255,377 | 53,511,696 | +1.4% |
| mm_heart_002_B | A002 | CGATGT | ERR3367792, 5 | 223,752,533–288,368,425 | 64,615,893 | 63,696,811 | +1.4% |
| mm_heart_003_B | A003 | TTAGGC | ERR3367792, 6 | 288,368,426–349,526,161 | 61,157,736 | 60,926,576 | +0.4% |
| mm_heart_004_S | A007 | CAGATC | ERR3367796, 4 | 190,552,653–241,584,851 | 51,032,199 | 50,616,313 | +0.8% |
| mm_heart_005_S | A009 | GATCAG | ERR3367796, 5 | 241,584,852–295,691,279 | 54,106,428 | 53,678,289 | +0.8% |
| mm_heart_006_S | A011 | GGCTAC | ERR3367796, 6 | 295,691,280–351,791,306 | 56,100,027 | 55,677,041 | +0.8% |

## 4. Why the other six blocks were excluded

| Source run, block | Reads | Barcode | TruSeq index |
|---|---|---|---|
| ERR3367792, 1 | 63,138,213 | TGACCA | 4 |
| ERR3367792, 2 | 52,267,448 | ACAGTG | 5 |
| ERR3367792, 3 | 54,091,494 | GCCAAT | 6 |
| ERR3367796, 1 | 61,047,132 | ACTTGA | 8 |
| ERR3367796, 2 | 66,871,684 | TAGCTT | 10 |
| ERR3367796, 3 | 62,633,836 | CTTGTA | 12 |

- Their barcodes are not listed in Table S1.
- Every Table S1 sample already has a block that matches on both barcode and size.
- A size match alone is not enough. For example, block 1 (63.1 M) is close to mm_heart_002 (63.7 M), but mm_heart_002's barcode is in block 5.
- Position in the file was not used as a criterion.

These blocks are real mouse Ribo-seq: mouse-specific mtDNA k-mers, a 28–29 nt footprint peak, and about 70% of their most common footprints shared with the paper samples. They were sequenced in the same pools and lanes. Where they came from is unknown. They are not any other sample in ERP111489, which has no other mouse samples. They are not among the six libraries used.

## 5. Other checks

- **Species.** Every block is mouse: 26–47% of reads contain mouse-specific mitochondrial 22-mers, against ≤ 0.34% human and ≤ 0.16% rat.
- **Integrity.** ERR3367792 and ERR3367796 match their ENA `fastq_md5`.

## 6. Caveats and confirmation

- **The label-to-sequence step is inferred.** Reading "A00n" as TruSeq index n is not stated in the paper. It is supported by the three Singapore barcodes being predicted in advance.
- **Per-read barcodes are available.** The originally submitted files keep the Illumina header on every read (e.g. `@SN541:311:C7EU1ACXX:2:2207:1654:2125 1:N:0:TGACCAA`). Demultiplexing those by header would confirm the block boundaries read by read. Its first read matches read 1 of ERR3367792, and its barcode matches block 1.
- **The extra libraries.** The submitters (MDC Berlin; run aliases `ena-RUN-MDC-…`) can confirm what they are; they or the ENA helpdesk can correct the records.

## Files

`split/` contains one gzipped FASTQ per Table S1 sample, cut from the source runs using the read ranges in section 3. Read names keep their ENA form, so every read can be traced to its source run and position. Each file's read count and first read were checked against the expected boundaries, and all matched. MD5s are in `split/md5sums.txt`.

| File | Reads (verified) | First read |
|---|---|---|
| `mm_heart_001_B_Ri.fastq.gz` | 54,255,377 | `@ERR3367792.169497156` |
| `mm_heart_002_B_Ri.fastq.gz` | 64,615,893 | `@ERR3367792.223752533` |
| `mm_heart_003_B_Ri.fastq.gz` | 61,157,736 | `@ERR3367792.288368426` |
| `mm_heart_004_S_Ri.fastq.gz` | 51,032,199 | `@ERR3367796.190552653` |
| `mm_heart_005_S_Ri.fastq.gz` | 54,106,428 | `@ERR3367796.241584852` |
| `mm_heart_006_S_Ri.fastq.gz` | 56,100,027 | `@ERR3367796.295691280` |
