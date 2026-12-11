#!/usr/bin/env bash
# Novel transcripts: how ms_stringtie_novel.gtf was assembled from the bulk RNA-seq (24 tissues, 569 libraries).
#
# The ORF-calling runs read this GTF (deposited as results/novel_transcripts/ms_stringtie_novel.gtf). The assembly
# was made in 2023 with one cluster job per step; this script runs the same commands with the same settings, one
# library after another. The alignment settings are copied from the @PG line of the deposited BAMs; the StringTie
# settings from the command line each per-library GTF and the merged GTF record in their headers.
#
# Libraries: 569 of the 571 sequenced. Adrenal_F_RW_ZT4_S2 and BF_M_Sed_ZT4_S33 have no usable reads (broken
# FASTQs) and were neither assembled nor counted.
#
#   1  STAR index      GRCm39 primary assembly + GENCODE vM33, --sjdbOverhang 99
#   2  STAR            align each library (paired end, reverse stranded)
#   3  StringTie       assemble each library, guided by GENCODE vM33
#   4  StringTie       merge the per-library assemblies into ms_stringtie.gtf
#   5  novel subset    keep the transcripts the merge did not match to a GENCODE transcript (MSTRG.*)
#   6  gffcompare      class codes against Ensembl 110 (the ORF-calling workflow repeats this and picks the classes)
#
# Tools: STAR 2.7.6a, StringTie 2.1.6, gffcompare 0.12.6.
#
# usage: bash novel_transcripts.sh LIBRARIES.txt FASTQ_DIR GENOME.fa GENCODE_vM33.gtf ENSEMBL_110.gtf OUT_DIR [THREADS]
#   LIBRARIES.txt  one library name per line; reads are FASTQ_DIR/<name>_R1_001.fastq.gz and <name>_R2_001.fastq.gz
#   GENOME.fa      GRCm39 primary assembly with chr-style names (GENCODE GRCm39.primary_assembly.genome.fa)
#   ENSEMBL_110.gtf  Ensembl 110 with chr-style names, for step 6 only
set -euo pipefail

[[ $# -ge 6 ]] || { awk 'NR > 1 && /^#/ { print; next } NR > 1 { exit }' "$0"; exit 1; }
LIBS=$1; FASTQ=$2; GENOME=$3; GENCODE=$4; ENSEMBL=$5; OUT=$6; THREADS=${7:-8}
mkdir -p "$OUT"/{star_index,bam,stringtie,gffcompare}

# 1. STAR index, as built for the original run: GRCm39 primary assembly with the GENCODE vM33 splice junctions,
#    --sjdbOverhang 99 (the alignments pass the same value).
if [[ ! -f "$OUT/star_index/SA" ]]; then
  STAR --runMode genomeGenerate --runThreadN "$THREADS" \
    --genomeDir "$OUT/star_index" --genomeFastaFiles "$GENOME" \
    --sjdbGTFfile "$GENCODE" --sjdbOverhang 99
fi

while read -r id; do
  [[ -z "$id" ]] && continue
  bam="$OUT/bam/${id}Aligned.sortedByCoord.out.bam"

  # 2. Alignment: at most 2 loci per read, at most 4% mismatches per read length, at least 25% of the read
  #    matched and scored; introns 20 bp to 1 Mb. intronMotif writes the XS strand tag StringTie needs for
  #    spliced reads.
  if [[ ! -f "$bam" ]]; then
    STAR --runThreadN "$THREADS" --genomeDir "$OUT/star_index" \
      --readFilesIn "$FASTQ/${id}_R1_001.fastq.gz" "$FASTQ/${id}_R2_001.fastq.gz" \
      --readFilesCommand zcat \
      --outFileNamePrefix "$OUT/bam/$id" \
      --outSAMtype BAM SortedByCoordinate \
      --outSAMstrandField intronMotif \
      --outFilterMultimapNmax 2 \
      --outFilterScoreMinOverLread 0.25 \
      --outFilterMatchNminOverLread 0.25 \
      --outFilterMismatchNoverReadLmax 0.04 \
      --alignIntronMin 20 \
      --alignIntronMax 1000000 \
      --alignMatesGapMax 1000000 \
      --alignSJoverhangMin 12 \
      --alignSJDBoverhangMin 1 \
      --sjdbOverhang 99 \
      --sjdbScore 2
  fi

  # 3. Per-library assembly: guided by GENCODE vM33 (-G), reverse-stranded (first-strand) libraries (--rf),
  #    mitochondrial genome skipped (-x chrM), multi-mapping correction off (-u). Other settings are defaults
  #    (transcripts >= 200 bp, isoforms >= 1% of their locus).
  stringtie "$bam" -o "$OUT/stringtie/${id}.stringtie.gtf" -p "$THREADS" \
    -G "$GENCODE" --rf -x chrM -u
done < "$LIBS"

# 4. Merge: guided by GENCODE vM33, default merge settings (input transcripts >= 50 bp, FPKM and TPM >= 1,
#    isoforms >= 1% of their locus, retained-intron transcripts dropped). The merge copies the GENCODE
#    transcripts in: of the 286,247 transcripts in ms_stringtie.gtf, 149,168 carry GENCODE IDs and 137,079
#    are assembled transcripts with StringTie IDs (MSTRG.*).
ls "$OUT"/stringtie/*.stringtie.gtf > "$OUT/stringtie/gtf_list.txt"
stringtie --merge -p "$THREADS" -G "$GENCODE" -o "$OUT/ms_stringtie.gtf" "$OUT/stringtie/gtf_list.txt"

# 5. Novel subset: every line of a transcript whose ID starts with MSTRG. (the header comments are dropped).
#    Applied to the 2023 merge, this gives the deposited ms_stringtie_novel.gtf byte for byte (137,079 transcripts).
#    A gffcompare of the whole merge against GENCODE vM33 (-R) confirms the split: no MSTRG transcript has class
#    "=" (an intron chain identical to a GENCODE transcript), and the 149,168 others are GENCODE's own.
awk -F'\t' '!/^#/ && match($9, /transcript_id "[^"]+"/) {
  id = substr($9, RSTART + 15, RLENGTH - 16); if (id ~ /^MSTRG\./) print }' \
  "$OUT/ms_stringtie.gtf" > "$OUT/ms_stringtie_novel.gtf"

# 6. Class codes against Ensembl 110. The ORF-calling workflow runs this comparison itself (gffcompare -r <its
#    filtered Ensembl 110 GTF>), drops the 25 transcripts without a strand, and keeps classes u, i, j, k, o, m and
#    n (130,293 transcripts) for PRICE and u, i, j and o (87,894) for RiboCode. This step only tallies the codes.
gffcompare -r "$ENSEMBL" -o "$OUT/gffcompare/novel" "$OUT/ms_stringtie_novel.gtf"
grep -o 'class_code "[^"]*"' "$OUT/gffcompare/novel.annotated.gtf" | sort | uniq -c | sort -k1,1nr \
  > "$OUT/gffcompare/class_codes.txt"
echo "wrote $OUT/ms_stringtie.gtf, $OUT/ms_stringtie_novel.gtf, $OUT/gffcompare/class_codes.txt"
