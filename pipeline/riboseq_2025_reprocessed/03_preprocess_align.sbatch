#!/bin/bash
#SBATCH --job-name=tg25_ribo
#SBATCH --output=logs/03_ribo_%A_%a.out
#SBATCH --error=logs/03_ribo_%A_%a.err
#SBATCH --array=0-7
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=24:00:00
# As 03_preprocess_align.sbatch of the 2 h run, except step 1: these libraries carry the TruSeq
# small-RNA adapter, which is trimmed with the settings used when the run was first processed.
set -euo pipefail
source "${TG_SCRIPTS:-${TG_BASE:?set TG_BASE to the run directory}/scripts}/common.sh"
S=${SAMPLES[$SLURM_ARRAY_TASK_ID]}; FQ=$RAW/${FASTQS[$SLURM_ARRAY_TASK_ID]}
T=${SLURM_CPUS_PER_TASK:-16}
O=$RES/per_sample/$S
BAMDIR=$RES/bam_transcriptome
mkdir -p "$O"/{1_trim,2_rRNA,3_size,4_hsrRNA} "$BAMDIR" "$RES/00_structure_check"
nreads() { echo $(( $(zcat "$1" | wc -l) / 4 )); }
STATS=$O/${S}.read_stats.tsv
echo -e "sample\tstep\treads" > "$STATS"
echo "== $S ($FQ) $(date)"

# 1  adapter trimming for this library chemistry
cutadapt -j "$T" -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC --trim-n -m 15 \
    -o "$O/1_trim/${S}_trimmed.fastq.gz" "$FQ" > "$O/1_trim/${S}_cutadapt.log"
echo -e "$S\traw\t$(nreads "$FQ")" >> "$STATS"
echo -e "$S\ttrimmed\t$(nreads "$O/1_trim/${S}_trimmed.fastq.gz")" >> "$STATS"
(zcat "$O/1_trim/${S}_trimmed.fastq.gz" || true) | head -n 4000000 | gzip > "$RES/00_structure_check/${S}.1M.trimmed.fastq.gz"

# 2-5 identical to the 2 h run
bowtie2 -x "$REFS/rRNA" -U "$O/1_trim/${S}_trimmed.fastq.gz" --very-sensitive -p "$T" \
    --un-gz "$O/2_rRNA/${S}_nonrRNA.fastq.gz" 2> "$O/2_rRNA/${S}_bowtie2.log" \
  | samtools view -b -F 4 -o "$O/2_rRNA/${S}_rRNA.bam" -
echo -e "$S\tnon_Tg_rRNA\t$(nreads "$O/2_rRNA/${S}_nonrRNA.fastq.gz")" >> "$STATS"
cutadapt -j "$T" --maximum-length 50 -o "$O/3_size/${S}_nonrRNA_max50.fastq.gz" \
    "$O/2_rRNA/${S}_nonrRNA.fastq.gz" > "$O/3_size/${S}_cutadapt.log"
echo -e "$S\tmax50nt\t$(nreads "$O/3_size/${S}_nonrRNA_max50.fastq.gz")" >> "$STATS"
bowtie2 -x "$REFS/rRNA_hs" -U "$O/3_size/${S}_nonrRNA_max50.fastq.gz" --very-sensitive -p "$T" \
    --un-gz "$O/4_hsrRNA/${S}_nonrRNA_hs.fastq.gz" 2> "$O/4_hsrRNA/${S}_hsrRNA_bowtie2.log" > /dev/null
echo -e "$S\tnon_hs_rRNA\t$(nreads "$O/4_hsrRNA/${S}_nonrRNA_hs.fastq.gz")" >> "$STATS"
SAM=$O/${S}_nonrRNA_hs.sam
bbmap.sh in="$O/4_hsrRNA/${S}_nonrRNA_hs.fastq.gz" out="$SAM" path="$REFS/bbmap_tx" \
    minid=0.90 maxindel=3 ambiguous=all k=13 local=t threads="$T" -Xmx40g 2> "$O/${S}_bbmap.log"
samtools sort -@ "$T" -m 1G -o "$BAMDIR/${S}_nonrRNA_hs.bam" "$SAM"
samtools index "$BAMDIR/${S}_nonrRNA_hs.bam"
rm "$SAM"
echo -e "$S\tmapped_tx(primary)\t$(samtools view -c -F 0x904 "$BAMDIR/${S}_nonrRNA_hs.bam")" >> "$STATS"
echo -e "$S\tmapped_tx_reverse(primary)\t$(samtools view -c -F 0x904 -f 16 "$BAMDIR/${S}_nonrRNA_hs.bam")" >> "$STATS"
rm -f "$O/1_trim/${S}_trimmed.fastq.gz" "$O/2_rRNA/${S}_nonrRNA.fastq.gz" "$O/3_size/${S}_nonrRNA_max50.fastq.gz"
cat "$STATS"; echo "== $S done $(date)"
