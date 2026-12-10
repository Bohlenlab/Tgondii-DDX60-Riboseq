#!/bin/bash
#SBATCH --job-name=tg_ribo
#SBATCH --output=logs/03_ribo_%A_%a.out
#SBATCH --error=logs/03_ribo_%A_%a.err
#SBATCH --array=0-11
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=24:00:00
# Per-library preprocessing and alignment, in five steps:
#   1 trimming, 2 rRNA depletion, 3 size filter, 4 host rRNA depletion, 5 transcriptome alignment.
# Step 1 is specific to the library chemistry of this run (template-switching oligo, poly(A) tail).
set -euo pipefail
source "${TG_SCRIPTS:-${TG_BASE:?set TG_BASE to the run directory}/scripts}/common.sh"
S=${SAMPLES[$SLURM_ARRAY_TASK_ID]}
T=${SLURM_CPUS_PER_TASK:-16}
O=$RES/per_sample/$S
BAMDIR=$RES/bam_transcriptome          # all transcriptome BAMs together (counting scripts glob a folder)
mkdir -p "$O"/{1_trim,2_rRNA,3_size,4_hsrRNA} "$BAMDIR"
nreads() { echo $(( $(zcat "$1" | wc -l) / 4 )); }
STATS=$O/${S}.read_stats.tsv
echo -e "sample\tstep\treads" > "$STATS"
echo "== $S  $(date)"

# 1  SMARTer trimming: drop 3 nt TSO-derived 5' bases, trim poly(A)+adapter, keep inserts >=15 nt.
#    no-poly(A) reads (insert longer than the read) and too-short reads kept separately for QC.
cutadapt -j "$T" -u 3 -q 20 -a "A{15}" -e 0.2 -O 6 -m 15 \
    --too-short-output "$O/1_trim/${S}.tooshort.fastq.gz" \
    --untrimmed-output "$O/1_trim/${S}.nopolyA.fastq.gz" \
    -o "$O/1_trim/${S}_trimmed.fastq.gz" "$RAW/${S}_R1.fastq.gz" > "$O/1_trim/${S}_cutadapt.log"
echo -e "$S\traw\t$(nreads "$RAW/${S}_R1.fastq.gz")"      >> "$STATS"
echo -e "$S\ttrimmed\t$(nreads "$O/1_trim/${S}_trimmed.fastq.gz")" >> "$STATS"

# 2  T. gondii rRNA depletion (bowtie2 --very-sensitive, keep unmapped)
bowtie2 -x "$REFS/rRNA" -U "$O/1_trim/${S}_trimmed.fastq.gz" --very-sensitive -p "$T" \
    --un-gz "$O/2_rRNA/${S}_nonrRNA.fastq.gz" 2> "$O/2_rRNA/${S}_bowtie2.log" \
  | samtools view -b -F 4 -o "$O/2_rRNA/${S}_rRNA.bam" -
echo -e "$S\tnon_Tg_rRNA\t$(nreads "$O/2_rRNA/${S}_nonrRNA.fastq.gz")" >> "$STATS"

# 3  size filter <= 50 nt
cutadapt -j "$T" --maximum-length 50 -o "$O/3_size/${S}_nonrRNA_max50.fastq.gz" \
    "$O/2_rRNA/${S}_nonrRNA.fastq.gz" > "$O/3_size/${S}_cutadapt.log"
echo -e "$S\tmax50nt\t$(nreads "$O/3_size/${S}_nonrRNA_max50.fastq.gz")" >> "$STATS"

# 4  human (host) rRNA depletion
bowtie2 -x "$REFS/rRNA_hs" -U "$O/3_size/${S}_nonrRNA_max50.fastq.gz" --very-sensitive -p "$T" \
    --un-gz "$O/4_hsrRNA/${S}_nonrRNA_hs.fastq.gz" 2> "$O/4_hsrRNA/${S}_hsrRNA_bowtie2.log" > /dev/null
echo -e "$S\tnon_hs_rRNA\t$(nreads "$O/4_hsrRNA/${S}_nonrRNA_hs.fastq.gz")" >> "$STATS"

# 5  BBMap -> ToxoDB-68 transcriptome (same parameters as 5_align_transcriptome.sh; prebuilt index)
SAM=$O/${S}_nonrRNA_hs.sam
bbmap.sh in="$O/4_hsrRNA/${S}_nonrRNA_hs.fastq.gz" out="$SAM" path="$REFS/bbmap_tx" \
    minid=0.90 maxindel=3 ambiguous=all k=13 local=t threads="$T" -Xmx40g \
    2> "$O/${S}_bbmap.log"
samtools sort -@ "$T" -m 1G -o "$BAMDIR/${S}_nonrRNA_hs.bam" "$SAM"
samtools index "$BAMDIR/${S}_nonrRNA_hs.bam"
rm "$SAM"
echo -e "$S\tmapped_tx(primary)\t$(samtools view -c -F 0x904 "$BAMDIR/${S}_nonrRNA_hs.bam")" >> "$STATS"
echo -e "$S\tmapped_tx_reverse(primary)\t$(samtools view -c -F 0x904 -f 16 "$BAMDIR/${S}_nonrRNA_hs.bam")" >> "$STATS"

# Kept: rRNA BAM, cleaned FASTQ, transcriptome BAM, logs and stats.
# The intermediates below are removed; they can be regenerated from the kept files.
rm -f "$O/1_trim/${S}_trimmed.fastq.gz" "$O/2_rRNA/${S}_nonrRNA.fastq.gz" "$O/3_size/${S}_nonrRNA_max50.fastq.gz"
cat "$STATS"
echo "== $S done $(date)"
