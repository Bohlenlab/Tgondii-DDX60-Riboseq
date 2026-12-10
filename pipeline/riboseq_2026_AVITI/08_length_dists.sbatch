#!/bin/bash
#SBATCH --job-name=tg_lens
#SBATCH --output=logs/08_lens_%A_%a.out
#SBATCH --error=logs/08_lens_%A_%a.err
#SBATCH --array=0-11
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=01:00:00
# Read-length distributions per library for figures:
#   insert (1M trimmed subset), rRNA hits (first 2M primary), transcriptome (all primary)
set -euo pipefail
source "${TG_SCRIPTS:-${TG_BASE:?set TG_BASE to the run directory}/scripts}/common.sh"
S=${SAMPLES[$SLURM_ARRAY_TASK_ID]}
O=$RES/length_dists; mkdir -p "$O"
lens_fq()  { zcat "$1" | awk 'NR%4==2{L[length($0)]++} END{for(l in L) print l"\t"L[l]}'; }
lens_bam() { awk -F'\t' '{L[length($10)]++} END{for(l in L) print l"\t"L[l]}'; }
{
  lens_fq "$RES/00_structure_check/${S}.1M.trimmed.fastq.gz" | sed "s/^/insert_1M\t/"
  (samtools view -F 0x904 "$RES/per_sample/$S/2_rRNA/${S}_rRNA.bam" || true) | head -2000000 | lens_bam | sed "s/^/Tg_rRNA_2M\t/"
  samtools view -F 0x904 "$RES/bam_transcriptome/${S}_nonrRNA_hs.bam" | lens_bam | sed "s/^/transcriptome_primary\t/"
} | sort -k1,1 -k2,2n | sed "s/^/$S\t/" > "$O/${S}.lengths.tsv"
