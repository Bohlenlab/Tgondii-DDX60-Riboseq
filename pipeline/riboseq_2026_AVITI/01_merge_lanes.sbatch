#!/bin/bash
#SBATCH --job-name=tg_merge
#SBATCH --output=logs/01_merge_%A_%a.out
#SBATCH --error=logs/01_merge_%A_%a.err
#SBATCH --array=0-11
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=02:00:00
# Merge the two sequencing lanes per library into 0_raw/<sample>_R1.fastq.gz.
# The run must be unpacked under $TG_SRC before this step is submitted.
set -euo pipefail
source "${TG_SCRIPTS:-${TG_BASE:?set TG_BASE to the run directory}/scripts}/common.sh"
S=${SAMPLES[$SLURM_ARRAY_TASK_ID]}

[ -d "$SRC/$S" ] || { echo "ERROR: $SRC/$S not found - run not extracted yet?" >&2; exit 1; }
mkdir -p "$RAW/run_metrics"
cp "$SRC/$S/${S}_stats.json" "$RAW/run_metrics/" 2>/dev/null || true

# gzip streams concatenate validly
cat "$SRC/$S/${S}_L1_R1.fastq.gz" "$SRC/$S/${S}_L2_R1.fastq.gz" > "$RAW/${S}_R1.fastq.gz"
n=$(( $(zcat "$RAW/${S}_R1.fastq.gz" | wc -l) / 4 ))
echo -e "$S\t$n" > "$RAW/run_metrics/${S}.read_count.tsv"
md5sum "$RAW/${S}_R1.fastq.gz" > "$RAW/${S}_R1.fastq.gz.md5"
echo "$S merged: $n reads"
