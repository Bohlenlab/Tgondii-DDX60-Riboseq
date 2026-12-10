#!/bin/bash
#SBATCH --job-name=tg_psite
#SBATCH --output=logs/05b_psite_%A_%a.out
#SBATCH --error=logs/05b_psite_%A_%a.err
#SBATCH --array=0-11
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
# Sparse P-site tables (offset 12, 25-31 nt, forward strand) per library.
set -euo pipefail
source "${TG_SCRIPTS:-${TG_BASE:?set TG_BASE to the run directory}/scripts}/common.sh"
conda activate "$PYENV"
S=${SAMPLES[$SLURM_ARRAY_TASK_ID]}
mkdir -p "$RES/psites"
python "$SCRIPTS/psite_tables.py" "$RES/bam_transcriptome/${S}_nonrRNA_hs.bam" "$RES/psites/${S}.psites.tsv.gz" --offset 12
