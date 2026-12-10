#!/bin/bash
#SBATCH --job-name=tg_start
#SBATCH --output=logs/06_start_%j.out
#SBATCH --error=logs/06_start_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00
# Start-codon analysis: region count matrices, metagene, peak positions and P-site codons
# (Python), then the DESeq2 interaction tests of start-codon occupancy (R).
set -euo pipefail
source "${TG_SCRIPTS:-${TG_BASE:?set TG_BASE to the run directory}/scripts}/common.sh"
conda activate "$PYENV"
O=$RES/start_codon
python "$SCRIPTS/start_analysis.py" "$RES/psites" "$BASE/samples.tsv" "$REFS/Annotation Toxoplasma.csv" \
    "$REFS/Tgondii_transcripts_clean.fa" "$REFS/toxo_uorfs.tsv" "$O"
conda activate xtail_env
Rscript "$SCRIPTS/start_deseq2.R" "$O" "$BASE/samples.tsv"
