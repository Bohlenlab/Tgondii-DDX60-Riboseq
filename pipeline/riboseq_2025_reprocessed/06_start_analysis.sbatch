#!/bin/bash
#SBATCH --job-name=tg25_start
#SBATCH --output=logs/06_start_%j.out
#SBATCH --error=logs/06_start_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00
# Step 06 of the 2 h run, applied to this run.
set -euo pipefail
source "${TG_SCRIPTS:-${TG_BASE:?set TG_BASE to the run directory}/scripts}/common.sh"
conda activate "$PYENV"
O=$RES/start_codon
python "$SCRIPTS/start_analysis.py" "$RES/psites" "$BASE/samples.tsv" "$REFS/Annotation Toxoplasma.csv" \
    "$REFS/Tgondii_transcripts_clean.fa" "$REFS/toxo_uorfs.tsv" "$O"
sed 's/c("Hari-CHX", "CHX")/c("CHX")/' "$SCRIPTS/start_deseq2.R" > "$BASE/scripts/start_deseq2_CHXonly.R"
conda activate xtail_env
Rscript "$BASE/scripts/start_deseq2_CHXonly.R" "$O" "$BASE/samples.tsv"
