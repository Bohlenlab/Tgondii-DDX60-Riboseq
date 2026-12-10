#!/bin/bash
#SBATCH --job-name=tg_cnt12
#SBATCH --output=logs/05a_cnt12_%j.out
#SBATCH --error=logs/05a_cnt12_%j.err
#SBATCH --cpus-per-task=12
#SBATCH --mem=32G
#SBATCH --time=04:00:00
# Re-count CDS and 5'UTR with the P-site offset verified on this dataset (12 nt).
# The counts made with the 15 nt offset in step 04 are kept alongside as *_offset15.
set -euo pipefail
source "${TG_SCRIPTS:-${TG_BASE:?set TG_BASE to the run directory}/scripts}/common.sh"
conda activate "$PYENV"
B=$RES/bam_transcriptome; C=$RES/counts
[ -d "$B/cds_utr_output_offset15" ] || mv "$B/cds_utr_output" "$B/cds_utr_output_offset15"
for f in cds_raw_counts utr5_raw_counts; do [ -e "$C/${f}_offset15.tsv" ] || mv "$C/$f.tsv" "$C/${f}_offset15.tsv"; done
python "$SCRIPTS/13_count_CDS_5UTR.py" "$B" -p 12 -a "$REFS/Annotation Toxoplasma.csv" --offset-nt 12
python "$SCRIPTS/build_matrices.py" "$RES" "$BASE/samples.tsv" "$REFS/Annotation Toxoplasma.csv"
