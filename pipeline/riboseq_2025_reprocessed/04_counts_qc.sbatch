#!/bin/bash
#SBATCH --job-name=tg25_counts
#SBATCH --output=logs/04_counts_%j.out
#SBATCH --error=logs/04_counts_%j.err
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=12:00:00
# Steps 04 (counts at offset 15, metagenes, scaled CDS) and 05a (counts at offset 12) of the
# 2 h run, applied to this run.
set -euo pipefail
source "${TG_SCRIPTS:-${TG_BASE:?set TG_BASE to the run directory}/scripts}/common.sh"
T=${SLURM_CPUS_PER_TASK:-12}
B=$RES/bam_transcriptome; C=$RES/counts
ANNOT="$REFS/Annotation Toxoplasma.csv"
export MPLBACKEND=Agg
conda activate "$PYENV"
python "$SCRIPTS/13_count_CDS_5UTR.py" "$B" -p "$T" -a "$ANNOT" --offset-nt 15
cd "$REFS"
python "$SCRIPTS/10b_metagene_start_length.py" "$B" -p "$T"
python "$SCRIPTS/11_metagene_stop_plot_batch.py" "$B" -p "$T"
mkdir -p "$RES/cds_scaled"
ls "$B"/*.bam | xargs -P "$T" -I{} sh -c \
  'python "$0" "{}" -a "$1" -o "$2/$(basename {} .bam).cds_scaled_profile_offset15.tsv"' \
  "$SCRIPTS/12_single_bam_sclaed_CDS_plots.py" "$ANNOT" "$RES/cds_scaled"
python "$SCRIPTS/build_matrices.py" "$RES" "$BASE/samples.tsv" "$ANNOT"
# 05a: offset 12
mv "$B/cds_utr_output" "$B/cds_utr_output_offset15"
for f in cds_raw_counts utr5_raw_counts; do mv "$C/$f.tsv" "$C/${f}_offset15.tsv"; done
python "$SCRIPTS/13_count_CDS_5UTR.py" "$B" -p "$T" -a "$ANNOT" --offset-nt 12
python "$SCRIPTS/build_matrices.py" "$RES" "$BASE/samples.tsv" "$ANNOT"
echo done
