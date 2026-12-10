#!/bin/bash
#SBATCH --job-name=tg_counts
#SBATCH --output=logs/04_counts_%j.out
#SBATCH --error=logs/04_counts_%j.err
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=12:00:00
# Counting and QC over the transcriptome BAMs of every library:
#   13_count_CDS_5UTR.py              CDS and 5'UTR counts at a 15 nt P-site offset
#   10b_metagene_start_length.py      length-resolved start metagene (checks the P-site offset)
#                                     and whole-transcript counts
#   11_metagene_stop_plot_batch.py    stop-codon metagene
#   12_single_bam_sclaed_CDS_plots.py length-scaled CDS coverage
#   build_matrices.py                 raw count matrices in results/counts/
set -euo pipefail
source "${TG_SCRIPTS:-${TG_BASE:?set TG_BASE to the run directory}/scripts}/common.sh"
T=${SLURM_CPUS_PER_TASK:-12}
BAMDIR=$RES/bam_transcriptome
ANNOT="$REFS/Annotation Toxoplasma.csv"
export MPLBACKEND=Agg
conda activate "$PYENV"

python "$SCRIPTS/13_count_CDS_5UTR.py" "$BAMDIR" -p "$T" -a "$ANNOT" --offset-nt 15

# these two scripts read the annotation CSV from the working directory
cd "$REFS"
python "$SCRIPTS/10b_metagene_start_length.py" "$BAMDIR" -p "$T"
python "$SCRIPTS/11_metagene_stop_plot_batch.py" "$BAMDIR" -p "$T"

mkdir -p "$RES/cds_scaled"
ls "$BAMDIR"/*.bam | xargs -P "$T" -I{} sh -c \
  'python "$0" "{}" -a "$1" -o "$2/$(basename {} .bam).cds_scaled_profile_offset15.tsv"' \
  "$SCRIPTS/12_single_bam_sclaed_CDS_plots.py" "$ANNOT" "$RES/cds_scaled"

python "$SCRIPTS/build_matrices.py" "$RES" "$BASE/samples.tsv" "$ANNOT"
echo done
