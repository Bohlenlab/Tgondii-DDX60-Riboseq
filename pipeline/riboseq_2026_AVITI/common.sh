# Shared settings for the 2 h ribosome-profiling run, sourced by every step script.
#
# Required environment variables:
#   TG_BASE   run directory; holds samples.tsv and receives 0_raw/, results/ and logs/
#   TG_SRC    directory with one sub-directory per library, each holding the lane FASTQ files
#             (*_L1_R1*.fastq.gz, *_L2_R1*.fastq.gz)
# Optional:
#   TG_REFS     reference directory                      (default $TG_BASE/refs)
#   TG_SCRIPTS  directory holding these scripts          (default $TG_BASE/scripts)
#   TG_CONDA    path to conda's profile.d/conda.sh       (default $HOME/miniconda3/...)
#   TG_ENV      conda environment with the aligners      (default riboseq)
#   TG_PYENV    conda environment with pysam/matplotlib  (default lowinput_ribo)

BASE="${TG_BASE:?set TG_BASE to the run directory}"
SRC="${TG_SRC:?set TG_SRC to the directory holding the per-library FASTQ folders}"
REFS="${TG_REFS:-$BASE/refs}"
SCRIPTS="${TG_SCRIPTS:-$BASE/scripts}"
RAW=$BASE/0_raw
RES=$BASE/results

# library order = samples.tsv; the SLURM array index selects a library
mapfile -t SAMPLES < <(tail -n +2 "$BASE/samples.tsv" | cut -f1)

source "${TG_CONDA:-$HOME/miniconda3/etc/profile.d/conda.sh}"
conda activate "${TG_ENV:-riboseq}"

# the aligner environment carries no pysam or matplotlib; the Python steps use a second environment
PYENV="${TG_PYENV:-lowinput_ribo}"
