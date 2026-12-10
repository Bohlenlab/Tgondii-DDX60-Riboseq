# Shared settings for the 1 h ribosome-profiling run (TruSeq small-RNA libraries), sourced by every
# step script. The run is processed with the step scripts of the 2 h run; only the trimming step
# differs, and the same reference files are used.
#
# Required environment variables:
#   TG_BASE   run directory; holds samples.tsv and receives 0_raw/, results/ and logs/
#   TG_REFS   reference directory shared with the 2 h run
# Optional:
#   TG_SCRIPTS  directory holding the step scripts        (default $TG_BASE/scripts)
#   TG_CONDA    path to conda's profile.d/conda.sh        (default $HOME/miniconda3/...)
#   TG_ENV      conda environment with the aligners       (default riboseq)
#   TG_PYENV    conda environment with pysam/matplotlib   (default lowinput_ribo)

BASE="${TG_BASE:?set TG_BASE to the run directory}"
REFS="${TG_REFS:?set TG_REFS to the reference directory shared with the 2 h run}"
SCRIPTS="${TG_SCRIPTS:-$BASE/scripts}"
RAW=$BASE/0_raw
RES=$BASE/results

# column 1 = library name, column 5 = path of its FASTQ file
mapfile -t SAMPLES < <(tail -n +2 "$BASE/samples.tsv" | cut -f1)
mapfile -t FASTQS  < <(tail -n +2 "$BASE/samples.tsv" | cut -f5)

source "${TG_CONDA:-$HOME/miniconda3/etc/profile.d/conda.sh}"
conda activate "${TG_ENV:-riboseq}"
PYENV="${TG_PYENV:-lowinput_ribo}"
