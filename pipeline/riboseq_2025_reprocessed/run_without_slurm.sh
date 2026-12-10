#!/bin/bash
# Run the same step scripts on a host without SLURM.
#
# The *.sbatch files are executed directly: the loop below sets the two SLURM variables the scripts
# read (SLURM_ARRAY_TASK_ID selects the library, SLURM_CPUS_PER_TASK the thread count) and runs the
# libraries of a step in parallel. The #SBATCH header lines are ignored by bash.
#
# Required environment variables: TG_BASE, TG_REFS (see common.sh). Optional: TG_ENV / TG_PYENV if
# the conda environments carry different names on this host; TG_NLIB (default 8).
set -euo pipefail

B="${TG_BASE:?set TG_BASE to the run directory}"
S="${TG_SCRIPTS:-$B/scripts}"
L="$B/logs"
mkdir -p "$L"
N="${TG_NLIB:-8}"
IDS=$(seq 0 $((N - 1)))

step() {  # step <script> <log-prefix> <threads> <task ids...>
  local sc=$1 lp=$2 th=$3
  shift 3
  local pids=""
  for i in "$@"; do
    SLURM_ARRAY_TASK_ID=$i SLURM_CPUS_PER_TASK=$th bash "$S/$sc" > "$L/${lp}_$i.out" 2> "$L/${lp}_$i.err" &
    pids="$pids $!"
  done
  local ok=0
  for p in $pids; do wait "$p" || ok=1; done
  [ $ok -eq 0 ] || { echo "FAILED: $sc"; exit 1; }
  echo "done: $sc"
}

step 03_preprocess_align.sbatch 03_ribo 14 $IDS
step 04_counts_qc.sbatch       04_counts 24 0 &
P4=$!
step 05b_psites.sbatch         05b_psite 2 $IDS
step 08_length_dists.sbatch    08_lens   2 $IDS
step 06_start_analysis.sbatch  06_start  4 0
wait $P4 || { echo "FAILED: 04_counts_qc"; exit 1; }
echo "ALL DONE"
