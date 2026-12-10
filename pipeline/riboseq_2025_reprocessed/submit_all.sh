#!/bin/bash
# Submit the whole chain with dependencies. Only sbatch calls, so it runs on the login node.
set -euo pipefail
cd "${TG_SCRIPTS:-${TG_BASE:?set TG_BASE to the run directory}/scripts}"
j3=$(sbatch --parsable 03_preprocess_align.sbatch)
j4=$(sbatch --parsable --dependency=afterok:$j3 04_counts_qc.sbatch)
j5=$(sbatch --parsable --dependency=afterok:$j3 05b_psites.sbatch)
j6=$(sbatch --parsable --dependency=afterok:$j5 06_start_analysis.sbatch)
j8=$(sbatch --parsable --dependency=afterok:$j3 08_length_dists.sbatch)
echo "03=$j3 04=$j4 05b=$j5 06=$j6 08=$j8"
