#!/bin/bash
#SBATCH --job-name=tg_check
#SBATCH --output=logs/02_check_%j.out
#SBATCH --error=logs/02_check_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
# Sanity check of SMARTer smRNA-seq read structure on the first 1M reads per library:
#   read 1 = [3 nt TSO-derived][insert, sense][poly(A)][adapter]
# Reports: raw read length, first-3-nt composition, % reads with A10, and the
# trimmed insert-length distribution using the exact trimming settings of step 03.
set -euo pipefail
source "${TG_SCRIPTS:-${TG_BASE:?set TG_BASE to the run directory}/scripts}/common.sh"
OUT=$RES/00_structure_check; mkdir -p "$OUT"

for S in "${SAMPLES[@]}"; do
    sub=$OUT/${S}.1M.fastq.gz
    (zcat "$RAW/${S}_R1.fastq.gz" || true) | head -n 4000000 | gzip > "$sub"   # || true: SIGPIPE under pipefail
    zcat "$sub" | awk -v s="$S" 'NR%4==2{n++; L[length($0)]++; if($0~/AAAAAAAAAA/)a++}
        END{printf "%s\treads=%d\tpct_A10=%.1f\n", s, n, 100*a/n;
            printf "  raw length:"; for(l in L) if(L[l]/n>0.01) printf " %d:%.0f%%", l, 100*L[l]/n; print ""}'
    echo "  top first-3nt (count per 1M):"
    zcat "$sub" | awk 'NR%4==2{print substr($0,1,3)}' | sort | uniq -c | sort -nr | head -6 | sed 's/^/   /'
    cutadapt -j 4 -u 3 -q 20 -a "A{15}" -e 0.2 -O 6 -m 15 \
        --too-short-output /dev/null --untrimmed-output /dev/null \
        -o "$OUT/${S}.1M.trimmed.fastq.gz" "$sub" > "$OUT/${S}.cutadapt.txt"
    grep -E "Reads with adapters|too short|Reads written" "$OUT/${S}.cutadapt.txt" | sed 's/^/  /'
    zcat "$OUT/${S}.1M.trimmed.fastq.gz" | awk 'NR%4==2{L[length($0)]++; n++}
        END{printf "  insert length (%%):"; for(l=15;l<=45;l++) printf " %d:%.1f", l, 100*L[l]/n; print ""}'
    rm "$sub"
done
