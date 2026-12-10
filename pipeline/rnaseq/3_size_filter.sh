#!/usr/bin/env bash
set -euo pipefail

INDIR="2_rRNA_alignment"
OUTDIR="3_50nt_filtered"
mkdir -p "$OUTDIR"

for fq in "${INDIR}"/*_nonrRNA.fastq.gz; do
    [[ -e "$fq" ]] || { echo "No *_nonrRNA.fastq.gz files found in $INDIR"; exit 1; }

    base=$(basename "$fq" .fastq.gz)
    out="${OUTDIR}/${base}_max50.fastq.gz"

    echo "Filtering ≤50 nt: $fq → $out"

    cutadapt \
        --maximum-length 50 \
        -o "$out" \
        -j 10 \
        "$fq"
done
