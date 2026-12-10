#!/usr/bin/env bash
set -euo pipefail

ADAPTER="AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"

# Directory containing FASTQ files (default: current directory)
INDIR="${1:-.}"

# Create an output directory to avoid clutter
OUTDIR="${INDIR%/}/trimmed"
mkdir -p "$OUTDIR"

echo "Input directory:  $INDIR"
echo "Output directory: $OUTDIR"
echo "Adapter:          $ADAPTER"
echo

for fq in "$INDIR"/*.fastq.gz; do
    # Skip if no FASTQ files are found
    [[ -e "$fq" ]] || { echo "No .fastq.gz files found in $INDIR"; exit 1; }

    base=$(basename "$fq" .fastq.gz)
    outfile="${OUTDIR}/${base}_trimmed.fastq.gz"
    logfile="${OUTDIR}/${base}_cutadapt.log"

    echo "Trimming: $fq"
    echo " → Output: $outfile"
    echo

    cutadapt \
        -a "$ADAPTER" \
        --trim-n \
        -m 15 \
        -j 8 \
        -o "$outfile" \
        "$fq" \
        | tee "$logfile"
done

echo "All done."
