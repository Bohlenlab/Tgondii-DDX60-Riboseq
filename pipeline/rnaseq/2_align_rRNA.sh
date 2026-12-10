#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   ./align_rRNA.sh trimmed/ rRNA.fasta

TRIMDIR="${1:-trimmed}"
RRNA_FASTA="${2:-rRNA.fasta}"

if [[ ! -d "$TRIMDIR" ]]; then
    echo "Error: trimmed FASTQ directory '$TRIMDIR' not found." >&2
    exit 1
fi

if [[ ! -f "$RRNA_FASTA" ]]; then
    echo "Error: rRNA FASTA '$RRNA_FASTA' not found." >&2
    exit 1
fi

INDEX_PREFIX="${RRNA_FASTA%.fasta}"

echo "Trimmed reads:    $TRIMDIR"
echo "rRNA FASTA:       $RRNA_FASTA"
echo "Index prefix:     $INDEX_PREFIX"
echo

############################################
# Build index if missing
############################################

if ls "${INDEX_PREFIX}".*.bt2* >/dev/null 2>&1; then
    echo "Bowtie2 index already exists. Skipping build."
else
    echo "Building Bowtie2 index…"
    bowtie2-build --threads "$(sysctl -n hw.ncpu)" \
        "$RRNA_FASTA" "$INDEX_PREFIX"
    echo "Index built."
fi

############################################
# Alignment loop
############################################

OUTDIR="${TRIMDIR%/}/rRNA_alignment"
mkdir -p "$OUTDIR"

THREADS=$(sysctl -n hw.ncpu)

echo
echo "Output directory: $OUTDIR"
echo

for fq in "$TRIMDIR"/*_trimmed.fastq.gz; do
    [[ -e "$fq" ]] || { echo "No *_trimmed.fastq.gz files found in $TRIMDIR"; exit 1; }

    base=$(basename "$fq" _trimmed.fastq.gz)

    sam_out="${OUTDIR}/${base}_rRNA.sam"
    log_out="${OUTDIR}/${base}_bowtie2.log"
    unmapped_out="${OUTDIR}/${base}_nonrRNA.fastq.gz"

    echo "Aligning: $fq"
    echo " → SAM:         $sam_out"
    echo " → Unmapped:    $unmapped_out"
    echo

    bowtie2 \
        -x "$INDEX_PREFIX" \
        -U "$fq" \
        -S "$sam_out" \
        --very-sensitive \
        --threads "$THREADS" \
        --un-gz "$unmapped_out" \
        2> "$log_out"
done

echo "All done."
