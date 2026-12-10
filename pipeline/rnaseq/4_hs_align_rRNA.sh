#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   ./2_align_rRNA_hs.sh 3_50nt_filtered rRNA_hs.fasta

TRIMDIR="${1:-3_50nt_filtered}"
RRNA_FASTA="${2:-rRNA_hs.fasta}"

if [[ ! -d "$TRIMDIR" ]]; then
    echo "Error: input FASTQ directory '$TRIMDIR' not found." >&2
    exit 1
fi

if [[ ! -f "$RRNA_FASTA" ]]; then
    echo "Error: rRNA FASTA '$RRNA_FASTA' not found." >&2
    exit 1
fi

INDEX_PREFIX="${RRNA_FASTA%.fasta}"

echo "Input directory:  $TRIMDIR"
echo "Human rRNA FASTA: $RRNA_FASTA"
echo "Index prefix:     $INDEX_PREFIX"
echo

############################################
# Build Bowtie2 index if missing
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
# Human rRNA alignment loop
############################################

OUTDIR="4_human_rRNA_alignment"
mkdir -p "$OUTDIR"

THREADS=$(sysctl -n hw.ncpu)

echo
echo "Output directory: $OUTDIR"
echo

# NOTE: we now take *_nonrRNA.fastq.gz from the T. gondii step
for fq in "$TRIMDIR"/*_nonrRNA_max50.fastq.gz; do
    [[ -e "$fq" ]] || { echo "No *_nonrRNA_max50.fastq.gz files found in $TRIMDIR"; exit 1; }

    base=$(basename "$fq" _nonrRNA_max50.fastq.gz)

    sam_out="${OUTDIR}/${base}_hsrRNA.sam"
    log_out="${OUTDIR}/${base}_hsrRNA_bowtie2.log"
    unmapped_out="${OUTDIR}/${base}_nonrRNA_hs.fastq.gz"

    echo "Aligning to human rRNA: $fq"
    echo " → SAM:      $sam_out"
    echo " → Unmapped: $unmapped_out"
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


echo "All done (human rRNA removed)."
