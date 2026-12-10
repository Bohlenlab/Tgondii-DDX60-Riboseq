#!/usr/bin/env bash
set -euo pipefail

############################################
# User settings
############################################

# Now use the human rRNA–depleted files
FILTERED_DIR="4_human_rRNA_alignment"

FASTA="${TX_FASTA:-Tgondii_transcripts_clean.fa}"   # ToxoDB-68 ME49 transcriptome
OUTDIR="5_toxo_transcript_alignments"

mkdir -p "$OUTDIR"

############################################
# Step 1 — Build BBMap index if missing
############################################

echo "Checking BBMap index..."

if [ ! -e "ref/index" ]; then
    echo "No index found. Building BBMap index..."
    bbmap.sh ref="$FASTA" -Xmx12g
else
    echo "Existing BBMap index found. Using it."
fi

############################################
# Step 2 — Alignment loop
############################################

echo
echo "Starting alignment..."
echo

# Match the correct file pattern
for fq in "$FILTERED_DIR"/*_nonrRNA_hs.fastq.gz; do
    [[ -e "$fq" ]] || { echo "No *_nonrRNA_hs.fastq.gz files found in $FILTERED_DIR"; exit 1; }

    fname=$(basename "$fq" .fastq.gz)
    sam_out="${OUTDIR}/${fname}.sam"
    bam_out="${OUTDIR}/${fname}.bam"
    log_out="${OUTDIR}/${fname}.log"

    echo "Aligning: $fq"
    echo " → SAM: $sam_out"
    echo " → BAM: $bam_out"

    # Run alignment, create sorted BAM, index it
    bbmap.sh \
        in="$fq" \
        out="$sam_out" \
        ref="$FASTA" \
        minid=0.90 \
        maxindel=3 \
        ambiguous=all \
        k=13 \
        local=t \
        -Xmx12g \
        2> "$log_out"

    # Convert to sorted BAM using samtools
    samtools sort -@ "$(sysctl -n hw.ncpu)" -o "$bam_out" "$sam_out"
    samtools index "$bam_out"

    # Optional: remove SAM to save space
    rm "$sam_out"
done

echo
echo "All reads aligned."
echo "Results in: $OUTDIR"
