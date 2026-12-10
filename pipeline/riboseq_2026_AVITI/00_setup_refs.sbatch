#!/bin/bash
#SBATCH --job-name=tg_refs
#SBATCH --output=logs/00_refs_%j.out
#SBATCH --error=logs/00_refs_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
# One-off: reference indices + environment check.
#  - bowtie2 indices for T. gondii rRNA (rRNA.fasta) and human rRNA (rRNA_hs.fasta)

#  - BBMap index of the ToxoDB-68 transcriptome (k=13), built once so that parallel
#    array tasks do not each rebuild it
set -euo pipefail
source "${TG_SCRIPTS:-${TG_BASE:?set TG_BASE to the run directory}/scripts}/common.sh"
cd "$REFS"

for t in cutadapt bowtie2 bbmap.sh samtools python; do
    printf '%-10s %s\n' "$t" "$(command -v $t)"
done
cutadapt --version; bowtie2 --version | head -1; samtools --version | head -1
bbmap.sh --version 2>&1 | grep -i version | head -1 || true
conda activate "$PYENV"
python -c "import pysam, pandas, numpy, matplotlib; print('pysam', pysam.__version__, 'pandas', pandas.__version__)"
conda activate riboseq

[ -e rRNA.1.bt2 ]    || bowtie2-build --threads 8 rRNA.fasta rRNA
[ -e rRNA_hs.1.bt2 ] || bowtie2-build --threads 8 rRNA_hs.fasta rRNA_hs
[ -d bbmap_tx/ref ]  || bbmap.sh ref=Tgondii_transcripts_clean.fa path=bbmap_tx k=13 threads=8 -Xmx24g

md5sum rRNA.fasta rRNA_hs.fasta Tgondii_transcripts_clean.fa "Annotation Toxoplasma.csv" > refs_md5.txt
echo done
