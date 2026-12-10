# Processing pipeline

Both ribosome-profiling experiments are processed with the same step scripts, the same reference
files and the same tool versions. Only the trimming step differs, because the two sets of libraries
carry different adapters; everything after trimming is identical, which is what allows the two
experiments to be compared directly.

Paths are taken from environment variables, set before submitting:

| variable | meaning |
|---|---|
| `TG_BASE` | run directory; holds `samples.tsv` and receives `0_raw/`, `results/` and `logs/` |
| `TG_SRC` | directory with the per-library FASTQ folders (2 h run, lane merging) |
| `TG_REFS` | reference directory (default `$TG_BASE/refs`; the 1 h run points at the same one) |
| `TG_SCRIPTS` | directory holding the step scripts (default `$TG_BASE/scripts`) |
| `TG_CONDA`, `TG_ENV`, `TG_PYENV` | conda profile and environment names, if they differ from the defaults |

Submit from `$TG_BASE`, so that the relative `#SBATCH` log paths resolve to `$TG_BASE/logs`.

## 1. Ribosome profiling, 2 h depletion — `riboseq_2026_AVITI/`

SLURM batch scripts, run in numeric order as array jobs over the libraries of
`config/samples_2026_AVITI.tsv`. Every script sources `common.sh`.

| step | script | what it does |
|---|---|---|
| 00 | `00_setup_refs.sbatch` | bowtie2 indices of *T. gondii* and human rRNA, BBMap index of the transcriptome (k = 13), checksums of all references |
| 01 | `01_merge_lanes.sbatch` | concatenates the two lanes per library |
| 02 | `02_check_structure.sbatch` | read-structure check on a subset of reads (5′ bases from the template-switching oligo, poly(A) tail, insert lengths) |
| 03 | `03_preprocess_align.sbatch` | trimming `cutadapt -u 3 -q 20 -a A{15} -e 0.2 -O 6 -m 15`; *T. gondii* rRNA depletion; ≤ 50 nt size filter; host rRNA depletion; BBMap to the transcriptome; read counts per step |
| 04 | `04_counts_qc.sbatch` | CDS and 5′UTR counts, length-resolved start and stop metagenes, length-scaled CDS coverage, raw count matrices |
| 05a | `05a_counts_offset12.sbatch` | recount with the P-site offset verified on this dataset (12 nt) |
| 05b | `05b_psites.sbatch` → `psite_tables.py` | sparse P-site table per library: transcript, P-site, footprint length, count; 25–31 nt, sense strand |
| 06 | `06_start_analysis.sbatch` → `start_analysis.py`, `start_deseq2.R` | per-transcript region matrices (start codon, CDS body, 5′UTR, uORF start codons), start metagenes, DESeq2 interaction tests |
| 08 | `08_length_dists.sbatch` | read-length distributions (insert, rRNA, transcriptome) |

`10b_metagene_start_length.py`, `11_metagene_stop_plot_batch.py`, `12_single_bam_sclaed_CDS_plots.py`
and `13_count_CDS_5UTR.py` are the counting and metagene helpers called by step 04.

## 2. Ribosome profiling, 1 h depletion — `riboseq_2025_reprocessed/`

The libraries of `config/samples_2025_riboseq.tsv`, re-processed from the raw reads with the step
scripts above. Steps 00–02 do not apply: the references are shared with the 2 h run, and there is one
FASTQ per library. The matched RNA-seq of this experiment is handled in `rnaseq/`.

| step | script | what it does |
|---|---|---|
| 03 | `03_preprocess_align.sbatch` | trimming `cutadapt -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC --trim-n -m 15`, then steps 2–5 as in the 2 h run |
| 04 | `04_counts_qc.sbatch` | counts, metagenes, coverage and raw matrices |
| 05b | `05b_psites.sbatch` | P-site tables |
| 06 | `06_start_analysis.sbatch` | region matrices and DESeq2 start-versus-body tests |
| 08 | `08_length_dists.sbatch` | read-length distributions |

`submit_all.sh` submits the chain with dependencies on a SLURM cluster. `run_without_slurm.sh` runs
the same step scripts directly on a host without SLURM, setting the two SLURM variables the scripts
read and running the libraries of a step in parallel.

## 3. RNA-seq — `rnaseq/`

The RNA-seq libraries matched to the 1 h ribosome-profiling experiment
(`config/samples_rnaseq_DDX60.csv`), aligned to the same transcriptome as the footprints so that the
two assays are counted on the same basis.

| script | step |
|---|---|
| `1_trimming.sh` | cutadapt, TruSeq adapter, `--trim-n -m 15` |
| `2_align_rRNA.sh` | *T. gondii* rRNA depletion (bowtie2 `--very-sensitive`, unaligned reads retained) |
| `3_size_filter.sh` | ≤ 50 nt size filter (shared with the footprint pipeline) |
| `4_hs_align_rRNA.sh` | host rRNA depletion |
| `5_align_transcriptome.sh` | BBMap to the transcriptome; set `TX_FASTA` |
| `C_build_cds_count_matrix.py` | CDS raw count matrix; maps run identifiers to condition and replicate via the sample sheet |
| `A_reconstruct_counts_from_rpm.py` | whole-transcript raw counts, recovered from the RPM table because the original alignments were not retained; the recovery is validated inside the script |

## 4. Proteomics

The pSILAC/TMT measurement and the database search were performed by the collaborating laboratory.
This repository contains only the downstream analysis of the protein-level table
(`analysis/ZI_silac_cross.py`); the expected location of that table is given in
[`config/README.md`](../config/README.md).

## Tool versions

The conda environments of the compute hosts are exported in [`env/`](../env/README.md); the local
analysis environment is pinned in [`env/requirements.txt`](../env/requirements.txt).
