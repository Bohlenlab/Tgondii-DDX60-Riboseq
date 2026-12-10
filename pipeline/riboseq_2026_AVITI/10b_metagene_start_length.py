#!/usr/bin/env python3
import sys
import os
import glob
import argparse
import pandas as pd
import numpy as np
import pysam
import matplotlib.pyplot as plt
from collections import Counter
from multiprocessing import Pool, cpu_count

#############################################
# CONFIG
#############################################

ANNOT_FILE = "Annotation Toxoplasma.csv"
UP = 100
DOWN = 100
WINDOW = UP + DOWN + 1


#############################################
# HELPERS
#############################################

def clean_ref(name: str) -> str:
    """Strip quotes, spaces, and metadata after |."""
    name = name.strip().replace('"', "")
    return name.split("|")[0].split()[0]


def load_annotation(annot_file: str):
    """Load and clean annotation, return cds_start dict and list of transcript IDs."""
    df = pd.read_csv(annot_file, dtype=str)

    # Clean column names
    df.columns = [c.strip().replace(" ", "_") for c in df.columns]

    # Strip whitespace from string columns only
    for col in df.select_dtypes(include=["object"]):
        df[col] = df[col].str.strip()

    # Parse CDS start
    df["cds_start"] = pd.to_numeric(df["cds_start"], errors="coerce")

    # Keep only valid protein-coding transcripts
    df = df[
        (df["SO"].str.lower() == "protein_coding_gene") &
        (df["cds_start"].notna())
    ]

    df["cds_start"] = df["cds_start"].astype(int)

    # Clean transcript IDs
    df["Transcript_ID"] = df["Transcript_ID"].str.strip()

    cds_start = dict(zip(df["Transcript_ID"], df["cds_start"]))
    anno_ids = list(cds_start.keys())

    print(f"✓ Loaded {len(df)} protein-coding transcripts with CDS positions.\n")
    return cds_start, anno_ids


def process_bam(args):
    """
    Worker function: process a single BAM file.
    This runs in a separate process when using multiprocessing.Pool.
    """
    bamfile, cds_start, anno_ids, out_dir = args

    bam_name = os.path.basename(bamfile)
    prefix = os.path.splitext(bam_name)[0]

    print(f"\n==========================================")
    print(f"[PID worker] Processing BAM: {bamfile}")
    print(f"Prefix: {prefix}")
    print(f"==========================================\n")

    bam = pysam.AlignmentFile(bamfile, "rb")

    # Normalize reference names and find overlap with annotation
    bam_ids = [clean_ref(bam.get_reference_name(i)) for i in range(bam.nreferences)]
    anno_ids_set = set(anno_ids)
    overlap = set(bam_ids) & anno_ids_set

    print(f"[{prefix}] Overlap between BAM references and annotation: {len(overlap)} transcripts.\n")

    # Initialize metagene profile and counters
    meta = np.zeros(WINDOW, dtype=int)              # total counts per position
    meta_by_len = np.zeros((WINDOW, 50), dtype=int) # length 1–50 per position
    total_mapped = 0
    total_to_annotated = 0
    transcript_counts = Counter()

    for read in bam.fetch(until_eof=True):
        if read.is_unmapped:
            continue

        total_mapped += 1

        tx = clean_ref(bam.get_reference_name(read.reference_id))
        if tx not in cds_start:
            continue

        total_to_annotated += 1
        transcript_counts[tx] += 1  # whole-transcript count

        cds_pos = cds_start[tx]             # 1-based CDS start
        read_5p = read.reference_start + 1  # convert 0-based to 1-based
        d = read_5p - cds_pos

        if -UP <= d <= DOWN:
            idx = d + UP
            meta[idx] += 1

            # Read length: use query_length (number of bases in the read)
            read_len = read.query_length
            if read_len is not None and 1 <= read_len <= 50:
                meta_by_len[idx, read_len - 1] += 1

    bam.close()

    print(f"[{prefix}] Total mapped reads: {total_mapped}")
    print(f"[{prefix}] Reads mapping to CDS transcripts: {total_to_annotated}")
    print(f"[{prefix}] Reads contributing to metagene window: {meta.sum()}\n")

    # Normalization (for the standard metagene output)
    if total_to_annotated == 0:
        print(f"[{prefix}] WARNING: No reads mapped to annotated CDS transcripts. Skipping normalization.")
        rpm = np.zeros_like(meta, dtype=float)
        fraction = np.zeros_like(meta, dtype=float)
    else:
        rpm = meta / total_to_annotated * 1e6
        if meta.sum() > 0:
            fraction = meta / meta.sum()
        else:
            fraction = np.zeros_like(meta, dtype=float)

    # Save standard metagene output (unchanged)
    pos = np.arange(-UP, DOWN + 1)
    df_out = pd.DataFrame({
        "position_relative_to_CDS_start": pos,
        "raw_counts": meta,
        "rpm": rpm,
        "fraction_of_window_counts": fraction
    })

    metagene_tsv = os.path.join(out_dir, f"{prefix}.metagene_start_counts.tsv")
    df_out.to_csv(metagene_tsv, sep="\t", index=False)
    print(f"[{prefix}] ✓ Saved metagene table: {metagene_tsv}")

    # NEW: save length-resolved raw counts (1–50 nt)
    length_data = {"position_relative_to_CDS_start": pos}
    for L in range(1, 51):
        length_data[f"len_{L}"] = meta_by_len[:, L - 1]

    df_len = pd.DataFrame(length_data)
    len_tsv = os.path.join(out_dir, f"{prefix}.metagene_start_length_counts.tsv")
    df_len.to_csv(len_tsv, sep="\t", index=False)
    print(f"[{prefix}] ✓ Saved length-resolved metagene counts: {len_tsv}")

    # Plotting (still aggregated RPM)
    plt.figure(figsize=(10, 5))
    plt.plot(pos, rpm, lw=2)
    plt.axvline(0, linestyle='--', label='Start codon')
    plt.title(f"Start codon metagene profile (5′ ends, RPM) - {prefix}")
    plt.xlabel("Position relative to CDS start")
    plt.ylabel("Reads per million (RPM)")
    plt.grid(alpha=0.2)
    plt.legend()
    plt.tight_layout()

    metagene_png = os.path.join(out_dir, f"{prefix}.metagene_start.png")
    plt.savefig(metagene_png, dpi=200)
    plt.close()

    print(f"[{prefix}] ✓ Saved metagene plot: {metagene_png}")

    # Per-transcript counts (whole transcript)
    if total_to_annotated == 0:
        print(f"[{prefix}] No CDS-mapped reads; transcript counts table will be empty.\n")
        df_tx = pd.DataFrame(columns=[
            "Transcript_ID",
            "raw_counts",
            "rpm",
            "fraction_of_CDS_mapped_reads"
        ])
    else:
        all_txs = sorted(anno_ids_set)
        counts = [transcript_counts[tx] for tx in all_txs]

        df_tx = pd.DataFrame({
            "Transcript_ID": all_txs,
            "raw_counts": counts
        })
        df_tx["rpm"] = df_tx["raw_counts"] / total_to_annotated * 1e6
        df_tx["fraction_of_CDS_mapped_reads"] = df_tx["raw_counts"] / total_to_annotated

    transcript_tsv = os.path.join(out_dir, f"{prefix}.transcript_counts.tsv")
    df_tx.to_csv(transcript_tsv, sep="\t", index=False)
    print(f"[{prefix}] ✓ Saved per-transcript counts: {transcript_tsv}\n")

    # Return some stats if you ever want to aggregate later
    return {
        "bam": bamfile,
        "total_mapped": total_mapped,
        "total_to_annotated": total_to_annotated,
        "window_counts": int(meta.sum())
    }


#############################################
# MAIN
#############################################

def main():
    parser = argparse.ArgumentParser(
        description="Metagene start profile on all BAMs in a folder (parallel)."
    )
    parser.add_argument(
        "bam_folder",
        help="Folder containing .bam files"
    )
    parser.add_argument(
        "-p", "--processes",
        type=int,
        default=8,
        help="Number of worker processes (cores) to use [default: 8]"
    )
    args = parser.parse_args()

    bam_folder = args.bam_folder
    n_procs = args.processes

    if not os.path.isdir(bam_folder):
        print(f"ERROR: {bam_folder} is not a directory.")
        sys.exit(1)

    bam_files = sorted(glob.glob(os.path.join(bam_folder, "*.bam")))
    if not bam_files:
        print(f"No .bam files found in folder: {bam_folder}")
        sys.exit(1)

    print(f"\nFound {len(bam_files)} BAM files in: {bam_folder}\n")

    # Output directory
    out_dir = os.path.join(bam_folder, "metagene_start_output")
    os.makedirs(out_dir, exist_ok=True)
    print(f"Output will be written to: {out_dir}\n")

    # Load annotation once in the parent
    cds_start, anno_ids = load_annotation(ANNOT_FILE)

    # Decide number of processes
    max_procs = cpu_count()
    if n_procs > max_procs:
        print(f"Requested {n_procs} processes but only {max_procs} CPUs available. Using {max_procs}.")
        n_procs = max_procs

    n_procs = min(n_procs, len(bam_files))  # do not spawn more workers than BAMs
    print(f"Using {n_procs} worker processes.\n")

    # Build argument list for workers
    worker_args = [
        (bamfile, cds_start, anno_ids, out_dir)
        for bamfile in bam_files
    ]

    # Parallel processing
    with Pool(processes=n_procs) as pool:
        stats_list = pool.map(process_bam, worker_args)

    print("All BAM files processed.\n")

    # Write a summary table across BAMs
    summary_tsv = os.path.join(out_dir, "bam_summary_stats.tsv")
    pd.DataFrame(stats_list).to_csv(summary_tsv, sep="\t", index=False)
    print(f"✓ Saved BAM summary stats: {summary_tsv}")


if __name__ == "__main__":
    main()
