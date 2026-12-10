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

# Column in the annotation that defines the CDS stop position (1-based, transcript coords)
CDS_POS_COL = "cds_end"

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
    """
    Load and clean annotation, return cds_stop dict and list of transcript IDs.

    Expects a column named CDS_POS_COL (e.g. 'cds_stop') giving the CDS stop
    position in 1-based transcript coordinates.
    """
    df = pd.read_csv(annot_file, dtype=str)

    # Clean column names
    df.columns = [c.strip().replace(" ", "_") for c in df.columns]

    # Strip whitespace from string columns only
    for col in df.select_dtypes(include=["object"]):
        df[col] = df[col].str.strip()

    if CDS_POS_COL not in df.columns:
        raise ValueError(
            f"Required column '{CDS_POS_COL}' not found in annotation. "
            f"Available columns: {', '.join(df.columns)}"
        )

    # Parse CDS stop
    df[CDS_POS_COL] = pd.to_numeric(df[CDS_POS_COL], errors="coerce")

    # Keep only valid protein-coding transcripts with a CDS stop
    df = df[
        (df["SO"].str.lower() == "protein_coding_gene") &
        (df[CDS_POS_COL].notna())
    ]

    df[CDS_POS_COL] = df[CDS_POS_COL].astype(int)

    # Clean transcript IDs
    df["Transcript_ID"] = df["Transcript_ID"].str.strip()

    cds_stop = dict(zip(df["Transcript_ID"], df[CDS_POS_COL]))
    anno_ids = list(cds_stop.keys())

    print(f"✓ Loaded {len(df)} protein-coding transcripts with CDS stop positions.\n")
    return cds_stop, anno_ids


def process_bam(args):
    """
    Worker function: process a single BAM file.
    This runs in a separate process when using multiprocessing.Pool.
    """
    bamfile, cds_stop, anno_ids, out_dir = args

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
    meta = np.zeros(WINDOW, dtype=int)
    total_mapped = 0
    total_to_annotated = 0
    transcript_counts = Counter()

    for read in bam.fetch(until_eof=True):
        if read.is_unmapped:
            continue

        total_mapped += 1

        tx = clean_ref(bam.get_reference_name(read.reference_id))
        if tx not in cds_stop:
            continue

        total_to_annotated += 1
        transcript_counts[tx] += 1  # whole-transcript count

        stop_pos = cds_stop[tx]         # 1-based CDS stop
        read_5p = read.reference_start + 1  # convert 0-based to 1-based
        d = read_5p - stop_pos          # distance from CDS stop

        # Contribute to metagene window around CDS stop
        if -UP <= d <= DOWN:
            meta[d + UP] += 1

    bam.close()

    print(f"[{prefix}] Total mapped reads: {total_mapped}")
    print(f"[{prefix}] Reads mapping to CDS transcripts: {total_to_annotated}")
    print(f"[{prefix}] Reads contributing to metagene window: {meta.sum()}\n")

    # Normalization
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

    # Save metagene output
    pos = np.arange(-UP, DOWN + 1)
    df_out = pd.DataFrame({
        "position_relative_to_CDS_stop": pos,
        "raw_counts": meta,
        "rpm": rpm,
        "fraction_of_window_counts": fraction
    })

    metagene_tsv = os.path.join(out_dir, f"{prefix}.metagene_stop_counts.tsv")
    df_out.to_csv(metagene_tsv, sep="\t", index=False)
    print(f"[{prefix}] ✓ Saved stop-codon metagene table: {metagene_tsv}")

    # Plotting
    plt.figure(figsize=(10, 5))
    plt.plot(pos, rpm, lw=2)
    plt.axvline(0, linestyle='--', label='Stop codon')
    plt.title(f"Stop codon metagene profile (5′ ends, RPM) - {prefix}")
    plt.xlabel("Position relative to CDS stop")
    plt.ylabel("Reads per million (RPM)")
    plt.grid(alpha=0.2)
    plt.legend()
    plt.tight_layout()

    metagene_png = os.path.join(out_dir, f"{prefix}.metagene_stop.png")
    plt.savefig(metagene_png, dpi=200)
    plt.close()

    print(f"[{prefix}] ✓ Saved stop-codon metagene plot: {metagene_png}")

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

    # Return stats *and* the RPM vector for wide summary
    return {
        "bam": bamfile,
        "prefix": prefix,
        "total_mapped": total_mapped,
        "total_to_annotated": total_to_annotated,
        "window_counts": int(meta.sum()),
        "rpm_vector": rpm.tolist()
    }


#############################################
# MAIN
#############################################

def main():
    parser = argparse.ArgumentParser(
        description="Metagene STOP profile on all BAMs in a folder (parallel)."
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
    out_dir = os.path.join(bam_folder, "metagene_stop_output")
    os.makedirs(out_dir, exist_ok=True)
    print(f"Output will be written to: {out_dir}\n")

    # Load annotation once in the parent
    cds_stop, anno_ids = load_annotation(ANNOT_FILE)

    # Decide number of processes
    max_procs = cpu_count()
    if n_procs > max_procs:
        print(f"Requested {n_procs} processes but only {max_procs} CPUs available. Using {max_procs}.")
        n_procs = max_procs

    n_procs = min(n_procs, len(bam_files))  # do not spawn more workers than BAMs
    print(f"Using {n_procs} worker processes.\n")

    # Build argument list for workers
    worker_args = [
        (bamfile, cds_stop, anno_ids, out_dir)
        for bamfile in bam_files
    ]

    # Parallel processing
    with Pool(processes=n_procs) as pool:
        stats_list = pool.map(process_bam, worker_args)

    print("All BAM files processed.\n")

    # Write per-BAM summary stats
    summary_tsv = os.path.join(out_dir, "bam_summary_stats.tsv")
    pd.DataFrame([
        {
            "bam": s["bam"],
            "prefix": s["prefix"],
            "total_mapped": s["total_mapped"],
            "total_to_annotated": s["total_to_annotated"],
            "window_counts": s["window_counts"]
        }
        for s in stats_list
    ]).to_csv(summary_tsv, sep="\t", index=False)
    print(f"✓ Saved BAM summary stats: {summary_tsv}")

    # Build WIDE RPM summary across all samples
    if stats_list:
        pos = np.arange(-UP, DOWN + 1)
        wide_df = pd.DataFrame({
            "position_relative_to_CDS_stop": pos
        })

        for s in stats_list:
            sample_col = os.path.splitext(os.path.basename(s["bam"]))[0]
            rpm_vec = np.array(s["rpm_vector"], dtype=float)
            if rpm_vec.shape[0] != pos.shape[0]:
                raise ValueError(
                    f"RPM vector length mismatch for {sample_col}: "
                    f"{rpm_vec.shape[0]} vs expected {pos.shape[0]}"
                )
            wide_df[sample_col] = rpm_vec

        wide_tsv = os.path.join(out_dir, "metagene_stop_rpm_wide.tsv")
        wide_df.to_csv(wide_tsv, sep="\t", index=False)
        print(f"✓ Saved wide RPM metagene summary: {wide_tsv}")


if __name__ == "__main__":
    main()
