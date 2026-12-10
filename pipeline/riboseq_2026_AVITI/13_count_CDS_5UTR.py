#!/usr/bin/env python3
import sys
import os
import glob
import argparse
from collections import defaultdict

import numpy as np
import pandas as pd
import pysam
from multiprocessing import Pool, cpu_count


#############################################
# CONFIG
#############################################

ANNOT_FILE = "Annotation Toxoplasma.csv"
OFFSET_NT = 15  # shift CDS start and end upstream by 15 nt for P-site offset


#############################################
# HELPERS
#############################################

def clean_ref(name: str) -> str:
    """
    Normalize reference names: strip quotes, whitespace, and anything after '|'.
    Same logic as in your metagene scripts.
    """
    if name is None:
        return ""
    name = name.strip().replace('"', "")
    return name.split("|")[0].split()[0]


def load_annotation(annot_file: str):
    """
    Load annotation and return:
      - cds_start: dict Transcript_ID -> cds_start (1-based)
      - cds_end:   dict Transcript_ID -> cds_end   (1-based)
      - cds_len:   dict Transcript_ID -> CDS length in nt (unshifted)
      - tx_ids:    sorted list of Transcript_IDs

    Expects at least columns:
      - Transcript_ID
      - SO (used to filter for protein_coding_gene)
      - cds_start
      - cds_end
    """
    df = pd.read_csv(annot_file, dtype=str)

    # Clean column names
    df.columns = [c.strip().replace(" ", "_") for c in df.columns]

    required = {"Transcript_ID", "SO", "cds_start", "cds_end"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(
            f"Annotation file is missing required columns: {', '.join(missing)}. "
            f"Available columns: {', '.join(df.columns)}"
        )

    # Strip whitespace in string columns
    for col in df.select_dtypes(include=["object"]):
        df[col] = df[col].str.strip()

    # Parse start/end
    df["cds_start"] = pd.to_numeric(df["cds_start"], errors="coerce")
    df["cds_end"] = pd.to_numeric(df["cds_end"], errors="coerce")

    # Filter for protein-coding with valid CDS
    df = df[
        (df["SO"].str.lower() == "protein_coding_gene") &
        (df["cds_start"].notna()) &
        (df["cds_end"].notna())
    ].copy()

    if df.empty:
        raise ValueError("No protein_coding_gene entries with valid cds_start/cds_end found in annotation.")

    df["cds_start"] = df["cds_start"].astype(int)
    df["cds_end"] = df["cds_end"].astype(int)
    df["Transcript_ID"] = df["Transcript_ID"].str.strip()

    # CDS length (unshifted, just for reporting)
    df["cds_length_nt"] = (df["cds_end"] - df["cds_start"] + 1).astype(int)
    df = df[df["cds_length_nt"] > 0]

    cds_start = dict(zip(df["Transcript_ID"], df["cds_start"]))
    cds_end   = dict(zip(df["Transcript_ID"], df["cds_end"]))
    cds_len   = dict(zip(df["Transcript_ID"], df["cds_length_nt"]))
    tx_ids    = sorted(cds_start.keys())

    print(f"✓ Loaded {len(df)} protein-coding transcripts with valid CDS coordinates.", file=sys.stderr)
    return cds_start, cds_end, cds_len, tx_ids


#############################################
# WORKER
#############################################

def process_bam(args):
    """
    Worker function: process a single BAM file.
    Counts 5' read ends in CDS and 5'UTR per transcript, applies
    a -OFFSET_NT shift to CDS boundaries (P-site offset),
    and returns a per-transcript table (plus writes it to disk).
    """
    bamfile, cds_start, cds_end, cds_len, tx_ids, offset_nt, out_dir = args

    bam_name = os.path.basename(bamfile)
    prefix = os.path.splitext(bam_name)[0]

    print(f"\n==========================================", file=sys.stderr)
    print(f"[PID worker] Processing BAM: {bamfile}", file=sys.stderr)
    print(f"Prefix: {prefix}", file=sys.stderr)
    print(f"==========================================\n", file=sys.stderr)

    bam = pysam.AlignmentFile(bamfile, "rb")

    tx_set = set(tx_ids)

    # Initialize counters
    cds_counts = {tx: 0 for tx in tx_ids}
    utr5_counts = {tx: 0 for tx in tx_ids}

    total_mapped = 0
    total_to_annotated = 0  # any read mapping to a protein-coding transcript

    for read in bam.fetch(until_eof=True):
        if read.is_unmapped:
            continue

        total_mapped += 1

        ref_name = clean_ref(bam.get_reference_name(read.reference_id))
        if ref_name not in tx_set:
            continue

        total_to_annotated += 1

        # 1-based position of 5' end on reference
        read_5p = read.reference_start + 1

        cs_raw = cds_start[ref_name]
        ce_raw = cds_end[ref_name]

        # Apply -offset_nt shift to CDS boundaries (upstream shift)
        effective_cs = cs_raw - offset_nt
        effective_ce = ce_raw - offset_nt

        # If the effective CDS is invalid, skip this transcript
        if effective_ce < effective_cs:
            continue

        if read_5p < effective_cs:
            # 5' UTR (upstream of effective CDS start)
            utr5_counts[ref_name] += 1
        elif effective_cs <= read_5p <= effective_ce:
            # CDS
            cds_counts[ref_name] += 1
        else:
            # 3' UTR or beyond; ignore
            continue

    bam.close()

    print(f"[{prefix}] Total mapped reads: {total_mapped}", file=sys.stderr)
    print(f"[{prefix}] Reads mapping to protein-coding transcripts: {total_to_annotated}", file=sys.stderr)

    # Build per-transcript table for this sample
    rows = []
    for tx in tx_ids:
        cds_raw = cds_counts[tx]
        utr5_raw = utr5_counts[tx]

        if total_to_annotated > 0:
            cds_rpm = cds_raw / total_to_annotated * 1e6
            utr5_rpm = utr5_raw / total_to_annotated * 1e6
        else:
            cds_rpm = 0.0
            utr5_rpm = 0.0

        cs = cds_start[tx]
        ce = cds_end[tx]
        L_cds = cds_len[tx]
        L_utr5 = max(cs - 1, 0)  # length of 5'UTR in nt, based on raw CDS start

        rows.append({
            "sample": prefix,
            "Transcript_ID": tx,
            "cds_start": cs,
            "cds_end": ce,
            "cds_length_nt": L_cds,
            "utr5_length_nt": L_utr5,
            "cds_raw_counts": cds_raw,
            "cds_rpm": cds_rpm,
            "utr5_raw_counts": utr5_raw,
            "utr5_rpm": utr5_rpm,
            "total_reads_to_annotated": total_to_annotated
        })

    df = pd.DataFrame(rows)

    # Write per-sample table (long, per transcript)
    sample_tsv = os.path.join(out_dir, f"{prefix}.cds_utr5_counts.tsv")
    df.to_csv(sample_tsv, sep="\t", index=False)
    print(f"[{prefix}] ✓ Saved per-transcript CDS/5'UTR counts: {sample_tsv}", file=sys.stderr)

    return df


#############################################
# MAIN
#############################################

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Count 5' read ends in CDS and 5'UTR for all BAMs in a folder, "
            "using transcript annotation. Applies a fixed P-site offset "
            "by shifting CDS start/end upstream (default: 15 nt)."
        )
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
    parser.add_argument(
        "-a", "--annotation",
        default=ANNOT_FILE,
        help=f'Annotation CSV file (default: "{ANNOT_FILE}").'
    )
    parser.add_argument(
        "--offset-nt",
        type=int,
        default=OFFSET_NT,
        help=f"Number of nucleotides to shift CDS start and end upstream (default: {OFFSET_NT}).",
    )
    args = parser.parse_args()

    bam_folder = args.bam_folder
    n_procs = args.processes
    annot_file = args.annotation
    offset_nt = args.offset_nt

    if not os.path.isdir(bam_folder):
        print(f"ERROR: {bam_folder} is not a directory.", file=sys.stderr)
        sys.exit(1)

    bam_files = sorted(glob.glob(os.path.join(bam_folder, "*.bam")))
    if not bam_files:
        print(f"No .bam files found in folder: {bam_folder}", file=sys.stderr)
        sys.exit(1)

    print(f"\nFound {len(bam_files)} BAM files in: {bam_folder}\n", file=sys.stderr)

    if not os.path.isfile(annot_file):
        print(f"ERROR: Annotation file not found: {annot_file}", file=sys.stderr)
        sys.exit(1)

    # Output directory
    out_dir = os.path.join(bam_folder, "cds_utr_output")
    os.makedirs(out_dir, exist_ok=True)
    print(f"Output will be written to: {out_dir}\n", file=sys.stderr)

    # Load annotation once in the parent
    cds_start, cds_end, cds_len, tx_ids = load_annotation(annot_file)

    # Decide number of processes
    max_procs = cpu_count()
    if n_procs > max_procs:
        print(f"Requested {n_procs} processes but only {max_procs} CPUs available. Using {max_procs}.",
              file=sys.stderr)
        n_procs = max_procs

    n_procs = min(n_procs, len(bam_files))  # do not spawn more workers than BAMs
    print(f"Using {n_procs} worker processes.\n", file=sys.stderr)

    # Build argument list for workers
    worker_args = [
        (bamfile, cds_start, cds_end, cds_len, tx_ids, offset_nt, out_dir)
        for bamfile in bam_files
    ]

    # Parallel processing
    with Pool(processes=n_procs) as pool:
        df_list = pool.map(process_bam, worker_args)

    print("All BAM files processed.\n", file=sys.stderr)

    # Concatenate into one big long table
    combined = pd.concat(df_list, ignore_index=True)

    # Annotation (unique per transcript)
    annot_df = (
        combined
        .groupby("Transcript_ID", as_index=False)
        .agg({
            "cds_start": "first",
            "cds_end": "first",
            "cds_length_nt": "first",
            "utr5_length_nt": "first"
        })
    )

    # Wide CDS RPM table: rows = Transcript_ID, columns = samples
    cds_rpm_pivot = (
        combined
        .pivot(index="Transcript_ID", columns="sample", values="cds_rpm")
        .fillna(0.0)
    )
    cds_rpm_pivot = cds_rpm_pivot.reset_index()

    cds_wide = annot_df.merge(cds_rpm_pivot, on="Transcript_ID", how="left")

    cds_wide_tsv = os.path.join(out_dir, "cds_rpm_wide.tsv")
    cds_wide.to_csv(cds_wide_tsv, sep="\t", index=False)
    print(f"✓ Saved wide CDS RPM table: {cds_wide_tsv}", file=sys.stderr)

    # Wide 5'UTR RPM table
    utr_rpm_pivot = (
        combined
        .pivot(index="Transcript_ID", columns="sample", values="utr5_rpm")
        .fillna(0.0)
    )
    utr_rpm_pivot = utr_rpm_pivot.reset_index()

    # For UTR table we keep Transcript_ID and utr5_length_nt (CDS coords are optional)
    utr_annot_df = annot_df[["Transcript_ID", "utr5_length_nt"]]

    utr_wide = utr_annot_df.merge(utr_rpm_pivot, on="Transcript_ID", how="left")

    utr_wide_tsv = os.path.join(out_dir, "utr5_rpm_wide.tsv")
    utr_wide.to_csv(utr_wide_tsv, sep="\t", index=False)
    print(f"✓ Saved wide 5'UTR RPM table: {utr_wide_tsv}", file=sys.stderr)


if __name__ == "__main__":
    main()
