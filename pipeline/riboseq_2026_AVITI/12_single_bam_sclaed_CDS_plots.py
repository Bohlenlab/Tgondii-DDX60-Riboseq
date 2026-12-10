#!/usr/bin/env python3
import sys
import os
import argparse

import numpy as np
import pandas as pd
import pysam


# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------

def clean_ref(name: str) -> str:
    """
    Normalize reference names: strip quotes, whitespace, and anything after '|'.
    Same logic as in the metagene scripts.
    """
    if name is None:
        return ""
    name = name.strip().replace('"', "")
    return name.split("|")[0].split()[0]


def load_annotation(annot_file: str):
    """
    Load annotation and return:
      - cds_start: dict Transcript_ID -> cds_start (1-based, genomic/transcript coords as given)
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

    print(f"Loaded {len(df)} protein-coding transcripts with valid CDS coordinates.", file=sys.stderr)
    return cds_start, cds_end, cds_len, tx_ids


# ---------------------------------------------------------------------
# Core logic
# ---------------------------------------------------------------------

def compute_cds_scaled_profile(
    bam_path: str,
    annot_path: str,
    out_path: str = None,
    pct_min: int = -5,
    pct_max: int = 105,
    offset_nt: int = 15,
):
    """
    For a single BAM:
      - Count 5' read ends per transcript
      - Apply -offset_nt to cds_start and cds_end (effective CDS window)
      - Map positions to percentage of *effective* CDS length
      - Aggregate counts into integer percentage bins [pct_min, pct_max]
      - Normalize to RPM (per BAM, using reads mapped to CDS transcripts)
      - Write wide table: one row per transcript, columns pct_xx
    """
    cds_start, cds_end, cds_len, tx_ids = load_annotation(annot_path)

    n_bins = pct_max - pct_min + 1
    # profiles[tx] -> np.array of counts, length n_bins
    profiles = {tx: np.zeros(n_bins, dtype=np.int64) for tx in tx_ids}

    total_mapped = 0
    total_to_cds = 0

    bam = pysam.AlignmentFile(bam_path, "rb")

    print(f"Processing BAM: {bam_path}", file=sys.stderr)

    for read in bam.fetch(until_eof=True):
        if read.is_unmapped:
            continue

        total_mapped += 1

        ref_name = clean_ref(bam.get_reference_name(read.reference_id))
        if ref_name not in cds_start:
            continue

        total_to_cds += 1

        # 1-based position of 5' end on reference
        read_5p = read.reference_start + 1

        cs_raw = cds_start[ref_name]
        ce_raw = cds_end[ref_name]

        # Apply -offset_nt shift to CDS boundaries (15 nt upstream)
        effective_cs = cs_raw - offset_nt
        effective_ce = ce_raw - offset_nt
        L = effective_ce - effective_cs + 1

        if L <= 0:
            # Broken CDS after offset; ignore
            continue

        # Map this position to percentage of effective CDS length:
        #   0% ~ effective_cs, 100% ~ effective_ce
        pct = 100.0 * (read_5p - effective_cs) / L

        if pct < pct_min or pct > pct_max:
            continue

        bin_pct = int(round(pct))
        if bin_pct < pct_min or bin_pct > pct_max:
            continue

        idx = bin_pct - pct_min  # shift so pct_min maps to index 0
        profiles[ref_name][idx] += 1

    bam.close()

    print(f"Total mapped reads: {total_mapped}", file=sys.stderr)
    print(f"Reads mapping to CDS transcripts: {total_to_cds}", file=sys.stderr)

    # Build output table
    if out_path is None:
        prefix = os.path.splitext(os.path.basename(bam_path))[0]
        out_dir = os.path.dirname(bam_path) or "."
        out_path = os.path.join(out_dir, f"{prefix}.cds_scaled_profile_offset{offset_nt}.tsv")

    pct_labels = list(range(pct_min, pct_max + 1))

    rows = []
    for tx in tx_ids:
        counts = profiles[tx]

        if total_to_cds > 0:
            rpm = counts / total_to_cds * 1e6
        else:
            rpm = np.zeros_like(counts, dtype=float)

        row = {
            "Transcript_ID": tx,
            "cds_start": cds_start[tx],
            "cds_end": cds_end[tx],
            "cds_length_nt": cds_len[tx],  # unshifted CDS length
        }
        for i, p in enumerate(pct_labels):
            row[f"pct_{p}"] = rpm[i]

        rows.append(row)

    df = pd.DataFrame(rows)
    df.to_csv(out_path, sep="\t", index=False)

    print(f"✓ Written CDS-scaled RPM profile (offset {offset_nt} nt) to: {out_path}", file=sys.stderr)


# ---------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Compute CDS-scaled read depth (RPM) per transcript, "
            "from -5% to 105% of CDS length, with a 15-nt upstream shift "
            "of cds_start and cds_end."
        )
    )
    parser.add_argument(
        "bam",
        help="Input BAM file aligned to transcriptome (references match Transcript_ID in annotation).",
    )
    parser.add_argument(
        "-a", "--annotation",
        default="Annotation Toxoplasma.csv",
        help='Annotation CSV file (default: "Annotation Toxoplasma.csv").',
    )
    parser.add_argument(
        "-o", "--out",
        default=None,
        help="Output TSV file (default: PREFIX.cds_scaled_profile_offset15.tsv next to BAM).",
    )
    parser.add_argument(
        "--pct-min",
        type=int,
        default=-5,
        help="Minimum percentage bin (default: -5).",
    )
    parser.add_argument(
        "--pct-max",
        type=int,
        default=105,
        help="Maximum percentage bin (default: 105).",
    )
    parser.add_argument(
        "--offset-nt",
        type=int,
        default=15,
        help="Number of nucleotides to shift CDS start and end upstream (default: 15).",
    )

    args = parser.parse_args()

    if not os.path.isfile(args.bam):
        print(f"ERROR: BAM file not found: {args.bam}", file=sys.stderr)
        sys.exit(1)
    if not os.path.isfile(args.annotation):
        print(f"ERROR: Annotation file not found: {args.annotation}", file=sys.stderr)
        sys.exit(1)

    compute_cds_scaled_profile(
        bam_path=args.bam,
        annot_path=args.annotation,
        out_path=args.out,
        pct_min=args.pct_min,
        pct_max=args.pct_max,
        offset_nt=args.offset_nt,
    )


if __name__ == "__main__":
    main()
