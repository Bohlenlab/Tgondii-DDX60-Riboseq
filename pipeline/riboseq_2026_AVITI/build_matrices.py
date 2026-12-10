#!/usr/bin/env python3
"""Assemble RAW integer count matrices (+ read-stats table) from the per-sample outputs
of 13_count_CDS_5UTR.py and 10b_metagene_start_length.py.

The original DDX60 run only kept RPM in its wide tables (raw counts later had to be
reconstructed from RPM), so here raw counts are written explicitly.

usage: build_matrices.py <results_dir> <samples.tsv> <annotation.csv>
"""
import glob
import os
import sys

import pandas as pd

res, sheet, annot = sys.argv[1:4]
bamdir = os.path.join(res, "bam_transcriptome")
out = os.path.join(res, "counts")
os.makedirs(out, exist_ok=True)

order = pd.read_csv(sheet, sep="\t")["sample"].tolist()
ann = pd.read_csv(annot, dtype=str)
ann.columns = [c.strip().replace(" ", "_") for c in ann.columns]
gene = ann.set_index(ann["Transcript_ID"].str.strip())["Gene"].str.strip()


def sample_of(prefix):
    return prefix.replace("_nonrRNA_hs", "")


def wide(files, value_col, sample_from):
    cols = {}
    for f in files:
        d = pd.read_csv(f, sep="\t")
        s = sample_from(d, f)
        cols[s] = d.set_index("Transcript_ID")[value_col].astype(int)
    m = pd.DataFrame(cols).fillna(0).astype(int)
    missing = [s for s in order if s not in m.columns]
    if missing:
        sys.exit(f"missing samples in {value_col}: {missing}")
    m = m[order]
    m.insert(0, "Gene", gene.reindex(m.index).values)
    return m.rename_axis("Transcript_ID").reset_index()


cds_files = sorted(glob.glob(os.path.join(bamdir, "cds_utr_output", "*.cds_utr5_counts.tsv")))
by_sample = lambda d, f: sample_of(d["sample"].iloc[0])
wide(cds_files, "cds_raw_counts", by_sample).to_csv(os.path.join(out, "cds_raw_counts.tsv"), sep="\t", index=False)
wide(cds_files, "utr5_raw_counts", by_sample).to_csv(os.path.join(out, "utr5_raw_counts.tsv"), sep="\t", index=False)

tx_files = sorted(glob.glob(os.path.join(bamdir, "metagene_start_output", "*.transcript_counts.tsv")))
by_file = lambda d, f: sample_of(os.path.basename(f).replace(".transcript_counts.tsv", ""))
wide(tx_files, "raw_counts", by_file).to_csv(os.path.join(out, "whole_transcript_raw_counts.tsv"), sep="\t", index=False)

stats = pd.concat(pd.read_csv(f, sep="\t") for f in glob.glob(os.path.join(res, "per_sample", "*", "*.read_stats.tsv")))
st = stats.pivot(index="sample", columns="step", values="reads").reindex(order)
st = st[[c for c in stats["step"].unique()]]
st.to_csv(os.path.join(out, "read_stats_per_step.tsv"), sep="\t")
print(st.to_string())
print("matrices written to", out)
