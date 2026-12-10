#!/usr/bin/env python3
"""
C_build_cds_count_matrix.py
---------------------------
Assemble the CDS-restricted raw read-count matrix (coding transcripts only)
from the per-sample `*.transcript_counts.tsv` files produced by
13_count_CDS_5UTR.py (P-site offset 15 nt; reads counted within the CDS).

Columns are renamed to the standard replicate labels used throughout the
project (C1-4 = control batches by date; IAA1-4 = IAA batches by date), matching
the column order of the full-transcript matrix so the two are directly
comparable:
    batch order: 2025-07-02, 2025-07-25, 2025-07-31, 2025-08-01
Output: cds_raw_counts.tsv  (coding transcripts x 16 samples)
"""
import glob, os, re
import pandas as pd

ANALYSIS = "Analysis"
SAMPLE_SHEET = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config", "samples_rnaseq_DDX60.csv")
OUT = "Analysis/Xtails_unified/cds_raw_counts.tsv"

DATE_TO_REP = {"20250702": 1, "20250725": 2, "20250731": 3, "20250801": 4}

def load_counts(path):
    return pd.read_csv(path, sep="\t").set_index("Transcript_ID")["raw_counts"]

# ---- Ribo: condition + date parsed from filename ----
ribo = {}
for f in glob.glob(f"{ANALYSIS}/DDX60_*nonrRNA_hs.transcript_counts.tsv"):
    b = os.path.basename(f)
    cond = "C" if "CONTROL" in b else "IAA"
    date = re.search(r"_(\d{8})_", b).group(1)
    ribo[f"Ribo_{cond}{DATE_TO_REP[date]}"] = load_counts(f)

# ---- RNA: map 14442-AF-NN run_id -> date/condition via sample sheet ----
ss = pd.read_csv(SAMPLE_SHEET, comment="#")
# smart_id like '20250702_DDX60_CONTROL'; run_id like '14442-AF-47_S227_R1_001.fastq.gz'
rna_map = {}
for _, r in ss[ss["read_end"] == "R1"].iterrows():
    run = str(r["run_id"]).replace(".fastq.gz", "")
    date = re.search(r"(\d{8})", str(r["smart_id"])).group(1)
    cond = "C" if str(r["test_or_control"]).lower() == "control" else "IAA"
    rna_map[run] = f"RNA_{cond}{DATE_TO_REP[date]}"

rna = {}
for f in glob.glob(f"{ANALYSIS}/14442-AF-*.transcript_counts.tsv"):
    run = os.path.basename(f).replace(".trimmed.transcript_counts.tsv", "")
    if run in rna_map:
        rna[rna_map[run]] = load_counts(f)

order = ([f"Ribo_C{i}" for i in range(1, 5)] + [f"Ribo_IAA{i}" for i in range(1, 5)] +
         [f"RNA_C{i}"  for i in range(1, 5)] + [f"RNA_IAA{i}"  for i in range(1, 5)])
mat = pd.DataFrame({**ribo, **rna})
missing = [c for c in order if c not in mat.columns]
assert not missing, f"missing samples: {missing}"
mat = mat[order].fillna(0).astype(int)
mat.index.name = "Transcript_ID"
mat.to_csv(OUT, sep="\t")
print(f"Wrote {OUT}: {mat.shape[0]} coding transcripts x {mat.shape[1]} samples")
print("Per-sample CDS totals (millions):")
print((mat.sum() / 1e6).round(2).to_string())
