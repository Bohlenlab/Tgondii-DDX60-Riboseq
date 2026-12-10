#!/usr/bin/env python3
"""
A_reconstruct_counts_from_rpm.py
--------------------------------
Recover the *full-transcript* raw read-count matrix from the RPM-normalised
table `all_transcripts_rpm_wide.xlsx`, which is the count source behind the
original DDX60 heatmap/volcano figures. The raw BAM/FASTQ files are no longer
available, so the counts are reconstructed from the RPM values.

Principle
---------
RPM_i = raw_i * (1e6 / total_reads).  Every RPM in a sample column is therefore
an integer multiple of a fixed "quantum" u = 1e6 / total_reads, where u is the
RPM contributed by a single read. The smallest non-zero RPM in a column equals
that quantum (some transcript has exactly 1 read), so:

    total_reads = 1e6 / min_nonzero_RPM
    raw_i       = round(RPM_i / min_nonzero_RPM)

Validation built in:
  * residual of RPM_i/u from the nearest integer must be ~0 for ALL transcripts;
  * odd reconstructed counts must exist (proves the quantum is 1 read, not 2+);
  * inferred library size must exceed the CDS-only total for the same sample.
"""
import sys
import numpy as np
import pandas as pd

RPM_XLSX = "Analysis/Xtails/all_transcripts_rpm_wide.xlsx"
SHEET    = "all_transcripts_rpm_wide"
OUT_RAW  = "Analysis/Xtails_unified/full_transcript_raw_counts.tsv"
OUT_LIB  = "Analysis/Xtails_unified/inferred_library_sizes.tsv"

RIBO = [f"Ribo_C{i}" for i in range(1, 5)] + [f"Ribo_IAA{i}" for i in range(1, 5)]
RNA  = [f"RNA_C{i}"  for i in range(1, 5)] + [f"RNA_IAA{i}"  for i in range(1, 5)]
COLS = RIBO + RNA

def reconstruct(col_values):
    x = col_values.astype(float)
    nz = x[x > 0]
    u = nz.min()                      # RPM of a single read
    ratio = x / u
    resid = np.abs(ratio - np.round(ratio))
    raw = np.round(ratio).astype(np.int64)
    total = 1e6 / u
    odd_exist = bool((raw % 2 == 1).any())
    return raw, total, resid.max(), odd_exist

def main():
    d = pd.read_excel(RPM_XLSX, SHEET)
    missing = [c for c in COLS if c not in d.columns]
    if missing:
        sys.exit(f"ERROR: missing expected columns: {missing}")

    out = pd.DataFrame({"Transcript_ID": d["Transcript_ID"].astype(str).str.strip()})
    if "Gene" in d.columns:
        out["Gene"] = d["Gene"]
    lib_rows = []
    print(f"{'sample':10s} {'inferred_total':>15s} {'max_int_resid':>13s} {'odd_counts?':>11s}")
    for c in COLS:
        raw, total, maxr, odd = reconstruct(d[c].values)
        out[c] = raw
        lib_rows.append({"sample": c, "inferred_total_reads": int(round(total)),
                         "max_integer_residual": maxr, "odd_counts_present": odd,
                         "sum_reconstructed": int(raw.sum())})
        flag = "" if (maxr < 1e-3 and odd) else "   <-- CHECK"
        print(f"{c:10s} {total:15,.0f} {maxr:13.2e} {str(odd):>11s}{flag}")

    out.to_csv(OUT_RAW, sep="\t", index=False)
    pd.DataFrame(lib_rows).to_csv(OUT_LIB, sep="\t", index=False)
    print(f"\nWrote {OUT_RAW}  ({len(out)} transcripts x {len(COLS)} samples)")
    print(f"Wrote {OUT_LIB}")

    # ---- sanity vs CDS-only totals (full-transcript must be >= CDS-only) ----
    cds = {"Ribo_C1": ("DDX60_CONTROL_20250702_S21", 3670545),
           "Ribo_IAA1": ("DDX60_IAA_20250702_S22", 8418592)}
    print("\nSanity check (inferred full-transcript total vs CDS-only total):")
    for c, (name, cds_t) in cds.items():
        inf = lib_rows[COLS.index(c)]["inferred_total_reads"]
        ok = "OK" if inf >= cds_t else "WARNING < CDS"
        print(f"  {c:10s} ({name}): full={inf:,}  CDS={cds_t:,}  -> {ok}")

if __name__ == "__main__":
    main()
