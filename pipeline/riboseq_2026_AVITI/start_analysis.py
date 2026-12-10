#!/usr/bin/env python3
"""Start-codon (harringtonine) analysis from sparse P-site tables.

Per transcript and library (P-site offset 12, footprints 25-31 nt):
  mstart     P-sites at the annotated AUG (cds_start-1 .. cds_start+1)
  body       P-sites in the CDS body (cds_start+30 .. cds_end-30), i.e. elongating ribosomes
  utr5       P-sites upstream of cds_start-1
  ustart     P-sites at the AUGs of predicted upstream uORFs (+-1 nt), summed per transcript
             (uORF starts falling inside the mORF start window are excluded)
Outputs (results/start_codon/):
  matrix_{mstart,body,utr5,ustart}.tsv      raw counts, transcripts x libraries (-> DESeq2)
  uorf_start_counts.tsv                      per predicted uORF, raw counts at its start
  metagene_psite_start.tsv                   P-sites at -90..+90 nt from the AUG, per library
                                             (raw + per million CDS-body P-sites)
  peak_position_summary.tsv                  where the dominant P-site peak (-30..+30) of each
                                             well-covered transcript sits relative to the AUG
  utr5_psite_codons.tsv                      codon in the P-site for all 5'UTR P-sites, per library
                                             (AUG / near-cognate / other) -> start-codon stringency
  library_summary.tsv                        global start/body etc. per library

usage: start_analysis.py <psite_dir> <samples.tsv> <annotation.csv> <transcripts.fa> <uorfs.tsv> <outdir>
"""
import os
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

psdir, sheet, annot, fasta, uorfs, out = sys.argv[1:7]
os.makedirs(out, exist_ok=True)
samples = pd.read_csv(sheet, sep="\t")
order = samples["sample"].tolist()

# ---------------- annotation / sequences ----------------
ann = pd.read_csv(annot, dtype=str)
ann.columns = [c.strip().replace(" ", "_") for c in ann.columns]
for c in ann.columns:
    ann[c] = ann[c].astype(str).str.strip()
ann = ann[(ann["SO"].str.lower() == "protein_coding_gene")].copy()
ann["cds_start"] = pd.to_numeric(ann["cds_start"], errors="coerce")
ann["cds_end"] = pd.to_numeric(ann["cds_end"], errors="coerce")
ann = ann.dropna(subset=["cds_start", "cds_end"])
ann = ann[ann["cds_end"] > ann["cds_start"]]
cs = dict(zip(ann["Transcript_ID"], ann["cds_start"].astype(int)))
ce = dict(zip(ann["Transcript_ID"], ann["cds_end"].astype(int)))
gene = dict(zip(ann["Transcript_ID"], ann["Gene"]))
txs = sorted(cs)

seqs, cur, buf = {}, None, []
with open(fasta) as fh:
    for line in fh:
        if line.startswith(">"):
            if cur:
                seqs[cur] = "".join(buf).upper()
            cur = line[1:].strip().replace('"', "").split("|")[0].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if cur:
        seqs[cur] = "".join(buf).upper()

uo = pd.read_csv(uorfs, sep="\t")
uo = uo[uo["uorf_type"] == "upstream_uORF"].copy()
uo["uorf_id"] = uo["Transcript_ID"] + "_u" + uo["uorf_index"].astype(str)
ustarts = defaultdict(list)
for t, s, uid in zip(uo["Transcript_ID"], uo["uorf_start_nt"].astype(int), uo["uorf_id"]):
    if t in cs and abs(s - cs[t]) > 1:
        ustarts[t].append((s, uid))

NEAR = {"CUG", "GUG", "UUG", "ACG", "AUA", "AUU", "AUC", "AAG", "AGG"}


def codon_class(cod):
    cod = cod.replace("T", "U")
    if cod == "AUG":
        return "AUG"
    if cod in NEAR:
        return "near_cognate"
    return "other"


W = 90
mats = {k: {} for k in ["mstart", "body", "utr5", "ustart"]}
uorf_counts = {}
meta_raw, meta_norm, peaks, codons, libsum = {}, {}, [], [], []

for s in order:
    f = os.path.join(psdir, f"{s}.psites.tsv.gz")
    d = pd.read_csv(f, sep="\t")
    d = d.groupby(["Transcript_ID", "psite"], as_index=False)["count"].sum()
    d = d[d["Transcript_ID"].isin(cs)]
    d["cs"] = d["Transcript_ID"].map(cs)
    d["ce"] = d["Transcript_ID"].map(ce)
    d["rel"] = d["psite"] - d["cs"]

    is_m = d["rel"].between(-1, 1)
    is_b = (d["psite"] >= d["cs"] + 30) & (d["psite"] <= d["ce"] - 30)
    is_u = d["rel"] < -1
    for k, m in [("mstart", is_m), ("body", is_b), ("utr5", is_u)]:
        mats[k][s] = d[m].groupby("Transcript_ID")["count"].sum().reindex(txs, fill_value=0)

    # uORF starts
    pos = {(t, p): c for t, p, c in zip(d["Transcript_ID"], d["psite"], d["count"])}
    uc, us = {}, defaultdict(int)
    for t, lst in ustarts.items():
        for st, uid in lst:
            v = pos.get((t, st - 1), 0) + pos.get((t, st), 0) + pos.get((t, st + 1), 0)
            uc[uid] = v
            us[t] += v
    uorf_counts[s] = pd.Series(uc)
    mats["ustart"][s] = pd.Series(us, dtype=float).reindex(txs, fill_value=0).astype(int)

    # metagene around AUG
    body_tot = mats["body"][s].sum()
    win = d[d["rel"].between(-W, W)].groupby("rel")["count"].sum().reindex(range(-W, W + 1), fill_value=0)
    meta_raw[s] = win
    meta_norm[s] = win / body_tot * 1e6

    # dominant peak position per transcript in -30..+30 (needs >= 20 P-sites in window)
    w = d[d["rel"].between(-30, 30)]
    g = w.groupby("Transcript_ID")
    tot = g["count"].sum()
    idx = w.loc[g["count"].idxmax()].set_index("Transcript_ID")["rel"]
    ok = tot[tot >= 20].index
    rel = idx.reindex(ok)
    peaks.append({
        "sample": s, "n_transcripts": len(rel),
        "peak_at_AUG(-1..+1)": float(rel.between(-1, 1).mean()),
        "peak_upstream(<-1)": float((rel < -1).mean()),
        "peak_downstream(>+1)": float((rel > 1).mean()),
        "peak_downstream_in_frame": float(((rel > 1) & (rel % 3 == 0)).mean()),
    })

    # P-site codons in 5'UTRs
    u = d[is_u]
    cc = defaultdict(int)
    for t, p, c in zip(u["Transcript_ID"], u["psite"], u["count"]):
        sq = seqs.get(t)
        if sq is None or p < 1 or p + 2 > len(sq):
            continue
        cc[codon_class(sq[p - 1:p + 2])] += c
    totc = sum(cc.values()) or 1
    codons.append({"sample": s, **{f"{k}_frac": cc[k] / totc for k in ["AUG", "near_cognate", "other"]},
                   "utr5_psites": totc})

    libsum.append({
        "sample": s, "psites_total": int(d["count"].sum()),
        "mstart": int(mats["mstart"][s].sum()), "body": int(body_tot),
        "utr5": int(mats["utr5"][s].sum()), "ustart": int(mats["ustart"][s].sum()),
    })
    print("done", s, flush=True)


def write_mat(m, name):
    df = pd.DataFrame(m)[order]
    df.insert(0, "Gene", [gene.get(t, "") for t in df.index])
    df.rename_axis("Transcript_ID").reset_index().to_csv(os.path.join(out, name), sep="\t", index=False)


for k in mats:
    write_mat(mats[k], f"matrix_{k}.tsv")
ucs = pd.DataFrame(uorf_counts).fillna(0).astype(int)[order]
ucs = uo.set_index("uorf_id")[["Transcript_ID", "uorf_start_nt", "uorf_length_nt", "kozak_score", "kozak_context"]] \
    .join(ucs, how="inner")
ucs.rename_axis("uorf_id").reset_index().to_csv(os.path.join(out, "uorf_start_counts.tsv"), sep="\t", index=False)

mr = pd.DataFrame(meta_raw)[order].add_suffix("_raw")
mn = pd.DataFrame(meta_norm)[order].add_suffix("_perM_body")
pd.concat([mr, mn], axis=1).rename_axis("psite_rel_AUG").to_csv(os.path.join(out, "metagene_psite_start.tsv"), sep="\t")

ls = pd.DataFrame(libsum).merge(samples, on="sample")
ls["mstart_per_body"] = ls["mstart"] / ls["body"]
ls["ustart_per_mstart"] = ls["ustart"] / ls["mstart"]
ls["utr5_per_body"] = ls["utr5"] / ls["body"]
ls.to_csv(os.path.join(out, "library_summary.tsv"), sep="\t", index=False)
pd.DataFrame(peaks).merge(samples, on="sample").to_csv(os.path.join(out, "peak_position_summary.tsv"), sep="\t", index=False)
pd.DataFrame(codons).merge(samples, on="sample").to_csv(os.path.join(out, "utr5_psite_codons.tsv"), sep="\t", index=False)
print(ls.to_string())
