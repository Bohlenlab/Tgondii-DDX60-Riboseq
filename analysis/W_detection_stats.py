#!/usr/bin/env python3
"""Collect the size and the inclusion criterion of every transcript and uORF set used in the figures.

Inputs:  P-site tables, ToxoDB annotation, the per-set tables written by the analysis scripts
Outputs: analysis/out_initiation/detection_stats.tsv
Usage:   TG_ROOT=<project root> python3 W_detection_stats.py
"""
import os

import numpy as np
import pandas as pd

ROOT = os.environ["TG_ROOT"]   # project data root, see config/README (data layout)
P = f"{ROOT}/AVITI_2026-11_Riboseq"
sheet = pd.read_csv(f"{P}/server/samples.tsv", sep="\t"); sheet = sheet[sheet.drug == "CHX"]
ART = set(pd.read_csv(f"{P}/analysis/out_artefacts/artefact_transcripts.tsv", sep="\t").Transcript_ID)
ann = pd.read_csv(f"{ROOT}/Annotation Toxoplasma.csv", dtype=str)
ann.columns = [c.strip().replace(" ", "_") for c in ann.columns]
ann = ann.apply(lambda c: c.str.strip())
pc = ann[ann.SO.str.lower() == "protein_coding_gene"].set_index("Transcript_ID")
CS = pd.to_numeric(pc.cds_start, errors="coerce").dropna().astype(int)
CE = pd.to_numeric(pc.cds_end, errors="coerce").reindex(CS.index).astype(int)
rows = []
def add(set_, cutoff, n, unit="transcripts", used_in=""):
    rows.append({"set": set_, "cutoff": cutoff, "n": n, "unit": unit, "used in": used_in})

add("protein-coding transcripts in ToxoDB-68 annotation", "SO = protein_coding_gene", len(pc))
add("  with CDS coordinates", "cds_start / cds_end annotated", len(CS))
add("artefact transcripts removed", "top 2 of 50 CDS bins > 80 % of CDS P-sites in any of 12 libraries with >= 20 CDS P-sites", len(ART), used_in="all")
lib_tot, body = {}, {}
for s in sheet["sample"]:
    d = pd.read_csv(f"{P}/results/psites/{s}.psites.tsv.gz", sep="\t")
    d = d[d.length.between(25, 31) & d.Transcript_ID.isin(CS.index) & ~d.Transcript_ID.isin(ART)]
    rel = d.psite - d.Transcript_ID.map(CS); rel_end = d.psite - d.Transcript_ID.map(CE)
    lib_tot[s] = d.groupby("Transcript_ID")["count"].sum()
    body[s] = d[(rel >= 30) & (rel_end <= -30)].groupby("Transcript_ID")["count"].sum()
T = pd.DataFrame(lib_tot).fillna(0); B = pd.DataFrame(body).reindex(T.index).fillna(0)
for s in sheet["sample"]:
    add(f"P-sites, {s}", "25-31 nt, sense strand, protein-coding transcripts, artefacts removed", int(T[s].sum()), "P-sites")
add("transcripts with >= 1 P-site", "in any CHX library", int((T.sum(1) > 0).sum()))
add("transcripts with >= 1 P-site in every library", "all 6 CHX libraries", int((T > 0).all(1).sum()))
add("transcripts with >= 10 CDS-body P-sites (mean)", "mean over 6 libraries; CDS body = AUG+30 .. stop-30", int((B.mean(1) >= 10).sum()), used_in="size factors; Fig. 6e/g pre-filter")
add("transcripts with >= 100 CDS-body P-sites (mean)", "mean over 6 libraries", int((B.mean(1) >= 100).sum()))
sv = open(f"{P}/analysis/out_initiation/summary.txt").read().split("\n")[0]
add("Fig. 6c, 6d, ED 6d-f transcript set", "CDS >= 600 nt, 5'UTR and 3'UTR >= 50 nt, >= 30 CDS P-sites in every library", int(sv.split()[-1]), used_in="Fig. 6c, d; ED 6d, e, f")
for tag, fig in [("mORF", "Fig. 6e"), ("uORF", "Fig. 6g")]:
    x = pd.read_csv(f"{P}/analysis/out_uorf/per_transcript_start_vs_body_{tag}.tsv", sep="\t")
    add(f"{fig} per-transcript set ({'main-ORF AUG' if tag == 'mORF' else 'translated-uORF AUGs'})",
        ">= 3 start-codon P-sites summed over 6 libraries and mean CDS-body P-sites >= 10" + ("" if tag == "mORF" else "; mRNAs with >= 1 translated uORF"),
        len(x), used_in=fig)
U = pd.read_csv(f"{ROOT}/toxo_uorfs.tsv", sep="\t")
U = U[(U.uorf_type == "upstream_uORF") & U.Transcript_ID.isin(CS.index) & ~U.Transcript_ID.isin(ART)]
add("predicted upstream uORFs (AUG-initiated, entirely in the 5'UTR)", "toxo_uorfs.tsv, type upstream_uORF", len(U), "uORFs")
add("  ... in transcripts", "", U.Transcript_ID.nunique())
TU = pd.read_csv(f"{P}/analysis/out_uorf/uorfs_with_psites.tsv", sep="\t", index_col=0)
add("uORFs with >= 1 P-site", "pooled over 6 CHX libraries, uAUG .. last sense codon", len(TU), "uORFs")
c1 = TU.uorf_length_aa >= 6; c2 = TU.psites >= 10; c3 = TU.codons_covered >= 3; c4 = TU.frame0_frac >= .5
add("  + >= 6 codons", "", int(c1.sum()), "uORFs")
add("  + >= 10 P-sites", "", int((c1 & c2).sum()), "uORFs")
add("  + >= 3 codons covered", "", int((c1 & c2 & c3).sum()), "uORFs")
add("  + >= 50 % of P-sites in frame 0 = translated uORFs", "", int(TU.translated.sum()), "uORFs", "Fig. 6f, g, h; ED 6f")
add("  ... in mRNAs", "", TU[TU.translated].Transcript_ID.nunique(), used_in="Fig. 6g, h")
D = pd.DataFrame(rows)
D.to_csv(f"{P}/analysis/out_initiation/detection_stats.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 110)
print(D.to_string(index=False))
