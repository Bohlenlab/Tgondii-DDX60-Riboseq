#!/usr/bin/env python3
"""Gene-ontology rank tests for the start-codon and TE outcomes.

Each GO term is tested with a two-sided Mann-Whitney test of its genes against all other genes,
with Benjamini-Hochberg adjustment; secretory and membrane classes are summarised separately.

Inputs:  analysis/out_features/features_per_transcript.tsv (X_start_TE_features.py), external_GO/
Outputs: analysis/out_features/GO_rank_{start,TE}.tsv, GO_secretory_summary.tsv
Usage:   python3 Y_start_TE_GO.py
"""
import gzip
import os
import re
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = os.environ["TG_ROOT"]   # project data root, see config/README (data layout)
P = f"{ROOT}/AVITI_2026-11_Riboseq"
O = f"{P}/analysis/out_features"
C_START, C_TE, C_GREY = "#ed7e20", "#2f74b5", "#c6c6c6"
gid = lambda t: re.match(r"(TGME49_\d+)", t).group(1)

F = pd.read_csv(f"{O}/features_per_transcript.tsv", sep="\t", index_col=0)
COR = pd.read_csv(f"{O}/feature_correlations.tsv", sep="\t")
Q = pd.read_csv(f"{O}/quintiles.tsv", sep="\t")
START, TE = "start", "TE (placeholder RNA)"

# ------------------------------------------------------------------ GO
obo, names, nsp, cur = defaultdict(set), {}, {}, None
for line in open(f"{P}/external_GO/go-basic.obo"):
    line = line.strip()
    if line == "[Term]":
        cur = None
    elif line.startswith("id: GO:"):
        cur = line[4:]
    elif cur and line.startswith("name: "):
        names[cur] = line[6:]
    elif cur and line.startswith("namespace: "):
        nsp[cur] = line[11:]
    elif cur and line.startswith("is_a: "):
        obo[cur].add(line[6:16])
    elif cur and line.startswith("relationship: part_of "):
        obo[cur].add(line[22:32])
anc = {}


def ancestors(t):
    if t not in anc:
        s = {t}
        for p in obo.get(t, ()):
            s |= ancestors(p)
        anc[t] = s
    return anc[t]


g2go = defaultdict(set)
with gzip.open(f"{P}/external_GO/uniprot_ME49_go.tsv.gz", "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    for line in fh:
        f = dict(zip(hdr, line.rstrip("\n").split("\t")))
        loci = set(re.findall(r"TGME49_\d+", f.get("Gene Names", "") + " " + f.get("Gene Names (ordered locus)", "")))
        for l in loci:
            for g in [g.strip() for g in f.get("Gene Ontology IDs", "").split(";") if g.strip()]:
                g2go[l] |= ancestors(g)

GO_RES = {}
for lab, col, tag in [("start-codon accumulation", START, "start"), ("TE change (placeholder RNA)", TE, "TE")]:
    y = F[col].dropna()
    y.index = [gid(t) for t in y.index]
    y = y.groupby(level=0).mean()
    ann_g = [g for g in y.index if g in g2go]
    t2g = defaultdict(set)
    for g in ann_g:
        for t in g2go[g]:
            t2g[t].add(g)
    rows = []
    for t, G in t2g.items():
        if not 10 <= len(G) <= 500 or t in ("GO:0008150", "GO:0003674", "GO:0005575"):
            continue
        inn, out = y[list(G)], y.drop(list(G))
        rows.append({"GO": t, "term": names.get(t, ""), "namespace": nsp.get(t, ""), "n": len(G),
                     "median_in_term": inn.median(), "median_other": out.median(),
                     "delta_median": inn.median() - out.median(), "p": stats.mannwhitneyu(inn, out).pvalue})
    R = pd.DataFrame(rows)
    R["padj"] = multipletests(R.p, method="fdr_bh")[1]
    R = R.sort_values("p")
    R.to_csv(f"{O}/GO_rank_{tag}.tsv", sep="\t", index=False)
    GO_RES[col] = R
    print(f"\n=== GO rank test, {lab}  ({len(ann_g)}/{len(y)} genes with GO; {len(R)} terms)")
    print(R.head(14)[["term", "namespace", "n", "median_in_term", "median_other", "padj"]].round(3).to_string(index=False))
    print(f"terms with padj < 0.05: {(R.padj < .05).sum()}")

# ------------------------------------------------------------------ secretory / membrane classes
SEC_TERMS = {"GO:0005576": "extracellular region", "GO:0020003": "symbiont-containing vacuole",
             "GO:0020008": "rhoptry", "GO:0020026": "merozoite dense granule", "GO:0016020": "membrane",
             "GO:0005783": "endoplasmic reticulum", "GO:0005794": "Golgi apparatus", "GO:0020009": "microneme"}
sec_rows = []
for col, tag in [(START, "start"), (TE, "TE")]:
    y = F[col].dropna()
    y.index = [gid(t) for t in y.index]
    y = y.groupby(level=0).mean()
    for t, lab in SEC_TERMS.items():
        G = [g for g in y.index if g in g2go and t in g2go[g]]
        if len(G) < 10:
            continue
        inn, out = y[G], y.drop(G)
        sec_rows.append({"outcome": tag, "GO": t, "term": lab, "n": len(G), "median_in_term": inn.median(),
                         "median_other": out.median(), "p": stats.mannwhitneyu(inn, out).pvalue})
    for key, lab in [("signal peptide (SignalP, ToxoDB)", "signal peptide"), ("transmembrane (ToxoDB)", "transmembrane")]:
        d = pd.concat([F[key], F[col]], axis=1).dropna()
        a, b = d[d[key] == 1][col], d[d[key] == 0][col]
        sec_rows.append({"outcome": tag, "GO": "-", "term": lab, "n": len(a), "median_in_term": a.median(),
                         "median_other": b.median(), "p": stats.mannwhitneyu(a, b).pvalue})
SEC = pd.DataFrame(sec_rows)
SEC["padj"] = SEC.groupby("outcome").p.transform(lambda p: multipletests(p, method="fdr_bh")[1])
SEC.to_csv(f"{O}/GO_secretory_summary.tsv", sep="\t", index=False)
print("\n=== secretory / membrane classes")
print(SEC.round(4).to_string(index=False))
print("wrote GO rank tests to", O)
