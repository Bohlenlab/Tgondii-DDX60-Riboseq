#!/usr/bin/env python3
"""Flag transcripts whose CDS coverage is concentrated in a few positions.

Rule: split each CDS into 50 equal-length bins and count P-sites per bin; a transcript is flagged in
a library if the two fullest bins hold more than TOP_FRAC of its CDS P-sites. Libraries with fewer
than MIN CDS P-sites are not evaluated, because the rule is trivially met at low counts. A
transcript flagged in at least one library of the run is removed from all libraries, so that
batch-matched pairs stay comparable. Flags are reported separately for bins inside the CDS and for
the bin containing the start codon, because an initiation peak can legitimately fill the first bin.

Inputs:  P-site tables of the run, ToxoDB annotation
Outputs: analysis/out_artefacts/ (flagged transcripts and per-library detail),
         figures/29_artefact_filter_metagenes.pdf (metagenes before and after removal)
Usage:   TG_ROOT=<project root> python3 Q_artefact_filter.py
"""
import os

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "Arial", "font.size": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .6,
                     "legend.frameon": False, "axes.titlesize": 7.5, "axes.titlelocation": "left"})
ROOT = os.environ["TG_ROOT"]   # project data root, see config/README (data layout)
P = f"{ROOT}/AVITI_2026-11_Riboseq"
O = f"{P}/analysis/out_artefacts"
os.makedirs(O, exist_ok=True)
NB, TOP_FRAC, MIN = 50, .80, 20
C_ET, C_IAA = "#257de0", "#f47230"

ann = pd.read_csv(f"{ROOT}/Annotation Toxoplasma.csv", dtype=str)
ann.columns = [c.strip().replace(" ", "_") for c in ann.columns]
ann = ann.apply(lambda c: c.str.strip())
ann = ann[ann.SO.str.lower() == "protein_coding_gene"].set_index("Transcript_ID")
CS = pd.to_numeric(ann.cds_start, errors="coerce").dropna().astype(int)
CE = pd.to_numeric(ann.cds_end, errors="coerce").reindex(CS.index).astype(int)
OKT = CS.index[(CE - CS + 1) >= 150]                    # >= 50 codons, so each bucket is >= 1 codon

# 2026 run only (CHX + harringtonine libraries)
RUNS = {"2026 CHX": (f"{P}/results", f"{P}/server/samples.tsv", "CHX"),
        "2026 Hari": (f"{P}/results", f"{P}/server/samples.tsv", "Hari-CHX")}
LIB, SHEET = {}, {}
for run, (res, sh, drug) in RUNS.items():
    s = pd.read_csv(sh, sep="\t")
    s = s[s.drug == drug].sort_values(["treatment", "batch"])
    SHEET[run] = s
    for smp in s["sample"]:
        d = pd.read_csv(f"{res}/psites/{smp}.psites.tsv.gz", sep="\t")
        d = d[d.length.between(25, 31) & d.Transcript_ID.isin(OKT)]
        LIB[(run, smp)] = d.groupby(["Transcript_ID", "psite"])["count"].sum().reset_index()

# ---------------------------------------------------------------- bucket test per library
rows = []
for (run, smp), d in LIB.items():
    cs, ce = d.Transcript_ID.map(CS).values, d.Transcript_ID.map(CE).values
    inc = (d.psite.values >= cs) & (d.psite.values <= ce)
    x = d[inc].copy()
    L = (x.Transcript_ID.map(CE) - x.Transcript_ID.map(CS) + 1).values
    x["bucket"] = np.minimum(((x.psite.values - x.Transcript_ID.map(CS).values) * NB) // L, NB - 1).astype(int)
    B = x.groupby(["Transcript_ID", "bucket"])["count"].sum().unstack(fill_value=0).reindex(columns=range(NB), fill_value=0)
    tot = B.sum(axis=1)
    srt = np.sort(B.values, axis=1)[:, ::-1]
    top2 = srt[:, :2].sum(axis=1) / tot.values
    order = np.argsort(-B.values, axis=1, kind="stable")[:, :2]
    rows.append(pd.DataFrame({"run": run, "sample": smp, "Transcript_ID": B.index, "cds_reads": tot.values,
                              "top2_frac": top2, "top_bucket1": order[:, 0] + 1, "top_bucket2": order[:, 1] + 1,
                              "top_bucket_frac": srt[:, 0] / tot.values}))
T = pd.concat(rows, ignore_index=True)
T["tested"] = T.cds_reads >= MIN
T["artefact"] = T.tested & (T.top2_frac > TOP_FRAC)
T["type"] = np.where(~T.artefact, "", np.where((T.top_bucket1 == 1) | (T.top_bucket2 == 1), "start", "internal"))
T.to_csv(f"{O}/bucket_test_per_library.tsv.gz", sep="\t", index=False, compression="gzip")

A = T[T.artefact]
flag = A.groupby("Transcript_ID").agg(n_libraries=("sample", "size"), runs=("run", lambda v: ",".join(sorted(set(v)))),
                                      types=("type", lambda v: ",".join(sorted(set(v)))),
                                      max_top2_frac=("top2_frac", "max"), max_cds_reads=("cds_reads", "max"),
                                      top_buckets=("top_bucket1", lambda v: ",".join(map(str, sorted(set(v))))))
flag["class"] = np.where(flag.types.str.contains("internal"), "internal", "start")
flag["product"] = ann.Gne_Product.reindex(flag.index).values
# share of all CDS reads these transcripts carry
for run in RUNS:
    t = T[T.run == run]
    flag[f"share_CDS_reads_{run}"] = (t[t.Transcript_ID.isin(flag.index)].groupby("Transcript_ID").cds_reads.sum()
                                      / t.cds_reads.sum()).reindex(flag.index)
flag = flag.sort_values(["class", "n_libraries", "max_cds_reads"], ascending=[True, False, False])
flag.to_csv(f"{O}/artefact_transcripts.tsv", sep="\t")
with pd.ExcelWriter(f"{O}/artefact_transcripts.xlsx") as xw:
    flag.to_excel(xw, sheet_name="flagged")
summ = T.groupby(["run", "sample"]).agg(transcripts_tested=("tested", "sum"), artefacts=("artefact", "sum"),
                                        internal=("type", lambda v: int((v == "internal").sum())),
                                        start=("type", lambda v: int((v == "start").sum())))
summ["CDS_reads_in_artefacts_pct"] = (T[T.artefact].groupby(["run", "sample"]).cds_reads.sum()
                                      / T.groupby(["run", "sample"]).cds_reads.sum() * 100).reindex(summ.index).fillna(0).round(2)
summ.to_csv(f"{O}/summary_per_library.tsv", sep="\t")
pd.set_option("display.width", 220)
print(summ.to_string())
print("\nflagged transcripts:", len(flag), flag["class"].value_counts().to_dict())
print(flag.head(40)[["n_libraries", "runs", "class", "max_top2_frac", "max_cds_reads", "top_buckets", "product"]].to_string())

# ---------------------------------------------------------------- metagenes before / after
REMOVE = {"all flags": set(flag.index), "internal only": set(flag.index[flag["class"] == "internal"])}


def metagenes(d, drop):
    d = d[~d.Transcript_ID.isin(drop)]
    cs, ce = d.Transcript_ID.map(CS), d.Transcript_ID.map(CE)
    rs, re_ = d.psite - cs, d.psite - (ce - 2)              # re_: 0 = first nt of the stop codon
    body = d[(rs >= 90) & (re_ < -90)]["count"].sum()       # CDS body (excl. first / last 30 codons)
    st = d[rs.between(-45, 75)].groupby(rs)["count"].sum().reindex(range(-45, 76), fill_value=0) / body * 1000
    sp = d[re_.between(-75, 30)].groupby(re_)["count"].sum().reindex(range(-75, 31), fill_value=0) / body * 1000
    L = (ce - cs + 1)
    cd = d[(L >= 600) & (rs >= 0) & (d.psite <= ce)]
    pct = (np.floor((cd.psite - cd.Transcript_ID.map(CS)) / (cd.Transcript_ID.map(CE) - cd.Transcript_ID.map(CS) + 1) * 100)).astype(int)
    sc = cd.groupby(pct)["count"].sum().reindex(range(100), fill_value=0)
    sc = sc / sc.loc[40:59].mean()
    return st, sp, sc


GW_MIN = 50   # gene-weighted: transcripts with >= 50 CDS-body P-sites in every library of the run


def metagenes_gw(d, keep):
    """each transcript scaled to its own CDS-body density (P-sites per nt), then averaged over transcripts"""
    d = d[d.Transcript_ID.isin(keep)]
    cs, ce = d.Transcript_ID.map(CS), d.Transcript_ID.map(CE)
    rs, re_ = d.psite - cs, d.psite - (ce - 2)
    inb = (rs >= 90) & (re_ < -90)
    dens = d[inb].groupby("Transcript_ID")["count"].sum() / (CE - CS + 1 - 180).reindex(keep)
    w = d["count"] / d.Transcript_ID.map(dens)
    n = len(keep)
    st = w[rs.between(-45, 75)].groupby(rs).sum().reindex(range(-45, 76), fill_value=0) / n
    sp = w[re_.between(-75, 30)].groupby(re_).sum().reindex(range(-75, 31), fill_value=0) / n
    L = ce - cs + 1
    m = (L >= 600) & (rs >= 0) & (d.psite <= ce)
    pct = np.floor(rs[m] / L[m] * 100).astype(int)
    sc = (w[m] / (L[m] / 100)).groupby(pct).sum().reindex(range(100), fill_value=0) / ((L >= 600).groupby(d.Transcript_ID).first().sum())
    sc = sc / sc.loc[40:59].mean()
    return st, sp, sc


GWKEEP = {}
for run in RUNS:
    bodies = []
    for smp in SHEET[run]["sample"]:
        d = LIB[(run, smp)]
        rs, re_ = d.psite - d.Transcript_ID.map(CS), d.psite - (d.Transcript_ID.map(CE) - 2)
        bodies.append(d[(rs >= 90) & (re_ < -90)].groupby("Transcript_ID")["count"].sum())
    B = pd.concat(bodies, axis=1).fillna(0)
    GWKEEP[run] = [t for t in B.index[(B >= GW_MIN).all(axis=1)] if t not in REMOVE["internal only"] and CE[t] - CS[t] + 1 >= 300]
    print(run, "gene-weighted transcripts:", len(GWKEEP[run]))
pd.Series({r: len(v) for r, v in GWKEEP.items()}).to_csv(f"{O}/geneweighted_n_transcripts.tsv", sep="\t")

MG = {}
for (run, smp), d in LIB.items():
    MG[("gene-weighted (filtered)", run, smp)] = metagenes_gw(d, GWKEEP[run])
for key, drop in [("before", set()), ("after: internal removed", REMOVE["internal only"])]:
    for (run, smp), d in LIB.items():
        MG[(key, run, smp)] = metagenes(d, drop)
src = []
for (key, run, smp), (st, sp, sc) in MG.items():
    for nm, v in [("start", st), ("stop", sp), ("scaledCDS", sc)]:
        src.append(pd.DataFrame({"set": key, "run": run, "sample": smp, "profile": nm, "pos": v.index, "value": v.values}))
pd.concat(src).to_csv(f"{O}/metagenes_before_after.tsv.gz", sep="\t", index=False, compression="gzip")

KEYS = ["before", "after: internal removed", "gene-weighted (filtered)"]
KL = {"before": "read-pooled", "after: internal removed": "read-pooled, filtered", "gene-weighted (filtered)": "gene-weighted"}
fig, ax = plt.subplots(9, 3, figsize=(7.4, 15), gridspec_kw={"hspace": 1.0, "wspace": .35})
for j, run in enumerate(RUNS):
    for i, nm in enumerate(["start", "scaledCDS", "stop"]):
        for k, key in enumerate(KEYS):
            a = ax[i * 3 + k, j]
            for tr, col in [("ETOH", C_ET), ("IAA", C_IAA)]:
                libs = SHEET[run][SHEET[run].treatment == tr]["sample"]
                M = pd.concat([MG[(key, run, l)][["start", "stop", "scaledCDS"].index(nm)] for l in libs], axis=1)
                a.fill_between(M.index, M.min(axis=1), M.max(axis=1), color=col, alpha=.2, lw=0)
                a.plot(M.index, M.mean(axis=1), color=col, lw=.7, label="EtOH" if tr == "ETOH" else "IAA")
            a.set_title(f"{run} · {nm} · {KL[key]}", fontsize=6.3)
            a.set_xlabel({"start": "P-site rel. to AUG (nt)", "stop": "P-site rel. to stop codon (nt)",
                          "scaledCDS": "position along CDS (%; CDS ≥ 600 nt)"}[nm], fontsize=6)
            if j == 0:
                a.set_ylabel({"start": "per 1,000 body P-sites", "stop": "per 1,000 body P-sites",
                              "scaledCDS": "density / 40–60 %"}[nm] if key != "gene-weighted (filtered)" else
                             {"start": "density / CDS body", "stop": "density / CDS body", "scaledCDS": "density / 40–60 %"}[nm], fontsize=6)
ax[0, 2].legend(loc="upper right", fontsize=6)
for i in range(3):                      # same y-axis for the two read-pooled rows
    for j in range(3):
        a1, a2 = ax[i * 3, j], ax[i * 3 + 1, j]
        lo, hi = min(a1.get_ylim()[0], a2.get_ylim()[0]), max(a1.get_ylim()[1], a2.get_ylim()[1])
        a1.set_ylim(lo, hi); a2.set_ylim(lo, hi)
fig.text(.01, .07, f"Artefact rule: CDS split into {NB} equal buckets; transcript flagged if the 2 fullest buckets hold > {TOP_FRAC:.0%} "
         f"of its CDS P-sites in any library with ≥ {MIN} CDS P-sites.\n'internal removed' = flagged transcripts whose top buckets "
         f"lie inside the CDS (not the AUG bucket) removed from all libraries. Mean of batch pairs, band = range.\n'gene-weighted' = each transcript (≥ {GW_MIN} CDS-body P-sites in every library of the run, artefacts removed) scaled to its own CDS-body density, then averaged.",
         fontsize=5.5, color="#444")
fig.savefig(f"{P}/figures/29_artefact_filter_metagenes.pdf", bbox_inches="tight")
fig.savefig(f"{O}/29_preview.png", bbox_inches="tight", dpi=140)
