#!/usr/bin/env python3
"""Decompose the depletion-induced change in 5'UTR and early-CDS P-sites by position class.

The transcript set and the gene weighting are those of the region analysis: per transcript, the
counts of a class are divided by the region length and by the CDS-body density, then averaged over
transcripts, so that the classes add up to the value of the whole region.

5'UTR P-sites (P-site <= AUG - 4), first match wins:
  uAUG             P-site within -1..+1 of any upstream AUG, any frame
  translated uORF  inside a uORF called translated (S_uorf_analysis.py), uAUG to stop
  other uAUG-ORF   inside any other ORF starting at an upstream AUG, including overlapping uORFs
                   and N-terminal extensions
  no uAUG-ORF      5'UTR positions covered by no AUG-initiated ORF
Early-CDS P-sites (codons 2-10, AUG + 3 .. + 29):
  dAUG in frame / out of frame   P-site within -1..+1 of a downstream AUG
  frame 0 / frame +1/+2          all other P-sites, by frame relative to the main AUG

Each class is also compared with the share of the increase expected if the increase were spread
uniformly over the region, per batch-matched pair. Peaks at internal AUGs are quantified in and out
of frame as a control, since only initiation can produce an out-of-frame peak.

Inputs:  P-site tables, ToxoDB annotation, translated uORFs, artefact list
Outputs: analysis/out_initiation/, figures/32_initiation_decomposition.pdf
Usage:   TG_ROOT=<project root> python3 V_initiation_decomposition.py
"""
import os

import matplotlib
import numpy as np
import pandas as pd
from scipy import stats

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "Arial", "font.size": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7,
                     "legend.frameon": False, "axes.titlesize": 7.5})
ROOT = os.environ["TG_ROOT"]   # project data root, see config/README (data layout)
P = f"{ROOT}/AVITI_2026-11_Riboseq"
O = f"{P}/analysis/out_initiation"
os.makedirs(O, exist_ok=True)
CTRL, IAA = "#2f74b5", "#ed7e20"

sheet = pd.read_csv(f"{P}/server/samples.tsv", sep="\t")
sheet = sheet[sheet.drug == "CHX"].sort_values(["treatment", "batch"]).reset_index(drop=True)
ART = set(pd.read_csv(f"{P}/analysis/out_artefacts/artefact_transcripts.tsv", sep="\t").Transcript_ID)
ann = pd.read_csv(f"{ROOT}/Annotation Toxoplasma.csv", dtype=str)
ann.columns = [c.strip().replace(" ", "_") for c in ann.columns]
ann = ann.apply(lambda c: c.str.strip())
ann = ann[ann.SO.str.lower() == "protein_coding_gene"].set_index("Transcript_ID")
CS = pd.to_numeric(ann.cds_start, errors="coerce").dropna().astype(int)
CE = pd.to_numeric(ann.cds_end, errors="coerce").reindex(CS.index).astype(int)
SEQ, cur, buf = {}, None, []
for line in open(f"{ROOT}/Tgondii_transcripts_clean.fa"):
    if line.startswith(">"):
        if cur:
            SEQ[cur] = "".join(buf).upper()
        cur = line[1:].strip().replace('"', "").split("|")[0].split()[0]; buf = []
    else:
        buf.append(line.strip())
SEQ[cur] = "".join(buf).upper()
TL = pd.Series({k: len(v) for k, v in SEQ.items()}).reindex(CS.index)

LIB = {}
for s in sheet["sample"]:
    d = pd.read_csv(f"{P}/results/psites/{s}.psites.tsv.gz", sep="\t")
    d = d[d.length.between(25, 31) & d.Transcript_ID.isin(CS.index) & ~d.Transcript_ID.isin(ART)]
    LIB[s] = d.groupby(["Transcript_ID", "psite"], as_index=False)["count"].sum()

tx = CS.index[~CS.index.isin(ART) & TL.notna()]
cand = [t for t in tx if CE[t] - CS[t] + 1 >= 600 and CS[t] - 1 >= 50 and TL[t] - CE[t] >= 50]
cdsc = pd.concat([d[(d.psite >= d.Transcript_ID.map(CS)) & (d.psite <= d.Transcript_ID.map(CE))].groupby("Transcript_ID")["count"].sum()
                  .rename(s) for s, d in LIB.items()], axis=1)
K = [t for t in cand if t in cdsc.index and (cdsc.loc[t].fillna(0) >= 30).all()]
print("transcripts:", len(K), "| AUG at annotated start:", np.mean([SEQ[t][CS[t] - 1:CS[t] + 2] == "ATG" for t in K]).round(3))

STOPS = {"TAA", "TAG", "TGA"}
tr_u = pd.read_csv(f"{P}/analysis/out_uorf/uorfs_with_psites.tsv", sep="\t", index_col=0)
tr_u = tr_u[tr_u.translated]
TRU = {}
for _, r in tr_u.iterrows():
    TRU.setdefault(r.Transcript_ID, []).append((int(r.uorf_start_nt), int(r.uorf_end_nt)))

# ---- position classes per transcript (1-based positions)
U_CLASSES = ["uAUG", "translated uORF", "other uAUG-ORF", "no uAUG-ORF"]
E_CLASSES = ["dAUG in frame", "dAUG out of frame", "frame 0", "frame +1/+2"]
ucls, ecls, info = {}, {}, []
INT_IN, INT_OUT, UAUGS = {}, {}, {}
for t in K:
    s, cs, ce = SEQ[t], CS[t], CE[t]
    L5 = cs - 4
    lab = np.full(L5 + 1, 3, dtype=np.int8)                  # index = position (1..L5); 3 = no uAUG-ORF
    uaugs = [p for p in range(1, cs) if s[p - 1:p + 2] == "ATG"]
    for p in uaugs:
        q = p
        while q + 2 <= len(s) and s[q - 1:q + 2] not in STOPS:
            q += 3
        lo, hi = p, min(q + 2, L5)
        if lo <= L5:
            lab[lo:hi + 1] = np.minimum(lab[lo:hi + 1], 2)
    for (a, b) in TRU.get(t, []):
        lab[a:min(b, L5) + 1] = np.minimum(lab[a:min(b, L5) + 1], 1)
    for p in uaugs:
        lab[max(p - 1, 1):min(p + 1, L5) + 1] = 0
    ucls[t] = lab
    # early CDS: positions cs+3 .. cs+29
    e = np.where((np.arange(cs + 3, cs + 30) - cs) % 3 == 0, 2, 3).astype(np.int8)
    daug = [p for p in range(cs + 1, cs + 31) if s[p - 1:p + 2] == "ATG"]
    has_oof = False
    for p in daug:
        inf = (p - cs) % 3 == 0
        has_oof |= (not inf) and p <= cs + 29
        for q in range(p - 1, p + 2):
            if cs + 3 <= q <= cs + 29:
                e[q - cs - 3] = 0 if inf else 1
    ecls[t] = e
    # internal AUGs in the CDS body (for the peak analysis), >= 30 nt from both ends
    body_aug = [p for p in range(cs + 30, ce - 60) if s[p - 1:p + 2] == "ATG"]
    INT_IN[t] = [p for p in body_aug if (p - cs) % 3 == 0]
    INT_OUT[t] = [p for p in body_aug if (p - cs) % 3 != 0]
    UAUGS[t] = [p for p in uaugs if 16 <= p <= cs - 20]
    info.append({"Transcript_ID": t, "utr5_len": cs - 1, "n_uAUG": len(uaugs), "translated_uORF": t in TRU,
                 "oof_AUG_codons2_10": has_oof})
INFO = pd.DataFrame(info).set_index("Transcript_ID")
INFO["utr5_group"] = np.where(INFO.translated_uORF, "translated uORF", np.where(INFO.n_uAUG > 0, "uAUG, no translated uORF", "no uAUG"))
print(INFO.utr5_group.value_counts().to_string(), "\n", INFO.oof_AUG_codons2_10.value_counts().to_string())

# ---- random expectation: fraction of positions of each class per transcript (footprints placed uniformly within
#      each transcript's 5'UTR / codons 2-10, keeping the transcript's own total density)
FU = np.array([np.bincount(ucls[t][1:], minlength=4)[:4] / (CS[t] - 4) for t in K])
FE = np.array([np.bincount(ecls[t], minlength=4)[:4] / 27 for t in K])
EXP = []
# ---- per library, gene-weighted components
Kx = pd.Index(K)
blen = ((CE[Kx] - 30) - (CS[Kx] + 30) + 1).values
rows, grp_rows, peak_rows = [], [], []
for smp, d in LIB.items():
    d = d[d.Transcript_ID.isin(Kx)]
    g = dict(tuple(d.groupby("Transcript_ID")))
    U = np.zeros((len(K), 4)); E = np.zeros((len(K), 4)); bd = np.zeros(len(K))
    pk = {"in": np.zeros(2), "out": np.zeros(2), "uAUG": np.zeros(2)}
    for i, t in enumerate(K):
        x = g.get(t)
        if x is None:
            continue
        cs, ce = CS[t], CE[t]
        pos, cnt = x.psite.values, x["count"].values
        bd[i] = cnt[(pos >= cs + 30) & (pos <= ce - 30)].sum() / blen[i]
        m = pos <= cs - 4
        U[i] = np.bincount(ucls[t][pos[m]], weights=cnt[m], minlength=4)[:4]
        m = (pos >= cs + 3) & (pos <= cs + 29)
        E[i] = np.bincount(ecls[t][pos[m] - cs - 3], weights=cnt[m], minlength=4)[:4]
        cov = np.zeros(len(SEQ[t]) + 40); np.add.at(cov, pos, cnt)
        for key, plist in [("in", INT_IN[t]), ("out", INT_OUT[t]), ("uAUG", UAUGS[t])]:
            for p in plist:
                pk[key][0] += cov[p - 1:p + 2].sum()
                pk[key][1] += cov[p - 15:p - 3].sum() + cov[p + 4:p + 16].sum()
    L5 = (CS[Kx] - 4).values
    Ud = U / L5[:, None] / bd[:, None]
    Ed = E / 27 / bd[:, None]
    r = {"sample": smp}
    for j, c in enumerate(U_CLASSES):
        r[f"5UTR|{c}"] = Ud[:, j].mean()
    for j, c in enumerate(E_CLASSES):
        r[f"cds2-10|{c}"] = Ed[:, j].mean()
    rows.append(r)
    ex = {"sample": smp}
    for j, c in enumerate(U_CLASSES):
        ex[f"5UTR|{c}"] = (Ud.sum(1) * FU[:, j]).mean()
    for j, c in enumerate(E_CLASSES):
        ex[f"cds2-10|{c}"] = (Ed.sum(1) * FE[:, j]).mean()
    EXP.append(ex)
    tot5 = pd.Series(Ud.sum(1), index=Kx); totE = pd.Series(Ed.sum(1), index=Kx)
    gr = {"sample": smp}
    for gname, idx in INFO.groupby("utr5_group").groups.items():
        gr[f"5UTR total | {gname}"] = tot5[idx].mean()
    for flag, idx in INFO.groupby("oof_AUG_codons2_10").groups.items():
        gr[f"cds2-10 total | {'with' if flag else 'without'} out-of-frame AUG"] = totE[idx].mean()
    grp_rows.append(gr)
    peak_rows.append({"sample": smp, **{f"peak/flank | {k}": v[0] / 3 / (v[1] / 24) for k, v in pk.items()}})

def paired(df):
    df = df.set_index("sample").join(sheet.set_index("sample")[["treatment", "batch"]])
    out = []
    for c in [c for c in df.columns if c not in ("treatment", "batch")]:
        p_ = df.pivot(index="batch", columns="treatment", values=c)
        t_, pv = stats.ttest_rel(p_.IAA, p_.ETOH)
        out.append({"measure": c, "EtOH": p_.ETOH.mean(), "IAA": p_.IAA.mean(), "delta": (p_.IAA - p_.ETOH).mean(),
                    "fold": (p_.IAA / p_.ETOH).mean(), "fold_per_pair": ", ".join(f"{v:.2f}" for v in p_.IAA / p_.ETOH), "P_paired_t": pv})
    return pd.DataFrame(out)

C = paired(pd.DataFrame(rows))
for reg in ["5UTR", "cds2-10"]:
    m = C.measure.str.startswith(reg + "|")
    C.loc[m, "share_of_region_EtOH"] = C.loc[m, "EtOH"] / C.loc[m, "EtOH"].sum()
    C.loc[m, "share_of_increase"] = C.loc[m, "delta"] / C.loc[m, "delta"].sum()
GR = paired(pd.DataFrame(grp_rows))
PK = paired(pd.DataFrame(peak_rows))
XP = paired(pd.DataFrame(EXP)).set_index("measure")
C = C.set_index("measure")
C["positions_share"] = [FU[:, U_CLASSES.index(m.split("|")[1])].mean() if m.startswith("5UTR") else FE[:, E_CLASSES.index(m.split("|")[1])].mean() for m in C.index]
C["expected_EtOH"], C["expected_IAA"] = XP.EtOH, XP.IAA
C["enrichment_EtOH"], C["enrichment_IAA"] = C.EtOH / XP.EtOH, C.IAA / XP.IAA
for reg in ["5UTR", "cds2-10"]:
    m = C.index.str.startswith(reg + "|")
    C.loc[m, "expected_share_of_increase"] = XP.loc[m, "delta"] / XP.loc[m, "delta"].sum()
# enrichment over random per library pair -> does the enrichment itself change with IAA?
_o = pd.DataFrame(rows).set_index("sample"); _e = pd.DataFrame(EXP).set_index("sample")
_r = (_o / _e).join(sheet.set_index("sample")[["treatment", "batch"]])
C["P_enrichment_change"] = [stats.ttest_rel(*[_r.pivot(index="batch", columns="treatment", values=m)[k] for k in ("IAA", "ETOH")]).pvalue for m in C.index]
C = C.reset_index()
# share of the increase / share expected at random, per batch-matched pair (sister panels of the decomposition)
_s = sheet.set_index("sample")[["treatment", "batch"]]
_od = _o.join(_s); _ed = _e.join(_s)
SR = []
for reg in ["5UTR", "cds2-10"]:
    cols = [c for c in _o.columns if c.startswith(reg + "|")]
    groups = [(c, [c]) for c in cols]
    if reg == "cds2-10":
        groups.append(("cds2-10|dAUG (both)", [c for c in cols if "dAUG" in c]))
    for b in sorted(_od.batch.unique()):
        o_ = {tr: _od[(_od.batch == b) & (_od.treatment == tr)][cols].iloc[0] for tr in ("ETOH", "IAA")}
        e_ = {tr: _ed[(_ed.batch == b) & (_ed.treatment == tr)][cols].iloc[0] for tr in ("ETOH", "IAA")}
        do, de = o_["IAA"] - o_["ETOH"], e_["IAA"] - e_["ETOH"]
        for name, cc in groups:
            so, se = do[cc].sum() / do.sum(), de[cc].sum() / de.sum()
            SR.append({"measure": name, "batch": b, "share_of_increase": so, "expected_share": se, "ratio": so / se})
SR = pd.DataFrame(SR)
SRs = SR.groupby("measure").agg(share_mean=("share_of_increase", "mean"), expected_mean=("expected_share", "mean"),
                                ratio_mean=("ratio", "mean"), ratio_min=("ratio", "min"), ratio_max=("ratio", "max")).reset_index()
# one-sample t-test of log2(ratio) against 0 (pairs with a negative share are not log-transformable -> NaN)
SRs["P_log2ratio_vs_0"] = [stats.ttest_1samp(np.log2(SR[SR.measure == m].ratio.where(SR[SR.measure == m].ratio > 0)).dropna(), 0).pvalue
                           if (SR[SR.measure == m].ratio > 0).sum() >= 2 else np.nan for m in SRs.measure]
SR.to_csv(f"{O}/share_ratio_per_pair.tsv", sep="\t", index=False)
SRs.to_csv(f"{O}/share_ratio_summary.tsv", sep="\t", index=False)
print(SR.round(3).to_string(index=False)); print(SRs.round(4).to_string(index=False))
C.to_csv(f"{O}/components.tsv", sep="\t", index=False)
print(C[["measure", "positions_share", "share_of_region_EtOH", "enrichment_EtOH", "enrichment_IAA", "P_enrichment_change",
         "share_of_increase", "expected_share_of_increase"]].round(3).to_string(index=False))
GR.to_csv(f"{O}/transcript_groups.tsv", sep="\t", index=False)
PK.to_csv(f"{O}/internal_AUG_peaks.tsv", sep="\t", index=False)
INFO.to_csv(f"{O}/transcript_info.tsv", sep="\t")
pd.set_option("display.width", 250)
for n, x in [("components", C), ("groups", GR), ("peaks", PK)]:
    print(f"\n== {n}\n" + x.round(4).to_string(index=False))
with open(f"{O}/summary.txt", "w") as fh:
    fh.write(f"transcripts: {len(K)}\n")
    fh.write(INFO.utr5_group.value_counts().to_string() + "\n")
    for n, x in [("components", C), ("groups", GR), ("peaks", PK)]:
        fh.write(f"\n== {n}\n" + x.round(4).to_string(index=False) + "\n")

# ---- figure
fig, ax = plt.subplots(1, 4, figsize=(7.4, 2.3), gridspec_kw={"wspace": .65, "width_ratios": [1, 1, 1.15, 1]})
for a, reg, cls, ttl in [(ax[0], "5UTR", U_CLASSES, "5′UTR P-sites"), (ax[1], "cds2-10", E_CLASSES, "codons 2–10 P-sites")]:
    x = C[C.measure.str.startswith(reg + "|")].reset_index(drop=True)
    cols = ["#d62728", "#ed7e20", "#fcd98a", "#c6c6c6"]
    for k, (cn, cond) in enumerate([("EtOH", "−IAA"), ("IAA", "+IAA")]):
        bottom = 0
        for j, c in enumerate(cls):
            v = x.loc[j, cn]
            a.bar(k, v, bottom=bottom, color=cols[j], width=.6, edgecolor="white", lw=.4, label=c if k == 0 else None)
            bottom += v
    a.set_xticks([0, 1]); a.set_xticklabels(["−IAA", "+IAA"])
    a.set_ylabel("density rel. to CDS body")
    a.set_title(ttl)
    a.legend(fontsize=5.3, loc="upper left", bbox_to_anchor=(0, -.17), handlelength=1)
a = ax[2]
g = GR.reset_index(drop=True)
for i, r in g.iterrows():
    a.barh(i, r.fold, color="#fcd98a", edgecolor=IAA, lw=.6)
    a.text(r.fold + .03, i, f"{r.fold:.2f}× (P = {r.P_paired_t:.3f})", va="center", fontsize=5.3)
a.set_yticks(range(len(g))); a.set_yticklabels([m.replace(" | ", "\n") for m in g.measure], fontsize=5.3)
a.axvline(1, color="k", lw=.6, ls="--"); a.set_xlim(0, 2.6); a.invert_yaxis()
a.set_xlabel("+IAA / −IAA"); a.set_title("by transcript group")
a = ax[3]
p_ = PK.reset_index(drop=True)
for i, r in p_.iterrows():
    a.bar(i - .18, r.EtOH, .34, color=CTRL); a.bar(i + .18, r.IAA, .34, color=IAA)
a.set_xticks(range(len(p_))); a.set_xticklabels(["in-frame\nCDS AUG", "out-of-frame\nCDS AUG", "uAUG"], fontsize=5.5)
a.axhline(1, color="k", lw=.6, ls="--"); a.set_ylabel("P-sites at AUG / flanks"); a.set_title("AUG peaks")
fig.savefig(f"{P}/figures/32_initiation_decomposition.pdf", bbox_inches="tight")
fig.savefig(f"{O}/32_preview.png", dpi=180, bbox_inches="tight")
