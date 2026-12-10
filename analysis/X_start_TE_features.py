#!/usr/bin/env python3
"""Relate transcript features to the change in start-codon occupancy and to the change in TE.

Outcomes
  start    DESeq2 log2 fold change of start-codon versus CDS-body P-sites
           (analysis/out_uorf/per_transcript_start_vs_body_mORF.tsv)
  TE       xtail log2 fold change of translational efficiency
  riboCDS  log2 fold change of CDS P-sites per million CDS P-sites, which needs no RNA-seq

Features per transcript (ToxoDB transcript models): region lengths, upstream and downstream AUGs,
predicted and translated uORFs, start-codon context (-3, +4 and a T. gondii position weight matrix
built from the most highly translated transcripts), GC content, RNAfold minimum free energy,
N-terminal protein features, expression and the start-codon occupancy already present in the
control libraries.

Statistics: Spearman correlation with Benjamini-Hochberg adjustment; partial Spearman controlling
for expression, and for the baseline start occupancy in the case of the start outcome; a
multivariable OLS on rank-normalised features reported as standardised coefficients; quintile
profiles of the main features.

The script also writes the footprint geometry tables used in the figures: 5' and 3' boundaries of
the footprints at the AUG, the position of the occupancy maximum per transcript, the uAUG / mAUG
balance, and the codons under the P-sites in 5'UTRs.

Inputs:  P-site tables, ToxoDB annotation and sequences, outcome tables above, artefact list
Outputs: analysis/out_features/*.tsv, figures/33_start_TE_features.pdf
Usage:   TG_ROOT=<project root> python3 X_start_TE_features.py
"""
import os

import matplotlib
import numpy as np
import pandas as pd
import RNA
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"pdf.fonttype": 42, "font.family": "Arial", "font.size": 7})
ROOT = os.environ["TG_ROOT"]   # project data root, see config/README (data layout)
P = f"{ROOT}/AVITI_2026-11_Riboseq"
O = f"{P}/analysis/out_features"
os.makedirs(O, exist_ok=True)
sheet = pd.read_csv(f"{P}/server/samples.tsv", sep="\t")
sheet = sheet[sheet.drug == "CHX"].sort_values(["treatment", "batch"]).reset_index(drop=True)
ART = set(pd.read_csv(f"{P}/analysis/out_artefacts/artefact_transcripts.tsv", sep="\t").Transcript_ID)

# ------------------------------------------------------------------ annotation, sequences
ann = pd.read_csv(f"{ROOT}/Annotation Toxoplasma.csv", dtype=str)
ann.columns = [c.strip().replace(" ", "_") for c in ann.columns]
ann = ann.apply(lambda c: c.str.strip())
ann = ann[ann.SO.str.lower() == "protein_coding_gene"].set_index("Transcript_ID")
CS = pd.to_numeric(ann.cds_start, errors="coerce").dropna().astype(int)          # 1-based A of AUG
CE = pd.to_numeric(ann.cds_end, errors="coerce").reindex(CS.index).astype(int)    # 1-based last nt of stop
SEQ, cur, buf = {}, None, []
for line in open(f"{ROOT}/Tgondii_transcripts_clean.fa"):
    if line.startswith(">"):
        if cur:
            SEQ[cur] = "".join(buf).upper()
        cur = line[1:].strip().replace('"', "").split("|")[0].split()[0]; buf = []
    else:
        buf.append(line.strip())
SEQ[cur] = "".join(buf).upper()

# ------------------------------------------------------------------ P-sites (CHX)
LIB, LEN, ENDS, LDIST = {}, {}, [], []
for s in sheet["sample"]:
    d = pd.read_csv(f"{P}/results/psites/{s}.psites.tsv.gz", sep="\t")
    d = d[d.Transcript_ID.isin(CS.index) & ~d.Transcript_ID.isin(ART)]
    d = d.assign(rel=d.psite - d.Transcript_ID.map(CS))           # 0 = P-site on the A of the AUG
    LEN[s] = d[d.rel.between(-1, 1) | ((d.rel >= 30) & (d.psite <= d.Transcript_ID.map(CE) - 30))]
    LIB[s] = d[d.length.between(25, 31)]
    # footprint-boundary profiles around the AUG: all aligned reads near the start, 5' and 3' ends of the SAME reads.
    # The read 5' end is psite - 12, so the -12 peak is set by the offset; the 3' end profile is independent of it.
    near = d[d.rel.between(-50, 50)]
    e5 = (near.rel - 12).rename("pos")
    e3 = (near.rel - 12 + near.length - 1).rename("pos")
    # footprint LENGTH distribution at start codons and in the CDS body (same reads, no length filter)
    body_sel = (d.rel >= 30) & (d.psite <= d.Transcript_ID.map(CE) - 30)
    for reg, sel in [("start", d.rel.between(-1, 1)), ("body", body_sel)]:
        hl = d[sel].groupby("length")["count"].sum().reindex(range(18, 41), fill_value=0)
        LDIST.append(pd.DataFrame({"sample": s, "region": reg, "length": hl.index, "frac": hl / hl.sum()}))
    for tag, pos, lo, hi in [("5' end", e5, -40, 20), ("3' end", e3, -20, 40)]:
        h = near.groupby(pos)["count"].sum().reindex(range(lo, hi + 1), fill_value=0)
        ENDS.append(pd.DataFrame({"sample": s, "end": tag, "pos": h.index, "frac": h / h.sum()}))
ENDS = pd.concat(ENDS).merge(sheet[["sample", "treatment", "batch"]], on="sample")
ENDS.to_csv(f"{O}/claim_footprint_end_profiles.tsv", sep="\t", index=False)
LDIST = pd.concat(LDIST).merge(sheet[["sample", "treatment", "batch"]], on="sample")
LDIST.to_csv(f"{O}/claim_footprint_length_by_region.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ outcomes
st = pd.read_csv(f"{P}/analysis/out_uorf/per_transcript_start_vs_body_mORF.tsv", sep="\t", index_col=0)
te = pd.read_csv(f"{P}/results/xtail_placeholder/cds_offset12_xtail_summary.tsv", sep="\t", index_col=0)
te = te[~te.index.isin(ART)]
cds_counts = pd.concat([d[(d.rel >= 0) & (d.psite <= d.Transcript_ID.map(CE))].groupby("Transcript_ID")["count"].sum().rename(s)
                        for s, d in LIB.items()], axis=1).fillna(0)
cpm = cds_counts / cds_counts.sum() * 1e6
E_, I_ = [s for s in sheet["sample"] if s.startswith("ETOH")], [s for s in sheet["sample"] if s.startswith("IAA")]
ribo_lfc = np.log2((cpm[I_].mean(1) + 1) / (cpm[E_].mean(1) + 1))

# ------------------------------------------------------------------ features
uo = pd.read_csv(f"{ROOT}/toxo_uorfs.tsv", sep="\t")
tr_u = pd.read_csv(f"{P}/analysis/out_uorf/uorfs_with_psites.tsv", sep="\t")
n_tr_u = tr_u[tr_u.translated].groupby("Transcript_ID").size()
sec = pd.read_csv(f"{P}/analysis/out_TE/secretory_annotation_tested_genes.tsv", sep="\t", index_col=0)
CODON = {a + b + c: aa for (a, b, c), aa in zip(
    [(x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-.4, H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9, F=2.8,
          P=-1.6, S=-.8, T=-.7, W=-.9, Y=-1.3, V=4.2)
NEAR = {"CTG", "GTG", "TTG", "ACG", "ATT", "ATC", "ATA", "AGG", "AAG", "CTG"}

tx = [t for t in CS.index if t not in ART and t in SEQ and CS[t] >= 1 and CE[t] <= len(SEQ[t])
      and SEQ[t][CS[t] - 1:CS[t] + 2] == "ATG"]
body_ctrl = pd.concat([d[(d.rel >= 30) & (d.psite <= d.Transcript_ID.map(CE) - 30)].groupby("Transcript_ID")["count"].sum()
                       .rename(s) for s, d in LIB.items() if s in E_], axis=1).fillna(0).mean(1)

# PWM of the start context (-6..-1, +4..+6) from the 300 most highly translated transcripts vs all transcripts
def ctx(t):
    s, c = SEQ[t], CS[t] - 1
    return s[c - 6:c] + s[c + 3:c + 6] if c >= 6 else None
cx = pd.Series({t: ctx(t) for t in tx}).dropna()
dens = (body_ctrl / pd.Series({t: max(CE[t] - CS[t] - 60, 1) for t in tx})).reindex(cx.index).fillna(0)
top = cx[dens.sort_values(ascending=False).index[:300]]
def freq(xs):
    m = np.ones((9, 4))
    for x in xs:
        for i, b in enumerate(x):
            if b in "ACGT":
                m[i, "ACGT".index(b)] += 1
    return m / m.sum(1, keepdims=True)
PWM = np.log2(freq(top) / freq(cx))
pwm_score = cx.map(lambda x: sum(PWM[i, "ACGT".index(b)] for i, b in enumerate(x) if b in "ACGT"))
pd.DataFrame(PWM, index=[f"{p}" for p in [-6, -5, -4, -3, -2, -1, 4, 5, 6]], columns=list("ACGT")).round(2).to_csv(f"{O}/start_context_PWM_top300.tsv", sep="\t")


def mfe(s):
    return RNA.fold(s)[1] / len(s) if len(s) >= 20 else np.nan


rows = []
for t in tx:
    s, c, e = SEQ[t], CS[t] - 1, CE[t]           # c: 0-based A of AUG; e: 1-based end of stop
    u5, cds, u3 = s[:c], s[c:e], s[e:]
    aa = "".join(CODON.get(cds[i:i + 3], "X") for i in range(0, min(len(cds), 90), 3))
    uaug = [i for i in range(len(u5) - 2) if u5[i:i + 3] == "ATG"]
    n10 = cds[3:30]
    r = {"Transcript_ID": t,
         "5'UTR length (log10)": np.log10(len(u5) + 1), "CDS length (log10)": np.log10(len(cds)),
         "3'UTR length (log10)": np.log10(len(u3) + 1),
         "upstream AUGs (n)": len(uaug), "upstream AUGs per 100 nt": len(uaug) / max(len(u5), 1) * 100,
         "predicted uORFs (n)": ((uo.Transcript_ID == t) & (uo.uorf_type == "upstream_uORF")).sum() if False else np.nan,
         "translated uORFs (n)": n_tr_u.get(t, 0),
         "distance first uAUG to mAUG (log10)": np.log10(len(u5) - max(uaug) + 1) if uaug else np.nan,
         "near-cognate starts in 5'UTR per 100 nt": sum(u5[i:i + 3] in NEAR for i in range(len(u5) - 2)) / max(len(u5), 1) * 100,
         "in-frame AUG in codons 2-10": int(any(n10[i:i + 3] == "ATG" for i in range(0, 27, 3))),
         "out-of-frame AUG in codons 2-10": int(any(cds[i:i + 3] == "ATG" for i in range(3, 30) if i % 3)),
         "out-of-frame AUGs in codons 2-50 (n)": sum(cds[i:i + 3] == "ATG" for i in range(3, 150) if i % 3),
         "-3 purine": int(c >= 3 and s[c - 3] in "AG"), "+4 G": int(s[c + 3:c + 4] == "G"),
         "start context score (T. gondii PWM)": pwm_score.get(t, np.nan),
         "GC 5'UTR": (u5.count("G") + u5.count("C")) / max(len(u5), 1), "GC CDS": (cds.count("G") + cds.count("C")) / len(cds),
         "GC -30..+30": (lambda x: (x.count("G") + x.count("C")) / len(x))(s[max(c - 30, 0):c + 33]),
         "MFE/nt 5'UTR last 60 nt": mfe(u5[-60:]), "MFE/nt -30..+30": mfe(s[max(c - 30, 0):c + 33]),
         "MFE/nt CDS +1..+90": mfe(cds[:90]),
         "N-term hydrophobicity aa 2-10": np.mean([KD.get(a, 0) for a in aa[1:10]]),
         "N-term max hydrophobicity (9-aa window, aa 1-30)": max(np.mean([KD.get(a, 0) for a in aa[i:i + 9]]) for i in range(0, max(len(aa) - 8, 1))),
         "N-term net charge aa 2-10": sum(a in "KR" for a in aa[1:10]) - sum(a in "DE" for a in aa[1:10]),
         "N-term prolines aa 2-10": aa[1:10].count("P"),
         "signal peptide (SignalP, ToxoDB)": sec.SP.get(t, np.nan), "transmembrane (ToxoDB)": sec.TM.get(t, np.nan),
         "expression (log10 CDS-body P-sites, -IAA)": np.log10(body_ctrl.get(t, 0) + 1)}
    rows.append(r)
F = pd.DataFrame(rows).set_index("Transcript_ID")
pu = uo[uo.uorf_type == "upstream_uORF"].groupby("Transcript_ID").size()
F["predicted uORFs (n)"] = pu.reindex(F.index).fillna(0)
F["overlapping uORF (predicted)"] = uo[uo.uorf_type == "overlapping_uORF"].groupby("Transcript_ID").size().reindex(F.index).fillna(0).gt(0).astype(int)
for c_ in ["signal peptide (SignalP, ToxoDB)", "transmembrane (ToxoDB)"]:
    F[c_] = F[c_].map({True: 1, False: 0, "True": 1, "False": 0})
F["baseline start occupancy (log2 start/body, -IAA)"] = np.log2(st.ratio_ETOH.replace(0, np.nan)).reindex(F.index)

OUT = {"start": st.log2FC, "TE (placeholder RNA)": te.median_log2FC_TE, "Ribo CDS (log2 +IAA/-IAA)": ribo_lfc.reindex(te.index)}
F.join(pd.DataFrame(OUT)).to_csv(f"{O}/features_per_transcript.tsv", sep="\t")


def rankz(x):
    return pd.Series(stats.norm.ppf((x.rank() - .5) / x.notna().sum()), index=x.index)


res, mv = [], []
for on, y in OUT.items():
    y = y.dropna()
    idx = F.index.intersection(y.index)
    ctl = ["expression (log10 CDS-body P-sites, -IAA)"] + (["baseline start occupancy (log2 start/body, -IAA)"] if on == "start" else [])
    for f in F.columns:
        if f in ctl:
            if f == "baseline start occupancy (log2 start/body, -IAA)" and on != "start":
                continue
        d = pd.concat([F.loc[idx, f], y[idx]], axis=1).dropna()
        if d.iloc[:, 0].nunique() < 2:
            continue
        rho, p = stats.spearmanr(d.iloc[:, 0], d.iloc[:, 1])
        # partial Spearman: residuals of the ranks after regressing on the ranked controls
        cc = [c_ for c_ in ctl if c_ != f]
        dd = pd.concat([F.loc[idx, [f] + cc], y[idx].rename("y")], axis=1).dropna()
        R = dd.rank()
        X = sm.add_constant(R[cc])
        rx = R[f] - sm.OLS(R[f], X).fit().fittedvalues
        ry = R.y - sm.OLS(R.y, X).fit().fittedvalues
        prho, pp = stats.pearsonr(rx, ry)
        res.append({"outcome": on, "feature": f, "n": len(d), "spearman_rho": rho, "P": p, "partial_rho": prho, "partial_P": pp,
                    "controls": " + ".join(c_.split(" (")[0] for c_ in cc)})
    # multivariable model on rank-normalised features
    cols = [c_ for c_ in F.columns if F.loc[idx, c_].notna().mean() > .9 and F.loc[idx, c_].nunique() > 1
            and c_ not in ("upstream AUGs per 100 nt", "distance first uAUG to mAUG (log10)")]
    if on != "start":
        cols = [c_ for c_ in cols if not c_.startswith("baseline")]
    dd = pd.concat([F.loc[idx, cols], y[idx].rename("y")], axis=1).dropna()
    Z = dd.apply(rankz)
    fit = sm.OLS(Z.y, sm.add_constant(Z[cols])).fit()
    for c_ in cols:
        mv.append({"outcome": on, "feature": c_, "n": len(dd), "beta_std": fit.params[c_], "P": fit.pvalues[c_], "model_R2": fit.rsquared})
R_ = pd.DataFrame(res)
R_["padj"] = R_.groupby("outcome").P.transform(lambda p: multipletests(p, method="fdr_bh")[1])
R_["partial_padj"] = R_.groupby("outcome").partial_P.transform(lambda p: multipletests(p, method="fdr_bh")[1])
R_.sort_values(["outcome", "P"]).to_csv(f"{O}/feature_correlations.tsv", sep="\t", index=False)
MV = pd.DataFrame(mv)
MV.sort_values(["outcome", "P"]).to_csv(f"{O}/feature_multivariable.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 52); pd.set_option("display.max_rows", 200)
for on in OUT:
    print(f"\n=== {on}")
    print(R_[R_.outcome == on].sort_values("P")[["feature", "n", "spearman_rho", "padj", "partial_rho", "partial_padj"]].round(4).to_string(index=False))
    m = MV[MV.outcome == on]
    print(f"multivariable R2 = {m.model_R2.iloc[0]:.3f} (n = {m.n.iloc[0]})")
    print(m.sort_values("P")[["feature", "beta_std", "P"]].head(12).round(4).to_string(index=False))
ib = st.log2FC.reindex(te.index).dropna()
r_, p_ = stats.spearmanr(ib, te.median_log2FC_TE[ib.index])
r2, p2 = stats.spearmanr(ib, ribo_lfc[ib.index])
print(f"\nstart log2FC vs TE log2FC: rho = {r_:.3f}, P = {p_:.2g}, n = {len(ib)}; vs Ribo CDS log2FC: rho = {r2:.3f}, P = {p2:.2g}")

# ------------------------------------------------------------------ quintile profiles
show = ["5'UTR length (log10)", "upstream AUGs (n)", "translated uORFs (n)", "CDS length (log10)", "start context score (T. gondii PWM)",
        "MFE/nt -30..+30", "out-of-frame AUGs in codons 2-50 (n)", "signal peptide (SignalP, ToxoDB)",
        "expression (log10 CDS-body P-sites, -IAA)", "baseline start occupancy (log2 start/body, -IAA)"]
fig, ax = plt.subplots(2, len(show), figsize=(len(show) * 1.45, 3.4), sharey="row")
q_rows = []
for i, (on, y) in enumerate(list(OUT.items())[:2]):
    for j, f in enumerate(show):
        a = ax[i, j]
        d = pd.concat([F[f], y], axis=1, join="inner").dropna(); d.columns = ["x", "y"]
        if d.x.nunique() <= 4:
            d["bin"] = d.x.clip(upper=3).astype(int).astype(str).replace("3", "≥3")
        else:
            d["bin"] = pd.qcut(d.x.rank(method="first"), 5, labels=["Q1", "Q2", "Q3", "Q4", "Q5"]).astype(str)
        g = d.groupby("bin").y.agg(["median", "count", lambda v: v.quantile(.25), lambda v: v.quantile(.75)])
        g.columns = ["median", "n", "q25", "q75"]
        a.errorbar(range(len(g)), g["median"], yerr=[g["median"] - g.q25, g.q75 - g["median"]], fmt="o-", ms=2.5, lw=.8, color="#ed7e20" if i == 0 else "#2f74b5")
        a.axhline(0, color="grey", lw=.4, ls="--")
        a.set_xticks(range(len(g))); a.set_xticklabels(g.index, fontsize=5)
        if i == 0:
            a.set_title(f, fontsize=5.5)
        rr = R_[(R_.outcome == on) & (R_.feature == f)]
        if len(rr):
            a.text(.03, .97, f"ρ = {rr.spearman_rho.iloc[0]:.2f}\npartial {rr.partial_rho.iloc[0]:.2f}", transform=a.transAxes, va="top", fontsize=5)
        for k_, v in g.iterrows():
            q_rows.append({"outcome": on, "feature": f, "bin": k_, **v.to_dict()})
    ax[i, 0].set_ylabel(["start-codon log2FC\n(rel. to CDS body)", "TE log2FC\n(placeholder RNA)"][i])
fig.tight_layout()
fig.savefig(f"{P}/analysis/figures/33_start_TE_features.pdf") if os.path.isdir(f"{P}/analysis/figures") else None
os.makedirs(f"{P}/figures", exist_ok=True)
fig.savefig(f"{P}/figures/33_start_TE_features.pdf"); fig.savefig(f"{O}/33_preview.png", dpi=170)
pd.DataFrame(q_rows).to_csv(f"{O}/quintiles.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ footprint geometry tables
print("\n=== claim checks")
# (a) footprint boundaries at the AUG (all lengths, P-site -1..+1) vs CDS body
geo = []
for s, d in LEN.items():
    d = d.assign(region=np.where(d.rel.between(-1, 1), "start", "body"), five=d.rel - 12, three=d.rel - 12 + d.length - 1)
    for reg, x in d.groupby("region"):
        L = x.groupby("length")["count"].sum(); L = L / L.sum()
        rec = {"sample": s, "region": reg, "mean_length": (L * L.index).sum(), "frac_25_31": L.loc[25:31].sum(), "modal_length": L.idxmax()}
        if reg == "start":
            a5 = x[x.rel == 0]                       # P-site exactly on the A of the AUG
            f5 = a5.groupby("five")["count"].sum(); f3 = a5.groupby("three")["count"].sum()
            rec.update({"modal_5end_rel_AUG": f5.idxmax(), "modal_3end_rel_AUG": f3.idxmax(),
                        "frac_3end_+15..+17": f3.loc[15:17].sum() / f3.sum()})
        geo.append(rec)
GEO = pd.DataFrame(geo).merge(sheet[["sample", "treatment", "batch"]])
GEO.to_csv(f"{O}/claim_footprint_geometry.tsv", sep="\t", index=False)
print(GEO.groupby(["region", "treatment"])[["mean_length", "frac_25_31", "modal_length", "modal_5end_rel_AUG", "modal_3end_rel_AUG"]].mean().round(2))
for reg in ["start", "body"]:
    pv = GEO[GEO.region == reg].pivot(index="batch", columns="treatment", values="mean_length")
    print(f"mean footprint length {reg}: -IAA {pv.ETOH.mean():.2f}, +IAA {pv.IAA.mean():.2f}, paired t P = {stats.ttest_rel(pv.IAA, pv.ETOH).pvalue:.3f}")
