#!/usr/bin/env python3
"""uORF analysis of the 2 h experiment.

uORFs are predicted AUG-initiated ORFs lying entirely within the annotated 5'UTR (toxo_uorfs.tsv,
type upstream_uORF; 1-based, start = A of the AUG, end = last nt of the stop codon).

  1 metagene around uAUGs at least 50 nt upstream of the main AUG, per 1,000 CDS-body P-sites,
    with the main AUG metagene for comparison
  2 library-level ratios: uAUG / body, mAUG / body and 5'UTR / body, paired by batch
  3 translated uORFs, called on the pooled libraries so that the call is blind to condition:
    at least 6 codons, at least 10 P-sites between the uAUG and the last sense codon, at least
    3 distinct codons covered and at least 50 % of P-sites in frame 0 of the uAUG
  4 per-transcript uORF versus main-ORF body counts, tested with the DESeq2 interaction model in
    S_uorf.R, together with uAUG versus mAUG and the mAUG / body change in the same mRNAs
  5 length-scaled 5'UTR-CDS-3'UTR metagene, gene-weighted

Inputs:  P-site tables, region count matrices, ToxoDB annotation, uORF predictions, artefact list
Outputs: analysis/out_uorf/, figures/30_uORF_DDX60_CHX.pdf
Usage:   TG_ROOT=<project root> python3 S_uorf_analysis.py [CHX|Hari-CHX]
"""
import os
import subprocess
import sys

import matplotlib
import numpy as np
import pandas as pd
from scipy import stats

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "Arial", "font.size": 7,
                     "axes.labelsize": 7.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
                     "axes.titlesize": 7.5, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7,
                     "legend.frameon": False, "mathtext.default": "regular"})
ROOT = os.environ["TG_ROOT"]   # project data root, see config/README (data layout)
P = f"{ROOT}/AVITI_2026-11_Riboseq"
R = f"{P}/results"
DRUG = sys.argv[1] if len(sys.argv) > 1 else "CHX"      # CHX (default) or Hari-CHX
O = f"{P}/analysis/out_uorf" + ("" if DRUG == "CHX" else f"/{DRUG}")
os.makedirs(O, exist_ok=True)
CTRL, IAA, CTRL_F, IAA_F = "#73a9d4", "#ed7e20", "#e4f4f8", "#fcd98a"
COL, FILL, LAB = {"ETOH": CTRL, "IAA": IAA}, {"ETOH": CTRL_F, "IAA": IAA_F}, {"ETOH": "(−IAA)", "IAA": "(+IAA)"}
PT = r"$\it{P}$"

sheet = pd.read_csv(f"{P}/server/samples.tsv", sep="\t")
sheet = sheet[sheet.drug == DRUG].sort_values(["treatment", "batch"])
LIBS = {tr: sheet[sheet.treatment == tr]["sample"].tolist() for tr in ["ETOH", "IAA"]}
ART = set(pd.read_csv(f"{P}/analysis/out_artefacts/artefact_transcripts.tsv", sep="\t").Transcript_ID)
ann = pd.read_csv(f"{ROOT}/Annotation Toxoplasma.csv", dtype=str)
ann.columns = [c.strip().replace(" ", "_") for c in ann.columns]
ann = ann.apply(lambda c: c.str.strip())
ann = ann[ann.SO.str.lower() == "protein_coding_gene"].set_index("Transcript_ID")
CS = pd.to_numeric(ann.cds_start, errors="coerce").dropna().astype(int)
CE = pd.to_numeric(ann.cds_end, errors="coerce").reindex(CS.index).astype(int)
TL = {}
cur = None
for line in open(f"{ROOT}/Tgondii_transcripts_clean.fa"):
    if line.startswith(">"):
        cur = line[1:].strip().replace('"', "").split("|")[0].split()[0]
        TL[cur] = 0
    else:
        TL[cur] += len(line.strip())
TL = pd.Series(TL).reindex(CS.index)
TX = CS.index[~CS.index.isin(ART) & TL.notna()]

LIB, BODY = {}, {}
for smp in sheet["sample"]:
    d = pd.read_csv(f"{R}/psites/{smp}.psites.tsv.gz", sep="\t")
    d = d[d.length.between(25, 31) & d.Transcript_ID.isin(TX)].groupby(["Transcript_ID", "psite"])["count"].sum().reset_index()
    d["rel"] = d.psite - d.Transcript_ID.map(CS)
    d["rel_end"] = d.psite - d.Transcript_ID.map(CE)
    LIB[smp] = d
    BODY[smp] = d[(d.rel >= 30) & (d.rel_end <= -30)]["count"].sum()

U = pd.read_csv(f"{ROOT}/toxo_uorfs.tsv", sep="\t")
U = U[(U.uorf_type == "upstream_uORF") & U.Transcript_ID.isin(TX)].copy()
U["uid"] = U.Transcript_ID + "_u" + U.uorf_index.astype(str)
U["dist_to_mAUG"] = U.Transcript_ID.map(CS) - U.uorf_start_nt
print("upstream uORFs:", len(U), "in", U.Transcript_ID.nunique(), "transcripts")

# ------------------------------------------------------------------ 1 uAUG metagene
UM = U[U.dist_to_mAUG >= 50]
def uaug_meta(d):
    m = d.merge(UM[["Transcript_ID", "uorf_start_nt"]], on="Transcript_ID")
    m["r"] = m.psite - m.uorf_start_nt
    m = m[m.r.between(-30, 45) & (m.rel < -3)]                 # never count mAUG-region P-sites
    return m.groupby("r")["count"].sum().reindex(range(-30, 46), fill_value=0)
META_U = {s: uaug_meta(d) / BODY[s] * 1000 for s, d in LIB.items()}
META_M = {s: d[d.rel.between(-30, 45)].groupby("rel")["count"].sum().reindex(range(-30, 46), fill_value=0) / BODY[s] * 1000
          for s, d in LIB.items()}

# ------------------------------------------------------------------ 2 library level
ustart_pos = set()
for t, s0 in zip(U.Transcript_ID, U.uorf_start_nt):
    if CS[t] - s0 > 3:
        for k in (-1, 0, 1):
            ustart_pos.add((t, s0 + k))
rows = []
for s, d in LIB.items():
    key = pd.Series(list(zip(d.Transcript_ID, d.psite)), index=d.index)
    rows.append({"sample": s, "uAUG": d[key.isin(ustart_pos)]["count"].sum(), "mAUG": d[d.rel.between(-1, 1)]["count"].sum(),
                 "utr5": d[d.rel < -3]["count"].sum(), "body": BODY[s]})
LV = pd.DataFrame(rows).merge(sheet, on="sample")
for c in ["uAUG", "mAUG", "utr5"]:
    LV[f"{c}_per_body"] = LV[c] / LV.body
LV["uAUG_per_utr5"] = LV.uAUG / LV.utr5
LV["uAUG_per_mAUG"] = LV.uAUG / LV.mAUG
LV.to_csv(f"{O}/library_level.tsv", sep="\t", index=False)
lv_stats = []
for c in ["mAUG_per_body", "uAUG_per_body", "utr5_per_body", "uAUG_per_utr5", "uAUG_per_mAUG"]:
    x = LV.pivot(index="batch", columns="treatment", values=c)
    t, p = stats.ttest_rel(x.IAA, x.ETOH)
    lv_stats.append({"metric": c, "ETOH_mean": x.ETOH.mean(), "IAA_mean": x.IAA.mean(), "fold_mean_of_pairs": (x.IAA / x.ETOH).mean(),
                     "per_pair": np.round((x.IAA / x.ETOH).values, 3).tolist(), "paired_t_p": p})
LVS = pd.DataFrame(lv_stats)
LVS.to_csv(f"{O}/library_level_stats.tsv", sep="\t", index=False)
print(LVS.round(4).to_string())

# ------------------------------------------------------------------ 3 translated uORFs (pooled, condition-blind)
pool = pd.concat(LIB.values()).groupby(["Transcript_ID", "psite"])["count"].sum().reset_index()
m = pool.merge(U[["uid", "Transcript_ID", "uorf_start_nt", "uorf_end_nt", "uorf_length_aa"]], on="Transcript_ID")
m = m[(m.psite >= m.uorf_start_nt) & (m.psite <= m.uorf_end_nt - 3)]
m["frame"] = (m.psite - m.uorf_start_nt) % 3
m["codon"] = (m.psite - m.uorf_start_nt) // 3
g = m.groupby("uid")
TU = pd.DataFrame({"psites": g["count"].sum(), "frame0": m[m.frame == 0].groupby("uid")["count"].sum(),
                   "codons_covered": g.codon.nunique()}).fillna(0)
TU = TU.join(U.set_index("uid")[["Transcript_ID", "uorf_start_nt", "uorf_end_nt", "uorf_length_aa", "kozak_score", "dist_to_mAUG"]])
TU["frame0_frac"] = TU.frame0 / TU.psites
TU["translated"] = (TU.uorf_length_aa >= 6) & (TU.psites >= 10) & (TU.codons_covered >= 3) & (TU.frame0_frac >= .5)
TU["product"] = ann.Gne_Product.reindex(TU.Transcript_ID).values
TU.sort_values("psites", ascending=False).to_csv(f"{O}/uorfs_with_psites.tsv", sep="\t")
TR = TU[TU.translated]
if DRUG != "CHX":   # use the uORFs called as translated in the CHX libraries (harringtonine depletes elongating ribosomes)
    chx = pd.read_csv(f"{P}/analysis/out_uorf/uorfs_with_psites.tsv", sep="\t", index_col=0)
    TR = U.set_index("uid").loc[chx.index[chx.translated]]
print("uORFs with >=1 P-site:", len(TU), "| translated:", len(TR), "in", TR.Transcript_ID.nunique(), "transcripts")

# ------------------------------------------------------------------ 4 per-transcript counts -> DESeq2
upos = {}
for uid, r in TR.iterrows():
    upos.setdefault(r.Transcript_ID, set()).update(range(int(r.uorf_start_nt), int(r.uorf_end_nt) - 2))
uaug_tr = {}
for uid, r in TR.iterrows():
    uaug_tr.setdefault(r.Transcript_ID, set()).update({int(r.uorf_start_nt) - 1, int(r.uorf_start_nt), int(r.uorf_start_nt) + 1})
T2 = sorted(upos)
cnt = {k: {} for k in ["uorf", "uaug", "body", "maug", "uorfbody"]}
for s, d in LIB.items():
    dd = d[d.Transcript_ID.isin(T2)]
    key = list(zip(dd.Transcript_ID, dd.psite))
    inu = np.array([p in upos[t] for t, p in key])
    ina = np.array([p in uaug_tr[t] for t, p in key])
    cnt["uorf"][s] = dd[inu].groupby("Transcript_ID")["count"].sum().reindex(T2, fill_value=0)
    cnt["uorfbody"][s] = dd[inu & ~ina].groupby("Transcript_ID")["count"].sum().reindex(T2, fill_value=0)
    cnt["uaug"][s] = dd[ina].groupby("Transcript_ID")["count"].sum().reindex(T2, fill_value=0)
    cnt["body"][s] = dd[(dd.rel >= 30) & (dd.rel_end <= -30)].groupby("Transcript_ID")["count"].sum().reindex(T2, fill_value=0)
    cnt["maug"][s] = dd[dd.rel.between(-1, 1)].groupby("Transcript_ID")["count"].sum().reindex(T2, fill_value=0)
for k, v in cnt.items():
    pd.DataFrame(v)[sheet["sample"]].astype(int).to_csv(f"{O}/counts_{k}.tsv", sep="\t")
L2 = pd.DataFrame({k: pd.DataFrame(v).sum() for k, v in cnt.items()}).join(sheet.set_index("sample"))
L2["uAUG_per_mAUG"] = L2.uaug / L2.maug
L2["uORFbody_per_mORFbody"] = L2.uorfbody / L2.body
L2["uAUG_per_uORFbody"] = L2.uaug / L2.uorfbody
L2["mAUG_per_mORFbody"] = L2.maug / L2.body
l2s = []
for c in ["uAUG_per_mAUG", "uORFbody_per_mORFbody", "uAUG_per_uORFbody", "mAUG_per_mORFbody"]:
    x = L2.pivot(index="batch", columns="treatment", values=c)
    l2s.append({"metric (sum over mRNAs with translated uORFs)": c, "ETOH": x.ETOH.mean(), "IAA": x.IAA.mean(),
                "fold": (x.IAA / x.ETOH).mean(), "per_pair": np.round((x.IAA / x.ETOH).values, 3).tolist(),
                "paired_t_p": stats.ttest_rel(x.IAA, x.ETOH).pvalue})
# translated-uORF AUG metagene + library-level uAUG(translated) / global CDS body (for Fig. 6)
TRM = TR.reset_index()[["Transcript_ID", "uorf_start_nt"]].drop_duplicates()
def uaug_meta_tr(d):
    m = d.merge(TRM, on="Transcript_ID")
    m["r"] = m.psite - m.uorf_start_nt
    m = m[m.r.between(-30, 45) & (m.rel < -3)]
    return m.groupby("r")["count"].sum().reindex(range(-30, 46), fill_value=0)
pd.DataFrame({s_: uaug_meta_tr(d) / BODY[s_] * 1000 for s_, d in LIB.items()}).to_csv(f"{O}/metagene_translated_uAUG_per1000body.tsv", sep="\t")
pd.DataFrame(META_M).to_csv(f"{O}/metagene_mAUG_per1000body.tsv", sep="\t")
pd.DataFrame({"uAUG_translated": pd.DataFrame(cnt["uaug"]).sum(), "body_global": pd.Series(BODY)}).to_csv(f"{O}/library_translated_uAUG.tsv", sep="\t")
L2S = pd.DataFrame(l2s)
L2S.to_csv(f"{O}/translated_uorf_mrnas_library_level.tsv", sep="\t", index=False)
print(L2S.round(4).to_string())
sheet[["sample", "treatment", "batch"]].to_csv(f"{O}/coldata.tsv", sep="\t", index=False)
# genome-wide mAUG vs body for the same model (all transcripts, for comparison)
r_ = subprocess.run(["Rscript", f"{P}/analysis/S_uorf.R", O], capture_output=True, text=True)
print(r_.stdout, r_.stderr[-3000:] if r_.returncode else "")
DE = {k: pd.read_csv(f"{O}/deseq2_{k}.tsv", sep="\t", index_col=0) for k in ["uaug_vs_body", "uorf_vs_body", "uorfbody_vs_body", "uaug_vs_maug", "maug_vs_body", "uaug_vs_uorf"]}
PT_ = pd.DataFrame({k: v.log2FC for k, v in DE.items()})
PT_["n_translated_uORFs"] = TR.groupby("Transcript_ID").size().reindex(PT_.index)
PT_["product"] = ann.Gne_Product.reindex(PT_.index).values
PT_.to_csv(f"{O}/per_transcript_uorf_balance.tsv", sep="\t")
pst = []
for k in DE:
    v = DE[k].log2FC.dropna()
    w = stats.wilcoxon(v) if len(v) > 5 else None
    pst.append({"comparison": k, "n": len(v), "median_log2FC": v.median(), "fold": 2 ** v.median(), "frac_up": (v > 0).mean(),
                "wilcoxon_p": w.pvalue if w else np.nan, "padj<0.05 up": int(((DE[k].padj < .05) & (DE[k].log2FC > 0)).sum()),
                "padj<0.05 down": int(((DE[k].padj < .05) & (DE[k].log2FC < 0)).sum())})
PST = pd.DataFrame(pst)
PST.to_csv(f"{O}/per_transcript_stats.tsv", sep="\t", index=False)
print(PST.round(4).to_string())

# ------------------------------------------------------------------ 5 scaled metagene with UTRs
NB5, NBC, NB3 = 25, 100, 25


def scaled(d, keep):
    """gene-weighted: per transcript, P-site density per bin (reads / nt) divided by its own CDS density; mean over transcripts.
    Read-pooled profiles are dominated by single hot spots of very abundant mRNAs (e.g. ROP8 3'UTR)."""
    d = d[d.Transcript_ID.isin(keep)]
    cs, ce, tl = d.Transcript_ID.map(CS), d.Transcript_ID.map(CE), d.Transcript_ID.map(TL)
    b = np.where(d.psite < cs, np.floor((d.psite - 1) / (cs - 1) * NB5),
                 np.where(d.psite <= ce, NB5 + np.floor((d.psite - cs) / (ce - cs + 1) * NBC),
                          NB5 + NBC + np.floor((d.psite - ce - 1) / (tl - ce) * NB3))).astype(int)
    M = d.assign(b=b).groupby(["Transcript_ID", "b"])["count"].sum().unstack(fill_value=0)
    M = M.reindex(index=keep, columns=range(NB5 + NBC + NB3), fill_value=0).astype(float)
    k = pd.Index(keep)
    w5, wc, w3 = ((CS[k] - 1) / NB5).values, ((CE[k] - CS[k] + 1) / NBC).values, ((TL[k] - CE[k]) / NB3).values
    W = np.c_[np.repeat(w5[:, None], NB5, 1), np.repeat(wc[:, None], NBC, 1), np.repeat(w3[:, None], NB3, 1)]
    D = M.values / W
    cdsd = M.values[:, NB5:NB5 + NBC].sum(1) / (CE[k] - CS[k] + 1).values
    prof = pd.Series((D / cdsd[:, None]).mean(0))
    return prof / prof.loc[NB5 + 40:NB5 + 59].mean()


cand = [t for t in TX if CE[t] - CS[t] + 1 >= 600 and CS[t] - 1 >= 50 and TL[t] - CE[t] >= 50]
cdsc = pd.concat([d[(d.rel >= 0) & (d.rel_end <= 0)].groupby("Transcript_ID")["count"].sum().rename(s) for s, d in LIB.items()], axis=1)
KEEP = [t for t in cand if t in cdsc.index and (cdsc.loc[t].fillna(0) >= 30).all()]
SCU = {s: scaled(d, KEEP) for s, d in LIB.items()}
pd.DataFrame(SCU).to_csv(f"{O}/scaled_metagene_utr_cds_utr.tsv", sep="\t")
print("scaled metagene transcripts (CDS>=600, UTRs>=50 nt, >=30 CDS P-sites in every CHX library):", len(KEEP))
f10 = {s: v.loc[NB5:NB5 + 9].mean() / v.loc[NB5 + 45:NB5 + 54].mean() for s, v in SCU.items()}
x = pd.Series(f10).rename("f").to_frame().join(sheet.set_index("sample")).pivot(index="batch", columns="treatment", values="f")
print("first10/mid10 from this profile (offset 12):", x.round(3).to_dict(), "fold", round((x.IAA / x.ETOH).mean(), 3),
      "P", round(stats.ttest_rel(x.IAA, x.ETOH).pvalue, 4))
utr_enrich = {s: (v.loc[NB5:NB5 + NBC - 1].mean() / v.loc[:NB5 - 1].mean(), v.loc[NB5:NB5 + NBC - 1].mean() / v.loc[NB5 + NBC:].mean())
              for s, v in SCU.items()}
print("CDS/5'UTR and CDS/3'UTR density:", {k: tuple(np.round(v, 1)) for k, v in utr_enrich.items()})

# ------------------------------------------------------------------ figure 30 (exploratory)
fig, ax = plt.subplots(2, 3, figsize=(7.4, 4.8), gridspec_kw={"wspace": .5, "hspace": .6})
for a, META, ttl in [(ax[0, 0], META_M, "main AUG"), (ax[0, 1], META_U, f"uORF AUGs (n = {len(UM):,} uORFs)")]:
    for tr in ["ETOH", "IAA"]:
        M = pd.concat([META[s] for s in LIBS[tr]], axis=1)
        a.fill_between(M.index, M.mean(1) - M.std(1, ddof=1), M.mean(1) + M.std(1, ddof=1), color=COL[tr], alpha=.25, lw=0)
        a.plot(M.index, M.mean(1), color=COL[tr], lw=.9, label=LAB[tr])
    a.set_xlabel("P-site relative to AUG (nt)")
    a.set_ylabel("P-sites per 1,000 CDS-body P-sites")
    a.set_title(ttl, loc="left")
    a.legend(loc="upper right")
# bars: fold per metric
a = ax[0, 2]
mets = [("mAUG_per_body", "main AUG\n/ CDS body"), ("uAUG_per_body", "uORF AUGs\n/ CDS body"), ("utr5_per_body", "5′UTR\n/ CDS body")]
for k, (c, lab) in enumerate(mets):
    xx = LV.pivot(index="batch", columns="treatment", values=c)
    fc = xx.IAA / xx.ETOH
    a.bar(k, fc.mean(), color=IAA_F, edgecolor=IAA, width=.6)
    a.scatter(np.full(3, k), fc, color=IAA, s=12, zorder=3, lw=0)
    p = LVS.set_index("metric").loc[c, "paired_t_p"]
    a.text(k, fc.max() * 1.05, f"{fc.mean():.2f}×\n{PT} = {p:.3f}", ha="center", fontsize=5.8)
a.axhline(1, color="k", lw=.6, ls="--")
a.set_xticks(range(3)); a.set_xticklabels([l for _, l in mets], fontsize=6)
a.set_ylabel("+IAA / −IAA (per batch pair)")
a.set_ylim(0, a.get_ylim()[1] * 1.15)
a.set_title("Library level (n = 3 pairs)", loc="left")
# per-transcript distributions for transcripts with translated uORFs
cmp = [("maug_vs_body", "main AUG / CDS body", IAA), ("uaug_vs_uorf", "uAUG / uORF body", "#b05a00"),
       ("uorf_vs_body", "uORF / mORF body", "#5b5b5b")]
a = ax[1, 0]
for k, lab, col in cmp:
    v = DE[k].log2FC.dropna()
    a.hist(v.clip(-4, 4), bins=np.arange(-4, 4.01, .4), density=True, histtype="step", color=col, lw=1,
           label=f"{lab} ({2 ** v.median():.2f}×, n = {len(v)})")
    a.axvline(v.median(), color=col, lw=.8)
a.axvline(0, color="k", lw=.6, ls="--")
a.set_xlabel("log$_2$(+IAA/−IAA) per transcript")
a.set_ylabel("density")
a.set_title(f"mRNAs with a translated uORF (n = {len(T2)})", loc="left")
a.legend(loc="upper left", fontsize=5.5, bbox_to_anchor=(0, 1.0))
a.set_ylim(0, a.get_ylim()[1] * 1.5)
# scatter uORF/mORF balance control vs IAA
a = ax[1, 1]
cu = pd.read_csv(f"{O}/counts_uorf.tsv", sep="\t", index_col=0)
cb = pd.read_csv(f"{O}/counts_body.tsv", sep="\t", index_col=0)
bal = {tr: (cu[LIBS[tr]].sum(1) + .5) / (cb[LIBS[tr]].sum(1) + .5) for tr in ["ETOH", "IAA"]}
ok = (cb[sheet["sample"]].sum(1) >= 20)
a.scatter(bal["ETOH"][ok], bal["IAA"][ok], s=6, color=IAA, alpha=.5, lw=0)
lim = [min(bal["ETOH"][ok].min(), bal["IAA"][ok].min()) / 1.5, max(bal["ETOH"][ok].max(), bal["IAA"][ok].max()) * 1.5]
a.plot(lim, lim, "k--", lw=.7)
a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(lim); a.set_ylim(lim); a.set_aspect("equal")
a.set_xlabel("uORF / mORF-body P-sites (−IAA)")
a.set_ylabel("uORF / mORF-body P-sites (+IAA)")
a.set_title("uORF–mORF balance", loc="left")
# scaled metagene with UTRs
a = ax[1, 2]
for tr in ["ETOH", "IAA"]:
    M = pd.concat([SCU[s] for s in LIBS[tr]], axis=1)
    a.fill_between(M.index, M.mean(1) - M.std(1, ddof=1), M.mean(1) + M.std(1, ddof=1), color=COL[tr], alpha=.25, lw=0)
    a.plot(M.index, M.mean(1), color=COL[tr], lw=.9, label=LAB[tr])
a.axvspan(NB5, NB5 + NBC, color="#f4f4f4", zorder=0, lw=0)
a.set_xticks([0, NB5, NB5 + 50, NB5 + NBC, NB5 + NBC + NB3])
a.set_xticklabels(["5′ end", "AUG", "50 %", "stop", "3′ end"], fontsize=6)
a.set_ylabel("P-site density (relative to 40–60 % CDS)")
a.set_title(f"5′UTR–CDS–3′UTR (n = {len(KEEP):,})", loc="left")
a.legend(loc="upper right")
fig.savefig(f"{P}/figures/30{'' if DRUG == 'CHX' else 'b'}_uORF_DDX60_{DRUG}.pdf", bbox_inches="tight")
fig.savefig(f"{O}/30_preview.png", dpi=170, bbox_inches="tight")
