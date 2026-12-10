#!/usr/bin/env python3
"""Build Figure 6 and the combined Extended Data figure, with their source data and statistics.

Style: control light blue, depleted orange; bars show the mean with SD and the individual
batch-matched pairs; panel letters lowercase bold; Arial throughout. The artefact transcripts of
Q_artefact_filter.py are removed everywhere; P-site offset 12 nt, footprints 25-31 nt.

Figure 6
  a, b  main-ORF start and stop metagenes, per 1,000 CDS-body P-sites, broken y axis
  c     length-scaled 5'UTR-CDS-3'UTR metagene, gene-weighted (from S_uorf_analysis.py)
  d     region densities relative to the CDS body, depleted over control, per batch-matched pair
  e     per-transcript main-ORF start-codon occupancy, control versus depleted
  f     metagene around translated-uORF start codons
  g     as e, for translated-uORF start codons summed per mRNA
  h     start-codon P-sites per 1,000 CDS-body P-sites per library, main ORFs and uORFs
  i-l   drawn by ZG_main_virulence.draw(): TE volcano of the 1 h experiment, footprint changes of
        the two experiments, GO of the shared downregulated set, single-transcript coverage

Extended Data figure
  a-c   read fate, footprint lengths and reading frame of the 2 h libraries
  d, e  codons 2-10: position classes and the share of the increase against the random expectation
  f, g  mRNA features and the GO rank test against start-codon accumulation
  h, i  the same as d and e for the 5'UTR
  j     footprint length at start codons against the CDS body
  k-n   the same QC panels for the 1 h experiment, drawn by ZF_ED_2025_QC.draw()

Inputs:  P-site tables and count matrices of both runs, the output tables of the analysis scripts
Outputs: figures/publication/Fig6_*.pdf, EDFig_*.pdf, source_data_Fig6_EDFig.xlsx,
         Fig6_EDFig_stats.txt
Usage:   TG_ROOT=<project root> python3 R_fig6_publication.py
"""
import os
import re

import matplotlib
import numpy as np
import pandas as pd
from scipy import stats

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import matplotlib.ticker as mticker
from matplotlib.ticker import LogLocator, NullFormatter

plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "Arial", "font.size": 7,
    "axes.labelsize": 7.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
    "axes.titlesize": 7.5, "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": .7, "xtick.major.width": .7, "ytick.major.width": .7, "xtick.major.size": 3, "ytick.major.size": 3,
    "legend.frameon": False, "mathtext.default": "regular"})
ROOT = os.environ["TG_ROOT"]   # project data root, see config/README (data layout)
P = f"{ROOT}/AVITI_2026-11_Riboseq"
R = f"{P}/results"
OUT = f"{P}/figures/publication"
os.makedirs(OUT, exist_ok=True)

# Fig. 5 palette (sampled from the manuscript PDF)
CTRL, IAA = "#73a9d4", "#ed7e20"            # dots / lines
CTRL_F, IAA_F = "#e4f4f8", "#fcd98a"        # bar fills
V_UP, V_DOWN, V_NS = "#ff7e79", "#a77bdc", "#c6c6c6"
COL = {"ETOH": CTRL, "IAA": IAA}
FILL = {"ETOH": CTRL_F, "IAA": IAA_F}
LAB = {"ETOH": "(−IAA)", "IAA": "(+IAA)"}
LINE = {"ETOH": "#2f74b5", "IAA": IAA}     # metagene lines: darker blue (Fig. 5 read-fate blue) for contrast
DRUG = {"CHX": "CHX"}   # the harringtonine libraries of this run are not used here
PT = r"$\it{P}$"

sheet = pd.read_csv(f"{P}/server/samples.tsv", sep="\t")
sheet = sheet[sheet.drug == "CHX"].reset_index(drop=True)
ART = set(pd.read_csv(f"{P}/analysis/out_artefacts/artefact_transcripts.tsv", sep="\t").Transcript_ID)
ann = pd.read_csv(f"{ROOT}/Annotation Toxoplasma.csv", dtype=str)
ann.columns = [c.strip().replace(" ", "_") for c in ann.columns]
ann = ann.apply(lambda c: c.str.strip())
ann = ann[ann.SO.str.lower() == "protein_coding_gene"].set_index("Transcript_ID")
CS = pd.to_numeric(ann.cds_start, errors="coerce").dropna().astype(int)
CE = pd.to_numeric(ann.cds_end, errors="coerce").reindex(CS.index).astype(int)
STATS, SRC = [], {}


def libs(drug, tr):
    return sheet[(sheet.drug == drug) & (sheet.treatment == tr)].sort_values("batch")["sample"].tolist()


def pexp(p):
    m, e = f"{p:.1e}".split("e")
    return f"{PT} = {m} × 10$^{{{int(e)}}}$"


def pfmt(p):
    return f"{PT} < 0.0001" if p < 1e-4 else f"{PT} = {p:.3f}" if p >= .001 else f"{PT} = {p:.4f}"


def letter(ax, l, dx=-.32, dy=1.08):
    ax.text(dx, dy, l, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")


def bracket(ax, x1, x2, y, text, h=.03):
    yr = ax.get_ylim()[1] - ax.get_ylim()[0]
    ax.plot([x1, x1, x2, x2], [y - h * yr, y, y, y - h * yr], color="k", lw=.7)
    ax.text((x1 + x2) / 2, y + .015 * yr, text, ha="center", va="bottom", fontsize=6.5)


def bars_paired(ax, d, ylabel, title):
    """d: DataFrame index batch, columns ETOH, IAA. Bars mean +- SD, dots, thin pair lines, paired t-test."""
    for k, tr in enumerate(["ETOH", "IAA"]):
        v = d[tr].values
        ax.bar(k, v.mean(), width=.62, color=FILL[tr], edgecolor=COL[tr], lw=.7, zorder=1)
        ax.errorbar(k, v.mean(), yerr=np.std(v, ddof=1), color=COL[tr], capsize=3, lw=.8, capthick=.8, zorder=2)
    for _, r in d.iterrows():
        ax.plot([0, 1], [r.ETOH, r.IAA], color="#bbbbbb", lw=.5, zorder=2)
    for k, tr in enumerate(["ETOH", "IAA"]):
        ax.scatter(np.full(len(d), k), d[tr], s=16, color=COL[tr], zorder=3, lw=0)
    t, p = stats.ttest_rel(d.IAA, d.ETOH)
    fc = (d.IAA / d.ETOH).mean()
    top = d.values.max()
    ax.set_ylim(0, top * 1.5)
    bracket(ax, 0, 1, top * 1.14, pfmt(p))
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["−IAA", "+IAA"])
    ax.set_xlim(-.6, 1.6)
    ax.set_ylabel(ylabel)
    ax.set_title(title, loc="center", pad=2)
    return fc, p


# ======================================================================= data
LIB = {}
for smp in sheet["sample"]:
    d = pd.read_csv(f"{R}/psites/{smp}.psites.tsv.gz", sep="\t")
    d = d[d.length.between(25, 31) & d.Transcript_ID.isin(CS.index) & ~d.Transcript_ID.isin(ART)]
    d = d.assign(rel=d.psite - d.Transcript_ID.map(CS), rel_end=d.psite - d.Transcript_ID.map(CE),
                 L=(d.Transcript_ID.map(CE) - d.Transcript_ID.map(CS) + 1))
    LIB[smp] = d
BODY = {s: d[(d.rel >= 30) & (d.rel_end <= -30)]["count"].sum() for s, d in LIB.items()}   # as start_analysis.py

# library-level AUG / body from the start_analysis matrices, artefacts removed
mm = pd.read_csv(f"{R}/start_codon/matrix_mstart.tsv", sep="\t", index_col=0)
mb = pd.read_csv(f"{R}/start_codon/matrix_body.tsv", sep="\t", index_col=0)
keep = ~mm.index.isin(ART)
LS = pd.DataFrame({"mstart": mm.loc[keep, sheet["sample"]].sum(), "body": mb.loc[mb.index.isin(mm.index[keep]), sheet["sample"]].sum()})
LS["AUG_per_body"] = LS.mstart / LS.body
LS = LS.join(sheet.set_index("sample"))

# 5'UTR-CDS-3'UTR profile (gene-weighted, offset 12; analysis/S_uorf_analysis.py): 25 + 100 + 25 bins
NB5 = 25
SCU = pd.read_csv(f"{P}/analysis/out_uorf/scaled_metagene_utr_cds_utr.tsv", sep="\t", index_col=0)

# per-transcript DESeq2 (start vs body), artefacts removed
DE = {}
for drug in DRUG:
    x = pd.read_csv(f"{R}/start_codon/deseq2_mstart_vs_body_{drug}.tsv", sep="\t")
    DE[drug] = x[~x.Transcript_ID.isin(ART)].reset_index(drop=True)


# ======================================================================= Fig. 6 (CHX)
drug = "CHX"
UO = f"{P}/analysis/out_uorf"


def lines_mean_sd(a, M, tr, lw=1):
    m, se = M.mean(axis=1), M.std(axis=1, ddof=1)
    a.fill_between(M.index, m - se, m + se, color=COL[tr], alpha=.25, lw=0)
    a.plot(M.index, m, color=COL[tr], lw=lw, label=LAB[tr])


def cloud(a, re, ri, lfc, xlab, ylab, lim):
    a.scatter(re, ri, s=4, color=IAA, alpha=.45, lw=0, rasterized=True, clip_on=False)
    med, up, w = lfc.median(), (lfc > 0).mean(), stats.wilcoxon(lfc)
    a.plot(lim, lim, color="k", lw=.7, ls="--", label="no change")
    a.plot(lim, np.array(lim) * 2 ** med, color=IAA, lw=1, label=f"median ({2 ** med:.2f}-fold)")
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(lim); a.set_ylim(lim); a.set_aspect("equal")
    a.set_xlabel(xlab); a.set_ylabel(ylab)
    a.legend(loc="upper left", fontsize=5.6, handlelength=1.3)
    a.text(.98, .03, f"n = {len(lfc):,}\n{up:.0%} increased\n{pexp(w.pvalue)}", transform=a.transAxes, ha="right", va="bottom", fontsize=5.3)
    return med, up, w.pvalue


# Fig. 6 holds two blocks: the start-codon panels a-h (this script) stacked on top of the
# virulence / metabolism panels i-l (ZG_main_virulence.draw). ROWOFF lifts a-h above them.
VIR_R1Y = 2.62                  # bottom edge of the i-k row
ROWOFF = 4.37                   # shift applied to the original a-h row positions
FW, FH = 7.1, 9.0
fig = plt.figure(figsize=(FW, FH))


def ax_in(x, y, w, h):          # position in inches -> axes
    return fig.add_axes([x / FW, y / FH, w / FW, h / FH])


def meta_err(a, M, tr):
    """mean line + per-position SD error lines (thin, transparent), n = 3 replicates"""
    m, se = M.mean(axis=1), M.std(axis=1, ddof=1)
    lc = LINE[tr]
    a.errorbar(M.index, m, yerr=se, fmt="none", ecolor=lc, elinewidth=.5, alpha=.4, capsize=0, zorder=1)
    a.plot(M.index, m, color=lc, lw=.8, label=LAB[tr], zorder=4 if tr == "ETOH" else 3,
           path_effects=[pe.Stroke(linewidth=1.5, foreground="white"), pe.Normal()])


def broken(x0, y0, w, h, lo, hi, frac=.5):
    """two-segment y axis: bottom (lo) and top (hi), top gets `frac` of the height; returns (top, bottom)"""
    gap = .06
    hb = h * (1 - frac) - gap / 2
    ht = h * frac - gap / 2
    ab = ax_in(x0, y0, w, hb)
    at = ax_in(x0, y0 + hb + gap, w, ht)
    ab.set_ylim(*lo); at.set_ylim(*hi)
    at.spines["bottom"].set_visible(False); at.tick_params(axis="x", bottom=False, labelbottom=False)
    dy_t, dy_b = .025 * h / ht, .025 * h / hb
    at.plot((-.035, .035), (-dy_t, dy_t), transform=at.transAxes, color="k", clip_on=False, lw=.7)
    ab.plot((-.035, .035), (1 - dy_b, 1 + dy_b), transform=ab.transAxes, color="k", clip_on=False, lw=.7)
    return at, ab


A = {}
YLO, YHI = (0, 3), (3, 42)
row1_y, row1_h = 2.55 + ROWOFF, 1.85
row2_y, S = .5 + ROWOFF, 1.27
LET = {}
TOPW = 1.3
# a / b: start and stop metagenes, broken y axes (cut at 3; upper segment = half of the height)
for key, x0, rng, rel_fn, xlab, ttl in [("a", .55, (-30, 60), lambda d: d.rel, "P-site relative to AUG (nt)", "main ORF start"),
                                         ("b", 2.2, (-60, 30), lambda d: d.rel_end + 2, "P-site rel. to stop codon (nt)", "main ORF stop")]:
    at, ab = broken(x0, row1_y, TOPW, row1_h, YLO, YHI)
    src = {}
    for tr in ["ETOH", "IAA"]:
        M = []
        for s in libs(drug, tr):
            d = LIB[s]
            r_ = rel_fn(d)
            k = r_.between(*rng)
            M.append(d[k].groupby(r_[k])["count"].sum().reindex(range(rng[0], rng[1] + 1), fill_value=0) / BODY[s] * 1000)
        M = pd.concat(M, axis=1, keys=libs(drug, tr))
        meta_err(at, M, tr); meta_err(ab, M, tr)
        src[tr] = M
        STATS.append(f"Fig 6{key} {tr}: max of mean {M.mean(axis=1).max():.1f} at {M.mean(axis=1).idxmax()}")
    SRC[f"Fig6{key}_{ttl.replace(' ', '_')}"] = pd.concat(src.values(), axis=1)
    for a_ in (at, ab):
        a_.set_xlim(*rng)
    at.set_yticks([10, 20, 30, 40]); ab.set_yticks([0, 1, 2, 3])
    ab.set_xticks(list(range(rng[0], rng[1] + 1, 30)))
    ab.set_xlabel(xlab)
    if key == "a":
        ab.set_ylabel("P-sites per 1,000 CDS-body P-sites")
        ab.yaxis.set_label_coords(-.2, 1.0)
        at.legend(loc="upper right", fontsize=6, handlelength=1.2, borderaxespad=0)
    at.set_title(ttl, loc="center", pad=3)
    LET[key] = (x0 - .45, row1_y + row1_h + .1)
# c 5'UTR-CDS-3'UTR
XC, WC = 3.95, 1.45
a = ax_in(XC, row1_y, WC, row1_h)
src = {}
for tr in ["ETOH", "IAA"]:
    M = SCU[libs(drug, tr)]
    meta_err(a, M, tr); src[tr] = M
SRC["Fig6c_utr_cds_utr_geneweighted"] = pd.concat(src.values(), axis=1)
for xv in (NB5 - .5, NB5 + 99.5):
    a.axvline(xv, color="#999", lw=.5, ls=":")
a.set_xticks([0, NB5, NB5 + 100, NB5 + 125]); a.set_xticklabels(["5′", "AUG", "stop", "3′"], fontsize=6)
for xc, lab in [(NB5 / 2, "5′UTR"), (NB5 + 50, "CDS"), (NB5 + 112.5, "3′UTR")]:
    a.text(xc, 1.0, lab, ha="center", va="bottom", fontsize=6.3, transform=a.get_xaxis_transform())
a.set_xlim(0, 150)
a.set_xlabel("scaled transcript position")
a.set_ylabel("P-site density (rel. to mid-CDS)")
LET["c"] = (XC - .45, row1_y + row1_h + .1)
# d where do the extra ribosomes sit? region / CDS-body P-sites, IAA / control per pair
REG = [("5′UTR", lambda d: d.rel <= -4, lambda k: CS[k] - 4),
       ("start\ncodon", lambda d: d.rel.between(-1, 1), lambda k: 3 + 0 * CS[k]),
       ("codons\n2–10", lambda d: d.rel.between(3, 29), lambda k: 27 + 0 * CS[k]),
       ("stop\ncodon", lambda d: (d.rel_end + 2).between(-3, 2), lambda k: 6 + 0 * CS[k]),
       ("3′UTR", lambda d: d.rel_end + 2 >= 3, lambda k: TLEN[k] - CE[k])]
# gene-weighted, same transcripts as panel c (CDS >= 600 nt, UTRs >= 50 nt, >= 30 CDS P-sites in every library):
# per transcript, region density (P-sites / nt) / CDS-body density, averaged over transcripts. Read-pooled values are
# dominated by single hot spots, which is why the gene-weighted form is used.
TLEN = {}
cur = None
for line in open(f"{ROOT}/Tgondii_transcripts_clean.fa"):
    if line.startswith(">"):
        cur = line[1:].strip().replace('"', "").split("|")[0].split()[0]; TLEN[cur] = 0
    else:
        TLEN[cur] += len(line.strip())
TLEN = pd.Series(TLEN).reindex(CS.index)
_tx = CS.index[~CS.index.isin(ART) & TLEN.notna()]
_cand = [t for t in _tx if CE[t] - CS[t] + 1 >= 600 and CS[t] - 1 >= 50 and TLEN[t] - CE[t] >= 50]
_cdsc = pd.concat([d[(d.rel >= 0) & (d.rel_end <= 0)].groupby("Transcript_ID")["count"].sum().rename(s_) for s_, d in LIB.items()], axis=1)
KREG = pd.Index([t for t in _cand if t in _cdsc.index and (_cdsc.loc[t].fillna(0) >= 30).all()])
blen = (CE[KREG] - 30) - (CS[KREG] + 30) + 1
rows = []
for s_ in sheet["sample"]:
    d = LIB[s_][LIB[s_].Transcript_ID.isin(KREG)]
    bd = d[(d.rel >= 30) & (d.rel_end <= -30)].groupby("Transcript_ID")["count"].sum().reindex(KREG, fill_value=0) / blen
    r_ = {"sample": s_}
    for lab, f, ln in REG:
        rd = d[f(d)].groupby("Transcript_ID")["count"].sum().reindex(KREG, fill_value=0) / ln(KREG)
        r_[lab] = (rd / bd).mean()
    rows.append(r_)
RG = pd.DataFrame(rows).set_index("sample").join(sheet.set_index("sample")[["batch", "treatment"]])
STATS.append(f"Fig 6d gene-weighted region densities: n = {len(KREG)} transcripts (same set as Fig 6c)")
XD, WD = 5.95, 1.1
a = ax_in(XD, row1_y, WD, row1_h)
fcs = {}
for i, (lab, _, _) in enumerate(REG):
    d = RG.pivot(index="batch", columns="treatment", values=lab)
    f = d.IAA / d.ETOH
    t, p = stats.ttest_rel(d.IAA, d.ETOH)      # same test as panel h
    fcs[lab] = f
    a.bar(i, f.mean(), width=.65, color=IAA_F, edgecolor=IAA, lw=.7)
    a.errorbar(i, f.mean(), yerr=np.std(f, ddof=1), color=IAA, capsize=2, lw=.8, capthick=.8)
    a.scatter(np.full(len(f), i), f, s=8, color=IAA, zorder=3, lw=0)
    a.text(i, max(f.max(), 1.0) + .1, pfmt(p).replace(f"{PT} = ", "").replace(f"{PT} < ", "<"), ha="center", va="bottom", fontsize=5.2, rotation=90)
    STATS.append(f"Fig 6d {lab.replace(chr(10), ' ')}: gene-weighted density / CDS-body density, IAA/control per pair "
                 f"{', '.join(f'{v:.2f}' for v in f)}; mean {f.mean():.2f}; paired t-test P = {p:.4f}")
SRC["Fig6d_region_per_body_per_library"] = RG
a.axhline(1, color="k", lw=.6, ls="--")
a.set_xticks(range(len(REG))); a.set_xticklabels([l for l, _, _ in REG], fontsize=5.6, rotation=90)
a.set_xlim(-.6, len(REG) - .4)
a.set_ylim(0, max(v.max() for v in fcs.values()) * 1.35)
a.set_ylabel("+IAA / −IAA (density rel. to CDS body)")
a.set_title("region change", loc="center", pad=3)
LET["d"] = (XD - .48, row1_y + row1_h + .1)

# row 2: four equal square panels, aligned
X2 = [.48, 2.27, 3.92, 5.78]
# f translated-uORF start metagene (order follows the text: e main-ORF cloud, f uORF metagene, g uORF cloud, h bars)
mu = pd.read_csv(f"{UO}/metagene_translated_uAUG_per1000body.tsv", sep="\t", index_col=0)
TRN = pd.read_csv(f"{UO}/uorfs_with_psites.tsv", sep="\t", index_col=0)
TRN = TRN[TRN.translated]
a = ax_in(X2[1], row2_y, S, S)
for tr in ["ETOH", "IAA"]:
    meta_err(a, mu[libs(drug, tr)].loc[-30:45], tr)
SRC["Fig6f_uAUG_metagene_translated"] = mu
a.set_xlim(-30, 45); a.set_xticks([-30, 0, 30])
a.set_xlabel("P-site relative to uORF AUG (nt)"); a.set_ylabel("P-sites per 1,000\nCDS-body P-sites", labelpad=2)
a.set_title(f"uORF start ({len(TRN):,} uORFs)", loc="center", pad=3, fontsize=6.8)
a.legend(loc="upper right", handlelength=1.2, fontsize=6, borderaxespad=0)
# f / g clouds (filter: >= 3 start P-sites summed over libraries, mean body >= 10; U_start_per_transcript.R)
# f: all mRNAs (with or without uORFs); g: mRNAs with translated uORFs (80S footprints in frame), summed over their uAUGs
CL = {tag: pd.read_csv(f"{UO}/per_transcript_start_vs_body_{tag}.tsv", sep="\t") for tag in ["mORF", "uORF"]}
CLIM = [1e-3, 1]    # axis range; points outside it are drawn on the border and counted in the stats file
for key, xx, tag, ttl in [("e", X2[0], "mORF", "main ORF AUG / CDS body"), ("g", X2[2], "uORF", "translated uORF AUGs / CDS body")]:
    x = CL[tag]
    a = ax_in(xx, row2_y, S, S)
    med, up, pw = cloud(a, x.ratio_ETOH.clip(*CLIM), x.ratio_IAA.clip(*CLIM), x.log2FC.dropna(), "−IAA", "+IAA", CLIM)
    for ax_ in (a.xaxis, a.yaxis):
        ax_.set_major_locator(matplotlib.ticker.FixedLocator([1e-3, 1e-2, 1e-1, 1]))
        ax_.set_minor_locator(LogLocator(base=10, subs=[1.0], numticks=12)); ax_.set_minor_formatter(NullFormatter())
    a.xaxis.labelpad = 1; a.yaxis.labelpad = 0
    a.set_title(ttl, loc="center", pad=3, fontsize=6.8 if tag == "mORF" else 6.2)
    STATS.append(f"Fig 6{key} {tag} start/body per transcript (>= 3 start P-sites in total, mean body >= 10): n = {x.log2FC.notna().sum()}, "
                 f"median {2 ** med:.2f}-fold, {up:.1%} up, Wilcoxon P = {pw:.2e}; padj<0.05 up {((x.padj < .05) & (x.log2FC > 0)).sum()}, "
                 f"down {((x.padj < .05) & (x.log2FC < 0)).sum()}; axis {CLIM[0]:.1e}-{CLIM[1]:.1e}, "
                 f"points outside (drawn on border): {((x[['ratio_ETOH', 'ratio_IAA']] < CLIM[0]) | (x[['ratio_ETOH', 'ratio_IAA']] > CLIM[1])).any(axis=1).sum()}")
    SRC[f"Fig6{key}_{tag}_per_transcript"] = x
# h bars
lu = pd.read_csv(f"{UO}/library_translated_uAUG.tsv", sep="\t", index_col=0)
LS["uAUG_per_body"] = lu.uAUG_translated / lu.body_global
a = ax_in(X2[3], row2_y, S, S)
gs_ = []
for k, (col, lab) in enumerate([("AUG_per_body", "main ORF"), ("uAUG_per_body", "uORFs")]):
    d = LS.pivot(index="batch", columns="treatment", values=col) * 1000
    x0 = k * 2.6
    for t_, tr in enumerate(["ETOH", "IAA"]):
        v = d[tr].values
        a.bar(x0 + t_, v.mean(), width=.7, color=FILL[tr], edgecolor=COL[tr], lw=.7, label=LAB[tr] if k == 0 else None)
        a.errorbar(x0 + t_, v.mean(), yerr=np.std(v, ddof=1), color=COL[tr], capsize=2.5, lw=.8, capthick=.8)
    for _, r in d.iterrows():
        a.plot([x0, x0 + 1], [r.ETOH, r.IAA], color="#bbbbbb", lw=.5, zorder=2)
    for t_, tr in enumerate(["ETOH", "IAA"]):
        a.scatter(np.full(3, x0 + t_), d[tr], s=10, color=COL[tr], zorder=3, lw=0)
    t, p = stats.ttest_rel(d.IAA, d.ETOH)
    fc = (d.IAA / d.ETOH).mean()
    gs_.append((x0, d.values.max(), p, fc))
    STATS.append(f"Fig 6h {lab}: per 1,000 body P-sites {d.ETOH.mean():.1f} -> {d.IAA.mean():.1f}, fold {fc:.3f}, paired t-test P = {p:.4f}")
    SRC[f"Fig6h_{lab.replace(' ', '_')}"] = d
top = max(v for _, v, _, _ in gs_)
a.set_ylim(0, top * 1.45)
for x0, v, p, fc in gs_:
    bracket(a, x0, x0 + 1, v * 1.08, f"{pfmt(p)}\n{fc:.2f}-fold")
a.set_xticks([.5, 3.1]); a.set_xticklabels(["main ORF\nAUG", "uORF\nAUGs"])
a.set_xlim(-.6, 4.2)
a.set_ylabel("start-codon P-sites per\n1,000 CDS-body P-sites", labelpad=2)
a.legend(loc="lower center", fontsize=5.6, handlelength=1, ncol=2, bbox_to_anchor=(.5, .98), borderaxespad=0, columnspacing=.8)
for k, xx in zip("efgh", X2):
    LET[k] = (max(xx - .5, .02), row2_y + S + .17)
for k, (xx, yy) in LET.items():
    fig.text(xx / FW, yy / FH, k, fontsize=10, fontweight="bold", va="bottom", ha="left")
# rows 3-4: importing the module runs its analysis and exposes draw()
import ZG_main_virulence as VIR            # noqa: E402  (after the rcParams/style setup above)

VIR.draw(fig, FW, FH, R1Y=VIR_R1Y, letters="ijkl", caption=False)
fig.savefig(f"{OUT}/Fig6_start_codon_accumulation.pdf")
fig.savefig(f"{OUT}/Fig6_preview.png", dpi=200)

# ======================================================================= Extended Data (CHX)
EDW, EDH = 7.1, 14.9
ed = plt.figure(figsize=(EDW, EDH))
# the 2026 panels a-j occupy the upper part of the page; the 2025 QC block (k-n, drawn by
# ZF_ED_2025_QC.draw) sits underneath, so both experiments share one Extended Data figure
ED_SPLIT = 5.20                 # inches of figure height reserved for the 2025 block
g = ed.add_gridspec(4, 3, height_ratios=[1.15, 1, 1, 1], hspace=.62, wspace=.55, left=.13, right=.98,
                    top=.955, bottom=ED_SPLIT / EDH)
g2 = g[1, :].subgridspec(1, 2, wspace=.35)
# a read fate (original layout, Fig. 5 colours) + mapped reads
st = pd.read_csv(f"{R}/counts/read_stats_per_step.tsv", sep="\t", index_col=0)
order = libs(drug, "ETOH") + libs(drug, "IAA")
st = st.loc[order]
fate = pd.DataFrame({"too short / adapter dimer": st.raw - st.trimmed, r"$\it{T.\ gondii}$ rRNA": st.trimmed - st.non_Tg_rRNA,
                     "> 50 nt": st.non_Tg_rRNA - st.max50nt, "human rRNA": st.max50nt - st.non_hs_rRNA,
                     r"not aligned to $\it{T.\ gondii}$ transcriptome": st.non_hs_rRNA - st["mapped_tx(primary)"],
                     r"aligned to $\it{T.\ gondii}$ transcriptome": st["mapped_tx(primary)"]})
pct = fate.div(st.raw, axis=0) * 100
fcols = ["#d9d9d9", "#9e9e9e", "#fcd98a", "#ff7e79", "#cba1ff", "#2f74b5"]
a = ed.add_subplot(g[0, :])      # the aligned-read side bars were redundant with the blue stack segment
sh = sheet.set_index("sample")
ylab = [f"{'−' if sh.treatment[s] == 'ETOH' else '+'}IAA, replicate {k % 3 + 1}" for k, s in enumerate(order)]
y = np.arange(len(pct))[::-1]
left = np.zeros(len(pct))
for c, col in zip(pct.columns, fcols):
    a.barh(y, pct[c], left=left, color=col, height=.72, label=c, edgecolor="white", lw=.5)
    left += pct[c].values
a.set_yticks(y); a.set_yticklabels(ylab)
a.set_xlabel("% of sequenced reads"); a.set_xlim(0, 100)
a.legend(ncol=3, loc="lower center", bbox_to_anchor=(.5, 1.02), fontsize=5.8, handlelength=1, columnspacing=1)
mt = st["mapped_tx(primary)"] / 1e6
SRC["ED_a_read_fate_pct"] = pct; SRC["ED_a_read_fate_reads"] = fate
STATS.append("ED a: aligned reads (M): " + ", ".join(f"{s} {v:.2f}" for s, v in mt.items()))
# b lengths
a = ed.add_subplot(g2[0, 0])
sr = {}
for tr in ["ETOH", "IAA"]:
    M = []
    for s in libs(drug, tr):
        dd = pd.read_csv(f"{R}/length_dists/{s}.lengths.tsv", sep="\t", header=None, names=["s", "set", "len", "n"])
        dd = dd[dd.set == "transcriptome_primary"].set_index("len").n
        M.append((dd / dd.sum() * 100).rename(s))
    M = pd.concat(M, axis=1).fillna(0).loc[18:40]
    a.fill_between(M.index, M.mean(1) - M.std(1, ddof=1), M.mean(1) + M.std(1, ddof=1), color=COL[tr], alpha=.25, lw=0)
    a.plot(M.index, M.mean(1), color=COL[tr], lw=1, marker="o", ms=1.8, label=LAB[tr])
    sr[tr] = M
a.axvspan(24.5, 31.5, color="#f2f2f2", zorder=0, lw=0)
a.set_xlabel("footprint length (nt)"); a.set_ylabel("% of aligned reads")
a.legend(loc="upper right", fontsize=6)
SRC["ED_b_lengths"] = pd.concat(sr.values(), axis=1)
eb = a
# c frame
fr_rows = []
for s, dd in LIB.items():
    b_ = dd[(dd.rel >= 30) & (dd.rel_end <= -30)]
    f = b_.groupby(b_.rel % 3)["count"].sum()
    fr_rows.append({"sample": s, **{f"frame {k}": f.get(k, 0) / f.sum() * 100 for k in range(3)}})
FR = pd.DataFrame(fr_rows).merge(sheet, on="sample")
a = ed.add_subplot(g2[0, 1])
for k in range(3):
    for t_, tr in enumerate(["ETOH", "IAA"]):
        v = FR[FR.treatment == tr][f"frame {k}"]
        x0 = k + (t_ - .5) * .36
        a.bar(x0, v.mean(), width=.34, color=FILL[tr], edgecolor=COL[tr], lw=.6, label=LAB[tr] if k == 0 else None)
        a.errorbar(x0, v.mean(), yerr=v.std(ddof=1), color=COL[tr], capsize=2, lw=.6)
        a.scatter(np.full(len(v), x0), v, s=6, color=COL[tr], lw=0, zorder=3)
a.set_xticks(range(3)); a.set_xlabel("reading frame"); a.set_ylabel("% of CDS P-sites"); a.set_ylim(0, 100)
a.legend(loc="upper right", fontsize=6)
SRC["ED_c_frame"] = FR.set_index("sample")
ec = a
STATS.append("ED c: frame-0 % (mean): " + ", ".join(f"{tr} {FR[FR.treatment == tr]['frame 0'].mean():.1f}" for tr in ["ETOH", "IAA"]))
# row 3, in the order the text cites them (V_initiation_decomposition.py; gene-weighted, same transcripts as Fig. 6c/d):
#   d origin of the codon 2-10 P-sites (stacked)    e share of the +IAA increase / share expected at random
#   f origin of the 5'UTR P-sites (stacked)         g share of the +IAA increase / share expected at random
# "random" = footprints placed uniformly within each transcript's region, i.e. each class gets its share of positions.
CMP = pd.read_csv(f"{P}/analysis/out_initiation/components.tsv", sep="\t").set_index("measure")
SRP = pd.read_csv(f"{P}/analysis/out_initiation/share_ratio_per_pair.tsv", sep="\t")
SRS = pd.read_csv(f"{P}/analysis/out_initiation/share_ratio_summary.tsv", sep="\t").set_index("measure")
# (keys in components, label, colour); the two downstream-AUG classes are merged ("dAUG (both)")
DEC = {"cds2-10": ("codons 2–10", [(["dAUG in frame", "dAUG out of frame"], "dAUG (both)", "downstream AUG", "#a77bdc"),
                                    (["frame 0"], "frame 0", "main-ORF frame", "#73a9d4"),
                                    (["frame +1/+2"], "frame +1/+2", "frame +1/+2", "#c6c6c6")]),
       "5UTR": ("5′UTR", [(["uAUG"], "uAUG", "upstream AUG", "#ed7e20"), (["translated uORF"], "translated uORF", "translated uORF", "#f7b267"),
                          (["other uAUG-ORF"], "other uAUG-ORF", "other uAUG-ORF", "#fcd98a"),
                          (["no uAUG-ORF"], "no uAUG-ORF", "outside AUG-ORFs", "#c6c6c6")])}
y3 = g[2, 0].get_position(ed)


def ax_ed(x, w, slot=None):      # inches (x) -> figure axes on a gridspec row
    p = slot if slot is not None else y3
    return ed.add_axes([x / EDW, p.y0, w / EDW, p.height])


def stacked(a, reg):
    ttl, cls = DEC[reg]
    rows = []
    for k, cond in enumerate(["EtOH", "IAA"]):
        bottom = 0
        for keys, rk, lab, col in cls:
            v = CMP.loc[[f"{reg}|{kk}" for kk in keys], cond].sum()
            a.bar(k, v, bottom=bottom, width=.62, color=col, edgecolor="white", lw=.5)
            bottom += v
            rows.append({"class": lab, "condition": cond, "density_rel_CDS_body": v})
    a.set_xticks([0, 1]); a.set_xticklabels(["−IAA", "+IAA"]); a.set_xlim(-.55, 1.55)
    a.set_ylim(0, bottom * 1.12)
    a.set_ylabel("P-site density\nrel. to CDS body")
    a.set_title(ttl, pad=3)
    return pd.DataFrame(rows)


def share_ratio(a, reg):
    ttl, cls = DEC[reg]
    out = []
    for i, (keys, rk, lab, col) in enumerate(cls):
        y = len(cls) - 1 - i
        m = f"{reg}|{rk}"
        sh = CMP.loc[[f"{reg}|{kk}" for kk in keys], "share_of_increase"].sum()
        ex = CMP.loc[[f"{reg}|{kk}" for kk in keys], "expected_share_of_increase"].sum()
        r = sh / ex
        a.barh(y, r - 1, left=1, height=.6, color=col, edgecolor="white", lw=.5)
        pp = SRP[SRP.measure == m].ratio
        a.scatter(pp.clip(lower=.05), np.full(len(pp), y) + np.array([-.12, 0, .12])[:len(pp)], s=6, color="k", lw=0, zorder=3)
        pv = SRS.loc[m, "P_log2ratio_vs_0"]
        a.text(1.04, y, f"{sh:.0%} / {ex:.0%}", transform=a.get_yaxis_transform(), va="center", fontsize=5.6)
        out.append({"class": lab, "share_of_increase": sh, "expected_share_random": ex, "ratio": r,
                    "ratio_per_pair": ", ".join(f"{v:.2f}" for v in pp), "P_log2ratio_vs_0": pv})
    a.text(1.04, len(cls) - .45, "observed /\nrandom", transform=a.get_yaxis_transform(), va="bottom", fontsize=5.4, linespacing=1)
    a.axvline(1, color="k", ls="--", lw=.6)
    a.set_xscale("log"); a.set_xlim(.1, 50)
    a.xaxis.set_major_locator(mticker.FixedLocator([.1, 1, 10]))
    a.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))
    a.set_yticks(range(len(cls))); a.set_yticklabels([c[2] for c in cls][::-1])
    a.tick_params(axis="y", length=0)
    a.set_ylim(-.6, len(cls) - .4)
    a.set_xlabel("share of increase /\nshare at random")
    a.set_title("+IAA increase", pad=3)
    return pd.DataFrame(out)


# rows 3-4, lettered in the order the text cites them:
#   d, e  codons 2-10: composition and share-of-increase / random   (V_initiation_decomposition.py)
#   f, g  mRNA features and GO terms against start-codon accumulation
#         (f: X_start_TE_features.py feature_correlations.tsv; g: Y_start_TE_GO.py GO_rank_start.tsv)
#   h, i  5'UTR: composition and share-of-increase / random
#   j     footprint 5'/3' ends at start codons (X_start_TE_features.py); cited by the following section
y4 = g[3, 0].get_position(ed)
FEAT = f"{P}/analysis/out_features"
SBW, RW = .42, .75

ed_d = ax_ed(.72, SBW); SRC["ED_d_cds2-10_components"] = stacked(ed_d, "cds2-10")
ed_e = ax_ed(2.10, RW); SRC["ED_e_cds2-10_share_ratio"] = share_ratio(ed_e, "cds2-10")
ed_h = ax_ed(.72, SBW, y4); SRC["ED_h_5UTR_components"] = stacked(ed_h, "5UTR")
ed_i = ax_ed(2.10, RW, y4); SRC["ED_i_5UTR_share_ratio"] = share_ratio(ed_i, "5UTR")
for ls, reg in [("d, e", "cds2-10"), ("h, i", "5UTR")]:
    x = CMP[CMP.index.str.startswith(reg + "|")]
    STATS.append(f"ED {ls} {reg}: " + "; ".join(
        f"{m.split('|')[1]} {r.EtOH:.3f}->{r.IAA:.3f} ({r.fold:.2f}x, P={r.P_paired_t:.3f}; {r.share_of_increase:.0%} of increase, random "
        f"{r.expected_share_of_increase:.0%}; enrichment over random {r.enrichment_EtOH:.2f}->{r.enrichment_IAA:.2f}, P={r.P_enrichment_change:.3f})"
        for m, r in x.iterrows()))
    STATS.append(f"ED {ls} share ratio (observed/random) per pair: " + "; ".join(
        f"{m.split('|')[1]} {r.ratio_mean:.2f} [{r.ratio_min:.2f}-{r.ratio_max:.2f}], one-sample t on log2 P={r.P_log2ratio_vs_0:.4f}"
        for m, r in SRS[SRS.index.str.startswith(reg + "|")].iterrows()))

# f  mRNA features vs start-codon accumulation (partial Spearman)
ed_f = ax_ed(4.68, .80)
PRETTY = {"baseline start occupancy (log2 start/body, -IAA)": "start occupancy in controls",
          "MFE/nt -30..+30": "less structure at start", "5'UTR length (log10)": "5′UTR length",
          "translated uORFs (n)": "translated uORFs", "upstream AUGs (n)": "upstream AUGs",
          "predicted uORFs (n)": "predicted uORFs", "distance first uAUG to mAUG (log10)": "distance last uAUG→AUG",
          "start context score (T. gondii PWM)": "start context (PWM)", "-3 purine": "−3 purine", "+4 G": "+4 G",
          "N-term prolines aa 2-10": "N-term prolines", "CDS length (log10)": "CDS length", "GC 5'UTR": "GC, 5′UTR",
          "MFE/nt CDS +1..+90": "structure, CDS +1..+90", "expression (log10 CDS-body P-sites, -IAA)": "expression",
          "signal peptide (SignalP, ToxoDB)": "signal peptide", "transmembrane (ToxoDB)": "transmembrane",
          "out-of-frame AUGs in codons 2-50 (n)": "out-of-frame AUGs, codons 2–50"}
CO = pd.read_csv(f"{FEAT}/feature_correlations.tsv", sep="\t")
cs = CO[CO.outcome == "start"].copy()
cs["lab"] = cs.feature.map(lambda f: PRETTY.get(f, f))
cs = cs.reindex(cs.partial_rho.abs().sort_values(ascending=False).index).head(11).iloc[::-1]
yy = np.arange(len(cs))
ed_f.barh(yy, cs.partial_rho, color=[COL["IAA"] if p < .05 else "#c6c6c6" for p in cs.partial_padj],
          height=.68, edgecolor="white", lw=.4)
ed_f.axvline(0, color="k", lw=.6)
ed_f.set_yticks(yy); ed_f.set_yticklabels(cs.lab, fontsize=5.2); ed_f.tick_params(axis="y", length=0)
ed_f.set_xlim(-.28, .28); ed_f.set_xticks([-.2, 0, .2])
ed_f.set_xlabel("partial Spearman ρ")
ed_f.set_title("mRNA features vs start-codon\naccumulation ($R^2$ = 0.11, all features)", fontsize=6, pad=3)
SRC["ED_f_feature_correlations"] = cs
STATS.append("ED f: top features (partial rho): " + "; ".join(f"{r.lab} {r.partial_rho:+.2f} (padj {r.partial_padj:.3g})"
                                                              for _, r in cs.iloc[::-1].iterrows()))

# g  GO terms: nothing is enriched for start-codon accumulation
ed_g = ax_ed(6.22, .62)
GO = pd.read_csv(f"{FEAT}/GO_rank_start.tsv", sep="\t")
ed_g.scatter(2 ** GO.delta_median, -np.log10(GO.padj), s=4, color="#8c8c8c", lw=0, alpha=.55)
ed_g.axhline(-np.log10(.05), color=COL["IAA"], lw=.7, ls="--")
ed_g.text(.04, -np.log10(.05), "padj = 0.05", color=COL["IAA"], fontsize=5, va="bottom", ha="left",
          transform=ed_g.get_yaxis_transform())
ed_g.axvline(1, color="grey", lw=.5, ls=":")
ed_g.set_xscale("log"); ed_g.set_xlim(.45, 2.2)
ed_g.xaxis.set_major_locator(mticker.FixedLocator([.5, 1, 2]))
ed_g.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))
ed_g.xaxis.set_minor_locator(mticker.NullLocator())
ed_g.set_ylim(0, 1.6)
ed_g.set_xlabel("in term / other\ngenes (fold)", fontsize=6.3)
ed_g.set_ylabel("−log10 padj", fontsize=6.3)
ed_g.set_title(f"GO terms: 0 of {len(GO):,}\nenriched", fontsize=6, pad=3)
SRC["ED_g_GO_start"] = GO
STATS.append(f"ED g: GO rank test on start-codon accumulation: 0 of {len(GO)} terms padj < 0.05; "
             f"smallest padj {GO.padj.min():.3f} ({GO.iloc[0].term})")

# j  footprint length at start codons vs in the CDS body (replaces the earlier 5'/3'-end profiles:
#    the same point - footprints at starts are ordinary 80S footprints - read off a familiar plot)
ed_j = ax_ed(4.68, 1.45, y4)
LD = pd.read_csv(f"{FEAT}/claim_footprint_length_by_region.tsv", sep="\t")
bd = LD[LD.region == "body"].pivot(index="length", columns="sample", values="frac").mean(1) * 100
ed_j.plot(bd.index, bd, color="#9e9e9e", lw=1, ls=(0, (2.5, 1.5)), label="CDS body (both)", zorder=2)
for tr in ["ETOH", "IAA"]:
    m = LD[(LD.region == "start") & (LD.treatment == tr)].pivot(index="length", columns="sample", values="frac") * 100
    ed_j.fill_between(m.index, m.mean(1) - m.std(1, ddof=1), m.mean(1) + m.std(1, ddof=1), color=COL[tr], alpha=.25, lw=0)
    ed_j.plot(m.index, m.mean(1), color=COL[tr], lw=1, marker="o", ms=1.8, label=f"start codon {LAB[tr]}", zorder=3)
ed_j.axvspan(24.5, 31.5, color="#f2f2f2", zorder=0, lw=0)
ed_j.set_xlabel("footprint length (nt)"); ed_j.set_ylabel("% of reads")
ed_j.legend(fontsize=5.2, loc="upper right", handlelength=1.4, frameon=False, labelspacing=.25)
ed_j.set_title("footprint length at start codons", fontsize=6, pad=3)
SRC["ED_j_length_at_start"] = LD
_g = pd.read_csv(f"{FEAT}/claim_footprint_geometry.tsv", sep="\t")
_s = _g[_g.region == "start"]
STATS.append("ED j: mean footprint length at start codons {:.2f} (-IAA) vs {:.2f} (+IAA); CDS body {:.2f} vs {:.2f}".format(
    _s[_s.treatment == "ETOH"].mean_length.mean(), _s[_s.treatment == "IAA"].mean_length.mean(),
    _g[(_g.region == "body") & (_g.treatment == "ETOH")].mean_length.mean(),
    _g[(_g.region == "body") & (_g.treatment == "IAA")].mean_length.mean()))

ed.canvas.draw()
for l, ax_ in [("a", ed.axes[0]), ("b", eb), ("c", ec), ("d", ed_d), ("e", ed_e), ("f", ed_f), ("g", ed_g),
               ("h", ed_h), ("i", ed_i), ("j", ed_j)]:
    bb = ax_.get_tightbbox(ed.canvas.get_renderer()).transformed(ed.transFigure.inverted())
    ed.text(bb.x0 - .005, ax_.get_position().y1 + (.030 if l == "a" else .018), l, fontsize=10, fontweight="bold", va="bottom")
# ---- k-n  the same QC panels for the 2025 experiment (1 h, cycloheximide at lysis only)
import ZF_ED_2025_QC as ED25            # noqa: E402

SRC25, STATS25 = ED25.draw(ed, EDW, EDH, y0=.78, letters="klmn", caption=True, ref="a–c")
STATS += STATS25
ed.savefig(f"{OUT}/EDFig_start_accumulation_QC.pdf")
ed.savefig(f"{OUT}/EDFig_preview.png", dpi=200)

# ======================================================================= source data + stats
with pd.ExcelWriter(f"{OUT}/source_data_Fig6_EDFig.xlsx") as xw:
    for k, v in SRC.items():
        v.to_excel(xw, sheet_name=re.sub(r"[^A-Za-z0-9_]", "", k)[:31])
STATS.insert(0, f"CHX libraries only. Artefact transcripts removed: {len(ART)} (analysis/Q_artefact_filter.py). P-site offset 12, 25-31 nt.")
open(f"{OUT}/Fig6_EDFig_stats.txt", "w").write("\n".join(STATS) + "\n")
print("\n".join(STATS))
