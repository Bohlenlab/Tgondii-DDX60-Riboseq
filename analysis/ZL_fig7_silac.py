#!/usr/bin/env python3
"""Build Figure 7 and its Extended Data figure from the cross-analysis.

Figure 7, one row
  a  share of each protein newly made during the labelling window, per replicate
  b  volcano of newly synthesised protein, depleted over control, with the two Ribo-seq classes
  c  cumulative distribution of the same values for those classes against all quantified proteins
  d  the same as boxes, with the mRNAs tested for start-codon accumulation that did not accumulate
     as an internal control

Extended Data figure
  a  light against heavy channel
  b  GO enrichment of the proteins with reduced synthesis

All values come from ZI_silac_cross.py, which is imported rather than re-implemented, so figure and
tables cannot diverge.

Inputs:  ZI_silac_cross.py
Outputs: figures/publication/Fig7_pSILAC.pdf, EDFig_pSILAC_supplement.pdf, source data, stats
Usage:   TG_ROOT=<project root> python3 ZL_fig7_silac.py
"""
import os

import matplotlib
import numpy as np
import pandas as pd
from scipy import stats

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import ZI_silac_cross as Z                      # noqa: E402

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "Arial", "font.size": 7,
                     "axes.linewidth": .6, "xtick.major.width": .6, "ytick.major.width": .6})
OUT = f"{Z.P}/figures/publication"
os.makedirs(OUT, exist_ok=True)
C_DOWN, C_RP, C_GREY, C_ORA, C_BLU = "#c0392b", "#7b4fa8", "#c9c9c9", "#ed7e20", "#2f74b5"
ms = Z.ms
TE = Z.READOUTS["TE_1h_whole_tx"]
TE_DOWN = {g for g in ms.index if g in TE.index and TE.ribo_dir[g] == "down"}
# the figure uses the joint footprint set (down in BOTH runs) - the same set Fig. 6j/6k are built on.
# TE_DOWN is kept for the stats file: it carries a larger abundance-adjusted effect (see
# out_silac/class_comparison.tsv), but it is a different, 1 h-only definition.
JOINT = Z.SHARED_DOWN & set(ms.index)
ACC_HIT = set(Z.bg_a) & Z.ACC_SIG                     # significant start-codon accumulation
ACC_NS = set(Z.bg_a) - Z.ACC_SIG                      # tested for accumulation, not significant
MED = ms.MS_log2FC.median()
NAMED = {"TGME49_288380": "HSP90", "TGME49_288360": "TrpRS2",
         "TGME49_224850": "PABP", "TGME49_207640": "IleRS"}
NOFF = {"TGME49_288380": (-17, -8), "TGME49_288360": (-21, 3), "TGME49_224850": (6, -7),
        "TGME49_207640": (6, 2)}
SHORTGO = {"generation of precursor metabolites and energy": "precursor metab. / energy",
           "nucleoside diphosphate metabolic process": "nucleoside diphosphate metab.",
           "nucleoside diphosphate catabolic process": "nucleoside diphosphate catab.",
           "purine-containing compound metabolic process": "purine compound metabolism",
           "carbohydrate derivative catabolic process": "carbohydrate deriv. catabolism",
           "carbohydrate biosynthetic process": "carbohydrate biosynthesis",
           "nucleobase-containing small molecule metabolic process": "nucleobase small-molecule",
           "glucose metabolic process": "glucose metabolism",
           "cytoplasmic translation": "cytoplasmic translation",
           "cell redox homeostasis": "redox homeostasis"}
STATS = []
SRC = {}
FW, FH = 7.1, 2.55
fig = plt.figure(figsize=(FW, FH))
ax_in = lambda x, y, w, h: fig.add_axes([x / FW, y / FH, w / FW, h / FH])
# one row of four panels; the plotting areas are about the same width, the differences in the
# surrounding space are the GO term labels (b) and the group labels (d)
RY, RH = .62, 1.5

# ---------------------------------------------------------------- a  bulk synthesis rate
# the within-sample heavy/light ratio needs no between-sample normalisation (ZI_silac_cross.py)
rate = ax_in(.52, RY, .66, RH)
RATE = Z.RATE.copy()
CFILL, CLINE = {"Control": "#e4f4f8", "IAA": "#fcd98a"}, {"Control": "#2f74b5", "IAA": "#ed7e20"}
for i, cond in enumerate(["Control", "IAA"]):
    v = RATE[RATE.condition == cond].median_fraction_new_6h * 100
    rate.bar(i, v.mean(), width=.62, color=CFILL[cond], edgecolor=CLINE[cond], lw=.7, zorder=2)
    rate.errorbar(i, v.mean(), yerr=v.std(ddof=1), color=CLINE[cond], capsize=2.5, lw=.7, zorder=3)
    rate.scatter(np.full(len(v), i), v, s=7, color=CLINE[cond], lw=0, zorder=4)
cv = RATE[RATE.condition == "Control"].median_fraction_new_6h
iv = RATE[RATE.condition == "IAA"].median_fraction_new_6h
pv_rate = stats.ttest_ind(cv, iv, equal_var=False).pvalue
rate.plot([0, 0, 1, 1], [23.5, 24.3, 24.3, 23.5], color="k", lw=.6, clip_on=False)
rate.text(.5, 24.6, f"{iv.mean() / cv.mean():.2f}×\nP = {pv_rate:.3f}", ha="center", va="bottom", fontsize=5)
rate.set_xticks([0, 1]); rate.set_xticklabels(["−IAA", "+IAA"], fontsize=6.5)
rate.set_xlim(-.62, 1.62); rate.set_ylim(0, 29)
rate.set_yticks([0, 5, 10, 15, 20])
rate.set_ylabel("newly made protein after 6 h\n(% of signal, median protein)", fontsize=6.3)
rate.set_title("bulk synthesis", fontsize=6, pad=12)
SRC["Fig7a_bulk_synthesis_rate"] = RATE
STATS.append(f"Fig 7a: median fraction newly made in 6 h {cv.mean() * 100:.1f}% (-IAA) vs {iv.mean() * 100:.1f}% "
             f"(+IAA), ratio {iv.mean() / cv.mean():.2f}, Welch t-test P = {pv_rate:.3g}; rate constants "
             f"{-np.log(1 - cv.mean()) / 6:.4f}/h vs {-np.log(1 - iv.mean()) / 6:.4f}/h")

# ---------------------------------------------------------------- b  volcano
a = ax_in(1.95, RY, 1.45, RH)
x, y = ms.MS_log2FC.clip(-6, 6), ms.MS_negLogP
# the same two classes as panels c and d, drawn in the same colours; the joint set goes on top
rest = ms.index.difference(sorted(JOINT | ACC_HIT))
a.scatter(x[rest], y[rest], s=2, color=C_GREY, lw=0, alpha=.5, label="all quantified (2,465)")
a.scatter(x[sorted(ACC_HIT)], y[sorted(ACC_HIT)], s=4, color=C_BLU, lw=0, zorder=3,
          label=f"start-codon accumulation ({len(ACC_HIT)})")
a.scatter(x[sorted(JOINT)], y[sorted(JOINT)], s=6, color=C_DOWN, lw=0, zorder=4,
          label=f"reduced footprints in both runs ({len(JOINT)})")
a.axhline(1.3, color="k", lw=.5, ls="--")
a.axvline(0, color="grey", lw=.4, ls=":")
a.axvline(MED, color="#555555", lw=.7)
a.text(MED, 1.005, f"median {MED:.2f}", color="#555555", fontsize=5, ha="center", va="bottom",
       transform=matplotlib.transforms.blended_transform_factory(a.transData, a.transAxes))
for g, lab in NAMED.items():
    if g in ms.index:
        a.annotate(lab, (x[g], y[g]), xytext=NOFF[g], textcoords="offset points", fontsize=5,
                   color="#333333", zorder=6)
        a.scatter([x[g]], [y[g]], s=9, facecolor="none", edgecolor="#333333", lw=.5, zorder=6)
a.set_xlim(-6.3, 6.3); a.set_xticks([-6, -3, 0, 3, 6]); a.set_ylim(-1.55, y.max() * 1.06)
a.set_yticks([0, 1, 2, 3, 4, 5])          # the strip below 0 only carries the legend
a.set_xlabel("protein synthesis change,\n+IAA / −IAA (log2)")
a.set_ylabel("−log10 P")
a.text(.03, .99, f"{(ms.MS_dir == 'down').sum()} down", transform=a.transAxes, fontsize=5.6,
       color=C_DOWN, fontweight="bold", va="top")
a.text(.97, .99, f"{(ms.MS_dir == 'up').sum()} up", transform=a.transAxes, fontsize=5.6,
       color=C_ORA, fontweight="bold", va="top", ha="right")
a.legend(fontsize=4.8, frameon=False, loc="lower center", bbox_to_anchor=(.5, -.03),
         handlelength=.8, borderpad=.1, labelspacing=.22, markerscale=1.6)
a.set_title("newly synthesised protein, 1 h + 6 h label", fontsize=6, pad=9)
SRC["Fig7b_pSILAC_volcano"] = pd.DataFrame({"log2FC": ms.MS_log2FC, "negLogP": ms.MS_negLogP,
                                            "class": np.where(ms.index.isin(sorted(JOINT)),
                                                              "reduced footprints, both runs",
                                                              np.where(ms.index.isin(sorted(ACC_HIT)),
                                                                       "start-codon accumulation", "other"))})
STATS.append("comparison of the candidate classes is in out_silac/class_comparison.tsv; the 1 h TE-down "
             f"set (n = {len(TE_DOWN)} in MS) has median {ms.MS_log2FC[sorted(TE_DOWN)].median():+.2f} and a "
             f"larger abundance-adjusted deficit than the joint set shown here")
STATS.append(f"Fig 7b: {len(ms)} proteins, {(ms.MS_dir == 'down').sum()} down / {(ms.MS_dir == 'up').sum()} up "
             f"(|log2FC|>=1, p<=0.05), median {MED:+.2f}, {(ms.MS_log2FC < 0).mean() * 100:.0f}% negative")

# ---------------------------------------------------------------- c  cumulative distributions
b = ax_in(4.08, RY, 1.32, RH)
CLASSES = [("all proteins", set(ms.index), "#8a8a8a", 1.4),
           ("start-codon accum.", ACC_HIT, C_BLU, 1),
           ("FP down, both runs", JOINT, C_DOWN, 1)]
for lab, S, col, lw in CLASSES:
    v = np.sort(ms.MS_log2FC[sorted(S)].values)
    b.step(v, np.arange(1, len(v) + 1) / len(v), where="post", color=col, lw=lw,
           label=f"{lab} ({len(v)})")
b.axvline(MED, color="#8a8a8a", lw=.5, ls=":")
ty = .99
for lab, S, col, _ in CLASSES[1:]:
    S = sorted(S)
    pv = stats.mannwhitneyu(ms.MS_log2FC[S], ms.MS_log2FC[ms.index.difference(S)]).pvalue
    b.text(-5.8, ty, f"P = {pv:.0e}", color=col, fontsize=5, va="top", ha="left")
    ty -= .10
    STATS.append(f"Fig 7c {lab}: n = {len(S)}, median {ms.MS_log2FC[S].median():+.2f} vs "
                 f"{ms.MS_log2FC[ms.index.difference(S)].median():+.2f} for the rest, Mann-Whitney P = {pv:.2g}")
    SRC[f"Fig7c_{lab[:20]}"] = ms.MS_log2FC[S].rename("log2FC").to_frame()
b.set_xlim(-6, 3); b.set_ylim(0, 1)
b.set_xlabel("protein synthesis change,\n+IAA / −IAA (log2)")
b.set_ylabel("cumulative fraction")
b.legend(fontsize=4.4, frameon=False, loc="lower right", handlelength=.9, labelspacing=.25,
         borderaxespad=.2)

# ---------------------------------------------------------------- d  per-class boxes
c = ax_in(6.05, RY, .97, RH)
GROUPS = [("all quantified\nproteins", set(ms.index), "#8a8a8a"),
          ("accumulation\ntested, n.s.", ACC_NS, "#bdbdbd"),
          ("start-codon\naccumulation", ACC_HIT, C_BLU),
          ("footprints down,\nboth runs", JOINT, C_DOWN)]
for i, (lab, S, col) in enumerate(GROUPS):
    v = ms.MS_log2FC[sorted(S)]
    bp = c.boxplot([v.values], positions=[i], widths=.6, showfliers=False, patch_artist=True,
                   medianprops=dict(color="k", lw=1), whiskerprops=dict(lw=.6),
                   capprops=dict(lw=.6), boxprops=dict(lw=.6))
    bp["boxes"][0].set_facecolor(col); bp["boxes"][0].set_alpha(.55)
    bp["boxes"][0].set_edgecolor("#444444")
    if i:
        pv = stats.mannwhitneyu(v, ms.MS_log2FC[ms.index.difference(sorted(S))]).pvalue
        c.text(i, 2.1, "n.s." if pv > .05 else f"{pv:.0e}", ha="center", fontsize=4.6,
               color="#333333")
        STATS.append(f"Fig 7d {lab.replace(chr(10), ' ')}: n = {len(v)}, median {v.median():+.2f}, P = {pv:.2g}")
    c.text(i, -5.6, f"{len(v):,}", ha="center", fontsize=4.6, color="#555555")
    SRC[f"Fig7d_{lab.replace(chr(10), '_')[:25]}"] = v.rename("log2FC").to_frame()
c.axhline(MED, color="#8a8a8a", lw=.7, ls="--")
c.text(-.78, 2.1, "P", fontsize=4.6, color="#333333", ha="center")
c.text(-.78, -5.6, "n", fontsize=4.6, color="#555555", ha="center")
c.axhline(0, color="k", lw=.5, ls=":")
c.set_xticks(range(len(GROUPS)))
c.set_xticklabels([g[0].replace("\n", " ") for g in GROUPS], fontsize=4.8, rotation=30, ha="right",
                  rotation_mode="anchor")
c.set_xlim(-.9, len(GROUPS) - .4); c.set_ylim(-6, 2.6)
c.set_ylabel("protein synthesis change (log2)", fontsize=6.3, labelpad=1.5)

for l, x_, y_ in [("a", .04, RY + RH + .22), ("b", 1.42, RY + RH + .22),
                  ("c", 3.58, RY + RH + .22), ("d", 5.52, RY + RH + .22)]:
    fig.text(x_ / FW, y_ / FH, l, fontsize=10, fontweight="bold", va="bottom")
fig.savefig(f"{OUT}/Fig7_pSILAC.pdf")
fig.savefig(f"{OUT}/Fig7_preview.png", dpi=300)
plt.close(fig)

# ================================================================= Extended Data
SW, SH = 6.9, 2.95
sfig = plt.figure(figsize=(SW, SH))
s_in = lambda x, y, w, h: sfig.add_axes([x / SW, y / SH, w / SW, h / SH])
SY, SH_ = 1.05, 1.5

# ---- a  light vs heavy channel
s_ = s_in(.62, SY, 1.55, SH_)
SER = [("pre-existing\n(light channel)", Z.CHAN["Light_IAA_VS_Light_Control"], C_BLU),
       ("newly made\n(heavy channel)", Z.CHAN["Heavy_IAA_VS_Heavy_Control"], C_ORA)]
for i, (lab, v, col) in enumerate(SER):
    v = v.clip(-6, 4)
    parts = s_.violinplot([v.values], positions=[i], widths=.75, showextrema=False)
    for bb in parts["bodies"]:
        bb.set_facecolor(col); bb.set_alpha(.35); bb.set_edgecolor(col); bb.set_linewidth(.6)
    s_.plot([i - .26, i + .26], [v.median()] * 2, color=col, lw=1.4, zorder=3)
    s_.text(i, 3.3, f"median {v.median():+.2f}\nn = {len(v):,}", ha="center", va="bottom",
            fontsize=5.5, color=col)
    STATS.append(f"ED pSILAC a: {lab.replace(chr(10), ' ')} median {v.median():+.2f}, n = {len(v)}")
    SRC[f"EDFig_pSILAC_{'light' if i == 0 else 'heavy'}"] = v.rename("log2FC").to_frame()
s_.axhline(0, color="k", lw=.5, ls="--")
s_.set_xticks([0, 1]); s_.set_xticklabels([l for l, _, _ in SER], fontsize=5.4)
s_.set_xlim(-.65, 1.65); s_.set_ylim(-6.3, 4.6)
s_.set_ylabel("+IAA / −IAA (log2)")

# ---- b  GO of the proteins with reduced synthesis
sb = s_in(4.05, SY, 1.35, SH_)
G = Z.GO_MS[Z.GO_MS.namespace == "biological_process"].drop_duplicates("hit_genes")
top = G[G.padj < .05].nsmallest(9, "P").sort_values("fold")
yy = np.arange(len(top))
sz = 6 + (top.n_hits - top.n_hits.min()) / max(top.n_hits.max() - top.n_hits.min(), 1) * 44
sc = sb.scatter(top.fold, yy, s=sz, c=-np.log10(top.padj), cmap="YlOrRd", vmin=1.3,
               edgecolor="#555555", lw=.3, zorder=3)
for y_, f_ in zip(yy, top.fold):
    sb.plot([0, f_], [y_, y_], color="#dddddd", lw=.5, zorder=1)
sb.axvline(1, color="k", lw=.5, ls="--")
sb.set_yticks(yy)
sb.set_yticklabels([f"{SHORTGO.get(t, t)} ({k}/{n})" for t, k, n in
                   zip(top.term, top.n_hits, top.n_term)], fontsize=5)
sb.tick_params(axis="y", length=0)
sb.set_ylim(-.7, len(top) - .3); sb.set_xlim(0, top.fold.max() * 1.3)
sb.set_xlabel("fold enrichment")
sb.set_title(f"GO, reduced synthesis (n = {(ms.MS_dir == 'down').sum()})", fontsize=6, pad=3)
cax = sfig.add_axes([(4.05 + 1.35 + .06) / SW, (SY + .3) / SH, .05 / SW, .8 / SH])
cb = sfig.colorbar(sc, cax=cax)
cb.set_label("−log10 padj", fontsize=5, labelpad=1)
cb.ax.tick_params(labelsize=4.6, length=2, width=.5)
cb.locator = matplotlib.ticker.MaxNLocator(4)
cb.formatter = matplotlib.ticker.FormatStrFormatter("%.1f")
cb.update_ticks()
cb.outline.set_linewidth(.4)
SRC["EDFig_pSILAC_GO"] = G[G.padj < .05].drop(columns="hit_genes")
STATS.append("ED pSILAC b: " + "; ".join(f"{r.term} {r.fold:.1f}x padj {r.padj:.1e}" for _, r in top.iterrows()))


for l, x_, y_ in [("a", .06, SY + SH_ + .22), ("b", 2.45, SY + SH_ + .22)]:
    sfig.text(x_ / SW, y_ / SH, l, fontsize=10, fontweight="bold", va="bottom")
sfig.text(.06 / SW, .12 / SH,
          "a, The pre-existing proteome is unchanged between conditions, so the reduction in the heavy channel is not a loading or normalisation\n"
          f"offset. Within each sample the heavy/light ratio falls {Z.CHAN['Heavy_IAA_VS_Light_IAA'].median() - Z.CHAN['Heavy_control_VS_Light_control'].median():+.2f} log2 on depletion, reproducing the heavy-channel comparison without any\n"
          "between-sample normalisation. b, GO biological processes enriched among the proteins with reduced synthesis (hypergeometric test,\n"
          "BH-adjusted; background, the GO-annotated proteins quantified by mass spectrometry); the nine most significant terms after collapsing\n"
          "terms with identical hit genes. Dot size, hit genes; colour, adjusted P.",
          fontsize=5.2, color="#444444", va="bottom", linespacing=1.5)
sfig.savefig(f"{OUT}/EDFig_pSILAC_supplement.pdf")
sfig.savefig(f"{OUT}/EDFig_pSILAC_preview.png", dpi=300)
plt.close(sfig)

with pd.ExcelWriter(f"{Z.OUT}/source_data_Fig7_pSILAC.xlsx") as xw:
    for k, v in SRC.items():
        v.to_excel(xw, sheet_name=k[:31])
open(f"{Z.OUT}/Fig7_stats.txt", "w").write("\n".join(STATS) + "\n")
print("\n".join(STATS))
print(f"\nwrote {OUT}/Fig7_pSILAC.pdf and EDFig_pSILAC_supplement.pdf")
