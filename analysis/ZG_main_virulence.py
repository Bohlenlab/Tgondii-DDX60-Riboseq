#!/usr/bin/env python3
"""Transcript-level panels comparing the two ribosome-profiling experiments.

  a  volcano of the change in translational efficiency, 1 h experiment (the one with matched
     RNA-seq), transcripts passing padj < 0.05 highlighted
  b  footprint log2 fold change of the two experiments against each other, with the shared set and
     the mRNAs encoding ribosomal proteins marked
  c  GO enrichment of the shared downregulated set (hypergeometric test, Benjamini-Hochberg)
  d  single-transcript P-site coverage in both experiments

draw() places the panels on an existing figure, which is how R_fig6_publication.py adds them to
Figure 6; running the script directly writes them as a standalone figure.

Inputs:  ZD_rpf_deseq2_both_runs.R output, xtail output of the 1 h run, P-site tables, external_GO/
Outputs: figures/39_virulence_metabolism.pdf, analysis/out_TE_new/GO_shared_down.tsv
Usage:   TG_ROOT=<project root> python3 ZG_main_virulence.py
"""
import gzip
import os
import re
from collections import defaultdict

import matplotlib
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "Arial", "font.size": 7,
                     "axes.linewidth": .6, "xtick.major.width": .6, "ytick.major.width": .6})
ROOT = os.environ["TG_ROOT"]   # project data root, see config/README (data layout)
P = f"{ROOT}/AVITI_2026-11_Riboseq"
O = f"{P}/analysis/out_TE_new"
COL = {"ETOH": "#73a9d4", "IAA": "#ed7e20"}
LINE = {"ETOH": "#2f74b5", "IAA": "#ed7e20"}
C_DOWN, C_RP, C_GREY = "#c0392b", "#7b4fa8", "#c9c9c9"
gid = lambda t: re.match(r"(TGME49_\d+)", t).group(1)

ann = pd.read_csv(f"{ROOT}/Annotation Toxoplasma.csv", dtype=str)
ann.columns = [c.strip().replace(" ", "_") for c in ann.columns]
ann = ann.apply(lambda c: c.str.strip())
PRODC = [c for c in ann.columns if c.lower().startswith("gne")][0]
ann = ann[ann.SO.str.lower() == "protein_coding_gene"].set_index("Transcript_ID")
PROD = ann[PRODC]
CS = pd.to_numeric(ann.cds_start, errors="coerce").dropna().astype(int)
CE = pd.to_numeric(ann.cds_end, errors="coerce").reindex(CS.index).astype(int)
ART = set(pd.read_csv(f"{P}/analysis/out_artefacts/artefact_transcripts.tsv", sep="\t").Transcript_ID)

A = pd.read_csv(f"{O}/rpf_deseq2_2025_1h.tsv", sep="\t", index_col="Transcript_ID")
B = pd.read_csv(f"{O}/rpf_deseq2_2026_2h.tsv", sep="\t", index_col="Transcript_ID")
ids = A.index.intersection(B.index)
DOWN = set(ids[(A.padj[ids] < .05) & (A.log2FoldChange[ids] < 0) & (B.padj[ids] < .05) & (B.log2FoldChange[ids] < 0)])
UP = set(ids[(A.padj[ids] < .05) & (A.log2FoldChange[ids] > 0) & (B.padj[ids] < .05) & (B.log2FoldChange[ids] > 0)])
RHO = stats.spearmanr(A.log2FoldChange[ids], B.log2FoldChange[ids]).correlation
rp_mask = PROD.reindex(ids).fillna("").str.contains("ribosomal protein", case=False)
RP = set(ids[rp_mask.values])
print(f"shared down {len(DOWN)}, shared up {len(UP)}, rho {RHO:.2f}")

# ---------------------------------------------------------------- GO of the shared downregulated set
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
        for l in set(re.findall(r"TGME49_\d+", f.get("Gene Names", "") + " " + f.get("Gene Names (ordered locus)", ""))):
            for g in [x.strip() for x in f.get("Gene Ontology IDs", "").split(";") if x.strip()]:
                g2go[l] |= ancestors(g)

bg = {gid(t) for t in ids if gid(t) in g2go}
hit = {gid(t) for t in DOWN if gid(t) in g2go}
t2g = defaultdict(set)
for g in bg:
    for t in g2go[g]:
        t2g[t].add(g)
rows = []
for t, G in t2g.items():
    if not 5 <= len(G) <= 800 or t in ("GO:0008150", "GO:0003674", "GO:0005575"):
        continue
    k = len(G & hit)
    if k < 3:
        continue
    p = stats.hypergeom.sf(k - 1, len(bg), len(G), len(hit))
    rows.append({"GO": t, "term": names.get(t, ""), "namespace": nsp.get(t, ""), "n_term": len(G),
                 "n_hits": k, "expected": len(G) * len(hit) / len(bg), "fold": k / (len(G) * len(hit) / len(bg)),
                 "P": p, "hit_genes": ",".join(sorted(G & hit))})
GO = pd.DataFrame(rows)
GO["padj"] = multipletests(GO.P, method="fdr_bh")[1]
GO["_namelen"] = GO.term.str.len()
GO = GO.sort_values(["P", "n_term", "_namelen"])
GO.drop(columns="_namelen").to_csv(f"{O}/GO_shared_down.tsv", sep="\t", index=False)
# many GO terms are nested and pick out exactly the same hit genes; keep one representative per hit set
GOu = GO.drop_duplicates("hit_genes").drop(columns="_namelen").copy()
print(f"{len(GO)} terms -> {len(GOu)} after collapsing terms with identical hit sets")
print(f"GO: {len(hit)}/{len(DOWN)} shared hits annotated, background {len(bg)}; "
      f"{(GO.padj < .05).sum()} terms at padj<0.05")
print(GOu.head(12)[["term", "namespace", "n_term", "n_hits", "fold", "padj"]].round(3).to_string(index=False))

# ---------------------------------------------------------------- coverage for three shared hits
cnt26 = pd.read_csv(f"{P}/results/counts/cds_raw_counts.tsv", sep="\t", index_col=0)
E26 = [f"ETOH-CHX_{b}" for b in ("8-14", "8-17", "8-21")]
cov = cnt26.loc[[t for t in DOWN if t in cnt26.index], E26].mean(1)
cand = cov[cov >= 200].index                   # enough coverage to show a profile
SEL, seen = [], set()
for t in B.log2FoldChange[cand].sort_values().index:   # strongest decrease at 2 h first, one per gene
    if gid(t) in seen:
        continue
    SEL.append(t); seen.add(gid(t))
    if len(SEL) == 3:
        break
SHORT = {t: str(PROD.get(t, t))[:26] for t in SEL}
print("coverage examples:", [(SHORT[t], round(A.log2FoldChange[t], 2), round(B.log2FoldChange[t], 2)) for t in SEL])

RUNS = {"1 h": (f"{P}/results_2025", ["20250702", "20250725", "20250731", "20250801"]),
        "2 h": (f"{P}/results", ["8-14", "8-17", "8-21"])}
COV = {}
for run, (rdir, bs) in RUNS.items():
    for tr in ("ETOH", "IAA"):
        for b in bs:
            s = f"{tr}-CHX_{b}"
            d = pd.read_csv(f"{rdir}/psites/{s}.psites.tsv.gz", sep="\t")
            d = d[d.length.between(25, 31)]
            tot = d[d.Transcript_ID.isin(CS.index) & ~d.Transcript_ID.isin(ART)]["count"].sum()
            for t in SEL:
                x = d[d.Transcript_ID == t]
                COV[(run, tr, s, t)] = x.groupby("psite")["count"].sum() / tot * 1e6

# ======================================================================= figure panels


def draw(fig, FW, FH, R1Y=3.65, letters="abcd", caption=True):
    """Draw the four virulence/metabolism panels onto `fig`.

    Positions are inches from the figure's bottom-left corner. R1Y is the bottom edge of
    row 1 (the TE volcano, the run-vs-run scatter and the GO dot plot); the single-transcript
    profiles follow a fixed distance below it, so the whole block can be dropped into a
    taller figure as its lower two rows (see R_fig6_publication.py).
    """
    ax_in = lambda x, y, w, h: fig.add_axes([x / FW, y / FH, w / FW, h / FH])
    R1H = 1.3                  # plotting-area height shared by the three row-1 panels
    D_TOP = R1Y - 1.46         # bottom edge of the upper (1 h) profile panel

    # ---- a  TE volcano, 2025 (matched RNA); y axis broken at 4, top segment 30 % of the height
    te = pd.read_csv(f"{ROOT}/Analysis/Xtails_unified/cds_xtail_results.txt", sep="\t", index_col=0)
    te = te[~te.index.isin(ART)].dropna(subset=["log2FC_TE_final", "pvalue.adjust"])
    sig_d = te[(te["pvalue.adjust"] < .05) & (te.log2FC_TE_final < 0)]
    sig_u = te[(te["pvalue.adjust"] < .05) & (te.log2FC_TE_final > 0)]
    ns = te.drop(sig_d.index.union(sig_u.index))
    CUT, AH, GAP = 4., R1H, .055
    # the two segments plus the gap span exactly AH, so a is the same height as b and c
    a = ax_in(.78, R1Y, 1.25, (AH - GAP) * .7)                        # lower segment, 0 .. CUT
    a2 = ax_in(.78, R1Y + (AH - GAP) * .7 + GAP, 1.25, (AH - GAP) * .3)  # upper segment, CUT .. max
    ymax = float((-np.log10(te["pvalue.adjust"].clip(lower=1e-30))).max()) * 1.08
    for ax, lo, hi in ((a, -np.inf, CUT), (a2, CUT, np.inf)):
        for S, s_, col, z in [(ns, 2, C_GREY, 2), (sig_u, 5, "#ed7e20", 3), (sig_d, 5, C_DOWN, 4)]:
            y_ = -np.log10(S["pvalue.adjust"].clip(lower=1e-30))
            m = (y_ >= lo) & (y_ < hi)               # each segment gets only its own points,
            if not m.any():                          # so neither half can spill across the break
                continue
            # clip_on=False: a marker close to the break (or to +/-3) is drawn whole, overhanging
            # into the white gap, instead of being sliced in half by the axis edge
            ax.scatter(np.clip(S.log2FC_TE_final[m], -3, 3), y_[m], s=s_, color=col, lw=0, zorder=z,
                       alpha=.45 if col == C_GREY else 1, rasterized=False, clip_on=False)
        ax.axvline(0, color="grey", lw=.4, ls=":")
        ax.set_xlim(-3.12, 3.12); ax.set_xticks([-2, 0, 2])
    a.axhline(-np.log10(.05), color="k", lw=.5, ls="--")
    a.set_ylim(0, CUT); a2.set_ylim(CUT, ymax)
    a2.set_xticklabels([]); a2.tick_params(axis="x", length=0)
    a2.spines["bottom"].set_visible(False); a.spines["top"].set_visible(False)
    a2.set_yticks([t_ for t_ in range(10, 100, 10) if CUT < t_ < ymax])
    for ax, yf in ((a, 1.), (a2, 0.)):                       # break marks (no white masking strip:
        for xf in (0, 1):                                    # it would paint over the overhanging markers)
            ax.plot([xf - .018, xf + .018], [yf - .035, yf + .035], transform=ax.transAxes,
                    color="k", lw=.6, clip_on=False, zorder=11)
    a.set_xlabel("TE change, 1 h (log2)")
    fig.text(.21 / FW, (R1Y + AH / 2) / FH, "−log10 padj", rotation=90, va="center", ha="center", fontsize=7)
    for xf, ha, col, lab in [(.03, "left", C_DOWN, f"{len(sig_d)} down"), (.97, "right", "#ed7e20", f"{len(sig_u)} up")]:
        a.text(xf, .04, lab, transform=a.transAxes, ha=ha, va="bottom", fontsize=5.6, color=col, fontweight="bold")
    a2.set_title("translational efficiency, 1 h\n(matched RNA-seq)", fontsize=6, pad=3)

    # ---- b  footprints, run vs run
    b = ax_in(2.82, R1Y, 1.25, R1H)
    oth = ids.difference(DOWN | UP | RP)
    b.scatter(np.clip(A.log2FoldChange[oth], -2, 2), np.clip(B.log2FoldChange[oth], -2, 2),
              s=2, color=C_GREY, lw=0, alpha=.4, rasterized=True)
    for lab, st_, col, z in [(f"ribosomal protein (n = {len(RP)})", RP, C_RP, 3),
                             (f"shared, changed in both (n = {len(DOWN | UP)})", DOWN | UP, C_DOWN, 4)]:
        x = list(st_)
        b.scatter(np.clip(A.log2FoldChange[x], -2, 2), np.clip(B.log2FoldChange[x], -2, 2),
                  s=6, color=col, lw=0, zorder=z, label=lab)
    b.axhline(0, color="grey", lw=.4, ls=":"); b.axvline(0, color="grey", lw=.4, ls=":")
    b.plot([-2, 2], [-2, 2], color="k", lw=.5, ls="--")
    b.set_xlim(-2, 2); b.set_ylim(-2, 2)
    b.set_xlabel("footprint change, 1 h (log2)"); b.set_ylabel("footprint change, 2 h (log2)")
    b.legend(fontsize=5, frameon=False, loc="upper left", handlelength=.8, borderpad=.2, labelspacing=.3)
    b.set_title(f"ρ = {RHO:.2f} (n = {len(ids):,})", fontsize=6, pad=3)

    # ---- c  GO of the shared downregulated set, as a dot plot (size = hits, colour = padj)
    c = ax_in(5.72, R1Y, .95, R1H)
    top = GOu[GOu.padj < .05].nsmallest(8, "P").sort_values("fold")
    if len(top) == 0:
        top = GOu.nsmallest(8, "P").sort_values("fold")
    yy = np.arange(len(top))
    sz = 6 + (top.n_hits - top.n_hits.min()) / max(top.n_hits.max() - top.n_hits.min(), 1) * 46
    sc = c.scatter(top.fold, yy, s=sz, c=-np.log10(top.padj), cmap="YlOrRd", vmin=1.3,
                   edgecolor="#555555", lw=.3, zorder=3)
    for y_, f_ in zip(yy, top.fold):
        c.plot([0, f_], [y_, y_], color="#dddddd", lw=.5, zorder=1)
    c.axvline(1, color="k", lw=.5, ls="--")
    SHORTGO = {"nicotinamide nucleotide metabolic process": "nicotinamide nucleotide metab.",
               "carboxylic acid metabolic process": "carboxylic acid metabolism",
               "small molecule metabolic process": "small molecule metabolism",
               "protein-containing complex assembly": "protein complex assembly",
               "glycolytic process": "glycolysis"}
    c.set_yticks(yy)
    c.set_yticklabels([f"{SHORTGO.get(t, t)[:29]} ({k}/{n})" for t, k, n in zip(top.term, top.n_hits, top.n_term)],
                      fontsize=5)
    c.tick_params(axis="y", length=0)
    c.set_ylim(-.7, len(top) - .3)
    c.set_xlim(0, top.fold.max() * 1.25)
    c.set_xlabel("fold enrichment", fontsize=6.3)
    c.set_title(f"GO, {len(DOWN)} shared down\n({len(hit)} GO-annotated)", fontsize=6, pad=3)
    # colourbar beside the panel, not under it, so c stays the same height as a and b
    cax = fig.add_axes([(5.72 + .95 + .07) / FW, (R1Y + .1) / FH, .05 / FW, .7 / FH])
    cb = fig.colorbar(sc, cax=cax, orientation="vertical")
    cb.set_label("−log10 padj", fontsize=5, labelpad=1)
    cb.ax.tick_params(labelsize=4.6, length=2, width=.5)
    cb.outline.set_linewidth(.4)

    # ---- d  single-transcript coverage, both experiments
    for i, t in enumerate(SEL):
        x0 = .8 + i * 2.1
        last = int(max(max(COV[k].index.max() if len(COV[k]) else 0 for k in COV if k[3] == t), 1)) + 10
        # long annotated 3'UTRs (e.g. SRS17) are mostly empty: stop 150 nt past the stop codon
        pos_max = min(last, int(CE[t]) + 150) if t in CE.index else last
        grid = np.arange(0, pos_max + 1)
        for j, run in enumerate(["1 h", "2 h"]):
            ax = ax_in(x0, D_TOP - j * .68, 1.65, .56)
            for tr in ("ETOH", "IAA"):
                M = np.vstack([COV[k].reindex(grid, fill_value=0).values for k in COV if k[0] == run and k[1] == tr and k[3] == t])
                y = pd.Series(M.mean(0)).rolling(45, center=True, min_periods=1).mean()
                ax.fill_between(grid, 0, y, color=COL[tr], alpha=.35, lw=0)
                ax.plot(grid, y, color=LINE[tr], lw=.7, label={"ETOH": "−IAA", "IAA": "+IAA"}[tr])
            if t in CS.index:
                ax.axvspan(CS[t], CE[t], color="#f2f2f2", zorder=0, lw=0)
            ax.set_xlim(0, pos_max)
            ax.text(.99, .9, run, transform=ax.transAxes, ha="right", va="top", fontsize=5.6, fontweight="bold")
            if j == 0:
                ax.set_xticklabels([])
                lfc = f"1 h {A.log2FoldChange[t]:+.2f} | 2 h {B.log2FoldChange[t]:+.2f} (log2)"
                ax.set_title(f"{SHORT[t]}\n{lfc}", fontsize=5.4, pad=2)
                if i == 0:
                    ax.legend(fontsize=5, frameon=False, loc="upper left", handlelength=1)
            else:
                ax.set_xlabel("position in transcript (nt)", fontsize=6)
            if i == 0:
                ax.set_ylabel("P-sites per million", fontsize=5.6)

    if caption:
        fig.text(.3 / FW, (D_TOP - 1.64) / FH,
                 "{0}, The 1 h experiment has matched RNA-seq, so its translational-efficiency estimate needs no borrowed RNA. {1}, Footprint changes compared directly between\n"
                 "the two experiments (DESeq2 per experiment; no RNA involved, so the runs are independent). {2}, dot size, shared hits in term (also given in brackets).\n"
                 "{3}, grey, CDS; mean of 4 (1 h) and 3 (2 h) replicate libraries, 45-nt running mean; the x axis stops 150 nt past the stop codon.".format(*letters),
                 fontsize=5.5, color="#444444", linespacing=1.5)
    for l, x, y in [(letters[0], .15, R1Y + R1H + .10), (letters[1], 2.2, R1Y + R1H + .10),
                    (letters[2], 4.62, R1Y + R1H + .10), (letters[3], .15, D_TOP + .77)]:
        fig.text(x / FW, y / FH, l, fontsize=10, fontweight="bold", va="bottom")


if __name__ == "__main__":
    FW, FH = 7.1, 5.05
    fig = plt.figure(figsize=(FW, FH))
    draw(fig, FW, FH, R1Y=3.40)
    fig.savefig(f"{P}/figures/39_virulence_metabolism.pdf", dpi=300)
    fig.savefig(f"{O}/39_preview.png", dpi=170)
    print("wrote figures/39_virulence_metabolism.pdf")
