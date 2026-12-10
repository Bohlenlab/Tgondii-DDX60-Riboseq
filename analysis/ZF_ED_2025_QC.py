#!/usr/bin/env python3
"""QC panels of the 1 h ribosome-profiling experiment (cycloheximide at lysis only).

  a  read fate per library, with the sequencing depth of the matched RNA-seq beside it
  b  footprint length distribution
  c  reading frame of the CDS-body P-sites
  d  start-codon metagene extended into the CDS, summed per codon and smoothed over three codons

draw() places the four panels on an existing figure, which is how R_fig6_publication.py adds them
to the combined Extended Data figure; running the script directly writes them as a standalone
figure instead.

Inputs:  read statistics, length distributions and P-site tables of the 1 h run, ToxoDB annotation
Outputs: figures/publication/EDFig7_2025_QC.pdf, analysis/out_TE_new/ED2025_*.tsv
Usage:   TG_ROOT=<project root> python3 ZF_ED_2025_QC.py
"""
import os

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "Arial", "font.size": 7,
                     "axes.linewidth": .6, "xtick.major.width": .6, "ytick.major.width": .6})
ROOT = os.environ["TG_ROOT"]   # project data root, see config/README (data layout)
P = f"{ROOT}/AVITI_2026-11_Riboseq"
R = f"{P}/results_2025"
OUT = f"{P}/figures/publication"
O = f"{P}/analysis/out_TE_new"
os.makedirs(OUT, exist_ok=True)
COL = {"ETOH": "#73a9d4", "IAA": "#ed7e20"}
FILL = {"ETOH": "#e4f4f8", "IAA": "#fcd98a"}
LINE = {"ETOH": "#2f74b5", "IAA": "#ed7e20"}
LAB = {"ETOH": "(−IAA)", "IAA": "(+IAA)"}
B25 = ["20250702", "20250725", "20250731", "20250801"]
ORDER = [f"ETOH-CHX_{b}" for b in B25] + [f"IAA-CHX_{b}" for b in B25]

ann = pd.read_csv(f"{ROOT}/Annotation Toxoplasma.csv", dtype=str)
ann.columns = [c.strip().replace(" ", "_") for c in ann.columns]
ann = ann.apply(lambda c: c.str.strip())
ann = ann[ann.SO.str.lower() == "protein_coding_gene"].set_index("Transcript_ID")
CS = pd.to_numeric(ann.cds_start, errors="coerce").dropna().astype(int)
CE = pd.to_numeric(ann.cds_end, errors="coerce").reindex(CS.index).astype(int)
CDSLEN = (CE - CS + 1)
ART = set(pd.read_csv(f"{P}/analysis/out_artefacts/artefact_transcripts.tsv", sep="\t").Transcript_ID)
tr_of = lambda s: "ETOH" if s.startswith("ETOH") else "IAA"

FW_STD, FH_STD = 7.1, 4.85
# start-codon metagene window: deep enough into the CDS to show the run-off of initiating
# ribosomes. Only CDSs at least MWIN[1]+60 nt long enter this panel (and its normaliser), so the
# profile is not pulled down by transcripts whose CDS ends inside the window.
MWIN = (-45, 312)   # drawn out to 300; the spare codons keep the smoothing off the right edge
NLONG = int((CDSLEN >= 372).sum())


def draw(fig, FW, FH, y0=.78, h=1.22, ha=1.3, letters="abcd", caption=True,
         ref="Extended Data Fig. 6a–c"):
    """Draw the four 2025 QC panels onto `fig` (positions in inches from the bottom-left).

    y0 is the bottom edge of the lengths/frame/metagene row, h their height and ha the height
    of the read-fate panel above them. Used both for the standalone figure and as the lower
    block of the combined Extended Data figure (R_fig6_publication.py).
    """
    ax_in = lambda x, y, w, h_: fig.add_axes([x / FW, y / FH, w / FW, h_ / FH])
    SRC, STATS = {}, []

    # ---- a  read fate
    st = pd.read_csv(f"{R}/counts/read_stats_per_step.tsv", sep="\t", index_col=0).loc[ORDER]
    fate = pd.DataFrame({"too short / adapter dimer": st.raw - st.trimmed,
                         r"$\it{T.\ gondii}$ rRNA": st.trimmed - st.non_Tg_rRNA,
                         "> 50 nt": st.non_Tg_rRNA - st.max50nt,
                         "human rRNA": st.max50nt - st.non_hs_rRNA,
                         r"not aligned to $\it{T.\ gondii}$ transcriptome": st.non_hs_rRNA - st["mapped_tx(primary)"],
                         r"aligned to $\it{T.\ gondii}$ transcriptome": st["mapped_tx(primary)"]})
    pct = fate.div(st.raw, axis=0) * 100
    a = ax_in(1.25, y0 + h + .75, 3.55, ha)
    a2 = ax_in(5.15, y0 + h + .75, 1.15, ha)
    y = np.arange(len(pct))[::-1]
    left = np.zeros(len(pct))
    for c, col in zip(pct.columns, ["#d9d9d9", "#9e9e9e", "#fcd98a", "#ff7e79", "#cba1ff", "#2f74b5"]):
        a.barh(y, pct[c], left=left, color=col, height=.72, label=c, edgecolor="white", lw=.5)
        left += pct[c].values
    a.set_yticks(y)
    a.set_yticklabels([f"{'−' if tr_of(s) == 'ETOH' else '+'}IAA, replicate {k % 4 + 1}" for k, s in enumerate(ORDER)])
    a.set_xlabel("% of sequenced reads"); a.set_xlim(0, 100)
    a.legend(ncol=3, loc="lower center", bbox_to_anchor=(.5, 1.02), fontsize=5.8, handlelength=1, columnspacing=1)
    mt = st["mapped_tx(primary)"] / 1e6
    # side panel: the matched RNA-seq libraries (the Ribo-seq aligned counts are already the blue
    # segment of the stack). Counts are reads assigned to coding transcripts - the RNA FASTQs/BAMs
    # are no longer available, so a true "aligned reads" total cannot be recovered.
    rna = pd.read_csv(f"{ROOT}/Analysis/Xtails_unified/cds_raw_counts.tsv", sep="\t", index_col=0)
    rcols = [f"RNA_C{i}" for i in range(1, 5)] + [f"RNA_IAA{i}" for i in range(1, 5)]
    rm = rna[rcols].sum() / 1e6                      # same replicate order as ORDER (dates 1-4, -IAA then +IAA)
    a2.barh(y, rm.values, color="#2f74b5", height=.72)
    for yy, v in zip(y, rm.values):
        a2.text(v * 1.04, yy, f"{v:.1f} M", va="center", fontsize=5.5)
    a2.set_yticks([]); a2.spines["left"].set_visible(False)
    a2.set_xlabel("RNA-seq reads in CDSs\n(millions)")
    a2.set_xlim(0, rm.max() * 1.45)
    SRC["ED2025_k_RNAseq_reads"] = rm.rename("reads_in_CDS").to_frame()
    STATS.append("ED 2025 k: matched RNA-seq reads assigned to CDSs (M): " + ", ".join(f"{k_} {v:.2f}" for k_, v in rm.items()))
    SRC["ED2025_a_read_fate_pct"] = pct
    STATS.append("ED 2025 a: aligned reads (M): " + ", ".join(f"{s} {v:.2f}" for s, v in mt.items()))

    # ---- b  footprint lengths
    b = ax_in(.8, y0, 1.5, h)
    sr = {}
    for tr in ["ETOH", "IAA"]:
        M = []
        for s in [x for x in ORDER if tr_of(x) == tr]:
            d = pd.read_csv(f"{R}/length_dists/{s}.lengths.tsv", sep="\t", header=None, names=["s", "set", "len", "n"])
            d = d[d.set == "transcriptome_primary"].set_index("len").n
            M.append((d / d.sum() * 100).rename(s))
        M = pd.concat(M, axis=1).fillna(0).loc[18:40]
        b.fill_between(M.index, M.mean(1) - M.std(1, ddof=1), M.mean(1) + M.std(1, ddof=1), color=COL[tr], alpha=.25, lw=0)
        b.plot(M.index, M.mean(1), color=COL[tr], lw=1, marker="o", ms=1.8, label=LAB[tr])
        sr[tr] = M
    b.axvspan(24.5, 31.5, color="#f2f2f2", zorder=0, lw=0)
    b.set_xlabel("footprint length (nt)"); b.set_ylabel("% of aligned reads")
    b.legend(loc="upper right", fontsize=6)
    SRC["ED2025_b_lengths"] = pd.concat(sr.values(), axis=1)
    _all = pd.concat(sr.values(), axis=1)
    STATS.append(f"ED 2025 b: modal length {_all.mean(1).idxmax()} nt, {_all.loc[25:31].mean(1).sum():.1f}% within 25-31 nt")

    # ---- c, d  frame and start metagene (need the P-site tables)
    fr_rows, META = [], {}
    for s in ORDER:
        d = pd.read_csv(f"{R}/psites/{s}.psites.tsv.gz", sep="\t")
        d = d[d.length.between(25, 31) & d.Transcript_ID.isin(CS.index) & ~d.Transcript_ID.isin(ART)]
        cs, ce = d.Transcript_ID.map(CS), d.Transcript_ID.map(CE)
        rel = d.psite - cs
        body = d[(rel >= 30) & (d.psite <= ce - 30)]
        f = body.groupby((body.psite - body.Transcript_ID.map(CS)) % 3)["count"].sum()
        fr_rows.append({"sample": s, "treatment": tr_of(s), **{f"frame {k}": f.get(k, 0) / f.sum() * 100 for k in range(3)}})
        long_ = d.Transcript_ID.map(CDSLEN) >= MWIN[1] + 60
        k_ = rel.between(*MWIN) & long_
        m = d[k_].groupby(rel[k_])["count"].sum()
        bl = body[body.Transcript_ID.map(CDSLEN) >= MWIN[1] + 60]["count"].sum()
        META[s] = m.reindex(range(MWIN[0], MWIN[1] + 1), fill_value=0) / bl * 1000
    FR = pd.DataFrame(fr_rows)
    c = ax_in(3.1, y0, 1.25, h)
    for k in range(3):
        for t_, tr in enumerate(["ETOH", "IAA"]):
            v = FR[FR.treatment == tr][f"frame {k}"]
            x0 = k + (t_ - .5) * .36
            c.bar(x0, v.mean(), width=.34, color=FILL[tr], edgecolor=COL[tr], lw=.6, label=LAB[tr] if k == 0 else None)
            c.errorbar(x0, v.mean(), yerr=v.std(ddof=1), color=COL[tr], capsize=2, lw=.6)
            c.scatter(np.full(len(v), x0), v, s=6, color=COL[tr], lw=0, zorder=3)
    c.set_xticks(range(3)); c.set_xlabel("reading frame"); c.set_ylabel("% of CDS P-sites"); c.set_ylim(0, 100)
    c.legend(loc="upper right", fontsize=6)
    SRC["ED2025_c_frame"] = FR.set_index("sample")
    STATS.append("ED 2025 c: frame-0 % per library: " + ", ".join(f"{r['sample']} {r['frame 0']:.1f}" for _, r in FR.iterrows()))

    d_ = ax_in(5.15, y0, 1.6, h)
    # over 300 nt the 3-nt periodicity makes a per-nucleotide trace unreadable: sum each codon and
    # smooth over 3 codons, which leaves the start-codon peak in place and shows the run-off ramp.
    def codons(M):
        cb = M.groupby((M.index.to_series() // 3).values).mean()   # mean, so the units stay per nucleotide
        cb.index = cb.index * 3 + 1
        return cb.rolling(3, center=True, min_periods=1).mean()
    for tr in ["ETOH", "IAA"]:
        M = codons(pd.concat([META[s] for s in ORDER if tr_of(s) == tr], axis=1))
        d_.plot(M.index, M.mean(1), color=LINE[tr], lw=1 if tr == "ETOH" else .8, label=LAB[tr],
                path_effects=[pe.Stroke(linewidth=1.6, foreground="white"), pe.Normal()])
        d_.fill_between(M.index, M.mean(1) - M.std(1, ddof=1), M.mean(1) + M.std(1, ddof=1), color=COL[tr], alpha=.3, lw=0)
    d_.axvline(0, color="grey", lw=.5, ls=":")
    d_.set_xlim(MWIN[0], 300); d_.set_xticks(range(0, 301, 60))
    d_.set_xlabel("position relative to the A of the AUG (nt)")
    d_.set_ylabel("P-sites per 1,000\nCDS-body P-sites")
    lg = d_.legend(loc="upper right", fontsize=6)
    for hd in lg.get_lines():                     # the white halo must not bleach the legend handles
        hd.set_path_effects([pe.Normal()]); hd.set_linewidth(1.2)
    SRC["ED2025_d_start_metagene"] = pd.DataFrame(META)
    pk = {s: META[s].loc[-1:1].sum() for s in ORDER}
    ALL = pd.DataFrame(META).mean(1)
    ramp = (ALL.loc[0:30].mean(), ALL.loc[270:300].mean())
    STATS.append("ED 2025 d: start-codon P-sites per 1,000 CDS-body P-sites: " + ", ".join(f"{s} {v:.1f}" for s, v in pk.items()))
    STATS.append(f"ED 2025 d: run-off ramp, mean per-nt density 0-30 nt {ramp[0]:.3f} -> 270-300 nt {ramp[1]:.3f} "
                 f"(per 1,000 CDS-body P-sites; {NLONG} CDSs >= {MWIN[1] + 60} nt)")
    print("\n".join(STATS))

    LY = y0 + h + .12
    for l, x, y_ in [(letters[0], .15, LY + ha + .35), (letters[1], .15, LY),
                     (letters[2], 2.45, LY), (letters[3], 4.65, LY)]:
        fig.text(x / FW, y_ / FH, l, fontsize=10, fontweight="bold", va="bottom")
    if caption:
        fig.text(.15 / FW, (y0 - .66) / FH,
                 f"{letters[0]}–{letters[3]}, 2025 experiment: 1 h DDX60 depletion, cycloheximide added at parasite lysis only (not during harvest); "
                 f"4 batch-matched pairs.\nPanels as in {ref} for the 2026 experiment. {letters[3]}, Initiating ribosomes have run off: start-codon "
                 f"occupancy is {min(pk.values()):.1f}–{max(pk.values()):.1f} P-sites per 1,000 CDS-body P-sites, against 17.5–58 in the cycloheximide-arrested run, and footprint\n"
                 f"density climbs from {ramp[0]:.2f} over the first 30 nt of the CDS to {ramp[1]:.2f} at 270–300 nt. Profile summed per codon and smoothed over 3 codons; "
                 f"only CDSs ≥ {MWIN[1] + 60} nt (n = {NLONG:,}) contribute.",
                 fontsize=5.6, color="#444444", linespacing=1.5)
    return SRC, STATS


if __name__ == "__main__":
    fig = plt.figure(figsize=(FW_STD, FH_STD))
    SRC, STATS = draw(fig, FW_STD, FH_STD)
    with pd.ExcelWriter(f"{O}/source_data_EDFig7_2025.xlsx") as xw:
        for k, v in SRC.items():
            v.to_excel(xw, sheet_name=k[:31])
    open(f"{O}/EDFig7_2025_stats.txt", "w").write("\n".join(STATS) + "\n")
    fig.savefig(f"{OUT}/EDFig7_2025_QC.pdf", dpi=300)
    fig.savefig(f"{O}/EDFig7_preview.png", dpi=170)
    print("\nwrote figures/publication/EDFig7_2025_QC.pdf")
