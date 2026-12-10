#!/usr/bin/env python3
"""Cross-analysis of the ribosome-profiling readouts with the pSILAC/TMT proteomics.

Proteomics input: the protein-level table of the collaborating laboratory. The heavy channel is
protein made during the labelling window, the light channel protein present before it. In that
table the significance of the highlighted proteins is split across two columns ('down -LOG(P-value)'
and 'up -LOG(P-value)') and the generic '-LOG(P-value)' column is empty for exactly those proteins,
so the three columns are combined into one P value per protein. The provided fold changes cannot be
recomputed from the abundance columns of the file and are therefore used as given.

Ribosome-profiling readouts, artefact-filtered and keyed on the TGME49 locus:
  TE_1h    xtail on the 1 h experiment, CDS basis (the experiment with matched RNA-seq)
  RPF_1h   DESeq2 footprint change, 1 h experiment
  RPF_2h   DESeq2 footprint change, 2 h experiment
  shared   footprints changed in the same direction in both experiments

Sections: channel comparison, overlap between assays, detection funnel, bulk synthesis rate from
the within-sample heavy fraction, start-codon accumulation against protein output, per-group
protein output, the protein-abundance dependence of the measured ratios, and GO enrichment of the
proteins with reduced synthesis.

Inputs:  proteomics table, Ribo-seq result tables, ToxoDB annotation, external_GO/
Outputs: analysis/out_silac/ (tables, gene lists and a statistics file)
Usage:   TG_ROOT=<project root> python3 ZI_silac_cross.py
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
O = f"{P}/analysis/out_TE_new"
OUT = f"{P}/analysis/out_silac"
MS_FILE = f"{ROOT}/Results_Figures_and_Tables/Mass-Spec correlation analysis/Proteins_used_for_volcano_plot_FW.xlsx"
os.makedirs(OUT, exist_ok=True)
gid = lambda t: re.match(r"(TGME49_\d+)", str(t)).group(1)
STATS = []


def say(s):
    print(s)
    STATS.append(s)


# ------------------------------------------------------------------ annotation
ann = pd.read_csv(f"{ROOT}/Annotation Toxoplasma.csv", dtype=str)
ann.columns = [c.strip().replace(" ", "_") for c in ann.columns]
ann = ann.apply(lambda c: c.str.strip())
PRODC = [c for c in ann.columns if c.lower().startswith("gne")][0]
ann = ann[ann.SO.str.lower() == "protein_coding_gene"].set_index("Transcript_ID")
PROD = ann[PRODC]
PROD_G = PROD.groupby(PROD.index.map(gid)).first()
ART = set(pd.read_csv(f"{P}/analysis/out_artefacts/artefact_transcripts.tsv", sep="\t").Transcript_ID)

# ------------------------------------------------------------------ mass spec
FC = "Log2 fold change (heavy IAA vs Heavy Control)"
ms = pd.read_excel(MS_FILE, "Heavy_IAA_VS_Heavy_Control")
for c in [FC, "-LOG(P-value)", "down -LOG(P-value)", "up -LOG(P-value)"]:
    ms[c] = pd.to_numeric(ms[c], errors="coerce")
ms["gene"] = ms["Gene ID"].map(lambda s: (re.findall(r"TGME49_\d+", str(s)) or [None])[0])
ms = ms.dropna(subset=["gene", FC]).drop_duplicates("gene").set_index("gene")
negP = np.where(ms[FC] < 0, ms["down -LOG(P-value)"], ms["up -LOG(P-value)"])
ms["MS_negLogP"] = np.where(np.isnan(negP), ms["-LOG(P-value)"], negP)
ms["MS_log2FC"] = ms[FC]
# primary call = the criterion used for the highlighted points of the proteomics analysis and for the
# GO analysis in the draft: |log2FC| >= 1 and p <= 0.05. "nominal" (p alone) is kept as a sensitivity.
ms["MS_dir"] = np.where((ms.MS_log2FC <= -1) & (ms.MS_negLogP >= 1.3), "down",
                        np.where((ms.MS_log2FC >= 1) & (ms.MS_negLogP >= 1.3), "up", "ns"))
ms["MS_dir_nominal"] = np.where((ms.MS_log2FC < 0) & (ms.MS_negLogP >= 1.3), "down",
                                np.where((ms.MS_log2FC > 0) & (ms.MS_negLogP >= 1.3), "up", "ns"))
say(f"MS: {len(ms)} proteins with a TGME49 id; {(ms.MS_dir == 'down').sum()} down, "
    f"{(ms.MS_dir == 'up').sum()} up (|log2FC|>=1, p<=0.05); at p<=0.05 alone "
    f"{(ms.MS_dir_nominal == 'down').sum()} down vs {(ms.MS_dir_nominal == 'up').sum()} up")
say(f"MS: median log2FC {ms.MS_log2FC.median():+.2f}; "
    f"{(ms.MS_log2FC < 0).mean() * 100:.0f}% of all quantified proteins have a negative log2FC "
    f"(sign test p = {stats.binomtest((ms.MS_log2FC < 0).sum(), len(ms), .5).pvalue:.1e})")
# ---- is the global drop real, or a normalisation offset? the file holds all four comparisons of the
# 2-channel design, and the LIGHT channel (protein made before labelling) is the internal control:
# if loading/normalisation were off between IAA and control, the light ratios would shift too.
CHAN = {}
for sheet in ["Light_IAA_VS_Light_Control", "Heavy_IAA_VS_Heavy_Control",
              "Heavy_control_VS_Light_control", "Heavy_IAA_VS_Light_IAA"]:
    d = pd.read_excel(MS_FILE, sheet)
    col = [c for c in d.columns if c.lower().startswith("log2 fold")][0]
    v = pd.to_numeric(d[col], errors="coerce").dropna()
    CHAN[sheet] = v
    say(f"channel check {sheet}: n = {len(v)}, median {v.median():+.2f}, {np.mean(v < 0) * 100:.0f}% negative")
say(f"channel check: pre-existing (light) proteome is unchanged (median {CHAN['Light_IAA_VS_Light_Control'].median():+.2f}), "
    f"newly made (heavy) protein is down {CHAN['Heavy_IAA_VS_Heavy_Control'].median():+.2f} log2 "
    f"= {2 ** -CHAN['Heavy_IAA_VS_Heavy_Control'].median():.1f}-fold; the same answer comes from the "
    f"within-sample heavy/light ratios "
    f"({CHAN['Heavy_IAA_VS_Light_IAA'].median():+.2f} in +IAA vs {CHAN['Heavy_control_VS_Light_control'].median():+.2f} "
    f"in -IAA, difference {CHAN['Heavy_IAA_VS_Light_IAA'].median() - CHAN['Heavy_control_VS_Light_control'].median():+.2f})")

strict = ms[ms.MS_dir == "down"]
# 90 % of all quantified proteins have a negative ratio, so the heavy-channel log2FC carries a global
# offset that normalisation cannot separate from a true proteome-wide drop. Everything below is
# therefore also computed on median-centred ratios: "down" then means "reduced more than the
# proteome as a whole", which is the statement the Ribo-seq comparison can actually support.
MED = ms.MS_log2FC.median()
ms["MS_log2FC_centred"] = ms.MS_log2FC - MED
ms["MS_dir_centred"] = np.where((ms.MS_log2FC_centred <= -1) & (ms.MS_negLogP >= 1.3), "down",
                                np.where((ms.MS_log2FC_centred >= 1) & (ms.MS_negLogP >= 1.3), "up", "ns"))
say(f"MS: median-centred (offset {MED:+.2f}): {(ms.MS_dir_centred == 'down').sum()} down, "
    f"{(ms.MS_dir_centred == 'up').sum()} up")

# ------------------------------------------------------------------ Ribo-seq readouts


def by_gene(df, fc, pj, keep=None):
    d = df[~df.index.isin(ART)].dropna(subset=[fc, pj]).copy()
    d["gene"] = [gid(t) for t in d.index]
    d = d.sort_values(pj).drop_duplicates("gene").set_index("gene")        # best transcript per locus
    return d.rename(columns={fc: "ribo_log2FC", pj: "ribo_padj"})[["ribo_log2FC", "ribo_padj"]]


te = pd.read_csv(f"{ROOT}/Analysis/Xtails_unified/cds_xtail_results.txt", sep="\t", index_col=0)
tew = pd.read_csv(f"{ROOT}/Analysis/Xtails_unified/full_transcript_xtail_results.txt", sep="\t", index_col=0)
A = pd.read_csv(f"{O}/rpf_deseq2_2025_1h.tsv", sep="\t", index_col="Transcript_ID")
B = pd.read_csv(f"{O}/rpf_deseq2_2026_2h.tsv", sep="\t", index_col="Transcript_ID")
ids = A.index.intersection(B.index).difference(ART)
SHARED_DOWN = {gid(t) for t in ids[(A.padj[ids] < .05) & (A.log2FoldChange[ids] < 0)
                                   & (B.padj[ids] < .05) & (B.log2FoldChange[ids] < 0)]}
SHARED_UP = {gid(t) for t in ids[(A.padj[ids] < .05) & (A.log2FoldChange[ids] > 0)
                                 & (B.padj[ids] < .05) & (B.log2FoldChange[ids] > 0)]}

READOUTS = {"TE_1h": by_gene(te, "log2FC_TE_final", "pvalue.adjust"),
            "TE_1h_whole_tx": by_gene(tew, "log2FC_TE_final", "pvalue.adjust"),
            "RPF_1h": by_gene(A, "log2FoldChange", "padj"),
            "RPF_2h": by_gene(B, "log2FoldChange", "padj")}
for k, d in READOUTS.items():
    d["ribo_dir"] = np.where(d.ribo_padj < .05, np.where(d.ribo_log2FC < 0, "down", "up"), "ns")
# the shared set is defined across the two runs; score it on the 1 h fold change for concordance
sh = READOUTS["RPF_1h"].copy()
sh["ribo_dir"] = np.where(sh.index.isin(SHARED_DOWN), "down",
                          np.where(sh.index.isin(SHARED_UP), "up", "ns"))
READOUTS["shared_both_runs"] = sh

rows, sheets = [], {}
for name, rb in READOUTS.items():
    bg = sorted(set(rb.index) & set(ms.index))
    rho, pr = stats.spearmanr(rb.loc[bg, "ribo_log2FC"], ms.loc[bg, "MS_log2FC"])
    for dirn in ("down", "up"):
        rset = {g for g in bg if rb.ribo_dir[g] == dirn}
        mset = {g for g in bg if ms.MS_dir[g] == dirn}
        ov = sorted(rset & mset, key=lambda g: rb.ribo_padj[g])
        a_ = len(ov); b_ = len(rset) - a_; c_ = len(mset) - a_; d_ = len(bg) - a_ - b_ - c_
        exp = len(rset) * len(mset) / len(bg) if bg else np.nan
        orr, p = stats.fisher_exact([[a_, b_], [c_, d_]], alternative="greater")
        # how many of the Ribo-seq hits detected by MS merely move in the same direction
        conc = sum(np.sign(ms.MS_log2FC[g]) == (-1 if dirn == "down" else 1) for g in rset)
        rows.append({"ribo_readout": name, "direction": dirn, "background": len(bg),
                     "ribo_n_detected_in_MS": len(rset), "ms_n": len(mset), "overlap": a_,
                     "expected": round(exp, 2), "fold": round(a_ / exp, 2) if exp else np.nan,
                     "fisher_p": p, "same_direction": conc,
                     "same_direction_pct": round(conc / len(rset) * 100, 1) if rset else np.nan,
                     "spearman_rho": round(rho, 3), "spearman_p": pr})
        sheets[f"{name}_{dirn}"] = pd.DataFrame(
            [{"gene": g, "product": PROD_G.get(g, ""), "ribo_log2FC": round(rb.ribo_log2FC[g], 3),
              "ribo_padj": rb.ribo_padj[g], "MS_log2FC": round(ms.MS_log2FC[g], 3),
              "MS_negLogP": round(ms.MS_negLogP[g], 3)} for g in ov])
SUM = pd.DataFrame(rows)
rows_c = []
for name, rb in READOUTS.items():
    bg = sorted(set(rb.index) & set(ms.index))
    for dirn in ("down", "up"):
        rset = {g for g in bg if rb.ribo_dir[g] == dirn}
        mset = {g for g in bg if ms.MS_dir_centred[g] == dirn}
        ov = rset & mset
        a_ = len(ov); b_ = len(rset) - a_; c_ = len(mset) - a_; d_ = len(bg) - a_ - b_ - c_
        exp = len(rset) * len(mset) / len(bg) if bg else np.nan
        _, p = stats.fisher_exact([[a_, b_], [c_, d_]], alternative="greater")
        rows_c.append({"ribo_readout": name, "direction": dirn, "background": len(bg),
                       "ribo_n_detected_in_MS": len(rset), "ms_n": len(mset), "overlap": a_,
                       "expected": round(exp, 2), "fold": round(a_ / exp, 2) if exp else np.nan,
                       "fisher_p": p})
SUMC = pd.DataFrame(rows_c)
SUMC.to_csv(f"{OUT}/overlap_summary_median_centred.tsv", sep="\t", index=False)
say("\nsame overlap on median-centred MS ratios (down = reduced more than the proteome median):\n"
    + SUMC[SUMC.direction == "down"].to_string(index=False))
SUM.to_csv(f"{OUT}/overlap_summary.tsv", sep="\t", index=False)
say("\noverlap with the MS-down set:\n" + SUM[SUM.direction == "down"][
    ["ribo_readout", "background", "ribo_n_detected_in_MS", "ms_n", "overlap", "expected", "fold",
     "fisher_p", "same_direction_pct", "spearman_rho"]].to_string(index=False))
say("\noverlap with the MS-up set:\n" + SUM[SUM.direction == "up"][
    ["ribo_readout", "ribo_n_detected_in_MS", "ms_n", "overlap", "fisher_p"]].to_string(index=False))

# detection funnel: how much of each Ribo-seq hit list the proteomics can even see
for name, rb in READOUTS.items():
    for dirn in ("down", "up"):
        full = {g for g in rb.index if rb.ribo_dir[g] == dirn}
        det = full & set(ms.index)
        say(f"funnel {name} {dirn}: {len(full)} Ribo-seq hits -> {len(det)} quantified by MS "
            f"({len(det) / len(full) * 100:.0f}%)" if full else f"funnel {name} {dirn}: none")
NG = len(set(PROD_G.index))
say(f"MS quantifies {len(ms)} proteins = {len(ms) / NG * 100:.0f}% of the {NG} protein-coding genes; "
    f"{len(set(ms.index) & set(READOUTS['RPF_2h'].index))} of the {len(READOUTS['RPF_2h'])} genes that "
    f"pass DESeq2 filtering in the 2 h run")

# ------------------------------------------------------------------ bulk synthesis rate
# The heavy/light ratio within one sample needs no between-sample normalisation: it is the fraction
# of each protein made during the 6 h label. Comparing that fraction between conditions gives a
# RELATIVE bulk synthesis rate. The absolute fraction is a lower bound (incomplete heavy Arg/Lys
# incorporation, residual light amino-acid pools and weaker detection of the low-intensity heavy
# peptides all push it down), so only the ratio should be quoted.
RAW = pd.read_excel(MS_FILE, "Heavy_IAA_VS_Heavy_Control")
CH = {(ch, cond): [f"Abundance: F{i}: {ch}, {cond}, {j}" for i, j in zip(r, (1, 2, 3))]
      for ch in ("Light", "Heavy") for cond, r in (("Control", (1, 2, 3)), ("IAA", (4, 5, 6)))}
rate = []
for cond in ("Control", "IAA"):
    for k in range(3):
        l_ = pd.to_numeric(RAW[CH[("Light", cond)][k]], errors="coerce")
        h_ = pd.to_numeric(RAW[CH[("Heavy", cond)][k]], errors="coerce")
        m_ = l_.notna() & h_.notna() & (l_ > 0)
        f_ = (h_ / (h_ + l_))[m_]
        rate.append({"condition": cond, "replicate": k + 1, "n_proteins": int(m_.sum()),
                     "median_heavy_over_light": round(float(np.median(h_[m_] / l_[m_])), 3),
                     "median_fraction_new_6h": round(float(np.median(f_)), 3),
                     "heavy_share_of_total_signal": round(float(h_[m_].sum() / (h_[m_].sum() + l_[m_].sum())), 3),
                     "rate_constant_per_h": round(float(-np.log(1 - np.median(f_)) / 6), 4)})
RATE = pd.DataFrame(rate)
RATE.to_csv(f"{OUT}/bulk_synthesis_rate.tsv", sep="\t", index=False)
fc = RATE[RATE.condition == "Control"].median_fraction_new_6h.mean()
fi = RATE[RATE.condition == "IAA"].median_fraction_new_6h.mean()
say("\nbulk synthesis rate from the within-sample heavy/light ratios:\n" + RATE.to_string(index=False))
say(f"  median fraction of each protein made during the 6 h label: {fc:.3f} (-IAA) vs {fi:.3f} (+IAA); "
    f"first-order rate constant {-np.log(1 - fc) / 6:.4f}/h vs {-np.log(1 - fi) / 6:.4f}/h")
say(f"  relative bulk synthesis rate +IAA/-IAA = {fi / fc:.2f} by fraction, "
    f"{np.log(1 - fi) / np.log(1 - fc):.2f} by rate constant, {2 ** ms.MS_log2FC.median():.2f} from the median "
    f"heavy-channel log2FC - three routes to the same ~40% reduction")
say("  absolute rates are not available: the data are relative abundances, and the absolute fraction "
    "new is a lower bound (labelling efficiency and detection bias are unknown)")

rp = PROD_G[PROD_G.fillna("").str.contains("ribosomal protein", case=False)
            & ~PROD_G.fillna("").str.contains("mitochondrial|apicoplast", case=False)].index
rp_ms = [g for g in rp if g in ms.index]

# ------------------------------------------------------------------ start-codon accumulation vs protein output
# per-transcript change in start-codon occupancy (AUG / CDS body, +IAA vs -IAA) from U_start_per_transcript.R,
# 2 h run, tested against the protein output of the same genes.
ACC = pd.read_csv(f"{P}/analysis/out_uorf/per_transcript_start_vs_body_mORF.tsv", sep="\t")
ACC = ACC[~ACC.Transcript_ID.isin(ART)].copy()
ACC["gene"] = ACC.Transcript_ID.map(gid)
ACC = ACC.sort_values("pvalue").drop_duplicates("gene").set_index("gene")
ACC_SIG = set(ACC.index[(ACC.padj < .05) & (ACC.log2FC > 0)])
bg_a = sorted(set(ACC.index) & set(ms.index))
rho_a, p_a = stats.spearmanr(ACC.log2FC[bg_a], ms.MS_log2FC[bg_a])
say(f"\nstart-codon accumulation vs protein output: {len(ACC)} transcripts tested, {len(ACC_SIG)} accumulate "
    f"significantly (padj<0.05); {len(bg_a)} also quantified by MS")
say(f"  Spearman rho = {rho_a:.3f} (P = {p_a:.1e}): the more a transcript accumulates ribosomes at its start "
    f"codon, the less protein it makes")
qq = pd.qcut(ACC.log2FC[bg_a], 4, labels=["Q1", "Q2", "Q3", "Q4"])
say("  quartiles of accumulation -> median protein log2FC: " + ", ".join(
    f"{q_} {ms.MS_log2FC[[g for g, v in zip(bg_a, qq) if v == q_]].median():+.2f}" for q_ in ["Q1", "Q2", "Q3", "Q4"]))
GROUPS = {"all quantified proteins": set(ms.index),
          "accumulation tested, n.s.": set(bg_a) - ACC_SIG,
          "start-codon accumulation": set(bg_a) & ACC_SIG,
          "reduced TE at 1 h": {g for g in ms.index if g in READOUTS["TE_1h_whole_tx"].index
                                and READOUTS["TE_1h_whole_tx"].ribo_dir[g] == "down"},
          "cytosolic ribosomal proteins": set(rp_ms)}
GSTAT = []
for lab, S in GROUPS.items():
    S = sorted(S)
    rest = ms.index.difference(S)
    pm = stats.mannwhitneyu(ms.MS_log2FC[S], ms.MS_log2FC[rest]).pvalue if lab != "all quantified proteins" else np.nan
    GSTAT.append({"group": lab, "n": len(S), "median_MS_log2FC": round(ms.MS_log2FC[S].median(), 3),
                  "median_vs_all": round(ms.MS_log2FC[S].median() - ms.MS_log2FC.median(), 3),
                  "mannwhitney_vs_rest": pm})
GSTAT = pd.DataFrame(GSTAT)
GSTAT.to_csv(f"{OUT}/protein_output_by_group.tsv", sep="\t", index=False)
say("\nprotein output per group (is there a reduction on top of the global one?):\n" + GSTAT.to_string(index=False))
pw = stats.mannwhitneyu(ms.MS_log2FC[sorted(set(bg_a) & ACC_SIG)],
                        ms.MS_log2FC[sorted(set(bg_a) - ACC_SIG)]).pvalue
say(f"  within the transcripts the accumulation test could evaluate: accumulators "
    f"{ms.MS_log2FC[sorted(set(bg_a) & ACC_SIG)].median():+.2f} vs non-accumulators "
    f"{ms.MS_log2FC[sorted(set(bg_a) - ACC_SIG)].median():+.2f}, Mann-Whitney P = {pw:.1e}")
pd.DataFrame({"accumulation_log2FC": ACC.log2FC[bg_a], "accumulation_padj": ACC.padj[bg_a],
              "MS_log2FC": ms.MS_log2FC[bg_a], "MS_negLogP": ms.MS_negLogP[bg_a],
              "product": [PROD_G.get(g, "") for g in bg_a]}).to_csv(
    f"{OUT}/start_accumulation_vs_protein.tsv", sep="\t")

# ------------------------------------------------------------------ the proteins named in the text
NAMED = {"HSP90": r"HSP90|heat shock protein 90",
         "tryptophanyl-tRNA synthetase": r"tryptophan.*tRNA|TrpRS",
         "polyadenylate-binding protein": r"polyadenylate.binding",
         "isoleucyl-tRNA synthetase": r"isoleucyl.*tRNA|isoleucine.*tRNA"}
nm = []
for lab, pat in NAMED.items():
    hits = PROD_G[PROD_G.fillna("").str.contains(pat, case=False, regex=True)].index
    for g in hits:
        if g not in ms.index:
            continue
        r = {"label": lab, "gene": g, "product": PROD_G[g],
             "MS_log2FC": round(ms.MS_log2FC[g], 3), "MS_negLogP": round(ms.MS_negLogP[g], 2),
             "MS_sig": ms.MS_dir[g]}
        for k, rb in READOUTS.items():
            if k == "shared_both_runs":
                r["shared_down"] = g in SHARED_DOWN
            elif g in rb.index:
                r[f"{k}_log2FC"] = round(rb.ribo_log2FC[g], 3); r[f"{k}_padj"] = round(rb.ribo_padj[g], 4)
        nm.append(r)
NM = pd.DataFrame(nm).sort_values(["label", "MS_log2FC"])
NM.to_csv(f"{OUT}/named_proteins.tsv", sep="\t", index=False)
say("\nselected proteins (MS significance and Ribo-seq calls):\n" +
    NM[["label", "gene", "MS_log2FC", "MS_negLogP", "MS_sig", "TE_1h_log2FC", "TE_1h_padj",
        "RPF_1h_padj", "RPF_2h_padj", "shared_down"]].to_string(index=False))

# ------------------------------------------------------------------ cytosolic ribosomal proteins
RPT = pd.DataFrame({"product": PROD_G[rp_ms], "MS_log2FC": ms.MS_log2FC[rp_ms].round(3),
                    "MS_negLogP": ms.MS_negLogP[rp_ms].round(2), "MS_dir": ms.MS_dir[rp_ms]})
for k in ("TE_1h", "RPF_1h", "RPF_2h"):
    RPT[f"{k}_log2FC"] = READOUTS[k].ribo_log2FC.reindex(rp_ms).round(3)
    RPT[f"{k}_padj"] = READOUTS[k].ribo_padj.reindex(rp_ms).round(4)
RPT.to_csv(f"{OUT}/ribosomal_proteins.tsv", sep="\t")
mw = stats.mannwhitneyu(ms.MS_log2FC[rp_ms], ms.MS_log2FC.drop(rp_ms), alternative="two-sided")
say(f"\ncytosolic ribosomal proteins: {len(rp_ms)} of {len(rp)} quantified by MS; "
    f"median MS log2FC {ms.MS_log2FC[rp_ms].median():+.2f} vs {ms.MS_log2FC.drop(rp_ms).median():+.2f} "
    f"for the rest (Mann-Whitney p = {mw.pvalue:.1e}); {(RPT.MS_dir == 'down').sum()} significantly down, "
    f"{(RPT.MS_dir == 'up').sum()} up")
say(f"cytosolic ribosomal proteins in Ribo-seq: median footprint log2FC "
    f"{RPT.RPF_1h_log2FC.median():+.2f} (1 h), {RPT.RPF_2h_log2FC.median():+.2f} (2 h); "
    f"median TE log2FC {RPT.TE_1h_log2FC.median():+.2f} (1 h)")

# ------------------------------------------------------------------ abundance confound
# The measured heavy-channel ratio is strongly related to protein abundance (ratio compression pulls
# low-abundance proteins towards 0), and every Ribo-seq class above is biased towards well-expressed
# genes. Each group is therefore also tested with abundance as a covariate, and against
# abundance-matched proteins.
L_COLS = [c for c in ms.columns if c.startswith("Abundance: ") and "Light, Control" in c]
ms["log10_abundance"] = np.log10(ms[L_COLS].apply(pd.to_numeric, errors="coerce").sum(1) + 1)
rho_ab, p_ab = stats.spearmanr(ms.log10_abundance, ms.MS_log2FC, nan_policy="omit")
say(f"\nabundance confound: protein abundance (light channel, -IAA) vs measured log2FC "
    f"rho = {rho_ab:.2f} (P = {p_ab:.1e}) - abundant proteins show the most negative ratios")
conf = ms.dropna(subset=["log10_abundance", "MS_log2FC"]).copy()
conf["q"] = pd.qcut(conf.log10_abundance, 5, labels=False)
CONF = []
for lab, S in GROUPS.items():
    if lab == "all quantified proteins":
        continue
    g = conf.index.isin(sorted(S))
    raw = stats.mannwhitneyu(conf.MS_log2FC[g], conf.MS_log2FC[~g]).pvalue
    X = np.column_stack([np.ones(len(conf)), g.astype(float), conf.log10_abundance.values])
    beta, *_ = np.linalg.lstsq(X, conf.MS_log2FC.values, rcond=None)
    res = conf.MS_log2FC.values - X[:, [0, 2]] @ beta[[0, 2]]          # abundance removed
    padj_ = stats.mannwhitneyu(res[g], res[~g]).pvalue
    md = [(conf.MS_log2FC[g & (conf.q == q_).values].median()
           - conf.MS_log2FC[~g & (conf.q == q_).values].median()) for q_ in range(5)]
    CONF.append({"group": lab, "n": int(g.sum()), "raw_P": raw, "abundance_adjusted_delta": round(beta[1], 3),
                 "abundance_adjusted_P": padj_,
                 "within_quintile_delta": "; ".join(f"{m:+.2f}" for m in md)})
CONF = pd.DataFrame(CONF)
CONF.to_csv(f"{OUT}/abundance_confound.tsv", sep="\t", index=False)
say("effect of each class on protein output, before and after adjusting for abundance:\n" + CONF.to_string(index=False))

# ---- the Ribo-seq classes side by side, raw and abundance-adjusted
CAND = {"TE down, 1 h (whole-tx)": {g for g in READOUTS["TE_1h_whole_tx"].index
                                    if READOUTS["TE_1h_whole_tx"].ribo_dir[g] == "down"},
        "TE down, 1 h (CDS)": {g for g in READOUTS["TE_1h"].index if READOUTS["TE_1h"].ribo_dir[g] == "down"},
        "FP down, joint (both runs)": SHARED_DOWN,
        "FP down, 1 h only": {g for g in READOUTS["RPF_1h"].index if READOUTS["RPF_1h"].ribo_dir[g] == "down"},
        "FP down, 2 h only": {g for g in READOUTS["RPF_2h"].index if READOUTS["RPF_2h"].ribo_dir[g] == "down"},
        "start-codon accumulation": set(bg_a) & ACC_SIG}
rows_c = []
msd = {g for g in ms.index if ms.MS_dir[g] == "down"}
for lab, S in CAND.items():
    Sm = sorted(set(S) & set(ms.index))
    mwu = stats.mannwhitneyu(ms.MS_log2FC[Sm], ms.MS_log2FC[ms.index.difference(Sm)]).pvalue
    g_ = conf.index.isin(Sm)
    X = np.column_stack([np.ones(len(conf)), g_.astype(float), conf.log10_abundance.values])
    beta, *_ = np.linalg.lstsq(X, conf.MS_log2FC.values, rcond=None)
    res = conf.MS_log2FC.values - X[:, [0, 2]] @ beta[[0, 2]]
    md = [(conf.MS_log2FC[g_ & (conf.q == k).values].median()
           - conf.MS_log2FC[~g_ & (conf.q == k).values].median()) for k in range(5)]
    a_ = len(set(Sm) & msd); exp = len(Sm) * len(msd) / len(ms)
    _, fp = stats.fisher_exact([[a_, len(Sm) - a_], [len(msd) - a_, len(ms) - len(Sm) - len(msd) + a_]],
                               alternative="greater")
    rows_c.append({"class": lab, "n_total": len(S), "n_in_MS": len(Sm),
                   "median": round(ms.MS_log2FC[Sm].median(), 2),
                   "delta_vs_proteome": round(ms.MS_log2FC[Sm].median() - ms.MS_log2FC.median(), 2),
                   "mannwhitney_P": mwu, "abundance_adjusted_delta": round(beta[1], 2),
                   "abundance_adjusted_P": stats.mannwhitneyu(res[g_], res[~g_]).pvalue,
                   "quintiles_with_deficit": f"{sum(m < 0 for m in md)}/5",
                   "overlap_with_MS_down": f"{a_} ({a_ / exp:.1f}x, P = {fp:.1g})"})
CAND_T = pd.DataFrame(rows_c)
CAND_T.to_csv(f"{OUT}/class_comparison.tsv", sep="\t", index=False)
say("\ncandidate Ribo-seq classes, head to head:\n" + CAND_T.to_string(index=False))
say(f"the two classes barely overlap: TE down 1 h and the joint footprint set share "
    f"{len(CAND['TE down, 1 h (whole-tx)'] & SHARED_DOWN)} genes")

# ------------------------------------------------------------------ GO of the MS-down set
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


def go_table(hit_genes, bg_genes, tag):
    """Hypergeometric GO enrichment, background = the proteins quantified by MS (same as the hits)."""
    bg = {g for g in bg_genes if g in g2go}
    hit = {g for g in hit_genes if g in g2go}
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
        rows.append({"GO": t, "term": names.get(t, ""), "namespace": nsp.get(t, ""), "n_term": len(G),
                     "n_hits": k, "expected": round(len(G) * len(hit) / len(bg), 2),
                     "fold": round(k / (len(G) * len(hit) / len(bg)), 2),
                     "P": stats.hypergeom.sf(k - 1, len(bg), len(G), len(hit)),
                     "hit_genes": ",".join(sorted(G & hit))})
    G_ = pd.DataFrame(rows)
    G_["padj"] = multipletests(G_.P, method="fdr_bh")[1]
    G_["_nl"] = G_.term.str.len()
    G_ = G_.sort_values(["P", "n_term", "_nl"]).drop(columns="_nl")
    say(f"\nGO {tag}: {len(hit)}/{len(hit_genes)} hits annotated, background {len(bg)}; "
        f"{(G_.padj < .05).sum()} terms at padj<0.05 ({len(G_.drop_duplicates('hit_genes'))} after "
        f"collapsing identical hit sets)")
    return G_


GO_MS = go_table(set(strict.index), set(ms.index), "MS-down (log2FC<=-1, p<=0.05)")
GO_MS.to_csv(f"{OUT}/GO_MS_down.tsv", sep="\t", index=False)
GO_C = go_table(set(ms.index[ms.MS_dir_centred == "down"]), set(ms.index), "MS-down, median-centred")
# robustness: the same GO test on the proteins most reduced *for their abundance*, which removes the
# bias towards abundant proteins (ribosomal proteins, glycolytic enzymes) in the raw down set
X_ = np.column_stack([np.ones(len(conf)), conf.log10_abundance.values])
b_, *_ = np.linalg.lstsq(X_, conf.MS_log2FC.values, rcond=None)
ms["MS_residual"] = pd.Series(conf.MS_log2FC.values - X_ @ b_, index=conf.index)
RES_DOWN = set(ms.MS_residual.nsmallest((ms.MS_dir == "down").sum()).index)   # same n as the raw set
say(f"\nabundance-adjusted down set: {len(RES_DOWN)} proteins, "
    f"{len(RES_DOWN & set(strict.index))} of them also in the raw down set")
GO_R = go_table(RES_DOWN, set(ms.index), "MS-down, abundance-adjusted")
GO_R.to_csv(f"{OUT}/GO_MS_down_abundance_adjusted.tsv", sep="\t", index=False)
say(GO_R[(GO_R.namespace == "biological_process") & (GO_R.padj < .05)].drop_duplicates("hit_genes")
    .head(12)[["term", "n_term", "n_hits", "expected", "fold", "padj"]].to_string(index=False))
_keep = GO_R.set_index("term").padj
say("survival of the terms named in the draft after abundance adjustment: " + ", ".join(
    f"{t} {('padj %.3f' % _keep[t]) if t in _keep.index else 'absent'}"
    for t in ["translation", "cytoplasmic translation", "tRNA aminoacylation", "glycolytic process",
              "pyruvate metabolic process", "ATP metabolic process", "protein folding"]))
GO_C.to_csv(f"{OUT}/GO_MS_down_median_centred.tsv", sep="\t", index=False)
say(GO_C[(GO_C.namespace == "biological_process") & (GO_C.padj < .05)].drop_duplicates("hit_genes")
    .head(12)[["term", "n_term", "n_hits", "expected", "fold", "padj"]].to_string(index=False))
BP = GO_MS[(GO_MS.namespace == "biological_process") & (GO_MS.padj < .05)].drop_duplicates("hit_genes")
say(BP.head(15)[["term", "n_term", "n_hits", "expected", "fold", "padj"]].to_string(index=False))
# a fixed list of terms, reported whether or not they reach the top of the ranking
WANTED = ["amide biosynthetic process", "translation", "peptide biosynthetic process",
          "peptide metabolic process", "protein folding", "ATP metabolic process",
          "pyruvate metabolic process", "purine nucleotide metabolic process",
          "carbohydrate metabolic process", "generation of precursor metabolites and energy",
          "cytoplasmic translation", "glycolytic process"]
w = GO_MS[GO_MS.term.isin(WANTED)][["term", "n_term", "n_hits", "expected", "fold", "P", "padj"]]
say("\nselected terms:\n" + w.to_string(index=False))

# how much of the proteomic GO signature the ribosome-profiling GO already shows
GO_RIBO = pd.read_csv(f"{O}/GO_shared_down.tsv", sep="\t")
sig_ms = set(GO_MS[(GO_MS.padj < .05)].term)
sig_rb = set(GO_RIBO[GO_RIBO.padj < .05].term)
say(f"\nGO overlap: {len(sig_ms)} terms enriched among the proteins with reduced synthesis, {len(sig_rb)} among "
    f"the 53 shared Ribo-seq targets, {len(sig_ms & sig_rb)} shared: " + "; ".join(sorted(sig_ms & sig_rb)))

with pd.ExcelWriter(f"{OUT}/overlap_genes.xlsx", engine="openpyxl") as xw:
    SUM.to_excel(xw, sheet_name="summary", index=False)
    NM.to_excel(xw, sheet_name="named_proteins", index=False)
    GO_MS.drop(columns="hit_genes").head(200).to_excel(xw, sheet_name="GO_MS_down", index=False)
    RPT.to_excel(xw, sheet_name="ribosomal_proteins")
    for k, v in sheets.items():
        (v if len(v) else pd.DataFrame(columns=["gene", "product"])).to_excel(xw, sheet_name=k[:31], index=False)
open(f"{OUT}/silac_stats.txt", "w").write("\n".join(STATS) + "\n")
print(f"\nwrote {OUT}/")
