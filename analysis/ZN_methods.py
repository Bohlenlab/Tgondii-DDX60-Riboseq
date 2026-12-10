#!/usr/bin/env python3
"""Methods text for the DDX60 Ribo-seq / RNA-seq / pSILAC analyses.

One source for two outputs: figures/publication/Methods.md (and the repository's docs/methods.md)
and figures/publication/Methods.docx for the manuscript. Wet-lab sections contributed by co-authors are marked
[TO ADD] rather than guessed. Only methods that stand behind a panel of Fig. 6, Fig. 7 or their
Extended Data figures are described.
"""
import os
import re

from docx import Document
from docx.shared import Pt, RGBColor

ROOT = os.environ["TG_ROOT"]   # project data root, see config/README (data layout)
P = f"{ROOT}/AVITI_2026-11_Riboseq"
OUT = f"{P}/figures/publication"

TITLE = "Methods — computational analysis of DDX60 depletion in Toxoplasma gondii"
INTRO = ("Sections marked [TO ADD] are contributed by co-authors or need an accession. Script names "
         "refer to the analysis repository; every script reads its inputs from the project root given "
         "by the environment variable TG_ROOT.")

SECTIONS = [
    ("Library preparation and sequencing", [
        "For the 2 h experiment, footprint size selection and library preparation were performed as described in "
        "Wagner, Bohlen et al., Nature Protocols 17, 2139–2187 (2022), following the DSP procedure of that "
        "protocol. The resulting libraries carry the template-switching oligo and poly(A) tail of the "
        "small-RNA-seq chemistry used there, which determines the trimming described below, and were sequenced "
        "single-end on an Element AVITI instrument over two lanes per library; the lanes were merged before "
        "processing.",

        "Library preparation and sequencing for the 1 h ribosome-profiling experiment and for the matched RNA-seq "
        "[TO ADD: section contributed by the co-authors who prepared and sequenced those libraries].",
    ]),

    ("Read processing and alignment", [
        "Both ribosome-profiling experiments were processed in this laboratory with the same pipeline (pipeline/ "
        "in the analysis repository). The reads of the 1 h experiment were re-processed from the original FASTQ "
        "files rather than taken from the earlier analysis of that experiment, so that the two experiments are "
        "treated identically and can be compared directly (Fig. 6j–l).",

        "Only the trimming step differs between the experiments, because the two library chemistries differ. "
        "Reads of the 2 h experiment were trimmed with cutadapt, removing the three 5′ nucleotides contributed by "
        "the template-switching oligo and then the poly(A) tail and adapter (-u 3 -q 20 -a 'A{15}' -e 0.2 -O 6 "
        "-m 15). Reads of the 1 h experiment were trimmed of the TruSeq small-RNA adapter instead "
        "(-a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC --trim-n -m 15). From this point on the two experiments were "
        "processed identically, with the same scripts, the same reference files and the same software versions.",

        "Trimmed reads were depleted of T. gondii rRNA by alignment to an rRNA reference with bowtie2 "
        "(--very-sensitive, unaligned reads retained), filtered to a maximum length of 50 nt, and depleted of "
        "human (host) rRNA by a second bowtie2 alignment with the same settings. The remaining reads were aligned "
        "to the T. gondii ME49 transcriptome (ToxoDB release 68) with BBMap (minid=0.90 maxindel=3 ambiguous=all "
        "k=13 local=t) and the alignments were sorted and indexed with samtools. Read counts at every step are "
        "reported in Extended Data Fig. 6a, k.",

        "Processing was run on a SLURM compute cluster (2 h experiment, and the first three libraries of the 1 h "
        "experiment) and on a second Linux server with the same pinned conda environment (remaining libraries of "
        "the 1 h experiment); the versions of all read-processing tools are identical on both machines and are "
        "given under Software.",
    ]),

    ("Footprint selection, P-site assignment and artefact filter", [
        "Primary alignments on the sense strand with a length of 25–31 nt were retained as ribosome footprints "
        "and assigned to P-sites with a constant offset of 12 nt from the 5′ end. The offset was determined from "
        "length-resolved start-codon metagenes: the 5′-end peak lay 12 nt upstream of the A of the AUG for every "
        "footprint length between 22 and 31 nt, and this offset places the dominant fraction of CDS P-sites in "
        "frame 0 (Extended Data Fig. 6c, m). Start codons are defined as P-sites at positions −1 to +1 relative "
        "to the A of the AUG, and the CDS body as CDS start + 30 nt to CDS end − 30 nt. To exclude transcripts "
        "whose coverage is dominated by single positions, each CDS of at least 150 nt was divided into 50 equal "
        "bins and a transcript was flagged if the two fullest bins held more than 80 % of its CDS P-sites in any "
        "library with at least 20 CDS P-sites. The 17 flagged transcripts were removed from every analysis "
        "(analysis/Q_artefact_filter.py).",
    ]),

    ("Count matrices", [
        "Per-transcript counts were computed from the P-site tables for the CDS, the CDS body, the start codon "
        "and the UTRs, restricted to protein-coding genes of the ToxoDB-68 annotation. For the RNA-seq libraries "
        "of the 1 h experiment the original alignments are no longer available; the count matrices were "
        "reconstructed exactly from the deposited RPM table (raw_i = round(RPM_i / min non-zero RPM); validated "
        "by integer residuals of ~1e-9 and by the recovery of odd counts) and are used for translational "
        "efficiency and for the sequencing-depth panel of Extended Data Fig. 6k, where they are reported as reads "
        "assigned to coding sequences rather than as aligned reads.",
    ]),

    ("Metagenes and region densities", [
        "Start- and stop-codon metagenes were computed as P-sites per position per 1,000 P-sites in the CDS body "
        "of the same library, averaged over transcripts and then over the libraries of a condition (mean ± SD "
        "over batch-matched pairs). For the length-scaled 5′UTR–CDS–3′UTR profile and for the region densities, "
        "transcripts with a CDS of at least 600 nt, both UTRs of at least 50 nt and at least 30 CDS P-sites in "
        "every library were used (n = 1,568). Each transcript was divided into 25 (5′UTR), 100 (CDS) and 25 "
        "(3′UTR) length-scaled bins, and the density of each bin was divided by the CDS-body density of the same "
        "transcript before averaging, so that every transcript contributes equally regardless of expression.",

        "For the 1 h experiment, the start-codon metagene was extended 300 nt into the CDS (Extended Data "
        "Fig. 6n). Only CDSs of at least 372 nt were used, and the normalisation was computed on the same subset, "
        "so that the profile is not pulled down by transcripts whose CDS ends inside the window; the profile was "
        "summed per codon and smoothed over three codons.",

        "Region densities (Fig. 6d) were computed on the same transcripts. A P-site was assigned to the 5′UTR "
        "at positions up to 4 nt upstream of the A of the AUG, to the start codon at −1 to +1, to codons 2–10 at "
        "+3 to +29, to the stop codon at −3 to +2 relative to the first nucleotide of the stop codon, and to the "
        "3′UTR downstream of it. Each region was expressed per nucleotide and divided by the CDS-body density of "
        "the same transcript before averaging over transcripts.",

        "For the coverage tracks of Fig. 6l, P-sites were counted per nucleotide of the transcript, expressed per "
        "million transcript-assigned P-sites of the same library, averaged over the libraries of a condition and "
        "smoothed with a 45-nt running mean; the tracks end 150 nt after the stop codon.",
    ]),

    ("uORF prediction and translated uORFs", [
        "AUG-initiated open reading frames located entirely within annotated 5′UTRs were predicted from the "
        "transcript sequences. A uORF was called translated if, pooled across the six libraries of the 2 h "
        "experiment and blind to condition, it was at least 6 codons long and carried at least 10 P-sites between "
        "the uAUG and its last sense codon, with at least three distinct codons covered and at least 50 % of "
        "P-sites in frame 0. This gave 3,930 translated uORFs in 1,629 mRNAs (analysis/S_uorf_analysis.py).",
    ]),

    ("Per-transcript start-codon occupancy", [
        "Changes in start-codon occupancy relative to the CDS body were estimated per transcript with DESeq2 "
        "using the interaction model ~ batch + condition + region + condition:region, where region denotes the "
        "start-codon and CDS-body counts of the same library. Size factors were estimated on CDS-body counts "
        "(median of ratios) and shared by both regions of a library, so that a global shift in start-codon "
        "occupancy is retained rather than normalised away. Transcripts with at least 3 start-codon P-sites "
        "summed over libraries and a mean of at least 10 CDS-body P-sites were tested (n = 1,552 main ORFs; "
        "n = 1,358 mRNAs for the uORF test, where the uAUGs of an mRNA were summed). The shift of the "
        "distribution of per-transcript log2 fold changes was tested with a two-sided Wilcoxon signed-rank test "
        "(analysis/U_start_per_transcript.R).",
    ]),

    ("Differential footprint abundance and the shared target set", [
        "Differential abundance of CDS footprints was tested separately for each experiment with DESeq2 using "
        "~ batch + treatment on CDS counts, so that the two experiments remain statistically independent and no "
        "RNA-seq is required (analysis/ZD_rpf_deseq2_both_runs.R). Transcripts changed at padj < 0.05 in the same "
        "direction in both experiments define the shared target set (53 down, 8 up of 3,251 transcripts tested in "
        "both; Fig. 6j), and the agreement between the experiments is reported as the Spearman correlation of the "
        "fold changes of all transcripts tested in both.",
    ]),

    ("Translational efficiency", [
        "Translational efficiency was quantified with xtail (bins = 1000, minMeanCount = 10) on the matched "
        "footprint and RNA-seq counts of the 1 h experiment, on a CDS basis (3,458 transcripts tested; Fig. 6i). "
        "The 2 h experiment has no matched RNA-seq; translational efficiency is therefore not reported for it, "
        "and the comparison between experiments is made on footprint changes instead.",
    ]),

    ("Origin of the ribosomes that accumulate at initiation sites", [
        "The increase in P-sites in the 5′UTR and in codons 2–10 was decomposed by position class (upstream or "
        "downstream AUGs, in or out of frame, translated uORFs, and the remaining positions). For each class the "
        "share of the +IAA increase that it carries was divided by the share expected if the increase were "
        "distributed over the region at random, and the log2 of this ratio was tested against zero with a "
        "one-sample t-test over the three batch-matched pairs (analysis/V_initiation_decomposition.py). Footprint "
        "length distributions at start codons and in the CDS body were compared on the same libraries "
        "(Extended Data Fig. 6j; analysis/X_start_TE_features.py).",
    ]),

    ("mRNA features and gene-ontology analyses", [
        "Per-transcript increases in start-codon occupancy were correlated with mRNA features (5′UTR length and "
        "GC content, upstream AUGs, predicted and translated uORFs, predicted RNA secondary structure around the "
        "start codon and in the early CDS, Kozak context, amino-acid composition of the first 30 residues, CDS "
        "length and expression) using partial Spearman correlations, computed as the correlation of the rank "
        "residuals after regressing out expression and the start-codon occupancy already present in the control "
        "libraries, with Benjamini–Hochberg adjustment (Extended Data Fig. 6f; analysis/X_start_TE_features.py, "
        "analysis/Y_start_TE_GO.py).",

        "Gene-ontology annotations were taken from UniProt for T. gondii ME49 and propagated to all ancestor "
        "terms using the is_a and part_of relations of the basic Gene Ontology (go-basic.obo). Enrichment of a "
        "gene set was tested with the hypergeometric distribution against the genes annotated in the same "
        "background set (the transcripts tested in both experiments for the shared target set, Fig. 6k; the "
        "proteins quantified by mass spectrometry for the proteomic set, Extended Data Fig. 7b), with "
        "Benjamini–Hochberg adjustment. Terms were restricted to 5–800 annotated genes and at least 3 hits, and "
        "nested terms that pick out an identical set of hit genes were collapsed to the most specific term. For "
        "the per-transcript start-codon increase, a rank-based test over all terms was used instead (two-sided "
        "Mann–Whitney per term; Extended Data Fig. 6g).",
    ]),

    ("Analysis of the pSILAC/TMT proteomics data", [
        "Protein-level fold changes and P values of the heavy (newly synthesised) channel were taken as provided "
        "by the proteomics analysis. In that table the significance of the highlighted proteins is split across "
        "two columns (separate columns for decreased and increased proteins), and these were combined with the "
        "generic P-value column to obtain one P value per protein. Proteins were called changed at |log2 fold "
        "change| ≥ 1 and P ≤ 0.05 (Fig. 7b; Extended Data Fig. 7b). Mass-spectrometric identifiers were mapped to "
        "TGME49 gene identifiers, and Ribo-seq transcripts were collapsed to genes by taking the most significant "
        "transcript per locus.",

        "Bulk protein synthesis was estimated from the ratio of newly made to pre-existing protein within each "
        "sample, which requires no normalisation between samples: for every protein the fraction of its signal in "
        "the heavy channel after 6 h of labelling was computed, and the median over proteins was taken per "
        "replicate (Fig. 7a; Welch t-test on three replicates per condition). First-order synthesis rate "
        "constants were derived as −ln(1 − f)/t. The absolute fractions are lower bounds, because the efficiency "
        "of heavy amino-acid incorporation and the detection bias against low-intensity heavy peptides are "
        "unknown; their ratio between conditions is insensitive to both. The light and heavy channels were "
        "compared separately as a control for loading and normalisation (Extended Data Fig. 7a).",

        "Protein output of the mRNA classes defined by ribosome profiling was compared with two-sided "
        "Mann–Whitney tests against all other quantified proteins (Fig. 7c, d; analysis/ZI_silac_cross.py).",
    ]),

    ("Statistics and reproducibility", [
        "All tests are two-sided. Library-level ratios were compared between batch-matched pairs with paired "
        "t-tests (n = 3 or n = 4 pairs as stated). Per-transcript and per-protein distributions were compared "
        "with Wilcoxon signed-rank or Mann–Whitney tests as stated, and multiple testing was controlled with the "
        "Benjamini–Hochberg procedure. Correlations are Spearman unless stated otherwise. No statistical method "
        "was used to predetermine sample size, and no data were excluded other than the 17 artefact transcripts "
        "defined above. Replicate numbers given in the figure legends are biological replicates (independent "
        "infections harvested on different days).",
    ]),

    ("Software", [
        "Read processing and alignment: cutadapt 5.2, bowtie2 2.5.4, BBMap 39.01, samtools 1.21, and Python "
        "3.13.18 with pysam 0.24.1 for P-site assignment (conda environments riboseq and lowinput_ribo on the "
        "SLURM cluster, tg_riboseq on the second server; the versions of all of these tools are identical on both "
        "machines, and the exported environments are in env/ of the analysis repository). Analysis: Python 3.12.2 "
        "with pandas 2.3.3, numpy 2.2.6, scipy 1.15.2, statsmodels 0.14.6, matplotlib 3.10.6, pysam 0.23.3 and "
        "openpyxl 3.1.5; R 4.6.0 with DESeq2 1.52.0 and xtail 1.2.0. Gene Ontology: go-basic.obo, release "
        "2026-07-26, with UniProt annotations for T. gondii ME49 retrieved on 1 December 2026.",
    ]),

    ("Data and code availability", [
        "Raw sequencing data (ribosome profiling and RNA-seq) and processed count matrices will be deposited at "
        "NCBI GEO [TO ADD: accession]. All processing and analysis code is available at "
        "https://github.com/Bohlenlab/Tgondii-DDX60-Riboseq, which "
        "contains the cluster pipeline for both ribosome-profiling experiments, the RNA-seq processing scripts, "
        "and the analysis scripts that produce every panel of Fig. 6, Fig. 7 and their Extended Data figures.",
    ]),
]

def main():
    md = [f"# {TITLE}", "", f"*{INTRO}*", ""]
    doc = Document()
    st = doc.styles["Normal"]; st.font.name = "Calibri"; st.font.size = Pt(10.5)
    t = doc.add_paragraph(); r = t.add_run(TITLE); r.bold = True; r.font.size = Pt(13)
    i = doc.add_paragraph(); ri = i.add_run(INTRO); ri.italic = True; ri.font.size = Pt(9)
    ri.font.color.rgb = RGBColor(0x55, 0x55, 0x55)
    for head, paras in SECTIONS:
        md += [f"## {head}", ""]
        h = doc.add_paragraph(); h.paragraph_format.space_before = Pt(10)
        rh = h.add_run(head); rh.bold = True; rh.font.size = Pt(11)
        for para in paras:
            md += [para, ""]
            p = doc.add_paragraph(); p.paragraph_format.space_after = Pt(6)
            for k, chunk in enumerate(re.split(r"(\[TO ADD[^\]]*\])", para)):
                if not chunk:
                    continue
                run = p.add_run(chunk)
                if chunk.startswith("[TO ADD"):
                    run.bold = True
                    run.font.color.rgb = RGBColor(0xC0, 0x30, 0x30)
    open(f"{OUT}/Methods.md", "w").write("\n".join(md) + "\n")
    doc.save(f"{OUT}/Methods.docx")
    n_todo = sum(p.count("[TO ADD") for _, ps in SECTIONS for p in ps)
    print(f"wrote {OUT}/Methods.md and .docx ({n_todo} [TO ADD] placeholders)")


if __name__ == "__main__":
    main()
