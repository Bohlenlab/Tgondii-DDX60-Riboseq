# Analysis and figure scripts

All scripts read their inputs from `$TG_ROOT` (layout in [`config/README.md`](../config/README.md)).
Unless a script states otherwise it uses the 2 h experiment, a P-site offset of 12 nt and footprints
of 25–31 nt, and the artefact transcripts of `Q_artefact_filter.py` are removed.

## Run order

| order | script | produces |
|---|---|---|
| 1 | `Q_artefact_filter.py` | `out_artefacts/artefact_transcripts.tsv`, the transcripts removed from every analysis |
| 2 | `S_uorf_analysis.py CHX` (calls `S_uorf.R`) | translated-uORF calls, region count matrices, uAUG metagene, length-scaled 5′UTR–CDS–3′UTR profile |
| 3 | `U_start_per_transcript.R` | per-transcript start-versus-body tests, for main ORFs and for uORFs |
| 4 | `V_initiation_decomposition.py` | position classes of the 5′UTR and early-CDS change (ED Fig. 6d, e, h, i) |
| 5 | `X_start_TE_features.py` | mRNA features against start-codon accumulation (ED Fig. 6f) and footprint lengths by region (ED Fig. 6j) |
| 6 | `Y_start_TE_GO.py` | GO rank tests (ED Fig. 6g) |
| 7 | `ZD_rpf_deseq2_both_runs.R` | footprint differential expression per experiment, and the shared target set |
| 8 | `ZG_main_virulence.py` | Fig. 6i–l and the GO enrichment of the shared set |
| 9 | `ZF_ED_2025_QC.py` | ED Fig. 6k–n |
| 10 | `R_fig6_publication.py` | **Fig. 6** and the **combined Extended Data figure**, source data and statistics; imports the two scripts above |
| 11 | `ZI_silac_cross.py` | the ribosome profiling × proteomics cross-analysis (`out_silac/`) |
| 12 | `ZL_fig7_silac.py` | **Fig. 7** and **Extended Data Fig. 7**, source data and statistics; imports `ZI_silac_cross.py` |
| 13 | `W_detection_stats.py` | set size and inclusion criterion of every transcript and uORF set used in the figures |
| 14 | `ZM_figure_legends.py`, `ZN_methods.py` | `docs/figure_legends.md` and `docs/methods.md`, with their `.docx` versions |

## Fig. 6 — panel map

| panel | content | computed in | definition |
|---|---|---|---|
| a | main-ORF start metagene | `R_fig6_publication.py` | P-sites per position around the A of the AUG, per 1,000 CDS-body P-sites; mean over pairs; y axis broken |
| b | main-ORF stop metagene | `R_fig6_publication.py` | as a, relative to the first nt of the stop codon |
| c | 5′UTR–CDS–3′UTR profile | `S_uorf_analysis.py` | 25 + 100 + 25 length-scaled bins; per transcript, density divided by its own CDS density, then averaged over transcripts; transcripts with CDS ≥ 600 nt, UTRs ≥ 50 nt and ≥ 30 CDS P-sites in every library |
| d | region change | `R_fig6_publication.py` | same transcripts as c; region density over CDS-body density per transcript, averaged; depleted over control per pair; paired t-test. Regions: 5′UTR (P-site ≤ −4), start codon (−1..+1), codons 2–10 (+3..+29), stop codon (−3..+2 from the stop), 3′UTR |
| e | main-ORF start codon versus CDS body, per transcript | `U_start_per_transcript.R` | transcripts with ≥ 3 start-codon P-sites summed over libraries and a mean CDS-body count ≥ 10; DESeq2 interaction log2 fold change; Wilcoxon signed-rank test |
| f | uORF start metagene | `S_uorf_analysis.py` | P-sites around the AUGs of translated uORFs, per 1,000 CDS-body P-sites |
| g | uORF start codons versus CDS body, per transcript | `U_start_per_transcript.R` | mRNAs with at least one translated uORF, P-sites summed over their uORF start codons; filter and test as in e |
| h | start-codon P-sites per library | `R_fig6_publication.py` | main-ORF and translated-uORF start codons per 1,000 CDS-body P-sites; paired t-test |
| i | TE volcano, 1 h experiment | `ZG_main_virulence.py` | xtail on CDS counts against the matched RNA-seq; fold changes clipped, y axis broken |
| j | footprint change, 1 h against 2 h | `ZG_main_virulence.py` | DESeq2 log2 fold change per experiment for the transcripts tested in both; Spearman correlation; ribosomal proteins and the shared set marked |
| k | GO of the shared downregulated set | `ZG_main_virulence.py` | hypergeometric test, Benjamini–Hochberg; background the GO-annotated transcripts tested in both experiments; nested terms with identical hit genes collapsed to the most specific |
| l | single-transcript coverage | `ZG_main_virulence.py` | P-sites per million transcript-assigned P-sites in both experiments, 45-nt running mean; 3′UTR truncated 150 nt after the stop codon |

**Translated uORF** (`S_uorf_analysis.py`): a predicted AUG uORF lying entirely in the 5′UTR, at
least 6 codons long, with — pooled over all libraries of the run, so blind to condition — at least
10 P-sites between the uAUG and the last sense codon, at least 3 distinct codons covered and at
least 50 % of P-sites in frame 0.

## Extended Data Fig. 6 — panel map

| panel | content | computed in |
|---|---|---|
| a | read fate per library and aligned reads | `R_fig6_publication.py` |
| b | footprint length distributions | `R_fig6_publication.py` |
| c | reading frame of the CDS-body P-sites | `R_fig6_publication.py` |
| d | position classes of the P-sites in codons 2–10 | `V_initiation_decomposition.py` |
| e | codons 2–10: share of the increase against the random expectation | `V_initiation_decomposition.py` |
| f | mRNA features against start-codon accumulation | `X_start_TE_features.py` |
| g | GO rank test on start-codon accumulation | `Y_start_TE_GO.py` |
| h | position classes of the P-sites in the 5′UTR | `V_initiation_decomposition.py` |
| i | 5′UTR: share of the increase against the random expectation | `V_initiation_decomposition.py` |
| j | footprint length at start codons against the CDS body | `X_start_TE_features.py` |
| k–n | read fate, footprint lengths, reading frame and the extended start metagene of the 1 h experiment | `ZF_ED_2025_QC.py` |

Panels d–j are drawn by `R_fig6_publication.py` from the tables of the scripts named above. The
Extended Data figure is assembled by `R_fig6_publication.py`, which imports `ZF_ED_2025_QC.draw()`
for k–n; running `ZF_ED_2025_QC.py` directly writes those four panels as a standalone figure.

### Position classes (`V_initiation_decomposition.py`)

Same transcripts and gene weighting as Fig. 6c, d. 5′UTR P-sites are assigned, first match wins, to
an upstream AUG (P-site −1..+1), a translated uORF, another ORF starting at an upstream AUG
(including overlapping uORFs and N-terminal extensions), or no AUG-initiated ORF. P-sites in codons
2–10 are assigned to downstream AUGs, in or out of frame, or by frame relative to the main AUG. The
classes add up to the region values of Fig. 6d, so each class's share of the change can be read off
directly. The random expectation places footprints uniformly within each transcript's region,
keeping its total density, so that every class receives its share of positions; panels e and i show
the observed share divided by that expectation, per batch-matched pair.

## Fig. 7 and Extended Data Fig. 7 — panel map

`ZI_silac_cross.py` carries the analysis and `ZL_fig7_silac.py` draws the figures, importing it, so
the panels and the tables cannot diverge. The proteomics input table is expected at the location
given in [`config/README.md`](../config/README.md).

| panel | content | definition |
|---|---|---|
| 7a | bulk synthesis | per sample, the median over proteins of heavy / (heavy + light) after the labelling window; bars mean ± SD of the replicates; Welch t-test |
| 7b | volcano of newly synthesised protein | fold changes and P values as provided by the proteomics analysis; the two Ribo-seq classes marked |
| 7c | cumulative distributions of those classes | Mann–Whitney against all other quantified proteins |
| 7d | the same as boxes | with the mRNAs tested for start-codon accumulation that did not accumulate as an internal control |
| ED 7a | light against heavy channel | the depletion-induced change in pre-existing and in newly made protein |
| ED 7b | GO of the proteins with reduced synthesis | hypergeometric test, Benjamini–Hochberg; background the GO-annotated quantified proteins |

### Outputs of `ZI_silac_cross.py` (`analysis/out_silac/`)

| file | content |
|---|---|
| `silac_stats.txt` | every value the analysis computes, in order |
| `overlap_summary.tsv`, `overlap_summary_median_centred.tsv`, `overlap_genes.xlsx` | overlap of each Ribo-seq class with the proteins of reduced synthesis, and the gene lists |
| `class_comparison.tsv` | the Ribo-seq classes side by side, raw and abundance-adjusted |
| `abundance_confound.tsv` | each class before and after adjusting for protein abundance, and within abundance quintiles |
| `bulk_synthesis_rate.tsv` | per replicate: median heavy/light, median fraction newly made, heavy share of the signal, rate constant |
| `start_accumulation_vs_protein.tsv`, `protein_output_by_group.tsv` | per-gene and per-class protein output |
| `GO_MS_down*.tsv` | GO enrichment of the proteins with reduced synthesis, for three definitions of that set |
| `named_proteins.tsv`, `ribosomal_proteins.tsv` | selected proteins; the cytosolic ribosomal proteins |

### Three points of data handling

* **Significance in the proteomics table is split across columns.** The P values of the highlighted
  proteins are in `down -LOG(P-value)` and `up -LOG(P-value)`, and the generic `-LOG(P-value)`
  column is empty for exactly those proteins, so the three columns are combined. The provided fold
  changes cannot be recomputed from the abundance columns and are used as given.
* **The light channel is the internal control for normalisation.** The change in the pre-existing
  (light) proteome is reported alongside the heavy channel, and the within-sample heavy/light ratio
  is computed, which needs no normalisation between samples. Median-centred ratios are written as a
  sensitivity check only; they remove any proteome-wide component of the effect.
* **Protein abundance affects the measured ratios.** Ratio compression makes the measured fold
  change depend on protein abundance, and the Ribo-seq classes are biased towards abundant proteins,
  so every class comparison is repeated with abundance as a covariate and within abundance quintiles
  (`abundance_confound.tsv`).

## Generated documents

| script | output |
|---|---|
| `ZM_figure_legends.py` | `figures/publication/Figure_legends.md` / `.docx`, copied to `docs/figure_legends.md` |
| `ZN_methods.py` | `figures/publication/Methods.md` / `.docx`, copied to `docs/methods.md` |
