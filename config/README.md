# Data layout expected under `$TG_ROOT`

```
$TG_ROOT/
  Annotation Toxoplasma.csv            ToxoDB-68 annotation (Transcript_ID, SO, cds_start, cds_end, ...)
  Tgondii_transcripts_clean.fa         ToxoDB-68 ME49 transcriptome
  toxo_uorfs.tsv                       predicted uORFs (Transcript_ID, uorf_type, uorf_start_nt, uorf_end_nt, ...)
  external_GO/
    go-basic.obo                       Gene Ontology (basic), for ancestor propagation
    uniprot_ME49_go.tsv.gz             UniProt GO annotation for T. gondii ME49
  Analysis/Xtails_unified/             RNA-seq + Ribo-seq counts and xtail results of the 1 h experiment
    cds_raw_counts.tsv, cds_xtail_results.txt, full_transcript_xtail_results.txt, README.md
  Results_Figures_and_Tables/
    Mass-Spec correlation analysis/Proteins_used_for_volcano_plot_FW.xlsx   pSILAC/TMT protein table (input of ZI)
  AVITI_2026-11_Riboseq/
    server/samples.tsv                 = config/samples_2026_AVITI.tsv
    server_2025/samples.tsv            = config/samples_2025_riboseq.tsv
    results/                           2 h experiment, pipeline outputs copied from the cluster
      psites/<sample>.psites.tsv.gz    05b
      start_codon/                     06 (matrix_mstart.tsv, matrix_body.tsv, deseq2_*.tsv)
      counts/read_stats_per_step.tsv   04
      counts/cds_raw_counts.tsv        04
      length_dists/<sample>.lengths.tsv 08
    results_2025/                      1 h experiment, same layout (psites/, counts/, length_dists/)
    analysis/out_TE/secretory_annotation_tested_genes.tsv
                                       per-transcript signal-peptide, transmembrane and apical/secretory
                                       flags from the ToxoDB annotation; input of X_start_TE_features.py
    analysis/out_artefacts/, out_uorf/, out_features/, out_initiation/, out_TE_new/, out_silac/
                                       written by the analysis scripts
    figures/publication/               written by R_fig6_publication.py and ZL_fig7_silac.py
```

Sample sheets in this folder:

| file | dataset |
|---|---|
| `samples_2026_AVITI.tsv` | libraries of the 2 h experiment (cycloheximide, and harringtonine + cycloheximide) |
| `samples_2025_riboseq.tsv` | libraries of the 1 h experiment, with their FASTQ names |
| `samples_rnaseq_DDX60.csv` | the RNA-seq libraries matched to the 1 h experiment |

Raw sequencing data are deposited separately; the accession is given in the Methods.
