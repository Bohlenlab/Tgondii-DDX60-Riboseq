#!/usr/bin/env Rscript
# Ribosome footprints only: DESeq2 on CDS counts, +IAA vs -IAA, run separately for the two experiments.
# No RNA-seq is involved, so the two runs are statistically independent of each other.
#   1 h run: cycloheximide added at lysis only, 4 batch-matched pairs
#   2 h run: cycloheximide present during harvest and lysis, 3 batch-matched pairs
# Design ~ batch + treatment (batch = biological replicate pair).
suppressMessages(library(DESeq2))
P <- file.path(Sys.getenv("TG_ROOT"), "AVITI_2026-11_Riboseq")
O <- file.path(P, "analysis", "out_TE_new"); dir.create(O, showWarnings = FALSE, recursive = TRUE)
art <- read.delim(file.path(P, "analysis/out_artefacts/artefact_transcripts.tsv"))$Transcript_ID

run <- function(label, file, ctrl, treat, batches) {
  M <- read.delim(file, check.names = FALSE, row.names = 1)
  M <- M[, c(ctrl, treat), drop = FALSE]
  M <- M[!(rownames(M) %in% art), ]
  M <- round(as.matrix(M)); mode(M) <- "integer"
  M <- M[rowSums(M) > 0, ]
  cd <- data.frame(treatment = factor(rep(c("ctrl", "IAA"), each = length(ctrl)), levels = c("ctrl", "IAA")),
                   batch = factor(c(batches, batches)))
  rownames(cd) <- colnames(M)
  keep <- rowMeans(M[, cd$treatment == "ctrl"]) >= 10 | rowMeans(M[, cd$treatment == "IAA"]) >= 10
  d <- DESeqDataSetFromMatrix(M[keep, ], cd, ~ batch + treatment)
  d <- DESeq(d, quiet = TRUE)
  r <- as.data.frame(results(d, contrast = c("treatment", "IAA", "ctrl")))
  r$Transcript_ID <- rownames(r)
  cat(sprintf("%s: tested %d, padj<0.05 %d (down %d / up %d)\n", label, nrow(r), sum(r$padj < .05, na.rm = TRUE),
              sum(r$padj < .05 & r$log2FoldChange < 0, na.rm = TRUE),
              sum(r$padj < .05 & r$log2FoldChange > 0, na.rm = TRUE)))
  write.table(r, file.path(O, paste0("rpf_deseq2_", label, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
}

b26 <- c("8-14", "8-17", "8-21")
run("2026_2h", file.path(P, "results/counts/cds_raw_counts.tsv"),
    paste0("ETOH-CHX_", b26), paste0("IAA-CHX_", b26), b26)
b25 <- c("20250702", "20250725", "20250731", "20250801")
run("2025_1h", file.path(P, "results_2025/counts/cds_raw_counts.tsv"),
    paste0("ETOH-CHX_", b25), paste0("IAA-CHX_", b25), b25)
