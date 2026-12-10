#!/usr/bin/env Rscript
# Per-transcript change in start-codon occupancy, IAA vs EtOH, paired by batch.
# Like a deltaTE / riborex interaction model, with "region" in place of RNA/Ribo:
#   counts ~ batch + condition + region + condition:region
#   (1) mstart_vs_body : ribosomes at the annotated AUG relative to elongating CDS-body ribosomes
#   (2) ustart_vs_mstart: P-sites at upstream-uORF AUGs relative to the annotated AUG
# Run separately for Hari-CHX (main readout) and CHX libraries.
# Size factors are per LIBRARY (median-of-ratios on CDS-body counts) and shared by both
# region columns of that library, so a global shift in start occupancy is NOT normalised
# away: log2FC is the absolute change in the region ratio. "log2FC_rel" = log2FC minus the
# median over tested transcripts (gene-specific change beyond the global effect).
suppressMessages({library(DESeq2)})
args <- commandArgs(TRUE); d <- args[1]                    # results/start_codon
sheet <- read.delim(args[2], stringsAsFactors = FALSE)
rd <- function(k) { m <- read.delim(file.path(d, paste0("matrix_", k, ".tsv")), check.names = FALSE)
                    rownames(m) <- m$Transcript_ID; m }
M <- list(mstart = rd("mstart"), body = rd("body"), ustart = rd("ustart"))
gene <- setNames(M$body$Gene, M$body$Transcript_ID)

run <- function(drug, num, den, min_num, min_den) {
  sh <- sheet[sheet$drug == drug, ]
  s <- sh$sample
  a <- as.matrix(M[[num]][, s]); b <- as.matrix(M[[den]][, s])
  keep <- rowMeans(a) >= min_num & rowMeans(b) >= min_den
  a <- a[keep, ]; b <- b[keep, ]
  cts <- cbind(a, b); colnames(cts) <- c(paste0(s, "|", num), paste0(s, "|", den))
  cd <- data.frame(batch = factor(rep(sh$batch, 2)),
                   condition = factor(rep(sh$treatment, 2), levels = c("ETOH", "IAA")),
                   region = factor(rep(c(num, den), each = length(s)), levels = c(den, num)))
  sf_lib <- estimateSizeFactorsForMatrix(as.matrix(M$body[, s])[rowMeans(as.matrix(M$body[, s])) >= 10, ])
  dds <- DESeqDataSetFromMatrix(cts, cd, ~ batch + condition + region + condition:region)
  sizeFactors(dds) <- rep(sf_lib, 2)
  dds <- DESeq(dds, quiet = TRUE)
  rn <- resultsNames(dds); term <- rn[grepl("conditionIAA.region", rn)]
  r <- as.data.frame(results(dds, name = term))
  r$log2FC_rel <- r$log2FoldChange - median(r$log2FoldChange, na.rm = TRUE)
  ratio <- function(cond) rowMeans(sweep(a[, sh$treatment == cond, drop = FALSE], 2, sf_lib[sh$treatment == cond], "/") + 0.5) /
                          rowMeans(sweep(b[, sh$treatment == cond, drop = FALSE], 2, sf_lib[sh$treatment == cond], "/") + 0.5)
  out <- data.frame(Transcript_ID = rownames(r), Gene = gene[rownames(r)],
                    mean_num = rowMeans(a), mean_den = rowMeans(b),
                    ratio_ETOH = ratio("ETOH"), ratio_IAA = ratio("IAA"),
                    log2FC = r$log2FoldChange, lfcSE = r$lfcSE, log2FC_rel = r$log2FC_rel,
                    pvalue = r$pvalue, padj = r$padj)
  out <- out[order(out$pvalue), ]
  f <- file.path(d, sprintf("deseq2_%s_vs_%s_%s.tsv", num, den, drug))
  write.table(out, f, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("%-9s %-6s vs %-6s tested=%5d  median log2FC=%+.2f  padj<0.05: up=%d down=%d -> %s\n",
              drug, num, den, nrow(out), median(out$log2FC, na.rm = TRUE),
              sum(out$padj < 0.05 & out$log2FC > 0, na.rm = TRUE),
              sum(out$padj < 0.05 & out$log2FC < 0, na.rm = TRUE), basename(f)))
}
for (drug in c("Hari-CHX", "CHX")) {
  run(drug, "mstart", "body", 5, 10)
  run(drug, "ustart", "mstart", 2, 5)
}
