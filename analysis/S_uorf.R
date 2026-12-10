# Paired interaction DESeq2 of region A against region B, per transcript:
#   counts ~ batch + condition + region + condition:region ; size factors from the CDS body, shared by both regions
#   -> log2FC = change of the A/B ratio in IAA vs EtOH.  Filter: mean A >= 3 and mean B >= 10 counts.
suppressMessages(library(DESeq2))
O <- commandArgs(TRUE)[1]
cd0 <- read.delim(file.path(O, "coldata.tsv"), stringsAsFactors = FALSE)
rd <- function(k) as.matrix(read.delim(file.path(O, paste0("counts_", k, ".tsv")), row.names = 1, check.names = FALSE))[, cd0$sample]
body <- rd("body")
sf <- estimateSizeFactorsForMatrix(body[rowMeans(body) >= 10, ])
for (cmp in list(c("uaug", "body"), c("uorf", "body"), c("uorfbody", "body"), c("uaug", "maug"), c("maug", "body"), c("uaug", "uorf"))) {
  a <- rd(cmp[1]); b <- rd(cmp[2])
  keep <- rowMeans(a) >= 3 & rowMeans(b) >= (if (cmp[2] == "maug") 3 else 10)
  cts <- cbind(a[keep, , drop = FALSE], b[keep, , drop = FALSE])
  colnames(cts) <- c(paste0(cd0$sample, "|a"), paste0(cd0$sample, "|b"))
  cd <- data.frame(batch = factor(rep(cd0$batch, 2)), condition = factor(rep(cd0$treatment, 2), levels = c("ETOH", "IAA")),
                   region = factor(rep(c("a", "b"), each = nrow(cd0)), levels = c("b", "a")))
  dds <- DESeqDataSetFromMatrix(cts, cd, ~ batch + condition + region + condition:region)
  sizeFactors(dds) <- rep(sf, 2)
  dds <- DESeq(dds, quiet = TRUE, fitType = if (sum(keep) < 50) "mean" else "parametric")
  r <- results(dds, name = "conditionIAA.regiona", independentFiltering = FALSE)
  out <- data.frame(Transcript_ID = rownames(r), mean_a = rowMeans(a[keep, , drop = FALSE]), mean_b = rowMeans(b[keep, , drop = FALSE]),
                    log2FC = r$log2FoldChange, lfcSE = r$lfcSE, pvalue = r$pvalue, padj = r$padj)
  write.table(out, file.path(O, paste0("deseq2_", cmp[1], "_vs_", cmp[2], ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("%s vs %s: tested %d, median lfc %+.3f\n", cmp[1], cmp[2], sum(keep), median(r$log2FoldChange, na.rm = TRUE)))
}
