# Per-transcript start-codon occupancy relative to the CDS body, tested with the DESeq2 interaction
# model:
#   counts ~ batch + condition + region + condition:region
# Size factors are estimated on the CDS-body counts (median of ratios) and shared by both regions of
# a library, so that a global shift in start-codon occupancy is not normalised away.
# Inclusion: at least 3 start-codon P-sites summed over the libraries and a mean CDS-body count of at
# least 10; the same filter is applied to main-ORF start codons (all mRNAs) and to translated-uORF
# start codons (summed per mRNA).
# ratio_<condition> = mean(start / sf + 0.5) / mean(body / sf + 0.5)
suppressMessages(library(DESeq2))
P <- file.path(Sys.getenv("TG_ROOT"), "AVITI_2026-11_Riboseq")   # see config/README
O <- file.path(P, "analysis/out_uorf")
sheet <- read.delim(file.path(P, "server/samples.tsv"), stringsAsFactors = FALSE)
sheet <- sheet[sheet$drug == "CHX", ]
art <- read.delim(file.path(P, "analysis/out_artefacts/artefact_transcripts.tsv"))$Transcript_ID
rdm <- function(f) { m <- read.delim(f, check.names = FALSE, row.names = 1); m <- m[!rownames(m) %in% art, ]; as.matrix(m[, sheet$sample]) }
mstart <- rdm(file.path(P, "results/start_codon/matrix_mstart.tsv"))
body_all <- rdm(file.path(P, "results/start_codon/matrix_body.tsv"))
sf <- estimateSizeFactorsForMatrix(body_all[rowMeans(body_all) >= 10, ])
run <- function(a, b, tag) {
  keep <- rowSums(a) >= 3 & rowMeans(b) >= 10
  a <- a[keep, ]; b <- b[keep, ]
  cts <- cbind(a, b); colnames(cts) <- c(paste0(sheet$sample, "|s"), paste0(sheet$sample, "|b"))
  cd <- data.frame(batch = factor(rep(sheet$batch, 2)), condition = factor(rep(sheet$treatment, 2), levels = c("ETOH", "IAA")),
                   region = factor(rep(c("s", "b"), each = nrow(sheet)), levels = c("b", "s")))
  dds <- DESeqDataSetFromMatrix(cts, cd, ~ batch + condition + region + condition:region)
  sizeFactors(dds) <- rep(sf, 2)
  dds <- DESeq(dds, quiet = TRUE)
  r <- results(dds, name = "conditionIAA.regions", independentFiltering = FALSE)
  ratio <- function(cond) { j <- sheet$treatment == cond
    rowMeans(sweep(a[, j, drop = FALSE], 2, sf[j], "/") + .5) / rowMeans(sweep(b[, j, drop = FALSE], 2, sf[j], "/") + .5) }
  out <- data.frame(Transcript_ID = rownames(r), mean_start = rowMeans(a), mean_body = rowMeans(b),
                    ratio_ETOH = ratio("ETOH"), ratio_IAA = ratio("IAA"), log2FC = r$log2FoldChange, lfcSE = r$lfcSE,
                    pvalue = r$pvalue, padj = r$padj)
  write.table(out, file.path(O, paste0("per_transcript_start_vs_body_", tag, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("%s: n = %d, median lfc %.3f (%.2f-fold), %.1f%% > 0\n", tag, nrow(out), median(out$log2FC, na.rm = TRUE),
              2^median(out$log2FC, na.rm = TRUE), 100 * mean(out$log2FC > 0, na.rm = TRUE)))
}
run(mstart, body_all, "mORF")
ua <- as.matrix(read.delim(file.path(O, "counts_uaug.tsv"), row.names = 1, check.names = FALSE)[, sheet$sample])
ub <- as.matrix(read.delim(file.path(O, "counts_body.tsv"), row.names = 1, check.names = FALSE)[, sheet$sample])
run(ua, ub, "uORF")
