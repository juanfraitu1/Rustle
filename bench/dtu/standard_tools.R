#!/usr/bin/env Rscript
# The standard packages on Rustle's count table, to show it is what they take (docs/DIFFERENTIAL_USAGE.md).
#   standard_tools.R TOOL TABLE.tsv OUT.tsv A1,A2 B1,B2 [GTF]      contrast = group B against group A
# TABLE = transcript_id, gene_id, one column per library (tools/diff_usage.py `*.table.tsv`, or `usage_test.py prep`;
# the junction table has the same shape). TOOL = saturn | drimseq | dexseq | edger | isoformswitch (this one needs
# the GTF of the run and reads PREFIX.counts.tsv just as well: it filters itself).
# OUT = transcript_id, gene_id, pval, FDR, usage_diff (+ the package's own columns for satuRn), in the table's order;
# `usage_test.py calls OUT --fdr-col FDR` counts the calls. Counts are fractional (EM): rounded where a package wants integers.
a <- commandArgs(trailingOnly = TRUE)
tool <- a[1]; A <- strsplit(a[4], ",")[[1]]; B <- strsplit(a[5], ",")[[1]]
d <- read.delim(a[2], check.names = FALSE, stringsAsFactors = FALSE)
m <- as.matrix(d[, c(A, B)]); rownames(m) <- d$transcript_id
group <- factor(rep(c("A", "B"), c(length(A), length(B))))
u <- m / rowsum(m, d$gene_id)[d$gene_id, ]
out <- data.frame(transcript_id = d$transcript_id, gene_id = d$gene_id, pval = NA_real_, FDR = NA_real_,
                  usage_diff = rowMeans(u[, B, drop = FALSE], na.rm = TRUE) - rowMeans(u[, A, drop = FALSE], na.rm = TRUE))
put <- function(id, p, q) { i <- match(id, out$transcript_id); out$pval[i] <<- p; out$FDR[i] <<- q }
if (tool == "saturn") {
  suppressMessages({library(satuRn); library(SummarizedExperiment)})
  se <- SummarizedExperiment(assays = list(counts = m), colData = data.frame(group = group, row.names = c(A, B)),
    rowData = data.frame(isoform_id = d$transcript_id, gene_id = d$gene_id, row.names = d$transcript_id))
  se <- fitDTU(se, formula = ~ 0 + group, parallel = FALSE, verbose = FALSE)
  pdf(NULL)
  se <- testDTU(se, contrasts = matrix(c(-1, 1), ncol = 1, dimnames = list(c("groupA", "groupB"), "BvA")),
                diagplot1 = FALSE, diagplot2 = FALSE, sort = FALSE)
  r <- as.data.frame(rowData(se)[["fitDTUResult_BvA"]])
  out$pval <- r$pval; out$FDR <- if (all(is.na(r$empirical_FDR))) r$regular_FDR else r$empirical_FDR   # under 500 tests satuRn has no empirical FDR
  out <- cbind(out, r[, c("regular_FDR", "empirical_pval", "empirical_FDR")])
} else if (tool == "drimseq") {
  suppressMessages(library(DRIMSeq))
  x <- dmDSdata(counts = data.frame(gene_id = d$gene_id, feature_id = d$transcript_id, m, check.names = FALSE),
                samples = data.frame(sample_id = c(A, B), group = group))
  design <- model.matrix(~ group, data = DRIMSeq::samples(x))
  set.seed(1)
  x <- dmTest(dmFit(dmPrecision(x, design = design), design = design), coef = "groupB")
  r <- results(x, level = "feature"); put(r$feature_id, r$pvalue, r$adj_pvalue)
} else if (tool == "dexseq") {
  suppressMessages(library(DEXSeq))
  x <- DEXSeqDataSet(round(m), data.frame(condition = group, row.names = c(A, B)), design = ~ sample + exon + condition:exon,
                     featureID = d$transcript_id, groupID = d$gene_id)
  r <- DEXSeqResults(testForDEU(estimateDispersions(estimateSizeFactors(x), quiet = TRUE)), independentFiltering = FALSE)
  put(r$featureID, r$pvalue, r$padj)
} else if (tool == "edger") {
  suppressMessages(library(edgeR))
  design <- model.matrix(~ group)
  y <- normLibSizes(DGEList(m, genes = data.frame(gene_id = d$gene_id, transcript_id = d$transcript_id)))
  r <- topSpliceDGE(diffSpliceDGE(glmQLFit(estimateDisp(y, design), design), coef = 2, geneid = "gene_id", exonid = "transcript_id", verbose = FALSE),
                    test = "exon", n = Inf)
  put(r$transcript_id, r$P.Value, r$FDR)
} else if (tool == "isoformswitch") {
  suppressMessages(library(IsoformSwitchAnalyzeR))
  x <- importRdata(isoformCountMatrix = data.frame(isoform_id = d$transcript_id, m, check.names = FALSE),
                   designMatrix = data.frame(sampleID = c(A, B), condition = as.character(group)),
                   isoformExonAnnoation = a[6], showProgress = FALSE, quiet = TRUE)
  x <- isoformSwitchTestSatuRn(preFilter(x, quiet = TRUE), reduceToSwitchingGenes = FALSE, quiet = TRUE)
  r <- x$isoformFeatures
  out <- data.frame(transcript_id = r$isoform_id, gene_id = r$gene_id, pval = NA_real_, FDR = r$isoform_switch_q_value, usage_diff = r$dIF)
} else stop("TOOL is saturn, drimseq, dexseq, edger or isoformswitch")
write.table(out, a[3], sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("%s: %d rows, %d with a p-value or FDR, FDR <= 0.05: %d\n", tool, nrow(out), sum(!is.na(out$FDR)), sum(out$FDR <= 0.05, na.rm = TRUE)))
