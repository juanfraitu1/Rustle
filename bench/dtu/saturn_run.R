#!/usr/bin/env Rscript
# satuRn itself on the table of `usage_test.py prep` (docs/PREREG_differential_usage_2026-12-10.md, row 2308).
#   saturn_run.R TABLE.tsv OUT.tsv A1,A2 B1,B2     contrast = group B against group A
suppressMessages({library(satuRn); library(SummarizedExperiment)})
a <- commandArgs(trailingOnly = TRUE)
A <- strsplit(a[3], ",")[[1]]; B <- strsplit(a[4], ",")[[1]]
d <- read.delim(a[1], check.names = FALSE, stringsAsFactors = FALSE)
m <- as.matrix(d[, c(A, B)]); rownames(m) <- d$transcript_id
se <- SummarizedExperiment(assays = list(counts = m),
  colData = data.frame(group = factor(rep(c("A", "B"), c(length(A), length(B)))), row.names = c(A, B)),
  rowData = data.frame(isoform_id = d$transcript_id, gene_id = d$gene_id, row.names = d$transcript_id))
se <- fitDTU(se, formula = ~ 0 + group, parallel = FALSE, verbose = FALSE)
L <- matrix(c(-1, 1), ncol = 1, dimnames = list(c("groupA", "groupB"), "BvA"))
pdf(NULL)
se <- testDTU(se, contrasts = L, diagplot1 = FALSE, diagplot2 = FALSE, sort = FALSE)
r <- rowData(se)[["fitDTUResult_BvA"]]
tot <- satuRn:::getTotalCount(m, data.frame(isoform_id = d$transcript_id, gene_id = d$gene_id))
u <- m / tot
r$usage_diff <- rowMeans(u[, B, drop = FALSE]) - rowMeans(u[, A, drop = FALSE])
write.table(cbind(transcript_id = d$transcript_id, gene_id = d$gene_id, r), a[2], sep = "\t", quote = FALSE, row.names = FALSE)
