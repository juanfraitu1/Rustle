# row 2563 scoring, on the tables of the current folder: Rscript score.R apes | panel [POP.txt]   (panel also writes panel.nj.nwk)
suppressMessages(library(ape)); what <- commandArgs(TRUE)[1]
if (what == "apes") {
  tr <- read.tree("apes.contree"); want <- read.tree(text = "((((HSA,(PTR,PPA)),GGO),(PPY,PAB)),SSY,MFA);")
  sup <- suppressWarnings(as.numeric(tr$node.label)); sup <- sup[!is.na(sup)]
  cat("A1 topology equal:", dist.topo(unroot(tr), unroot(want)) == 0, " bootstrap min:", min(sup), "\n")
  d <- read.table("apes.dist.tsv", header = TRUE); g <- function(a, b) d$distance[(d$a == a & d$b == b) | (d$a == b & d$b == a)]
  cat(sprintf("A2 d(HSA,PTR) %.5f d(HSA,GGO) %.5f d(HSA,PPY) %.5f d(HSA,SSY) %.5f d(HSA,MFA) %.5f; ratios %.3f (0.65-0.85) %.3f (0.40-0.58)\n",
      g("HSA","PTR"), g("HSA","GGO"), g("HSA","PPY"), g("HSA","SSY"), g("HSA","MFA"), g("HSA","PTR") / g("HSA","GGO"), g("HSA","GGO") / g("HSA","PPY")))
  p <- unlist(read.table("apes.patterns.tsv", header = TRUE))
  cat(sprintf("A3 sites HSA+PTR %d HSA+GGO %d PTR+GGO %d; share %.3f (>= 0.50), discordant agree %.3f (>= 0.85)\n", p[1], p[2], p[3], p[1] / sum(p), min(p[2:3]) / max(p[2:3])))
} else {
  d <- as.matrix(read.table("panel.dist.tsv", header = TRUE, row.names = 1, sep = "\t", check.names = FALSE))
  pop <- read.table(if (is.na(commandArgs(TRUE)[2])) "pop.txt" else commandArgs(TRUE)[2], header = TRUE); sp <- setNames(pop$Superpopulation, pop$SampleID)
  tips <- rownames(d); person <- sub("_h[12]$", "", tips); lab <- unname(sp[person]); hap <- !is.na(lab)
  cat("sequences", length(tips), "labelled haplotypes", sum(hap), "\n"); print(table(lab[hap]))
  nn <- sapply(which(hap), function(i) { o <- which(hap & person != person[i]); lab[o[which.min(d[i, o])]] == lab[i] })
  cat(sprintf("B1 nearest other person same superpopulation %d / %d = %.3f (>= 0.70)\n", sum(nn), length(nn), mean(nn)))
  print(round(tapply(nn, lab[hap], mean), 3))
  afr <- which(hap & lab == "AFR"); non <- which(hap & lab %in% c("EUR", "EAS", "SAS"))
  m <- function(ix) { x <- d[ix, ix]; mean(x[upper.tri(x)]) }
  cat(sprintf("B2 mean distance AFR %.6f, EUR+EAS+SAS %.6f, ratio %.3f (>= 1.15); to chimpanzee %.5f\n", m(afr), m(non), m(afr) / m(non), mean(d[hap, "PTR"])))
  tr <- root(nj(as.dist(d)), "PTR", resolve.root = TRUE); write.tree(tr, "panel.nj.nwk")
  pp <- prop.part(tr); lb <- attr(pp, "labels"); best <- NULL
  for (cl in pp) { n <- sum(lb[cl] %in% tips[non]); if (n >= 0.95 * length(non) && (is.null(best) || length(cl) < length(best))) best <- cl }
  cat(sprintf("B3 smallest clade with >= 95 %% of EUR+EAS+SAS: %d tips, holds %d / %d AFR = %.3f (<= 0.20)\n", length(best), sum(lb[best] %in% tips[afr]), length(afr), sum(lb[best] %in% tips[afr]) / length(afr)))
}
