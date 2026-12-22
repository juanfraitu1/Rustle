# The two figures of the page: Rscript plot.R TABLES   -> TABLES/fig/apes.svg, panel.all.svg, panel.auto.svg (panel.auto.svg is on the page)
suppressMessages(library(ape)); setwd(commandArgs(TRUE)[1]); dir.create("fig", showWarnings = FALSE)
nm <- c(HSA="human", PTR="chimpanzee", PPA="bonobo", GGO="gorilla", PPY="Bornean orangutan", PAB="Sumatran orangutan", SSY="siamang", MFA="macaque")
tr <- ladderize(root(read.tree("apes.scf.cf.tree"), "MFA", resolve.root = TRUE)); scf <- sub(".*/", "", tr$node.label); tr$tip.label <- nm[tr$tip.label]
svg("fig/apes.svg", width = 7.5, height = 4); par(mar = c(3, 0.5, 0.5, 0.5))
plot(tr, cex = 1, edge.width = 2, label.offset = 0.0005); nodelabels(ifelse(scf %in% c("", "Root"), NA, scf), frame = "none", adj = c(1.15, -0.5), cex = 0.8, col = "#555555")
axisPhylo(backward = FALSE, cex.axis = 0.8); mtext("substitutions per base", 1, line = 2, cex = 0.8); dev.off()
pop <- read.table("pop.txt", header = TRUE); sp <- setNames(pop$Superpopulation, pop$SampleID)
col <- c(AFR = "#E69F00", AMR = "#CC79A7", EAS = "#009E73", EUR = "#0072B2", SAS = "#D55E00", none = "#999999")
for (set in c("all", "auto")) {
  tr <- drop.tip(read.tree(paste0(set, "/panel.nj.nwk")), c("PTR", "HSA"))
  lab <- sp[sub("_h[12]$", "", tr$tip.label)]; lab[is.na(lab)] <- "none"
  ec <- rep("#bbbbbb", nrow(tr$edge)); tipedge <- match(seq_along(tr$tip.label), tr$edge[, 2]); ec[tipedge] <- col[lab]
  svg(paste0("fig/panel.", set, ".svg"), width = 7.5, height = 6.5); par(mar = rep(0.5, 4))
  plot(unroot(tr), type = "unrooted", show.tip.label = FALSE, edge.color = ec, edge.width = 1.2, no.margin = TRUE)
  tiplabels(pch = 16, col = col[lab], cex = 0.6)
  legend("topleft", legend = paste0(names(col)[1:5], " (", table(factor(lab, names(col)))[1:5], ")"), col = col[1:5], pch = 16, bty = "n", cex = 0.95); dev.off()
}
