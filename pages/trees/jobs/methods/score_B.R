# Published multi-copy trees against ours (PREREG T1-T3, U2).  Rscript score_B.R OUT/B
suppressMessages(library(ape)); setwd(commandArgs(TRUE)[1])
sp <- function(x) sub("_.*", "", x); pos <- function(x) as.numeric(sub("-.*", "", sub(".*_", "", x)))
rt <- function(t) { m <- grep("^MFA", t$tip.label, value = TRUE); if (length(m) > 1 && !is.monophyletic(unroot(t), m)) m <- m[1]; if (!length(m)) return(NULL); root(t, m, resolve.root = TRUE, edgelabel = TRUE) }
rd <- function(c) list(ML = read.tree(paste0(c, ".ml.treefile")), JC = read.tree(paste0(c, ".jc.treefile")), MP = read.tree(paste0(c, ".mp.contree")), NJ = read.tree(paste0(c, ".nj.nwk")))
cat("== T1 TBC1D3\n"); tr <- lapply(rd(189), rt)
for (m in names(tr)) { t <- tr[[m]]; L <- t$tip.label; p <- pos(L); h <- sp(L) == "CHM13"; clu <- h & p > 37.0e6 & p < 39.2e6
  G <- list(human_clusters = L[clu], human_all = L[h], Pan = L[sp(L) %in% c("PTR", "PPA")], gorilla = L[sp(L) == "GGO"], orangutan = L[sp(L) %in% c("PPY", "PAB")], siamang = L[sp(L) == "SSY"])
  for (g in names(G)) { n <- getMRCA(t, G[[g]]); inside <- extract.clade(t, n)$tip.label
    lab <- t$node.label[n - Ntip(t)]; cat(m, g, length(G[[g]]), "copies, one clade:", setequal(inside, G[[g]]), " support", lab, " foreign inside:", paste(names(table(sp(setdiff(inside, G[[g]])))), table(sp(setdiff(inside, G[[g]]))), collapse = " "), "\n")
    big <- max(sapply(Ntip(t) + seq_len(Nnode(t)), function(k) { x <- extract.clade(t, k)$tip.label; if (all(x %in% G[[g]])) length(x) else 0 })); cat("      largest pure clade", big, "\n") } }
# strict clock: time = calib * median tip distance below the node / median tip distance below the MFA split
date <- function(t, tips, calib = 25) { d <- node.depth.edgelength(t); ing <- t$tip.label[sp(t$tip.label) != "MFA"]; h <- function(x) { n <- getMRCA(t, x); k <- match(extract.clade(t, n)$tip.label, t$tip.label); median(d[k]) - d[n] }
  m <- t$tip.label[sp(t$tip.label) == "MFA"]; a <- match(m, t$tip.label); i <- match(ing, t$tip.label); D <- cophenetic(t); calib * 2 * h(tips) / median(D[i, a]) }
t <- tr$ML; L <- t$tip.label; p <- pos(L); clu <- L[sp(L) == "CHM13" & p > 37.0e6 & p < 39.2e6]
cat("== T2 human cluster copies, MFA = 25 My:", date(t, clu), "My (paper 2.0-2.6)\n")
cat("== T3 SRGAP2\n"); z <- lapply(rd(83), rt); nm <- function(L) { q <- pos(L); ifelse(sp(L) != "CHM13", sp(L), ifelse(q < 1.3e8, "C", ifelse(q < 1.435e8, "D", ifelse(q < 1.5e8, "B", "A")))) }
for (m in names(z)) { y <- z[[m]]; y$tip.label <- nm(y$tip.label); cat(m, write.tree(y, digits = 3), "\n")
  for (g in list(c("B", "D"), c("B", "C", "D"), c("A", "B", "C", "D"))) cat("   ", g, is.monophyletic(y, g), "\n") }
y <- z$ML; y0 <- y; o <- nm(y$tip.label); w <- function(g) y$tip.label[o %in% g]
for (g in list(c("A", "B", "C", "D"), c("B", "C", "D"), c("B", "D"), c("A", "B", "C", "D", "PTR", "PPA"))) cat("date", g, round(date(y, w(g)), 2), "My\n")
cat("== U2 families\n"); cat("family tips species sites informative PHI_p MLboot_median share_MPinML share_NJinML share_JCinML share_boot95\n")
ren <- c("83"="SRGAP2","175"="SPDYE","32"="GOLGA8","159"="NPIP","189"="TBC1D3","245"="LRRC37A","443"="NBPF","382"="GSTT4","37"="METTL2","481"="PLAC9","305"="OBP2","298"="RBM8","377"="ZNF587B/814","551"="ZNF761/765","27"="CCDC144","322"="TRIM48/49D","326"="CCT6","31"="GRAP","318"="GBA")
for (c in sub(".ml.treefile", "", list.files(pattern = "ml.treefile"))) { if (!file.exists(paste0(c, ".mp.contree")) || !file.exists(paste0(c, ".nj.nwk"))) next; T <- rd(c); u <- lapply(T, unroot); k <- function(x) { b <- bitsplits(x); apply(b$matsplit, 2, paste, collapse = "") }
  keep <- Reduce(intersect, lapply(u, function(x) x$tip.label)); u <- lapply(u, function(x) { x <- keep.tip(x, keep); x$node.label <- NULL; x })
  ps <- lapply(u, function(x) { pp <- prop.part(x); lb <- attr(pp, "labels"); unique(sapply(pp, function(i) { s <- sort(lb[i]); if (!(keep[1] %in% s)) s else sort(setdiff(keep, s)) } |> paste(collapse = "|"))) }); ps <- lapply(ps, function(s) s[s != ""])
  sh <- function(a) mean(ps$ML %in% ps[[a]]); q <- readLines(paste0(c, ".ml.iqtree")); inf <- sub(".*: ", "", grep("parsimony informative", q, value = TRUE)); sites <- sub(".*with ([0-9]+) nuc.*", "\\1", grep("^Input data", q, value = TRUE))
  ph <- grep("PHI \\(Normal\\)", readLines(paste0(c, ".phi")), value = TRUE); bt <- as.numeric(sub(".*/", "", T$ML$node.label)); bt <- bt[!is.na(bt)]
  cat(ren[c], Ntip(T$ML), length(unique(sp(T$ML$tip.label))), sites, inf, sub(".*: *", "", ph), median(bt), round(sh("MP"), 2), round(sh("NJ"), 2), round(sh("JC"), 2), round(mean(bt >= 95), 2), grep("Best-fit model", q, value = TRUE) |> sub(pattern = ".*: ", replacement = ""), "\n") }
