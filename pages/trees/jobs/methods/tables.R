# From the runs to the small tables the page reads.  Rscript tables.R OUT PAGE_TABLES
suppressMessages(library(ape)); a <- commandArgs(TRUE); O <- a[1]; P <- a[2]; sp <- function(x) sub("_.*", "", x)
f <- c(ML = "ml.treefile", JC = "jc.treefile", MP = "mp.contree", NJ = "nj.nwk")
for (fam in c(tbc1d3 = "189", srgap2 = "83")) for (m in names(f)) { t <- read.tree(file.path(O, "B", paste0(fam, ".", f[m]))); g <- t$tip.label[sp(t$tip.label) == "MFA"]
  if (length(g) > 1 && !is.monophyletic(unroot(t), g)) g <- sort(g)[1]; t <- ladderize(root(t, g, resolve.root = TRUE, edgelabel = TRUE)); write.tree(t, file.path(P, paste0(ifelse(fam == "189", "tbc1d3", "srgap2"), ".", m, ".nwk")), digits = 5) }
invisible(file.copy(file.path(O, "B/189.place.tsv"), file.path(P, "tbc1d3.place.tsv"), overwrite = TRUE))
yn <- function(x) ifelse(x, "yes", "no"); W <- function(d, n) write.table(d, file.path(P, n), sep = "\t", quote = FALSE, row.names = FALSE)
B <- file.path(O, "B"); rd <- function(c, m) { t <- read.tree(file.path(B, paste0(c, ".", f[m]))); g <- sort(t$tip.label[sp(t$tip.label) == "MFA"]); if (length(g) > 1 && !is.monophyletic(unroot(t), g)) g <- g[1]; root(t, g, resolve.root = TRUE, edgelabel = TRUE) }
pl <- read.delim(file.path(B, "189.place.tsv"), header = FALSE); at <- pl$V1[pl$V3 == "cluster"]; m1 <- pl$V1[pl$V2 == "MFA"][1]
G <- list(human = "CHM13", `chimpanzee and bonobo` = c("PTR", "PPA"), gorilla = "GGO", orangutans = c("PPY", "PAB"), siamang = "SSY")
L <- sapply(names(f), function(m) { t <- root(read.tree(file.path(B, paste0("189.", f[m]))), m1, resolve.root = TRUE); k <- keep.tip(t, union(at, m1)); sapply(G, function(g) yn(is.monophyletic(k, k$tip.label[sp(k$tip.label) %in% g]))) })
W(data.frame(lineage = names(G), copies = sapply(G, function(g) sum(sp(at) %in% g)), L), "tbc1d3.lineages.tsv")
height <- function(t, x) { d <- node.depth.edgelength(t); n <- getMRCA(t, x); e <- intersect(extract.clade(t, n)$tip.label, x); median(d[match(e, t$tip.label)]) - d[n] }
mfa <- function(t) { D <- cophenetic(t); m <- sp(t$tip.label) == "MFA"; median(D[!m, m]) / 2 }
t <- root(read.tree(file.path(B, "189.ml.treefile")), m1, resolve.root = TRUE); s <- rd("83", "ML"); q <- as.numeric(sub("-.*", "", sub(".*_", "", s$tip.label)))
w <- ifelse(sp(s$tip.label) != "CHM13", sp(s$tip.label), ifelse(q < 1.3e8, "C", ifelse(q < 1.435e8, "D", ifelse(q < 1.5e8, "B", "A")))); S <- function(x) s$tip.label[w %in% x]; Z <- function(g) at[sp(at) %in% g]
hc <- height(t, Z(c("CHM13", "PTR", "PPA"))); hs <- height(s, S(c("A", "B", "C", "D", "PTR", "PPA"))); r <- function(x) sprintf("%.1f", x)
one <- function(lab, pub, t, x, h) data.frame(split = lab, published = pub, hc = r(6.5 * height(t, x) / h), mfa = r(25 * height(t, x) / mfa(t)))
W(rbind(one("TBC1D3, human copies", "2.0 to 2.6", t, Z("CHM13"), hc), one("TBC1D3, gorilla copies", "4.0 to 6.0", t, Z("GGO"), hc), one("TBC1D3, orangutan copies", "15.6 to 20.0", t, Z(c("PPY", "PAB")), hc), one("TBC1D3, siamang copies", "14.3 to 18.5", t, Z("SSY"), hc),
  one("SRGAP2, A and B", "3.4", s, S(c("A", "B", "C", "D")), hs), one("SRGAP2, B and C", "2.4", s, S(c("B", "C", "D")), hs), one("SRGAP2, B and D", "1.0", s, S(c("B", "D")), hs)), "dates.tsv")
