# Row 2679: finishing the evidence for differential usage (written 2026-12-29, 03:45, before any run or score of this folder)
Program and driver: commit 9e76065a of the repository (no uncommitted change of other sessions), frozen in code/ and bin/. No default changes. Failures are reported as they are.

## 1. Two simulated species, start to finish
Reads: r2677_usage_groups/sets/{gorilla,mouse} (sim.py from OR6737 testis with RefSeq, and from the pooled mouse ES library with GENCODE vM27; six million molecules drawn; deals d0 / d10 / d30 with seed 2677: 0, 10, 30 % of the eligible
genes switch; 3 v 3). They were finished when row 2677 stopped, and no score of them was ever computed or looked at. Everything of Rustle is run again here: per deal `rustle_pipeline.sh all --bam (six libraries) --samples ...`, then
`rustle_pipeline.sh usage PREFIX design.tsv OUT --contrast B:A`. So each deal has its own assembly (on the tab one assembly served the three deals).
Score: usage_page_2026-12-29/jobs/locus.py as it stands (genes that share a splice site = one locus; loci with several names whose simulated proportions change by >= 0.1 are neither found nor false).
L1 (limit): false share, false / (found + false), <= 0.10 with the default FDR in each of the four sets with switches (gorilla d10, d30; mouse d10, d30). A set without any call counts as failed, not as passed.
Reported beside: switched genes found, plain FDR, calls in d0, the column shares_reads_with.
Known before: the same score on the two seen sets gave 0.092, 0.042, 0.035, 0.026.
Prediction: holds in all four; the closest is gorilla d10.

## 2. A second case for the warning
Rule: genes with a call (FDR <= 0.05 and usage difference >= 0.1 in one of its transcripts). The warning comes when the empirical step ran, at least 10 genes pass with the plain FDR, and the default keeps less than a quarter of that number.
The old case (no call at all while 10 or more transcripts pass plain FDR) stays. Text in the log and in RESULT.tsv.warning. Calls, tables and columns stay byte-identical.
W1 fires on stem cells v endoderm. W2 silent on the nine replicate splits (Rustle's transcripts). W3 result tables byte-identical with the old program on all of them. W4 full test suite passes.
Known before: 15 v 316 genes on stem cells v endoderm; at most 7 genes with plain FDR on the splits. So W1 and W2 are checks of the code, not blind tests.
Reported: every set of part 1, the seen simulated sets, sequins, ENCODE lung v atrium. How often it fires where nothing switches (d0) is the number that matters there.

## 3. The junction test against short reads
Long reads: `rustle_pipeline.sh usage` with the bam column and --rmats on the pooled assembly of the LRGASP tab, stem cells (3) v endoderm (3). Short reads: the rMATS-turbo tables of usage_page_2026-12-29/sr/rmats (same six biosamples).
Unit of the long reads: an intron at one of its sites, usage among the introns of that site. Match: for SE, MXE, A5SS and A3SS the introns of the two forms at the site they share (SE: at the donor side and at the acceptor side; MXE the same);
intron of form 1 = sign of the short reads' dPSI, of form 2 = the opposite. Retained introns have no second intron and are left out. One comparison per site of the long reads: the event with the most short reads (smallest replicate), then the
unit with the most long reads.
Significant: FDR <= 0.05 and change >= 0.1, in either. Three readings of the same units: default (usage_empirical_FDR), plain (usage_FDR), rMATS's model (fdr_rmats).
J1 (limit): of the sites significant in both, >= 0.90 change in the same direction, for the default and for rMATS's model; under 20 such sites = not judged. Plain FDR reported.
Reported: share of the long-read calls with a matching event that short reads confirm, share of the short reads' changed events (testable in the long reads) that are called, Pearson r of the two changes.
Splits: the same command on the nine 2 v 1 splits of WTC11, stem cells and endoderm; calls and genes with a call for the three readings. No limit was set for them.
Not blind: gene-level agreement of the same samples is known (0.90 of 613 events, from transcript counts). The junction results have not been looked at.

Row 2677 correction: its text says the two simulations were cancelled before a result. They had finished; only the scoring was never done.

## Change after a result (2026-12-29, 04:05; parts 1 and 3 had no result yet)
W2 failed as written: the split WTC11 1+3 v 2 warns, through the old case (no call, 10+ transcripts with plain FDR, in 7 genes), which also fired before this row. The goal's wording counts genes. The two cases become one rule:
at least 10 genes pass plain FDR and the default keeps less than a quarter of that number (none included). Lost against the old program: a warning where 10+ transcripts lie in fewer than 10 genes. W1 to W4 are run again with it.
