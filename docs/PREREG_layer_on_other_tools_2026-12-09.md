# PREREG row 2253: the family layers on other assemblers' transcripts

2026-12-09. Workspace `r2253_layer_on_other_tools`. Written before any label of another tool's transcripts was made or seen.

## Why

User (/goal): other possible uses and approaches for the family-wise assembly. The record (rows 1794-1799, 1809, 1820-1822,
1980, 2089, 2131, 2217, 2249) closes borrowing reads or structure across copies as a way to assemble. One use has no row: the
two reporting layers need only a GTF, the BAM and the score table, so they can tell the user of ANY assembler which of its
family transcripts the reads show at that copy. Until now both were run on Rustle's own assembly only (rows 1796, 1911).

## Seen before writing (step 0, descriptive)

- Counts per copy from the family-wise tables of 2026-11-18 (`famwise_design_2026-11-18/run`, exact band): A119b 3,987 of
  234,581 emitted (locus, chain) nodes have a count the ties leave open by more than 10% (2,934 by more than half, 2,468 with
  no molecule of their own); they lie in 2,368 family transcripts, of which 1,053 have no molecule tied to a place without a
  transcript (a closed count). KB3781: 327 of 74,186; 177 family transcripts, 114 closed. Not a claim of this row.
- Row 1918's label output on these planted sets for Rustle's own assembly (seed 1920, S: silent units with a transcript 33,
  homology_only 30, expressed 0) and the count of silent units each other tool builds (9 to 15 a set).

## Layers

- **EM** the label call of stage `o2`: `em_filter.py GTF x.bam x.bam.as_table.tsv OUT --label --min-em 1 --weighted 1`
  (`o2_status` expressed / shared / homology_only per locus = gene_id of the tool's GTF).
- **FW** the family-wise layer: `eq_classes.py ... --famwise` + `famwise.py --window 10`, exact-band status mapped
  certified or best_only -> expressed, tied_only -> shared, near_only or no_band_record -> homology_only.

## Data

Planted sets of row 1918 (`r1918_rerun_ragged/lab/s1920..s1924/{E,S}`: reads, truth, units, every tool's GTF made then).
All ten sets were looked at before with Rustle's labels; no layer was ever run on the other tools' GTFs. Tools: StringTie,
FLAIR, IsoQuant, bambu (and Rustle on primaries, `rp.gtf`, as a fifth, not counted in the bars). Scorer
`bench/o2_families/label_score.py` (unit = copies that cannot be told apart; a unit's label = best label of its transcripts).

## Claims (scenario S, five seeds pooled, per tool)

- **V1** silent units with a transcript labelled `expressed`: <= 0.10 of them.
- **V2** expressed units with a transcript labelled `homology_only`: <= 0.05 of them (also on scenario E).
- **V3** silent units with a transcript labelled `homology_only`: >= 0.60 of them.

The use is shown for a layer if V1 and V2 hold on 4 of 4 tools and V3 on 3 of 4.

Predictions: EM passes (the labels rest on the reads, not on the assembler). FW holds V1 and V2 and FAILS V3 (a silent
twin's exact ties are `tied_only`, mapped to shared).

## Limits

Planted reads equal the reference; seeds seen before; units and labels by locus, so a tool that joins two copies in one gene
gets one label for both; unspliced transcripts get no FW status; no real sample.

# PREREG row 2254: does a family's expression move between its copies from one sample to another

2026-12-09, same goal. Workspace `r2254_copy_usage`, tool `bench/famwise_eval/copy_usage.py`. Written before any table of
this row existed and before row 2253's output was read. No register row counts copy shares between samples.

- **Counts.** `eq_classes.py` on ONE set of gene models for all compared samples (WTC11: the loci of r3's run of row 2104;
  gorilla: the loci of OR6737's run), column `placed_w` = reads that fit that locus alone within 10 ms. Tied reads are
  not counted, so no toss enters.
- **Family.** Loci joined when any compared sample has them in one wide group (`group_w`). Tested: >= 2 loci with >= 5
  such reads over the samples, and >= 30 in each sample.
- **Call.** Chi-square on loci x samples, Benjamini-Hochberg 0.05 over the tested families, AND a locus whose share of the
  family's reads differs by >= 0.20 between the two samples.
- **N1 (null)** WTC11 r1 v r2, r1 v r3, r2 v r3 (one cell line): calls <= 0.02 of the tested families in each pair.
- **N2 (signal)** gorilla OR6737 (testis) v KB3781 (fibroblast): calls >= 0.10 of the tested families.

The use is shown if N1 and N2 hold. Prediction: both hold (N1 under 0.01, N2 0.2 to 0.4).

Limits: in N2 tissue and individual are one contrast; a shift can be a copy the other animal lacks or an allele that reads
as another copy (reference bias), not expression; depth differs between samples; A119b and HG002 not run (compute).

# Outcome (2026-12-09; jobs 4583903 and 4583902, under 0.1 node-hour together)

**Row 2253: EM labels PASS on 4 of 4 tools (V1, V2, V3); FW holds V1 and V2 and FAILS V3. Both as predicted.** The first
job (4583888) failed in the EM step for a snapshot path only (`em_filter.py` looks for `../../tools`); rerun unchanged.

Scenario S, seeds 1920-1924 pooled (silent units with a transcript; of them labelled expressed / homology_only; expressed
units with a transcript labelled homology_only):

| tool | silent units built | EM: expressed (V1) | EM: homology_only (V3) | EM: expressed units as homology_only (V2) | FW: expressed (V1) | FW: homology_only (V3) |
|---|---|---|---|---|---|---|
| StringTie | 63 | 4 = 0.063 | 43 = 0.683 | 8 of 303 = 0.026 | 3 = 0.048 | 0 |
| FLAIR | 71 (FW 67) | 3 = 0.042 | 45 = 0.634 | 4 of 303 = 0.013 | 5 = 0.075 | 0 |
| IsoQuant | 51 | 2 = 0.039 | 37 = 0.725 | 6 of 279 = 0.022 | 4 = 0.078 | 0 |
| bambu | 59 | 2 = 0.034 | 41 = 0.695 | 8 of 295 = 0.027 | 2 = 0.034 | 0 |
| Rustle on primaries (not in the bars) | 60 | 2 = 0.033 | 43 = 0.717 | 8 of 301 = 0.027 | 2 = 0.033 | 0 |

Scenario E (nothing silent): expressed units labelled homology_only 0.015 to 0.021 (EM), 0 to 0.002 (FW). The FW layer
calls every silent twin `shared` (47 to 62 a tool): it says "one of these copies", never "not this one".

SAY: the label call of stage `o2` works on the transcripts of any assembler: on planted families it marks 63 to 73% of the
silent copies StringTie, FLAIR, IsoQuant and bambu build as homology_only, for 1 to 3% of their expressed copies. Planted
reads only; no real sample; Rustle's own extended assembly gets 0.91 (row 1918) because it also builds the silent places.

**Row 2254: N1 FAILS, N2 holds (0.315): the use is NOT shown.** Calls between replicates of one cell line: r1 v r2 0 of
79, r1 v r3 5 of 78 = 0.064, r2 v r3 10 of 83 = 0.120 (bar 0.02; my prediction of under 0.01 was wrong). Gorilla testis v
fibroblast 28 of 89 = 0.315. A chi-square on read counts takes library differences for copy shifts; with a null of up to
0.12 the gorilla figure cannot be read. Only 78 to 89 families a pair reach the count bars. Not examined: what sets r3
apart; a test with replicate variance (rMATS-like, as row 2209) would need replicates on both sides.

## After the fact (2026-12-09, user: check why r3 differs; description, no bar)

13 of the 15 calls between replicates are families that mix a spliced locus with a single-exon one (a gene and its
intronless copy). In such families the single-exon locus has a smaller share in r3 than in r1 in 25 of 27 and than in r2
in 31 of 35; r2 against r1 it is larger in 29 of 34. So the libraries differ in how many reads sit alone at intronless
copies (order r2 > r1 > r3), a library property, not copy usage. Families of spliced loci only: 0 of 45, 1 of 51, 1 of 48
calls (0 to 0.021), at the bar. Not examined: what in the library does it (read completeness, unspliced RNA, DNA).
A test restricted to spliced copies would need a new row and an unseen null; with 45 to 51 families a pair it is small.

# PREREG row 2257: the labels on other assemblers' transcripts, HG002 (real reads), and the cause of row 2254's null

2026-12-09 (user: check what in the library causes it, and try the open item). Workspace `r2257_labels_other_tools_real`.
Written before any label of these GTFs existed.

## Part A: labels on real reads

- GTFs of StringTie, IsoQuant and bambu on the whole HG002 BAM on CHM13 (`r2224_resource_usage/HG002_kinnex.t2t.t8`, made
  for the resource row; FLAIR did not finish there). Label call as in row 2253 (`--label --min-em 1 --weighted 1`).
- Truth: origin of row 1785 (`r1785_truth_repair/hg/reads.tsv`, 18,297 decidable reads; all seen before). A read touches a
  locus when one of its listed placements shares >= 50 exon bases with it on its strand (the locus with the most); it
  originates there when that placement is an origin. Scorer `bench/o2_truth/label_origin.py`.
- A locus is judged with >= 2 decidable touching reads. A tool and label with under 30 judged loci is NOT JUDGED.
- **H1** judged `homology_only` loci with no originating read: >= 0.80. **H2** judged `expressed` loci with >= 1
  originating read: >= 0.90. Shown if both hold on 2 of 3 tools.
- Prediction: H2 holds; H1 is not judged on at least two tools (rows 2219 / 2252: this truth reaches few labelled loci),
  and where judged it holds.

## Part B: what in the library moves reads to intronless copies (description, no bar)

WTC11 r1, r2, r3, primaries: read length (median, share under 1 kb), share unspliced, and of the unspliced the share
outside every locus of r3's gene models, inside a locus off its exons, and on exons. Reading: DNA puts unspliced reads
outside loci and in introns alike; unspliced RNA puts them in introns; short reads raise the unspliced share on exons.
Prediction: the order r2 > r1 > r3 of row 2254 shows in the share of unspliced reads outside loci (DNA). Three libraries:
an order of three is weak evidence either way.

## Outcome of row 2257 (2026-12-09; jobs 4590084 and 4590156, about 0.25 node-hour)

**Part A: H1 NOT JUDGED on 3 of 3 tools, H2 FAILS on 3 of 3: not shown on real reads.** Labels made: StringTie 44,392
expressed / 102 shared / 243 homology_only loci; IsoQuant 19,045 / 4 / 1,074; bambu 7,370 / 2 / 172.

| tool | homology_only judged (bar 30) | expressed judged | with an originating read (H2, bar 0.90) |
|---|---|---|---|
| StringTie | 2 | 718 | 441 = 0.614 |
| IsoQuant | 1 | 473 | 302 = 0.638 |
| bambu | 2 | 159 | 121 = 0.761 |
| Rustle, labels of row 2219 (beside) | 24 | 777 | 482 = 0.620 |

Predicted: H1 not judged (right), H2 holds (WRONG). Rustle's own labels fail H2 alike, so the rule does not tell the tools
apart. After the fact, a read counted only at its PRIMARY placement: 395 of 396, 282 of 283, 116 of 116, Rustle 432 of
433; no homology_only locus judged. So the registered H2 failed on my touching rule (any listed placement, weak ones
included), and the primary version is close to circular (a decidable read's primary is right about 0.9 of the time).
The truth of row 1785 cannot test `homology_only` on any assembler: the planted result (row 2253) stays the evidence.

**Part B (description).** Primaries of WTC11 r1 / r2 / r3: median length 2,617 / 1,882 / 2,287; under 1 kb 0.074 / 0.187 /
0.111; unspliced 0.098 / 0.127 / 0.100; unspliced on exons 0.069 / 0.093 / 0.071, inside a locus off exons 0.018 / 0.019 /
0.017, outside loci 0.0113 / 0.0154 / 0.0110. r2 is the short-read library with more unspliced reads everywhere: that
fits its higher share at intronless copies. r1 and r3 do not differ in unspliced or outside-locus reads, so the r1 > r3
part of row 2254's order is NOT explained by these measures (prediction half right). The cause is read completeness for
r2; for r1 against r3 it stays open.
