# PREREG: is the limit at two-read sites depth, and can the family's own reads supply it? (register 2216, 2217, 2218; 2026-12-08)

## Current state
Registered before any new count. Script `bench/o2_truth/depth_borrow.py`; workspaces `r2216_error_share_vs_depth`,
`r2217_family_error_background`, `r2218_pooled_isoform_sites`. Not run yet.

## Question (user, 2026-12-08)
"How can we tackle or improve depth? Could this be another avenue to borrow info across the family?" and, on the three
steps offered, "Let's do all 3".

A site = one substitution carried by >= 2 reads of one tied group (row 2179's table, same sites, same labels: the
individual's two haplotypes say `in` or `out` of the DNA). Known before this row and not repeated: on HG002 0.581 of
12,792 judged sites are in the DNA; rule P (row 2040) keeps 4,654 at precision 0.820, recall 0.514; caller-style
evidence per site does not beat it (row 2179); a site with 2 reads is in the DNA for 0.40, with >= 30 for 0.92.
Samples: KB3781 (gorilla fibroblast, reported) and HG002 (judged). Both were seen in rows 2040 and 2179, but none of the
columns below was ever computed. Every constant below is fixed here; nothing is tuned on either sample.

## Row 2216: are the false two-read sites chance coincidences or recurring errors?
If two reads share an error by chance, more reads remove the site. If the error recurs at that place, more reads add
support at the same rate and depth does not help.
- Chance model per tied group: the substitution error rate e = substitutions carried by exactly one read of the group /
  aligned bases, pooled over the sample (it overstates e: rare real differences count as errors). At a position covered
  by c reads the chance that >= 2 share one wrong base is computed with the three wrong bases at 0.7 e, 0.15 e, 0.15 e
  (a strong transition bias, which raises the expectation). Expected sites = the sum over all covered positions.
- Observed = judged sites labelled `out` that are not A>G-like (`ag` = 0; A>G-like ones may be RNA editing).
- **D1** observed >= 10 x expected, in both samples.
- **D2** among those observed sites with >= 30 covering reads, at least half have >= 3 carrying reads (chance gives 2).
- Reading: D1 and D2 hold = recurring (errors of the method, or real RNA differences the assemblies lack); depth alone
  is not the lever. Both fail = chance; depth is. Predicted: both hold.

## Row 2217: the family's own reads as an error background and as a sample-aware family column
For a site at position p of locus g with base b, the reference alignment of g's exons (row 2040's `ref.paf`, at most
the first 50 other places per site) gives the matching position at other copies.
- Background places = those where the reference copy has the same base as g. Reads counted there: primary alignments
  with mapping quality >= 20, not among the tied reads of the group. bg_cov = reads covering, bg_alt = reads showing b,
  summed over the places.
- Sample column: a background place with >= 10 such reads of which >= 0.25 show b (the individual's copy there carries
  b although the reference copy does not).
- Background-like site: bg_cov >= 50, bg_alt >= 2 and bg_alt / bg_cov >= half the site's own share (n / cov), with no
  sample column and no reference family column (`psv` = 0).
- **B1** among sites with bg_cov >= 50 and `psv` = 0, background-like sites are in the DNA for <= 0.25 and the others
  for >= 0.50; and background-like sites are >= 0.10 of the `out` sites with bg_cov >= 50 (else it flags too little).
- **B2** among sites rule P drops, those with a sample column are in the DNA for >= 0.80, and they are >= 0.05 of the
  in-DNA sites P drops.
- **B3** rule PB = (P or sample column) and not background-like: on HG002 precision >= P + 0.03 at recall >= P.
- Predicted: B1 fails on the second half (few sites have a background with reads), B2 holds, B3 fails on precision.

## Row 2218: more reads of the same place
- Own reads = primary alignments at the locus that are not tied reads of the group, covering the site (any mapping
  quality). n_all = n + those showing b, cov_all = cov + those covering.
- **C1** of sites with n <= 4, at least 0.30 reach n_all >= 10.
- **C2** rule P read with n_all and cov_all: on HG002 recall >= P + 0.05 at precision >= P - 0.02.
- **C3** (measured, no bar) the sequence test decides per isoform: the share of sites with >= 2 carrying reads in the
  group but fewer than 2 in every isoform, and how many of those are in the DNA.
- Predicted: C1 fails (a tied group already holds most reads of its place), C2 fails, C3 under 0.10.

## Limits
Two individuals, tied groups only, substitutions only. Labels are the assemblies' (KB3781's CD99 pseudoautosomal case
of row 1933 is a known wrong `out`). Mapping quality 20 as "placed without doubt" is a convention, not a tested bar.
Hypervariable groups are left out as in row 2179.

## Results (2026-12-08, after the run; first sample KB3781, second HG002)
Reports: workspace `r2216_error_share_vs_depth/{kb,hg}.txt`, `r2217_family_error_background/report.txt`.

| claim | bar | KB3781 | HG002 | ruling | predicted |
|---|---|---|---|---|---|
| D1 observed / chance | >= 10 | 2.2 | 1.7 | fails | hold |
| D2 >= 3 carriers at >= 30 reads | >= 0.5 | 0.32 | 0.30 | fails | hold |
| B1 background-like in DNA / others / reach | <= 0.25, >= 0.50, >= 0.10 | 0.25 (1 of 4) / 0.26 / 0.005 | 0.05 / 0.54 / 0.148 | fails (holds on HG002 only) | fail |
| B2 P-dropped with a sample column, in DNA | >= 0.80 | 0.37 | 0.57 | fails | hold |
| B3 rule PB precision / recall | P + 0.03 / P | 0.715 / 0.615 | 0.775 / 0.592 | fails | fail |
| C1 n <= 4 reaching 10 carriers | >= 0.30 | 0.297 | 0.278 | fails | fail |
| C2 P with all reads precision / recall | P - 0.02 / P + 0.05 | 0.659 / 0.652 | 0.768 / 0.725 | fails on precision | fail |
| C3 < 2 carriers in every isoform | measured | 0.24 | 0.49 | prediction (< 0.10) wrong | |

Post hoc, not a claim: split by depth, the false sites at 2-9 covering reads are far above chance (468 v 0.3; 1,024 v 2.6)
and those at 100 or more reads are below it (87 v 290; 467 v 1,047), so D1's pooled ratio is ruled by the deep bin.
Run note: the first two jobs timed out (13 node-hours) because the count ran per family with `count_coverage`; the table
is now one task per site with a plain walk, identical on 400 KB3781 sites.
