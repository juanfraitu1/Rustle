# Real sequence differences vs read errors among tied copies: everything tried (2026-11-23 to 2026-12-01)

One place for the whole line of work. Each row's PREREG document and its register row (`NEGATIVE_RESULTS_REGISTER.md`)
hold the full numbers. This page gives the question, what was tried, the verdict and what may be said.
Wording rule throughout: the sequence test counts SEQUENCES, never copies, and never says which copy.

## The problem in one paragraph
Reads of near-identical family copies tie: minimap2's primary is on the wrong unit for 12.6% of planted reads, and
96.5% of those are exact `ms` ties whose candidates have identical AS, NM and clipping (row 1922). The only thing that
can separate them is a difference between the copies. But HiFi reads carry about 1.1-1.4 errors per kb at their true
copy (row 1923). The question of every row below is how to tell a difference that is in the DNA (allele or copy) from
a read error, and what to do with each.

## Samples and truth
| sample | role | truth |
|---|---|---|
| planted human families (`plant.py`, `--private`, `--het`) | development and fresh seeds | exact |
| KB3781 (gorilla fibroblast, T2T individual) | real, development | its own maternal / paternal assemblies |
| HG002 (Kinnex on CHM13) | real, judged | its own maternal / paternal assemblies |
| OR6737, A119b, WTC11 r1 / r3 | real, no truth or fresh controls | replicates, control classes |

"In the DNA" on real samples = the read's base matches its best maternal or paternal hit (rows 1929 / 1931).

## 1. Can one read's own alignment decide where it goes? NO
| row | tried | result |
|---|---|---|
| 1922 | overrule minimap2 among `ms`-tied candidates by AS, clipping, NM | no rule qualifies: the candidates are identical in 96% of ties |
| 1923 | error-aware re-scoring (homopolymer indels free or cheap), real reads with own-haplotype truth | KB3781 0 of 20,656 reads moved; HG002 fixes 4, breaks 39. Closed |
| 1936, 1938 | other aligners (VACmap, Winnowmap) | no gain at family loci |

Say: nothing inside one read decides an exact tie. Evidence has to come ACROSS reads.

## 2. Counting expressed sequences from differences that recur across reads
| row | tried | result |
|---|---|---|
| 1924 | my own counter (`sample_psv.py`, greedy haplotypes) | FAILS: exact 0.43 |
| 1925 | IsoCon run on Rustle's tied groups | holds: 0.571 exact, noisy |
| **1926** | **IsoCon's decision logic ported (`recurrence_test.py`: singletons dropped, per-read error probability, Raghavan bound, folding)** | **holds: 0.80 exact on unseen planted seeds (quote this), control never over-counts. Opt-in `RUSTLE_O2_SEQUENCES=1`** |
| 1927 | heterozygous copies | alleles counted as sequences: as a COPY count it over-counts 140 of 199 cells. Output is a count of sequences, not copies |
| 1932 | correlation clustering as the candidate step | equals the folding, purity lower (0.66 v 0.70). Reads covering no separating site cannot be placed by any clustering |
| 1985 | why a two-allele locus shows a third sequence | cause found: a second isoform contained in the first (`by_isoform`) |

## 3. On real reads, what are the recurrent non-reference sequences?
| row | tried | result |
|---|---|---|
| 1928 | KB3781 sequences against its own haplotypes | one sequence per locus is confirmed; splits mostly not (pair measure later withdrawn) |
| 1929 | mosaics of two tied copies? PCR duplicates? | neither: 23-28% of mismatches match another tied copy; independent molecules |
| 1930 | a lower-scoring haplotype hit? | 5 of 60. KB3781: 52 of 107 in the DNA, 8 partly, 47 nowhere |
| 1931 | HG002, second sample | 517 of 689 in the DNA, 98 nowhere (0.14) |
| (2026-11-24) | why KB3781 looked worse | 29 of its 47 unexplained are at CD99 in the pseudoautosomal region (assemblies hold one sequence where the male shows two alleles), 8 at one X repeat. Without them KB3781 matches HG002 |
| 2039 | the advisor's family pileup: are the unexplained ones patchworks of alleles in the animal's other family copies? | NO: 3 of 46 patchworks; 26 carry < 0.2 of their sites. Sites of confirmed sequences sit at a family PSV column 0.92 of the time, unexplained 0.48 |

QUOTE: on both samples about three quarters of recurrent non-reference sequences among tied copies are in the
individual's DNA and about 15% are not. Explanations tested and removed: error context, RNA editing (for these),
mosaics, PCR duplicates, a lower-ranked origin, patchworks of family alleles. Left open: a sequence both assemblies
lack, or a library property. The decisive data (the animal's genomic reads) do not exist for KB3781.

The advisor's "PSVs like SNPs" question (row 2039): a difference at a column where some family member carries the same
base was in the DNA for 0.72 of sites, outside every such column 0.17. A PSV column is evidence, not a caller.

## 4. Can recurrent differences warn that a read is in the wrong place?
| row | tried | result |
|---|---|---|
| 1978 | any recurrent difference from the reference as a warning | FAILS: it is the normal case in another individual (flags 86% of right reads) |
| 1979 | differences that are the bases of ANOTHER copy | holds narrowly: 21 of 21 wrong caught, 4% of right flagged; 19 of the 21 in NPIP, one individual. Not built |

## 5. Correcting errors (or non-DNA differences) in the reads
| row | tried | result |
|---|---|---|
| default | a difference in one read only is dropped; a read takes the alleles of the sequence it folds into | today's rule (arm A0 of row 2040) |
| 1381 | IsoCon-style neighbour correction | no gain on gorilla |
| 1933 | base qualities (IsoCon's model, Phred) | not better on KB3781 or HG002; removes confirmed and unconfirmed alike |
| 2011, 2014-2017 | RNA editing: fold sequences that differ only by linked A>G | works and is specific (HG002: 433 of 457 detected sites not in its DNA; fresh WTC11 replicates hold). **Default wherever the sequence test runs since 2026-12-01** |
| 2040 | without haplotypes: reference family pileup (P), correlation clustering (C), both (PC) | see below |

Row 2040, frozen on KB3781, judged on HG002:

| arm | kept non-ref sequences | confirmed in DNA | S | not-in-DNA read-sites set back | in-DNA read-sites set back |
|---|---|---|---|---|---|
| A0 (today) | 643 | 426 | 0.663 | 0.728 | 0.407 |
| PC (k 10, f 0.10) | 530 | 420 | 0.792 | 0.903 | 0.556 |
| C alone | 576 | 398 | 0.691 | 0.796 | 0.507 |

Not working by the registered rule (J3 failed; my bar was unattainable because today's rule already sets back 0.41 of
real read differences). What the data show: the kept sequences are confirmed more often (0.66 -> 0.79) at the cost of
15% more real read differences set back. Not wired; corrected reads are not written anywhere.

Row 2179 (2026-12-06), the same question at the level of single sites with the evidence a variant caller uses (support,
share, base quality, homopolymer, nearby indels, position, linkage between sites, family column): a model fit on KB3781
separates HG002's in-DNA sites from the rest with an area under the curve of 0.707 (bar 0.90) and is less precise than
rule P at P's recall (0.730 v 0.820). Error evidence is at chance. What separates is depth: 2 reads 0.40 in the DNA, 30
or more 0.92. WhatsHap, longcallR and Clair3-RNA drop tied reads (mapping quality cut, no secondaries) and assume two
haplotypes. `docs/PREREG_site_evidence_2026-12-06.md`.

Rows 2180 / 2181 (2026-12-06), two pieces ported from phasing tools (`docs/PREREG_phasing_ports_2026-12-06.md`): WhatsHap's
allele detection by realigning a 10-base window changes 0.75% of substitution read-sites on HG002 (what it changes is
0.48 not in the DNA v 0.21, but it is too little to matter; not wired); a haplotype count above two per locus as the
missing-copy rule calls 6 of 82 removed-copy groups and 79 of 1,843 null groups (rule L: 32 and 76; not adopted).

Rows 2182 / 2184 (2026-12-06): an INDEL carried by >= 2 reads of a tied group is in the DNA for 0.06 of sites (HG002 871 of
14,157; KB3781 84 of 1,571), substitutions 0.58: recurrent indels are recurrent errors. The window rule and the merging of
equal indels change about 1% (2182, all fail). Setting every indel back before the sequence test does not help (S 0.663 ->
0.635 on HG002, row 2184): the test already discounts them.
Row 2183 (O3): a cluster called in KB3781 is confirmed in a second gorilla for 13 of 31 removed copies and 7 of 76 null
groups; the registered recall bar fails; an enrichment, not a rule.
Row 2186 (O3): the same rule with its bar fixed (a cluster of >= 5 reads sharing half of the sites), on a part it had not
seen: 15 of 19 removed copies confirmed against 5 of 16 null groups, all three claims hold. A confirming label for calls.
Row 2187: the WhatsHap program run on HG002's tied reads keeps 10,513 sites that are in the DNA 0.585 of the time and
drops 1,670 that are 0.565; it does not sort them.
Row 2189: longcallR 2.0.0 run on the same reads: its PASS sites are 0.894 in the DNA but only 0.275 of the real ones;
everything it reports except its editing flag lands on rule P's point (0.851 at 0.507). Its editing flag marks 1,186
sites that are 0.116 in the DNA. A caller reaches what the two-part rule and the editing fold already do.
Row 2188: the site table on four more individuals (chimpanzee, bonobo, two orangutans), nothing fitted: the caller
evidence is at 0.48-0.65, recurrent indels are in the DNA for 0.04-0.10, but support does NOT separate there (only in
bonobo) and the two-part rule adds little (0.04-0.16 over the base). "Depth separates" is a statement about HG002 and
KB3781. Mitochondrial groups have no valid truth and must be left out of such tables.
Rows 2191 / 2192: Clair3-RNA run on the tied reads: 0.905 at recall 0.42 on HG002 (its training sample; rule P 0.832
there), 0.836 at 0.48 on KB3781 against 0.871 for rule P. Three tools run (WhatsHap, longcallR, Clair3-RNA), none beats
the two-part rule: no caller step in front of the sequence test.
Row 2190: the `placed` stage takes `RUSTLE_PLACED_SECOND_BAM` (unset by default) and labels its calls by a second
individual; on KB3781's own reference 5 of 13 judged allele calls are confirmed all the same.

## 6. Sequences as the sign of a copy the reference lacks (same machinery, O3)
| row | tried | result |
|---|---|---|
| 1983, 1986 | count of sequences / conflicting sequences at every read of a locus, planted hidden copies | finds 0.66-0.82 of hidden copies; false calls 0.05-0.21 |
| 2004 | real copies removed from the reference | fails: 0.40 of affected groups flagged, 0.26 of unaffected ones |
| 2010 | linked divergence of a cluster | same recall as the count at a sixth of the false calls; recall bar fails |
| 2018-2020 | place the flagged cluster's sequence and reassign reads | reads become assignable (0.745); the HG002 judgement unreadable (too few truth cases); 2020 registered, not run |

## 7. Is a recurring difference an error or a real base, and can more depth tell? (rows 2179, 2216-2218, 2026-12-08)
The question behind it: a difference from the reference that several reads share, at good base quality, in a tied group.
Is it a base of the individual's DNA (a copy-specific base the reference lacks) or an error that recurs? Truth is the
individual's own assembly (KB3781, HG002); only substitutions are judged. Pre-registration with all bars:
`PREREG_depth_and_family_background_2026-12-08.md`; script `bench/o2_truth/depth_borrow.py`.

What the site table of row 2179 already says (HG002, 12,792 judged sites, 0.58 in the DNA):
- Base quality does not separate the two; a recurring difference at good quality is in the DNA about as often as not.
- Depth does: with two covering reads 0.40 of the sites are in the DNA, with 30 or more 0.92.
- Recurring insertions and deletions are errors (0.06 in the DNA).
- Of the HG002 sites not in the DNA, 0.64 are A>G-like: RNA editing, not a sequencing error and not in any DNA pileup.
- Rule P (a reference family column, or 10 carriers and a tenth of the reads): precision 0.82, recall 0.51.

| row | question | KB3781 | HG002 | ruling |
|---|---|---|---|---|
| 2216 | false sites observed / expected if two reads share an error by chance (bar 10) | 2.2 | 1.7 | fails |
| 2217 | sites the other copies' reads mark as error background: in DNA (bar <= 0.25), and the rest (bar >= 0.50) | 0.25 (1 of 4) / 0.26 | 0.05 / 0.54 | holds on HG002 only, reaches too few sites |
| 2217 | sites rule P drops that a sample-aware family column marks: in DNA (bar 0.80) | 0.37 | 0.57 | fails |
| 2217 | rule P plus the background, precision / recall | 0.715 / 0.615 | 0.775 / 0.592 | fails (precision falls) |
| 2218 | rule P counting every read of the locus, precision / recall (P alone 0.763 / 0.577 and 0.820 / 0.514) | 0.659 / 0.652 | 0.768 / 0.725 | fails on precision (bar -0.02) |
| 2218 | sites with fewer than two carriers in every isoform | 0.24 | 0.49 | measured; over half are in the DNA |

What may be said:
- "Good quality and several reads" is not enough at low depth. Post hoc (not a registered claim, needs a fresh sample):
  at 2-9 covering reads the false sites are far above chance (468 observed v 0.3 expected on KB3781, 1,024 v 2.6 on
  HG002), so errors do recur there. At 100 or more reads the false sites are within chance (87 v 290, 467 v 1,047) and
  sit in 0.2-0.5% of the reads; a minimum carrier share removes them.
- A DNA pileup of the same individual is the only label used here that decides a single low-depth site. Without it the
  RNA reads give a graded answer (depth, a reference family column), not a decision per site.
- Borrowing across the family works as an error background where it applies (HG002: 15 of 302 such sites in the DNA)
  but applies to too few sites to change a rule.
- Counting the locus' other reads is the one lever that moves recall (HG002 0.51 -> 0.73); it costs 0.05-0.10 precision.
- The per-isoform split of the sequence test leaves a quarter to a half of the sites under two carriers per isoform.

Nothing of this is adopted or wired.

## What is in the tool today
- `recurrence_test.py` (row 1926) with `--max-patterns 1000` and the cache: opt-in `RUSTLE_O2_SEQUENCES=1`.
- Editing fold: default inside it (`RUSTLE_O2_EDITING` unset = 2).
- Not wired: quality model, correlation clustering, family pileup correction (PC), paralog-site warning.

## Do not re-offer
A site classifier from pileup evidence or a variant caller on tied groups (row 2179); per-read re-placement or error-context rules; mosaic / chimera filters; another clustering objective for the candidate
step; balance-pairing alleles into copies; base qualities; the family pileup as an explanation of the unexplained
sequences; genomic-read checks on KB3781 (none exist). Depth levers of rows 2216-2218 (chance model as a filter, family error background, sample-aware family
column, pooling the locus' other reads into rule P): all failed their bars.

## Open, the user's call
- PC (row 2040) as an opt-in, and whether to write corrected reads.
- Which reads hold the in-DNA differences PC erases; P alone on HG002.
- Row 2020 (placed consensus) is registered and not run.
