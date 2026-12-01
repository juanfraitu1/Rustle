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

## 6. Sequences as the sign of a copy the reference lacks (same machinery, O3)
| row | tried | result |
|---|---|---|
| 1983, 1986 | count of sequences / conflicting sequences at every read of a locus, planted hidden copies | finds 0.66-0.82 of hidden copies; false calls 0.05-0.21 |
| 2004 | real copies removed from the reference | fails: 0.40 of affected groups flagged, 0.26 of unaffected ones |
| 2010 | linked divergence of a cluster | same recall as the count at a sixth of the false calls; recall bar fails |
| 2018-2020 | place the flagged cluster's sequence and reassign reads | reads become assignable (0.745); the HG002 judgement unreadable (too few truth cases); 2020 registered, not run |

## What is in the tool today
- `recurrence_test.py` (row 1926) with `--max-patterns 1000` and the cache: opt-in `RUSTLE_O2_SEQUENCES=1`.
- Editing fold: default inside it (`RUSTLE_O2_EDITING` unset = 2).
- Not wired: quality model, correlation clustering, family pileup correction (PC), paralog-site warning.

## Do not re-offer
Per-read re-placement or error-context rules; mosaic / chimera filters; another clustering objective for the candidate
step; balance-pairing alleles into copies; base qualities; the family pileup as an explanation of the unexplained
sequences; genomic-read checks on KB3781 (none exist).

## Open, the user's call
- PC (row 2040) as an opt-in, and whether to write corrected reads.
- Which reads hold the in-DNA differences PC erases; P alone on HG002.
- Row 2020 (placed consensus) is registered and not run.
