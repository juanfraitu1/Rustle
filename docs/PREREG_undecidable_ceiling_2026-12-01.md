# PREREG row 2044: can linking reads ever place HG002's undecidable near ties? The ceiling (2026-12-01)

Test A of `docs/CLUSTERING_FOR_ASSIGNMENT_2026-12-01.md`; user: "let's try option A". Written before any count of this row is seen.

## Question

The advisor holds that clustering reads by variants (as Strainy does) is needed to assign reads to copies. Strainy's idea is
transitive: a read that covers no separating site is placed through reads it shares other sites with. For that to place a read,
the copies it ties between must DIFFER somewhere inside the read: if the tied copies are identical over the read's aligned part,
every site the read shares with any other read is the same in both copies, and no link through the read's own sequence can
carry a placement to it. (RNA reads are separate molecules: two reads of one transcript are not physically linked the way two
overlapping DNA reads of one haplotype are.) So the ceiling of option A is the share of undecidable reads whose tied HG002 copies
differ inside the read: those tie only because of the read's errors (or an allele), and a pileup or cluster could in principle
fix them.

## Data

Row 1829 layer 2 (HG002 Kinnex on CHM13, 30,000 near-tied reads, own-haplotype truth): the reads of class `2 undecidable`
(8,417; the A population is its sub-class `copies differ elsewhere`, 5,871). Read sequences from the primary records of
`r1829_near_tie_census/as_tabs/sel.bam`. HG002 v1.1 maternal and paternal indexes `r1776_hg002_room/{mat,pat}.mmi`, mapped exactly
as `neutral_truth.hap_hits` does (`minimap2 -a -x splice:hq -uf --eqx -N 20 -p 0.5`, plus `--cs`). Tied hits = as `tie_split.py`:
NM equal to the best hit's NM and aligned length >= 0.98 x the best's.

## Measure (`bench/o2_truth/undecidable_ceiling.py`)

For each pair of tied hits that are not one place (`neutral_truth.same_place` with the r1785 repair): their differences from the
read, in read coordinates (substitutions with the copy's base, insertions, deletions) on the read part both align. The pair is
IDENTICAL when the two sets are equal and the aligned read parts differ by < 10 bases at each end; else it DIFFERS. A read is
`differ` when any of its pairs differs.
- U_lo = share of reads with a differing pair of hits in ONE haplotype (certainly two copies).
- U_up = share with a differing pair of any two hits (a maternal and a paternal hit may be the two alleles of one copy).
Reported for the A population and for all undecidable reads; plus the share whose tied hits are all exact (NM 0).

## Decision rule (on the A population)

- U_up < 0.30: A STOPS. For at least 70% of these reads the tied copies are identical over the read, so no clustering, linking or
  error correction of reads can place them; only priors outside the read's sequence (expression share between copies, isoform
  structure, read ends) can.
- U_lo >= 0.30: A goes on to a pre-registered propagation test (a pileup / cluster placement of the `differ` reads, judged on the
  same truth).
- Otherwise: unresolved; the maternal / paternal pairs are matched to their CHM13 loci before any decision.

The 0.30 bar is the one proposed in the clustering document and accepted with "let's try option A"; it is not tuned.

## Prediction

U_up <= 0.10: a read ties between two copies that differ inside it only when it errs exactly at the separating sites, which HiFi
reads rarely do. I expect most tied hits to be exact (NM 0).

## Limits

One individual; the 68% of the 30,000 reads that are a truth limit are not in the population; reads selected on ms, so ties on AS
are not covered. Introns are not compared (copy sequence only); a pair spliced differently with equal NM counts as identical when
its base differences agree.
