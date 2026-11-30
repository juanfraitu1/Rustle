# Pre-registration: a cluster's linked divergence as the sign of a copy the reference lacks (register 2010, 2026-11-30)

User /goal: explore ways to use more correlational clustering like Strainy does, and methods like IsoCon's clustering, to
improve the codebase for any of the objectives.

## What exists already (not repeated)
IsoCon's test is ported (`recurrence_test.py`, row 1926) and is the sequence step of `locus_sequences.py` (row 1983).
Strainy's logic is ported as `copy_phasing` (correlation clustering of reads, allele slots; rows 1375-1401, 1823).
Correlation clustering as the candidate step of IsoCon's test: no gain on planted sets (row 1932). Correlation clustering
for families: failed (rows 1620-1625). Every one of these COUNTS clusters against allele slots. Row 2004 judged that
count on real reads: not specific (groups with a removed copy flagged 0.40, without 0.26).

## The idea tested here
Use what the clusters carry, not how many there are. The sites a sequence's reads carry together (linked sites: the
co-occurrence Strainy clusters on) are many for a copy the reference lacks and few for an allele or an error. And
tolerate what exact sequences do not: sequences of one locus that share at least half of the smaller one's linked sites
are one cluster (`linked_divergence.merge`).

Rule, frozen: a group is called when one merged cluster has >= 20 reads and its largest member carries >= 1 linked
substitution per kb (`linked_divergence.py --merged --rule 1,20,0`). No new alignment or detector run: it reads the dumps
of row 2004.

## Development (part 0 of row 2004, looked at; not counted)
Per sequence of >= 5 reads, removed copy's own (291) v other (6,441): AUC linked sites 0.975, linked substitutions per kb
0.945; share of the isoform's reads 0.41 and reads 0.49 (no signal). Positive groups holding an own sequence at all: 35
of 44. Merging: the removed copy's best pure sequence holds a median 0.246 of its reads in dumped sequences, its best
pure merged cluster 0.870 (pure for 22 of 26 copies). The rule: positive groups 23 of 44 (0.52), null groups 30 of 777
(0.039; by primaries 7 / 238, 6 / 267, 17 / 272). The count's flag on the same groups: 18 of 44 and 187 of 777.
The grid looked at: K 1 to 12 per kb, reads 5 to 30, single sequences and merged clusters; the rule was chosen on it.

## Judged: parts 1 and 2 of row 2004, pooled (their dumps were made for row 2004 and not read for this rule)
Groups as in row 2004: positive = >= 10 primaries of removed copies; null = none and >= 20 primaries.
- L1 (recall): positive groups called >= 0.45.
- L2 (false calls): null groups called <= 0.06, AND null groups with >= 500 primaries called <= 0.12.
- L3 (against the count, same groups): positive called >= the count's 33 of 82, AND null called <= half the count's 480
  of 1,843 (that is <= 240).

Predictions: L1 fails narrowly (about 0.42: part 1's removed copies are closer to where their reads land); L2 holds
(about 0.05, deep bin about 0.08); L3 holds on the null side and is a coin flip on the positive side.

## Limits known before looking
Same individual as the reference, so the null has no private copies but does have the second haplotype's alleles. An N
block is not a collapsed assembly. Origin of a read = its original primary. Depth and tissue of one sample. The null
calls are not known to be false: a copy the primary assembly really lacks would look the same (row 1929). The span used
for "per kb" is the span of the sites a sequence covers, a proxy.

## Outcome (parts 1 and 2 pooled, job run after the freeze; `r2010_linked_divergence/frozen.md5` verified)

| bar | result | verdict | predicted |
|---|---|---|---|
| L1 positive groups called >= 0.45 | 32 of 82 = 0.390 (16 of 43, 16 of 39) | FAILS | fail, about 0.42: right |
| L2 null groups called <= 0.06 | 76 of 1,843 = 0.041 | HOLDS | hold, about 0.05: right |
| L2 null groups with >= 500 primaries <= 0.12 | 43 of 634 = 0.068 | HOLDS | about 0.08: right |
| L3 positive >= the count's 33 of 82 | 32 | FAILS by one group | coin flip |
| L3 null <= 240 (half the count's 480) | 76 | HOLDS | hold: right |

Reading. Against the count of sequences on the same groups the rule finds the same number of groups with a removed copy
(32 v 33 of 82) and calls a sixth of the groups without one (76 v 480 of 1,843; by primaries 16 / 590, 17 / 619,
43 / 634). Of the groups it calls, 32 of 108 hold a removed copy; of the groups the count flags, 33 of 513. It does
not find more removed copies: recall stays near 0.4, below the bar. On development 35 of 44 positive groups held a
sequence of the removed copy at all, so the ceiling for any rule on these dumps is about 0.8; what is lost in between
is copies whose reads stay in clusters under 20 reads or under 1 linked substitution per kb.
Not known: what the 76 null calls are (second-haplotype alleles, misplaced paralog reads as in row 1979, or copies the
primary assembly lacks). Not built into the detector: the rule runs on its dump.

## What the null calls are (post hoc, user: "lets check what the 76 null calls"; `null_calls.py`, job r2010n)

The 76 calls are 56 distinct groups (the two parts share their null groups) with 61 calling clusters. Up to 30 reads
per cluster, and up to 30 plain reads of its locus (reads in sequences with no linked site), were aligned to KB3781's
maternal and paternal assemblies (`o2contested/haps`, options of row 1928). Cost = differences plus clipped bases per kb
of read. Predicted before looking: 60% second-haplotype alleles, 20% a separate place, 20% in neither.
First classes (cost on the better haplotype <= half the reference cost) put 34 of 87 null cluster rows "in neither
haplotype"; that threshold was too strict next to a read error of 3 to 7 per kb, and it mixed in mitochondrial loci.
Re-tabulated on distinct clusters (fits a haplotype = the cost drops by at least half the cluster's linked substitutions
per kb; a re-definition made after seeing the first table):

| class | null clusters (groups) | positive clusters (groups) |
|---|---|---|
| fits a haplotype where the plain reads of the locus land: allele of the locus | 31 (28) | 8 (7) |
| fits a haplotype at a separate place | 1 (1) | 15 (15) |
| fits a haplotype, the locus has no plain read to compare | 7 (7) | 13 (12) |
| differences stay on both haplotypes | 12 (12) | 0 |
| mitochondrial locus or tied with one (NC_011120.1) | 7 (5) | 2 (1) |
| one-site span (the per-kb proxy gives 1000) | 3 (3) | 1 (1) |

Reading. Half of the null calls are the second haplotype's allele of the same locus (heterozygous sites at 1 to 2.5 per
kb), which no rule on one sample's reads can tell from a copy without the haplotypes. One null call fits a haplotype at
a place apart from the locus: the only candidate for a copy the primary assembly lacks. The 12 whose differences stay
are small clusters where the per-kb proxy (span of covered sites, shorter than the read) overstates the density; not
resolved further. 8 of 56 null groups are artefacts of the rule that are cheap to remove (mitochondrial contig; the
span proxy), untested on new data. Prediction: alleles about right (51% to 62%), separate place wrong (1 of 61).
"Separate place" marks the removed copies (15 positive v 1 null) but needs the haplotype assemblies, so it is a check
of the truth, not a detector.

## The unresolved clusters, site by site (post hoc, user: "lets check for that"; `null_sites.py`, job r2010s)

Per linked substitution: is the read base a match in the read's cheapest alignment to the maternal or the paternal
assembly (most of the carrying reads, up to 30)? `r2010_linked_divergence/sites.tsv`.

| cluster class | linked substitutions | in the DNA | not in the DNA |
|---|---|---|---|
| null, allele of the locus | 809 | 723 | 86 |
| null, differences stay (12 clusters) | 214 | 60 | 154 |
| null, fits, no plain reads | 342 | 335 | 7 |
| null, separate place (1 cluster) | 28 | 28 | 0 |
| positive, separate place | 2,411 | 2,408 | 2 |
| positive, allele of the locus | 957 | 942 | 15 |
| mitochondrial (null / positive) | 572 / 177 | 122 / 67 | 437 / 107 (the haplotype assemblies do not carry the read's mitochondrial place) |

The 12 "differences stay" clusters are three things:
- 10 clusters, 1 to 8 linked sites each: EVERY site is in a haplotype. They are alleles; the cost of the whole read hid
  it. Second-haplotype alleles are therefore 41 of the 61 null clusters (48 with the 7 that have no plain reads).
- 1 cluster (DN_NC_073232.2_129769802_3, 97 reads): 28 of 32 sites not in the DNA, 22 of them A>G on the transcript
  strand, packed within 3.2 kb (12 inside 180 bases): RNA editing of the hyper-edited kind.
- 1 cluster (DN_NC_073229.2_20497552_7, 24 reads): 126 sites, none in either haplotype, the four transitions in equal
  numbers, 51 differences per kb on the reference and on both haplotypes: a sequence that is in none of the three
  assemblies. Not identified (not mitochondrial by the tie; could be an unassembled copy or foreign RNA).
Recurring sequencing errors are not the explanation anywhere: of the 154 sites not in the DNA 12 sit at a run of four
or more equal bases.
The one null "separate place" cluster (locus DN_NC_073224.2_130156127_4, 55 reads, 28 sites all in the DNA): on the
maternal assembly its reads land at CM054582.2 128.52 Mb, the plain reads of the locus at 133.69 Mb. Its group holds a
removed copy in the other part (positive there). Whether the primary assembly has that 128.5 Mb place was not checked.
