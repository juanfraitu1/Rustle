# Other places for correlation clustering or IsoCon's kind of clustering (2026-12-06)

User goal of 2026-12-06. A survey of every place in the project where reads, loci or copies are grouped, with what was
already tested, and two new checks run today. Earlier synthesis for read assignment: `docs/CLUSTERING_FOR_ASSIGNMENT_2026-12-01.md`.

The two methods, as used here: **correlation clustering** = pairs are marked "together" or "apart", the partition with the
fewest violated marks wins (Strainy; `copy_phasing`). **IsoCon's clustering** = nearest-neighbour graph of sequences,
consensus, then a statistical test whether a rare sequence is an error copy of a frequent one (ported: `recurrence_test.py`).

## Places already tested (do not re-offer)

| Place | Objective | Rows | Result |
|---|---|---|---|
| Reads of a tied group -> reference copy | O2 | 1823, 1829, 2041, 2102 | no gain: a cluster does not name its copy |
| Candidate step of the sequence test | O2 | 1932 | equals plain folding, slower |
| Sequences a reference lacks | O3 | 1983, 1986, 2004, 2010, 2183 | detects, not specific (alleles); linked sites cut false calls to a sixth |
| Error cleaning before counting | O2 | 2040, 2180-2184 | pileup helps, clustering adds little; indels are errors |
| Loci -> gene families | O1 | 1620-1625, negative edges 2026-11-10 | MCL is not the bottleneck |
| Read-through / allele bridges | assembly | prereg 2026-11-10 | closed |
| Whole reads without a reference (IsoCon, isoseq cluster2) | assembly | 1661, panels 2026-11-21 | worse at matched count |
| Thin isoforms, tier order | assembly | 1966 step 2 | sequence clustering needs depth the tiers lack |

## New today

### 1. Copies of a family across six apes, one per species (row 2193, registered, FAILS)
`docs/PREREG_copy_groups_clustering_2026-12-06.md`, `bench/pan_graph/copy_groups.py`, workspace `r2193_copy_groups`.
Different species attract when their distance is within twice the single-copy control distance, one species repels.
Judged by position (shared flanking named genes), eleven families of row 2082, 1,231 copies.

| | correlation clustering | reciprocal nearest (baseline) |
|---|---|---|
| controls (six genes) | one group each, all pairs same place | same |
| pairs in one group that are at the same place | 148 of 231 (0.641) | 1,661 of 2,671 (0.622) |
| copies reaching their same-place copy in a species | 275 of 4,139 (0.066) | 1,672 of 4,139 (0.404) |
| groups with two copies of one species | 15 | 33 |

K0 holds, K1 fails (0.641, bar 0.80), K2 fails (0.066, bar 0.60), K3 holds on precision and fails on reach. 1,014 of
1,101 groups are single copies: family copies differ between species far more than single-copy genes do, so a threshold
taken from single-copy genes joins almost nothing. My prediction was right on K1, wrong on K2 (I expected reach to hold).
By family the strict pairs are all at the same place in CT47A, GOLGA6L, GOLGA8, SPATA31, SPTBN5, TBC1D3 and XAGE, and
mostly at ANOTHER place in JMJD7-PLA2G4B (18 of 72), NPIP (3 of 14) and LRPAP1 (12 of 24): there the nearest sequence in
another species is not the copy at the same position. Registered reading: no grouping rule from distance; closed. Not
tried (would be fitted after the fact): a looser threshold or one per family. Slip: the registration said the method cannot
put two copies of a species in one group; the move step can, and did 15 times.

### 2. Groups of loci joined by tied reads (step 0, description, human WTC11 r2, no bar)
The `o2` stage joins loci that share >= 2 tied reads into groups by connected components, the place where a signed
partition could cut chains. 28,981 reads at two or more loci, 12,696 linked locus pairs, 248 groups: 180 of two loci, 68 of
three or more. In those 68, 0.68 of the locus pairs share no read directly (chains). But only 6 of 248 groups touch more
than one family of the families stage, so the chains run inside families. Nothing downstream is computed per group that a
cut would correct (the labels come from an EM over reads, not groups). Not a lever; no row.

## Places with no test and no case for one
- Transcript ends (one-dimensional; rows 1993, 1997 cover the rules of other tools).
- Split-read events (back-splices, repeated exons): tens of loci per sample, recurrence is already a read count.
- Protein tier and strict table: removal rules closed by the user (rows 2168-2176).
- Splicing similarity between copies as a grouping signal: junction similarity does not separate family pairs (row 2036).

## What can be said
Clustering has now been tried at every level of the project where things are grouped: reads, sequences, loci, families and
copies across species. It helps in one place only, detecting sequences a reference lacks (row 2010), and there it is not
specific. Everywhere else the simpler rule already in place does as well or better.

## Follow-up: the one place, tested for specificity (row 2194, 2026-12-07)
Row 2194 (`PREREG_o3_same_tissue_2026-12-06.md`) took the linked-sites rule of row 2010 and asked whether a second
individual of the same tissue sorts its calls (HG002 + GM12878, 124 copies removed, 19,055 null groups). It does not:
called removed copies confirmed 25 of 59 (0.42, bar 0.60), called null groups 70 of 210 (0.33); difference 0.09 against a
bar of 0.25. The rule alone calls 0.47 of the removed-copy groups and 0.023 of the null groups, so 0.17 of its calls are
real. Detection of missing copies from RNA reads is closed as "detects, not specific"; no opt-in step was built, and the
gorilla result of row 2186 did not carry over. With that the statement above stands without a remaining open place.

## Follow-up: the two places where the clustering still fits (rows 2306, 2311, 2026-12-10)
After rows 2304 / 2305 closed haplotype-aware assignment, the advisor's point was that IsoCon / Strainy-style
clustering would overcome it. What such clustering does: tell recurrent, linked differences from errors and group the
reads; it does not say PSV or allele, nor which reference copy. Two places were run (`docs/HAPLOTYPES_ON_FAMILY_GRAPHS.md`):
- A statement per group of tied copies from the ported IsoCon test (`bench/o2_families/expressed.py`): on HG002 the
  count agrees with the haplotypes' at 0.860 and 216 of 226 groups express at most as many sequences as copies.
- The reads of the arrays (class `unknown` of row 2305): only 0.110 are on a kept sequence, and there 0.264 of the
  non-reference sequences are on neither haplotype.
- As a default (row 2311): the count is stable on mouse and gorilla; a non-reference sequence is not a variant of the
  individual (inbred mouse 0.233 of groups). Stays opt-in.
The statement of this document stands: for the three objectives clustering gives a count, not a placement.
