# PREREG row 2209: replicate test of copy-specific splicing (rMATS's model, individuals as replicates)

Written 2026-12-07 before any count. User goal of the day: "Test rustle's robustness by performing a replicate test of
copy-specific splicing (rMATS / MntJULiP, with individuals as replicates); any set that is easy and fast."
The bars below are my proposal (the user asked not to be stopped for them); the user may move them, and then the
outcome is read again against theirs.

## Current state
RUN 2026-12-08 (job 4563983, 40 minutes on one node). ALL THREE CLAIMS HOLD in both directions.

## Result
| claim | calls of A119b in HG002 + WTC11 + GM12878 | calls of HG002 in A119b + WTC11 + GM12878 | bar | outcome |
|---|---|---|---|---|
| testable LARGE calls | 34 of 145 = 0.23 | 48 of 71 = 0.68 | >= 20 | read |
| R1 LARGE significant (FDR 0.05) in the call's direction | 30 of 34 = 0.882 [0.73, 0.95] | 43 of 48 = 0.896 [0.78, 0.95] | >= 0.60 | holds |
| R2 SAME significant with effect > 0.1 | 5 of 99 = 0.051 [0.02, 0.11] | 1 of 122 = 0.008 | <= 0.10 | holds |
| R3 LARGE with effect > 0.2 again | 22 of 34 = 0.647 [0.48, 0.79] | 42 of 48 = 0.875 | >= 0.50 | holds |

Beside, no bar: LARGE significant in the opposite direction 1 and 0; with rMATS `-c 0.2` (tests a difference above 0.2)
19 of 34 and 21 of 48 in direction; copy-specific calls 9 of 10 and 17 of 18 significant in direction; SMALL calls
significant in direction 64 of 200 and 80 of 348, effect > 0.2 again 17 and 9 (a SMALL call is still not a finding);
SAME significant at any effect 12 of 99 and 3 of 122.
My prediction (all hold; R1 0.8, R2 0.03, R3 0.7, a third testable) was right; testable was 0.23 one way, 0.68 the other.

- **May be said:** a LARGE between-copy call Rustle makes in one human individual is found again by a replicate test
  (rMATS's model, 2-3 other individuals of other tissues) in about 0.9 of the calls that can be tested, while calls of
  "no difference" are significant in 0.01-0.05.
- **May not be said:** that the calls that could not be tested replicate (111 of 145 testis calls have too few reads in
  the cell lines); that R3 is safely above its bar for the testis calls (interval from 0.48); that the difference is
  the copies' regulation (reads sit where they align best; cause not tested); anything for SMALL calls, other species,
  or a same-tissue set of individuals.
- The LARGE calls that did not repeat (4 + 5, in `*.calls.tsv`): in most both copies use the junction alike in the
  other individuals; not examined further.
- Files: workspace `r2209_replicate_copy_splicing/` (`{A119b,HG002}.score.txt`, `.calls.tsv` per call with the counts
  per replicate, rMATS inputs / outputs `*.c0.*`, `*.c02.*`, `gm.bam` = GM12878 on CHM13 + score table,
  `{gm,wtc1,wtc2,wtc3}.introns.tsv`, `score.py`, `run.sbatch`; rerun = rescore in seconds; rMATS = `pixi global` env `rmats`).

## Why
Rows 1802-1804 call a junction "used differently by two copies of a family" from ONE sample, by non-overlapping PSI
ranges; the table's docstring says "No test: counts are not replicated". Option B of the design of 2026-11-18
(replication in other individuals) was not chosen then. On the two gorillas a development check found LARGE calls again
in the other animal (47 of 48 and 66 of 66 in direction), with no test and on development samples. This row asks: does
a call made in one individual hold in a replicate test on OTHER individuals?

## Data (human on CHM13; one new alignment)
| individual | sample | reads |
|---|---|---|
| A119b | testis | r1802 run (frozen 2026-12-01): calls + intron dump |
| HG002 | lymphoblastoid, Kinnex | r1802 run: calls + intron dump |
| WTC11 | iPSC, replicates r1 + r2 + r3 summed (one individual) | `reads/HSA/WTC11_r{1,2,3}_mm.bam`, dump new |
| GM12878 | lymphoblastoid, ENCODE PacBio (ENCFF417VHJ + ENCFF450VAU + ENCFF694DIE, 6.35 M reads) | mapped to CHM13 here with the flags of `genomes/map_reads.sbatch`, dump new |

## Procedure
1. Discovery sample D = A119b, then D = HG002: its calls of row 1802 as frozen (`calls.load_calls` on `x.fam.psi.tsv`,
   MISKEYED calls of `x.sites.tsv` left out). Classes LARGE (gap > 0.2), SAME (control), SMALL (printed, no bar).
2. Replicates = the three OTHER individuals; D's own reads are never in the test. Per replicate and copy (U = the copy
   that uses the junction more, S = the other): inclusion = certain reads (`placed_w`, window 10) on the copy's introns
   under the key, skipping = certain reads on the other introns at the copy's anchor site, from
   `psi_bunches.py --introns` at the call's genome coordinates (as `crosscopy_2026-11-18/replicate.py`; nothing of the
   replicate's own assembly is used).
3. A replicate is used for a call with >= 10 certain reads at BOTH copies' sites; a call is TESTABLE with >= 2 such
   replicates.
4. rMATS 4.4.0 statistical model (`rMATSexe -c 0.0001`, its default), group 1 = copy U in each replicate, group 2 =
   copy S in each replicate, both form lengths 1 (junction counts of long reads). Benjamini-Hochberg over all testable
   calls of D. Effect = mean PSI of U minus mean PSI of S over the replicates used.
   Scorer: workspace `r2209_replicate_copy_splicing/score.py`, job `run.sbatch`.

## Claims (each for D = A119b and D = HG002; a claim is read only with >= 20 testable calls of its class)
- R1. Of the testable LARGE calls, at least 0.60 are significant (FDR <= 0.05) in the call's direction (effect > 0).
- R2. Control: of the testable SAME calls, at most 0.10 are significant with |effect| > 0.1.
- R3. Of the testable LARGE calls, at least 0.50 have an effect > 0.2 again (size, independent of the test's power).
Printed beside, no bar: the same with `-c 0.2` (rMATS tests |difference| > 0.2); SMALL calls; counts by number of
replicates; LARGE calls significant in the OPPOSITE direction; share of calls testable.

My prediction: all three hold in both directions; R1 about 0.8, R2 about 0.03, R3 about 0.7; a third of LARGE testable.

## What follows
A report only, no default. R1-R3 hold: the single-sample LARGE calls may be called replicated across individuals on
this genome. R2 fails: the test is too liberal here and R1 says nothing. R1 fails with R2 holding: the calls are
sample-specific (tissue or individual), and the page text of rows 1802-1804 must say so.

## Limits known beforehand
Tissues differ (testis, two lymphoblastoid lines, iPSC): a call that does not repeat may be tissue, not error, and
families silent outside testis are not testable. Two or three replicates. rMATS's model was made for short reads.
WTC11 and GM12878 are shallow. `placed` is where reads align best, not origin. One genome, one species. The calls'
families and columns are the discovery sample's. MntJULiP was not run (its test compares introns at one locus between
conditions; two copies are two loci).
