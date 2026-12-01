# PREREG: HG002's unexplained non-reference sequences in its genomic HiFi reads, windows from the individual's own context (register 2048, 2026-12-01)

## Current state
Registered before any count (1ac1542b). First run (job 4532061) scored nothing: a bug, see Deviation. RUN 2026-12-01 (job 4532168): G0 FAILS again narrowly = NO VERDICT; G1 holds. Script `bench/o2_truth/genomic_kmers.py prep-own`, workspace `r2048_genomic_reads_own_context`.

## Why a second row
Row 2042 gave NO VERDICT: its machinery gate G0 failed (0.877, bar 0.90). Cause found after that run: each window was
CHM13 with the sequence's own substitutions written in, so any other difference of the individual inside the 31 bases
(one every read of the group carries, which the sequence test does not list) made both the alt and the ref k-mer absent
from its DNA (385 of 3,671 confirmed sites). Where the window existed, confirmed sites were found 0.989. The user asked
for the corrected run. Row 2042's descriptive numbers are SEEN data for this row: its F (0.342) and its "all present
unexplained sites are in the assemblies" are not to be re-quoted as this row's results.

## Method (only the window changes; everything else is row 2042's)
- Same sequences, same classes (counts must reproduce 418 / 58 / 74 / 98), same genomic reads (HPRC 20 kb cells,
  `r2042_genomic_reads/dna/`), same assemblies, same counting (>= 3 reads = present), same sequence rule (>= 0.8 of
  scorable sites present = IN DNA READS, <= 0.2 = NOT, else partly).
- Window = the MAJORITY 31-mer of the sequence's own reads around the site, read from the sequence test's cache (each
  read's full set of differences at the locus read at). A read votes when the window lies inside one of its aligned
  blocks and holds none of its insertions or deletions. Kept when >= 2 reads agree, they are at least half of the
  voters, and the majority carries the sequence's alternative base at the centre. ref and decoys = the same window
  with the centre set to the reference base or the two other bases.

## Deviation (before any count, 2026-12-01)
Job 4532061 built 0 windows: pysam splits a read's aligned blocks at every `=`/`X` operation, so "inside one aligned
block" never held for 31 bases. Fixed to what the rule meant: the window lies inside the read's aligned span and
crosses none of its introns (and, as before, holds none of its insertions or deletions). No k-mer was counted before
the fix.

## Claims (unchanged from row 2042)
- G0 machinery (else NO VERDICT): of the sequences in the DNA at the best hit, >= 0.90 IN DNA READS.
- G1 specificity (else NO VERDICT): decoy rate over those sequences' sites <= 0.10.
- F = share of the unexplained sequences IN DNA READS: >= 0.5 MOSTLY REAL DNA; <= 0.2 MOSTLY NOT IN THE DNA; else MIXED.

## Described, not judged
As row 2042: present unexplained sites also in an assembly or in none; editing-like sequences apart; the other classes.

## Limits stated now
- An RNA-level difference (editing, a recurrent error) shared by the majority of a sequence's reads near a site enters
  the window and makes that site look absent from the DNA. This can only lower F, and G0 shows its size on sequences
  whose sites are in the DNA.
- Windows crossing a splice junction or an indel are still not scored.

## Predictions (mine)
G0 holds (about 0.95), G1 holds. F MIXED, close to row 2042's 0.34 (seen: this prediction is not independent).
Present unexplained sites mostly also in an assembly (seen in row 2042).

## Result (job 4532168, `r2048_genomic_reads_own_context/score.txt`)
Classes reproduced (418 / 58 / 74 / 98). 8,960 windows; 1,213 sites without a majority window (junction, indel or
disagreement), 33 whose majority lacks the alt base. Scored sequences 401 / 45 / 57 / 78.

| class | sequences | in DNA reads | partly | not | sites | alt present | decoy rate |
|---|---|---|---|---|---|---|---|
| in the DNA at the best hit | 401 | 357 (0.890) | 42 | 2 | 4,225 | 0.914 | 0.067 |
| one lower-scoring place | 45 | 31 | 8 | 6 | 472 | 0.744 | 0.052 |
| partly explained | 57 | 29 | 16 | 12 | 276 | 0.659 | 0.129 |
| explained nowhere | 78 | 28 (0.359) | 29 | 21 | 354 | 0.483 | 0.182 |

- **G0 FAILS (0.890, bar 0.90): NO VERDICT** for the second time. G1 holds (0.067). F = 0.359 is not read by its bands.
- Why (described after the run): of the 363 confirmed sites not present, 349 have neither the alt nor the ref window in
  the DNA reads, and 309 of those sit at TWO loci: `DN_chr1_144488621_12` (181, 1q21 segmental duplications) and
  `DN_chr16_22374645_3` (128). Even the reads' own context is not found in the genomic reads there. Not looked at
  further (candidates: copies too alike for a 31-mer to be the individual's, low DNA coverage, a cell-line difference).
  Outside them the counting finds confirmed sites as row 2042 did.
- Described, no verdict, consistent with row 2042: of the unexplained sites, 171 present (165 also in an assembly),
  69 absent with their ref window present (= not in the DNA), 114 with no window in the DNA at all. 16 of the 78
  unexplained sequences are editing-like.
- Predictions: G0 wrong again (0.890, predicted about 0.95); G1 right; F close to row 2042 (0.359 v 0.342) right.
