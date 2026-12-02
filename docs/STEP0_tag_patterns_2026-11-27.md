# STEP 0: other patterns in BAM tags and CIGARs (row 1988, 2026-11-27)

Question (user): do tags or CIGAR features not yet used help the assembly or the finding of family members?
Descriptive, no bar, on data already used: planted sets of row 1983 (seeds 1983-1985) and WTC11 replicates 2 and 3.
Already closed and not repeated: chain-level aggregates of `s1`, `s2`, `cm`, `rl`, `AS`, `SA`, clips and junction flanks for
the chain score (row 1770); supplementary links (rows 6, 1417); indels and mismatches as sequence differences (the
sequence test reads them already).

## 1. Reads of a copy the reference lacks, against the locus's own reads

`bench/o2_families/tag_census.py`, 19 features per primary; AUC of hidden-copy reads against resident reads, mean of three seeds,
all copies expressed. Workspace `r1988_tag_patterns/*.auc.txt`, `by_edits.txt`.

| feature | planted errors | near-HiFi |
|---|---|---|
| mismatches per kb (`X` in the CIGAR) | 0.67 | 0.68 |
| `de` | 0.65 | 0.67 |
| `NM` per kb | 0.64 | 0.66 |
| `s2 / s1` | 0.64 | 0.64 |
| MAPQ (lower in hidden) | 0.37 | 0.36 |
| clips, indels, `SA`, `rl`, `cm`, `s1`, introns, number of secondaries | 0.42-0.55 | 0.42-0.55 |

By how far the hidden copy is from its nearest relative (mismatch density): identical 0.44, 1-5 edits 0.75, 6-19 edits 0.86,
20 or more 0.81. Per locus (share of reads above twice the resident median, loci with 20 or more reads): 0.74-0.79 against
loci with no hidden copy. Weaker than the sequence count of rows 1983 / 1986; no clip or supplementary signal at all
(hidden-copy reads align end to end on a relative).

Misplaced reads of copies that ARE in the reference differ from resident reads only by ambiguity (`s2 / s1` 0.90, MAPQ and
the score gap to the best secondary 0.09): nothing beyond what the tie tables already use.

## 2. A repeat filter for `members` without a RepeatMasker file

`bench/o2_truth/place_tags.py`: per member place, medians over its hits. AUC of repeat rows (class 4 of `place_classes.py`)
against rows at a relative:

| feature | WTC11 r2 | WTC11 r3 |
|---|---|---|
| number of secondaries of the read | 0.89 | 0.89 |
| `rl` / read length | 0.69 | 0.81 |
| share of the read left unaligned | 0.51 | 0.45 |
| `de` | 0.44 | 0.44 |

As a filter (all rows of the pairs file, threshold 0.3, neighbours within 1 Mb kept):

| filter | r2 at a relative | r2 relatives kept | r3 at a relative | r3 relatives kept |
|---|---|---|---|---|
| none | 0.227 | 1.000 | 0.202 | 1.000 |
| RepeatMasker BED (today's opt-in) | 0.526 | 0.966 | 0.546 | 0.958 |
| median secondaries below the `-N 50` cap | 0.480 | 0.815 | 0.489 | 0.840 |
| median secondaries < 30 | 0.511 | 0.717 | 0.513 | 0.748 |
| BED and secondaries < 30 | 0.521 | 0.705 | 0.536 | 0.730 |

Reading: a place whose reads fill the aligner's cap of 50 secondaries is usually a transposable element. Dropping those
doubles the share at a relative with no annotation, at the cost of one relative in six (large families fill the cap too).
The BED is better on both columns; the count adds nothing on top of it. A candidate fallback for a genome with no repeat
annotation; not built, not judged on an unused sample, the user's call.

## Limits
- Simulated reads: clips and indels reflect the simulator; the planted sets were used before.
- The share "at a relative" here is over all rows of the pairs file and is lower than row 1968's (other denominator).
- The cap depends on the mapping command (`-N 50`); a BAM made with another `-N` needs another cut.
