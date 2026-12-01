# PREREG: HG002's unexplained non-reference sequences in its genomic HiFi reads, windows from the individual's own context (register 2048, 2026-12-01)

## Current state
Registered before any count (1ac1542b). First run (job 4532061) scored nothing: a bug, see Deviation. Script `bench/o2_truth/genomic_kmers.py prep-own`, workspace `r2048_genomic_reads_own_context`.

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
