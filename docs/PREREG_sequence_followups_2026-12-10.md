# Pre-registration: three follow-ups on the sequence count (row 2313)

## Current state
RUN 2026-12-10. A described; C0 FAILS (so C1 and B1 are not judged); B2 HOLDS, B3 FAILS. The folding rule is NOT a candidate. See "Outcome".

User, 2026-12-10: "lets check for those items" = the three items left open in `docs/HAPLOTYPES_ON_FAMILY_GRAPHS.md`.
All thresholds below are mine. Script `~/ws/r2313_sequence_followups/checks.py`. No default is touched.
Inputs, all existing: sequence tables of rows 2306 (HG002) and 2311 (gorilla KB3781, mouse testis), their haplotype
alignments (`mat.sam`, `pat.sam`), the read cache of row 2306, `tied.{U,S}.tsv` of row 2305.

## A. Where the 3,641 array reads go inside the test (description, no bar)
From the read cache of row 2306, each `unknown` read of row 2305 that is exactly tied, in a tested group and on no
kept sequence gets one class: not collected at any locus; intron chain fits several longer chains; pattern fits
several sequences; in a sequence with one read; in an isoform not tested (hypervariable); other.
Prediction: "pattern fits several sequences" is over half.

## C. Sequences without a substitution against the haplotypes
The lookup of row 1931 reads substitution sites only and skips these. Window lookup: a read shows an allele on a
haplotype hit when the read's 21 bases around the allele (10 either side) align there without mismatch, insertion,
deletion or clip. Classes per sequence as in row 1931 (0.8 of its reads at a best hit / at one lower hit / 0.2-0.8 /
nowhere), sequences with >= 3 reads.
- **C0 (validity):** on HG002's sequences WITH a substitution, the window class equals the class by the site alone in
  >= 0.85 of sequences. If not, C and B1 are NOT JUDGED.
- **C1:** sequences without a substitution, HG002 and gorilla pooled: on neither haplotype <= 0.20 (the bar the
  substitution sequences had). Prediction: FAILS, at 0.5 or more.

## B. Folding run-length differences (a new rule)
Rule: an insertion or deletion of one repeated base next to the same base in the genome (it only changes the length
of a run) is not a difference between sequences. Sequences of one cell (locus read at x isoform) that are equal
without those alleles become one.
- **B1 (premise):** sequences with >= 3 reads carrying such an allele, looked up at those alleles only (window lookup),
  HG002 and gorilla pooled: on neither haplotype >= 0.70.
- **B2 (no harm):** count of sequences equal to the haplotypes' (`hap_score.py`, row 1928) after folding >= before, on
  HG002 and on the gorilla separately.
- **B3 (mouse):** groups with a non-reference sequence <= 0.15 after folding (was 64 of 275 = 0.233).
Rule = candidate opt-in filter when B1 and B2 hold. B3 only says whether it changes the answer of row 2311.
Predictions: B1 holds, B2 holds (within +5 cells), B3 fails (about 0.19).

## Stop rule
One run. Window, shares and the run-length definition are not changed after the numbers are seen.

## Outcome (2026-12-10, job 4595493, 2 min)
| | result | |
|---|---|---|
| A | of the 3,641 reads: intron chain fits several longer chains 3,175 (0.872); in a sequence with one read 439 (0.121); pattern fits several sequences 24 (0.007); not collected 3 | description |
| C0 window class = site class >= 0.85 (HG002) | 382 of 464 = 0.823 (gorilla 68 of 70) | FAILS: the window lookup is not valid by its own bar |
| C1 no substitution, on neither haplotype <= 0.20 | HG002 10 of 41, gorilla 10 of 14; pooled 20 of 55 = 0.364 | NOT JUDGED (C0) |
| B1 run-length alleles on neither haplotype >= 0.70 | HG002 18 of 100 = 0.180 (39 at the best hit), gorilla 12 of 17 = 0.706; pooled 30 of 117 = 0.256 | NOT JUDGED (C0); would fail |
| B2 count agreement not lower | HG002 472 -> 480 of 549 (over 61 -> 52, under 16 -> 17); gorilla 116 -> 117 of 127 | HOLDS |
| B3 mouse groups with a non-reference sequence <= 0.15 | 53 of 275 = 0.193 (was 64) | FAILS |

Folding removes 51 of 1,435 sequences on HG002, 6 of 270 on the gorilla, 9 of 509 on the mouse.
**The folding rule is NOT a candidate:** its premise is not shown (not judged, and on HG002 the unjudged figure says
the opposite: most run-length sequences are in the DNA), and it does not bring the mouse under its bar.
Predictions: A wrong (I expected the variant pattern, it is the intron chain); C0 wrong (expected to hold); B1 wrong;
B2, B3 right (B3 predicted about 0.19).

## Reading
- The array reads are lost before any sequence is compared: 0.87 of them are partial reads whose intron chain fits
  several isoforms, so the per-isoform design sets them aside. That is a property of running the test per isoform.
- The window is stricter than the site (0.188 v 0.140 nowhere on HG002 substitution sequences), so its "nowhere"
  figures are upper bounds; even so, run-length sequences on HG002 are on a haplotype more often than not.
- Not done: no second window size (stop rule).
