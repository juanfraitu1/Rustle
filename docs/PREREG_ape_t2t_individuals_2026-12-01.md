# Row 2054: the multi-copy stages and the haplotype lookup on the four other T2T individuals (2026-12-01)

## Current state
Pre-registered, jobs submitted 2026-12-01. User request: more specimens like KB3781 (reads from the animal whose genome is
the reference, checked against both of its haplotypes).

## Samples and inputs
Cell-line Iso-Seq of the T2T individuals, aligned to their own RefSeq (v2.1 pri) genomes on 2026-11-15:
PTR AG18354 lcl, PPA PR00251 fib (UW runs only), PPY AG05252 fib, PAB AG06213 fib (`reads/TAG/*_mm.bam`).
Haplotypes (`genomes/fetch_haps.sh`, `genomes/TAG/haps/*.mmi`): PTR / PPY / PAB = pri + alt (v2.0);
PPA = mat + pat (its pri mixes chromosomes of both).

## Recipe
Identical to rows 1928 (KB3781) and 1931 (HG002): `assemble --seed-pool good`, `families`, `o2` with
`RUSTLE_O2_SEQUENCES=1` and the same three env switches; reads of the sequence table re-aligned to both haplotypes
(`splice:hq -uf --eqx -N 200 -p 0.2`); `r1931_hg002_sequences/explain.py` (site-by-site lookup) and
`r1928_real_haplotypes/hap_score.py`. One difference, by the user's choice (SD tracks parked): no SEDEF BED, so the
SD-based family labels are off on these four.

## Measure and reading (report only, nothing becomes a default)
Share of non-reference sequences (>= 3 reads) whose variants are in the individual's DNA (at the best hit or a lower
place). Earlier: HG002 0.75, KB3781 0.49.
- My prediction: each of the four between 0.45 and 0.80; the bonobo lowest (fragmentary RNA).
- Reading: >= 0.60 on at least three of four = KB3781's 0.49 is the outlier; <= 0.55 on at least three of four =
  HG002 is the outlier (human / CHM13 setting); otherwise mixed, no statement about which is typical.
- Missing haplotype in v2.0 vs pri v2.1 coordinates does not matter: reads are re-aligned, not lifted.

## Result (2026-12-02): the reading is "KB3781 is the outlier"
| | PTR lcl | PPA fib | PPY fib | PAB fib | HG002 | KB3781 |
|---|---|---|---|---|---|---|
| in the DNA (best hit + one lower place) | 135 / 195 = 0.692 | 228 / 393 = 0.580 | 86 / 120 = 0.717 | 78 / 106 = 0.736 | 0.75 | 52 / 107 = 0.486 |
| partly explained | 0.046 | 0.142 | 0.083 | 0.094 | | |
| explained nowhere | 0.262 | 0.277 | 0.200 | 0.170 | 0.142 | 0.439 |
| R3 pairs not separated by the haplotypes | 146 / 161 | 240 / 271 | 62 / 74 | 36 / 47 | | |
| families (no SD labels) / copies | 386 / 1,285 | 506 / 2,022 | 322 / 1,104 | 261 / 899 | | |
Prediction held: all four in 0.45-0.80, the bonobo lowest. Three of four >= 0.60. Why KB3781 is low is still open.
Same caveat as rows 1928 / 1931: most pairs of sequences at one locus are not separated by the haplotypes. Each job: 47-64 min.
