# PREREG row 2298: is minimap2's primary at the planted copy, by its `ms` lead? (2026-12-10)

User question 2026-12-10 (near-tie page): are the reads whose primary has the LOWER `ms` tag wrong, and is there an `ms`
lead past which the primary is always right? Real reads have no per-read truth; planted reads do.

**Data (on disk, nothing new planted or aligned).** `x.bam` of planted sets, `minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.1`:
- sample = reference: `r2243_no_cut_confirm/s{2243,2244,2245}/{E,S}` (six sets);
- sample != reference (`plant.py --private 0.001`): `r1924_sample_psv/v{1930,1931,1932}/{E,S}`, `r1925_isocon_groups/v{1933,1934,1935}/{E,S}` (twelve sets).
All seeds were looked at before for assembly scores, never for this measure. Reads are planted only at copies of known
multi-copy families (133 human copies, 108 units), tens of reads per copy, 0.5 % errors: not a whole sample.

**Measure** (`bench/o2_truth/planted_primary_truth.py`): per read, lead = ms(primary) - best ms of a record at another
place (other contig or > 5 kb away); the primary is right when it overlaps a copy of the planted copy's UNIT
(reference-identical copies share a unit). Bands: < 0, 0, 1-3, 4-5, 6-10, 11-15, 16-20, 21-50, > 50, no rival.
Both blocks reported separately.

**Bars (fixed before any run).**
- P1: lead > 10 -> primary at the true unit in >= 0.999 of reads, in each block.
- P2: an "always right" lead exists at or below 20: no read with lead > 20 has its primary outside the true unit, in each block.
- P3: reads with lead < 0 (primary's tag lower than the rival's) are NOT mostly wrong: primary at the true unit in >= 0.5, in each block (bar needs >= 30 such reads in the block, else "too few").
- P4: lead 1-10 -> primary at the true unit in >= 0.9, in each block.

**My predictions:** P1 holds, P2 holds (largest wrong lead <= 10), P3 holds on reference sets and is too few or near 0.5 on
private sets, P4 holds on reference sets and fails on private sets (a private variant at a differing site turns the lead).
Descriptive row: no default depends on it; the outcome goes to the near-tie page's wording.

## Outcome (2026-12-10, job 4594601; tables `r2298_planted_primary_truth/{reference,private}.tsv`, `canon_split.txt`)

Primary at the true unit, pooled (reference block: six sets; private block: twelve sets):

| ms lead | reference: reads | right | private: reads | right |
|---|---|---|---|---|
| < 0 | 56 | 0.554 | 171 | 0.532 |
| 0 | 15,351 | 0.706 | 30,788 | 0.710 |
| 1-3 | 130 | 0.708 | 260 | 0.746 |
| 4-5 | 5,279 | 0.9943 | 10,020 | 0.9942 |
| 6-10 | 2,768 | 0.9975 | 5,621 | 0.9975 |
| 11-15 | 2,408 | 0.9971 | 4,839 | 0.9986 |
| 16-20 | 761 | 0.9987 | 1,476 | 0.9966 |
| 21-50 | 1,793 | 0.9972 | 4,060 | 0.9953 |
| > 50 | 7,691 | 0.9969 | 15,237 | 0.9938 |
| no rival | 303 | 1.000 | 608 | 1.000 |

- **P1 FAILS** (0.9971; 0.9951 against 0.999). **P2 FAILS**: wrong primaries exist at every lead (largest 337; 328).
- **P3 HOLDS narrowly**: a primary with the lower tag is at the true unit about half the time (canonical models only: 10 of 29; 28 of 100).
- **P4 HOLDS** (0.9908; 0.9913), carried by leads 4-10; leads 1-3 are right in 0.71-0.75.
- Lead >= 4 pooled: 0.9964; 0.9952. The step is between 3 and 4, not at 10.
- Post-hoc (after the run): 34 of 37 (reference) and 124 of 126 (private) wrong primaries past a lead of 10 are reads of
  NPIP copies, at another NPIPB copy or at an unannotated place (chr16:21.3 Mb) where the read scores 100-400 higher than at
  its own locus; canonical and non-canonical models alike. Cause not established (truth defined on annotated copies; the
  reads do not align in full at their own locus).
- My predictions: P1, P2, P4 (private) wrong; P3 right.
- Limits: reads only at 133 copies of known families, tens of reads per copy, 0.5 % errors; leads of 1-3 are rare because
  one substitution costs 5.
