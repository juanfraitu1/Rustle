# PREREG row 2079: the real-read truth rebuilt by differences and by place (2026-12-03)

Registered before any result. Follows row 2078 (H3 failed) and `docs/HANDCHECK_sim_vs_real_2026-12-03.md`.
Script `bench/o2_truth/own_genome_sim.py` modes `real`, `h3b` (self-test passes). Workspace `~/ws/r2079_truth_by_place`.

## Question
The real-read "own genome" answer of rows 1972 / 2077 has two flaws found by hand: it compares haplotypes by alignment
score (which charges introns, so intronless retrocopies win) and it names the copy by sequence (an individual's copy at
one place can resemble the other paralog). With both removed, how often is the CHM13 primary right, and does the
simulation of row 2078 then match real reads per family?

## Method (real reads scored exactly as the simulated reads of row 2078)
- Reads and haplotype alignments of row 2077 (no intron limit), reads >= 1,000 bases; CHM13 alignments of row 1776.
- Per haplotype: the copy under the read's primary (row 2078's copies, >= 50 shared exon bases) and its DIFFERENCES =
  NM + read bases outside the alignment.
- Origin = the haplotype copy with fewer differences when the lead is >= 3; closer than that, the read is kept only when
  both haplotype copies have the same place on CHM13, else AMBIGUOUS (left out).
- Right on CHM13 = the CHM13 primary is on the copy at the origin copy's PLACE: row 2078's counterparts (copy level from
  50 kb flanks; array level from the array's outer flanks; ABSENT; UNDEFINED left out), built here for the paternal
  copies as well.

## Gate
- V0: >= 0.80 of the reads with a haplotype primary on a family copy are scored (not ambiguous, not undefined).

## Bars
- K1: the EIF2S3 / EIF2S3B family is right on CHM13 for >= 0.95 of its reads (the hand-checked artefact is gone).
- K2: real reads right on CHM13 >= 0.951 (row 2077: 0.941; a rise of >= 0.01).
- K3: across families with >= 50 scored real reads and >= 40 scored simulated reads, simulated and real accuracy on
  CHM13 correlate, Spearman >= 0.5 (>= 20 families, else too few). This is row 2078's H3 on a like-for-like truth.

## Prediction
V0 holds. K1 holds. K2 holds (about 0.96). K3 holds narrowly (0.5-0.6): both sides are now scored at the same level.

## Reading
K3 holds -> the simulation tracks real reads once the truth is by place: it can be used to ask "is this assembly close
enough for this family" on other pairs of assemblies. K3 fails -> real reads differ from simulated ones for a reason that
is not the truth rule (expression, isoforms, alleles); the largest gaps are listed and the simulation stays unvalidated.
Limits: the simulation's source is the maternal haplotype only, real reads come from both; array level is lenient inside
arrays on both sides; one individual.

## Current state (2026-12-03, job 4537498, 5 min; per-level lines added in a second run with identical totals)
- V0 HOLDS: 119,233 of 130,122 reads scored (0.916); ambiguous 9,525 (7.3%), undefined 1,364.
- K1 HOLDS: EIF2S3 / EIF2S3B 1.000.
- K2 HOLDS: real reads right on CHM13 by place 0.9937 (right 118,484, wrong copy 563, absent 109, unmapped 77);
  row 2077's truth gave 0.941.
- K3 FAILS narrowly: Spearman 0.460 over 129 families (row 2078's H3: 0.206 over 39).
Reported by level: copy level 0.9945 (maternal origin, 81,523 reads), 0.9941 (paternal, 13,291); array level 0.981
(maternal, 10,592), 0.999 (paternal, 13,827).

Reading (registered): K3 fails -> the simulation stays unvalidated per family; the gaps are listed. What the row does
establish: once the origin is chosen by differences and the right copy by place, a close assembly places the real family
reads of HG002 as the own genome does in 99.4% of the reads the own genome can place itself. The 5.9% disagreement of
row 2077 was mostly the truth rule (alignment score, naming by sequence).
The simulation is pessimistic against real reads (0.953 v 0.994): every copy gets 20 reads, while real reads come mostly
from copies that are easy to place.
Largest gaps (simulated, real): F391 GTF2H2 0.67 / 0.92; F232 0.78 / 0.99; F166 0.82 / 1.00; F343 0.77 / 0.92;
F3 NPIP 0.96 / 0.83; F1 0.88 / 1.00; F93 FAM156 0.70 / 0.78; F6 0.79 / 0.87.
Limits: the 9,525 ambiguous reads (the two haplotypes within 3 differences and at different places) are left out and are
the hard ones; counted as wrong they would give 0.920, but the own genome does not place them either. Array level is
lenient inside arrays. One individual, one reference.
Files: `~/ws/r2079_truth_by_place/real.txt`, `real.levels.txt`, `k.txt`.

## Later (2026-12-03, row 2080)
The 9,525 ambiguous reads are not "reads the own genome cannot place": 4,503 are the same array or compatible places named two ways (scored: 0.9939 of 123,736), 4,942 have a copy without a defined counterpart, 80 fit two really different places. See `docs/PREREG_ambiguous_reads_2026-12-03.md`.
