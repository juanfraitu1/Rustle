# PREREG: coverage term per isoform, and real against simulated reads (row 2207, 2026-12-07)

**Why.** Row 2205 (`docs/PREREG_coverage_term_2026-12-07.md`): the coverage term per locus removes shadow labels (36 -> 27)
but calls 31 more expressed units `homology_only` (28 -> 59). Its limits named two things not done: a profile per isoform
(one profile per locus reads a locus with several isoforms as unevenly covered) and real data. The user: "lets check it
with real data vs simulated data, and lets make a coverage profile per isoform instead of per locus to avoid penalizing
real loci with several isoforms".

## What is built (opt-in, written before any run; no default changes)
- `coverage_term.py --profile isoform`, `em_filter.py --coverage-profile isoform`: one profile per transcript of the
  locus. An alignment is counted at the transcript of its locus that holds all its introns (any transcript when none
  does) and shares the most exon bases with it, the shorter on a tie. Segments, counts and probabilities are that
  transcript's; the EM still shares reads between loci. Self-tests pass. Checked without looking at any label: both
  profiles count the same 59,151 alignments on one planted set.
- Workspace `r2207_coverage_isoform_real`: `pooldump.py` (the contested pool of row 2088 per alignment record, logic
  imported from `own_genome_sim.py`, which is not edited), `share_truth.py`, `sim_share.py`.

## Arms
`T1` today's label call; `T1c` + coverage per locus (row 2205's arm, rerun); `T1i` + coverage per isoform. A = 2, 100-base
segments, as before.

## Data
- Simulated: the eighteen planted sets of row 2205 (reused; `T1` and `T1c` label counts are known from row 2205, no
  `T1i` figure and no read-level figure of any arm has been looked at).
- Real: HG002 Kinnex on CHM13 (`r2092_switches_real/hg/g.multicopy.gtf`, the whole BAM). Truth by place (rows 2079,
  2088): a read's origin is the copy of its own haplotype assembly it fits best, the right place is that copy's place on
  CHM13. Pool = reads whose primary is wrong with a right-place alignment within 10 `ms`, or right with a wrong-place
  alignment within 10 (row 2088: 1,155 reads).

## Measures
- Label level, simulated, loci of the assembly: the three counts of row 2205.
- Read level, the same measure on both kinds of data: over tied reads, the mean share of the read that the EM gives to
  its true place. Simulated: planted copies as loci, scenario S, the eight human sets (true place = the copy the read
  was planted from). Real: the pool, scored on reads with both a right and a wrong locus among their EM candidates.
- Real, descriptive: how many loci change label under each arm.

## Gate
S0: `pooldump.py` reproduces row 2088's counts (primaries right 124,828, wrong 597; pool 1,155), and at least 300 pool
reads are scored. If S0 fails the real part is reported as not runnable and nothing is concluded from it.

## Claims
Simulated, `T1i` against `T1` (loci of the assembly):
- I1: expressed units labelled `homology_only`, all eighteen sets, rise by at most 1 (28 -> at most 29).
- I2: silent units labelled `expressed` or `shared`, eight human S sets, fall by at least 3 (36 -> at most 33).
- I3: gorilla S and Y-ampliconic S: silent units labelled `expressed` or `shared` do not rise.
Read level:
- R1 (simulated): mean share at the true copy, `T1i` >= `T1`.
- R2 (real): mean share at the right place, `T1i` >= `T1` - 0.005 (no harm).
- R3 (real against simulated): the sign of (`T1c` - `T1`) and of (`T1i` - `T1`) in the read-level measure is the same on
  real and simulated reads (differences under 0.002 count as zero).
I1 + I2 + I3 + R1 + R2 = a candidate for the labels (the default is the user's call) after one fresh planted seed.
Otherwise both profiles stay opt-in tools and a coverage penalty is not offered again.

## Predictions (mine)
I1 FAILS, but by less than the locus profile (a rise of 5 to 20, not 31): ragged 5' ends make real transcripts uneven
too, and that is not an isoform effect. I2 holds weakly or fails (fall of 2 to 6). I3 holds. R1 fails by a small amount
for `T1c`, about zero for `T1i`. R2 holds (change within 0.005). R3 holds for `T1c` (negative or zero on both), unsure
for `T1i`. Overall: not a candidate.

## Limits
One real individual; the pool leaves out reads ambiguous on HG002's own assembly (7.3%, row 2079); array copies are
judged at array level. Planted reads have sample = reference. The read-level measure on simulated reads uses planted
copies as loci, the real one the assembly's loci.

## Cost
One job, about 0.5 node-hours (cap 1.5).

## Current state
Registered 2026-12-07. No count yet.
