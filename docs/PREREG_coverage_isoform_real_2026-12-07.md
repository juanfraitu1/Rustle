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
RUN 2026-12-07 (job 4563754; all 108 planted label runs and the three HG002 runs exit 0). **I1 and R2 FAIL: not a
candidate.** Both profiles stay opt-in tools; a coverage penalty is not offered again.

### Outcome
Gate S0 HOLDS: the pool dump reproduces row 2088 (primaries right 124,828, wrong 597; pool 1,155); 1,072 pool reads are
listed by the EM and 1,022 are scored.

Label level, simulated, loci of the assembly (T1 / T1c per locus / T1i per isoform):

| claim | count | T1 | T1c | T1i | verdict (T1i) |
|---|---|---|---|---|---|
| I1 | expressed units labelled `homology_only`, eighteen sets | 28 | 59 | 59 | **FAILS** (+31; rises in 16 of 18 sets) |
| I2 | silent units labelled `expressed` or `shared`, eight human S sets | 36 | 27 | 28 | holds (-8) |
| I3 | the same, gorilla S / Y-ampliconic S | 3 / 3 | 3 / 3 | 3 / 3 | holds |

The profile per isoform does not repair the loss of true copies: it is as large as with the profile per locus. With
planted copies as loci (descriptive): shadow labels 40 / 30 / 27, expressed units called `homology_only` 20 / 48 / 59.

Read level: mean share of a tied read that the EM gives to its true place.

| data | reads | T1 | T1c | T1i |
|---|---|---|---|---|
| simulated (planted copies as loci, eight human S sets) | 21,947 | 0.5622 | 0.5811 | 0.5819 |
| real HG002 (pool, truth by place) | 1,022 | 0.5258 | 0.4750 | 0.5142 |
| real HG002: reads whose largest share is at a right place | 1,022 | 573 | 575 | 577 |

- R1 holds (simulated +0.020).
- R2 **FAILS** (real -0.012 for T1i, bar -0.005; -0.051 for T1c).
- R3 **FAILS**: the term helps on simulated reads and harms on real ones, for both profiles.

Real HG002, labels that change among 42,083 loci (T1 -> T1c / T1i): `shared` -> `homology_only` 85 / 86,
`homology_only` -> `shared` 38 / 38, `expressed` -> `homology_only` 9 / 8, `homology_only` -> `expressed` 4 / 4. There is
no truth for these labels.

**Reading.**
1. The profile per isoform does what was asked on real reads (it removes three quarters of the harm of the locus
   profile, -0.012 against -0.051) but not on the planted labels, where true copies are lost for another reason than
   several isoforms.
2. Simulated and real reads disagree on the sign. On planted reads the coverage term moves tied reads toward their
   true copy; on HG002 it moves them away. The planted reads overstate what coverage can tell.
3. In neither arm does the read whose largest share is at the right place change by more than 4 of 1,022: the term
   shifts shares, it hardly ever changes which place wins.
4. On this pool the EM's largest share is at the right place for 0.56 of the reads; minimap2's primary is right for
   0.689 (row 2088). The EM shares are a division of the read, not a better placement.

**My predictions.** I1 fails: right, but "by less than the locus profile" WRONG (the same +31). I2 holds: right. I3
holds: right. R1 "fails slightly for T1c, about zero for T1i": WRONG (both gain 0.02). R2 holds: WRONG (fails). R3 holds
for T1c: WRONG. Not a candidate: right.

**Limits.** One real individual, 1,022 reads; reads ambiguous on HG002's own assembly are outside the pool; the
simulated read-level figure uses planted copies as loci and the real one the assembly's loci, so part of the difference
could be the loci and not the reads (not separated). A = 2 and 100-base segments only. Cost: 0.58 node-hours.
