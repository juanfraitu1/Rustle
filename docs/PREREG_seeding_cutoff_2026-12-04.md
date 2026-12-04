# PREREG row 2119: the seeding cutoff and the family figure on HG002 (0.98, 0.97, 0.95) (2026-12-04)

User, after row 2114: "can we check which of the switches matter, or even if its worth it to lower the 0.98 and
0.99 further at least for the purpose of seeding". Workspace `r2119_seeding_cutoff`.

## Known before this run (files of row 2114, no bar)
- USP17L (486 of the 528 true pairs HG002 lost) is lost at the ASSEMBLY: the earlier run had 47 two-exon models
  in the array (chr4 9.12 - 9.39 Mb), 2 - 3 reads each; row 2114's run has 2 long models.
- The array has 26 primary alignments; 32 reads carry about 50 secondary records there each. Per read, 4 - 12
  secondaries score >= 0.99 x best, 12 - 34 between 0.98 and 0.99, 11 - 30 below 0.98.
- At today's code, the family stage's own floor-1 assembly (`x.oneread.d/f1.gtf`, pool good at 0.98) holds 47
  two-read models in the array; its side file keeps 2 (a lone-read locus needs no rival, row 1991).
  So 0.98 against 0.99 is the expected cause; a chr4-only run at both cutoffs was submitted before this
  registration (job 4548526), descriptive.

## What runs
`all --seed-pool good --seed-as-ratio R --to families` on HG002 (CHM13) at HEAD, R = 0.98, 0.97, 0.95; scored
as rows 2104 / 2114. Reference: R = 0.99 = row 2114 (0.770 / 0.457, precision_wide 0.789).
Conditional fourth run: R = 0.98 with `RUSTLE_ONEREAD_TIER=0 RUSTLE_EARLYENDS=0 RUSTLE_CAPSTARTS=0`, ONLY if C1 fails.

## Bars (fixed before any count)
- **C1 (the cutoff is the cause):** R = 0.98 gives precision and recall within 0.02 of 0.912 / 0.734. Holds:
  the switches do not matter for the figure and the fourth run is skipped.
- **L1 (lower is worth it), per R in 0.97, 0.95:** recall >= recall(0.98) + 0.03 AND precision_wide >=
  precision_wide(0.98) - 0.02.
- For every gain, name the families behind it (hit-pair difference by gene name) and say how many primary
  reads the largest one has. One sample: a pass makes a candidate to test elsewhere, not a default.

## Prediction
C1 holds. L1 fails for 0.97 (too little recall); 0.95 uncertain, I lean to fail. Whatever is gained will be a few
arrays whose copies are seeded by the same few reads.

## Cost
Three runs of about 1.7 to 2.5 node-hours: 5 to 8 node-hours (lower cutoffs admit more records).

## Current state
Run 2026-12-04 (jobs 4548591 - 4548593, 3 x 1 h 47 min = 5.4 node-hours). Each run's `x.assemble.seed_env`
shows its cutoff. The chr4 run (job 4548526) gave 2 array transcripts at 0.99 and 47 at 0.98.

**C1 HOLDS (as predicted): the cutoff is the cause; the switch run is skipped.**
**L1 PASSES for 0.97 and for 0.95 (predicted to fail: wrong).**

| cutoff | pred pairs | true | false | precision | precision_wide | recall |
|---|---|---|---|---|---|---|
| 0.99 (row 2114) | 265 | 204 | 61 | 0.770 | 0.789 | 0.457 |
| 0.98 | 762 | 695 | 67 | 0.912 | 0.919 | 0.732 |
| 0.97 | 1130 | 1058 | 72 | 0.936 | 0.941 | 0.785 |
| 0.95 | 1179 | 1098 | 81 | 0.931 | 0.937 | 0.794 |

The families behind each step (true pairs gained / lost, by gene name):
- 0.99 -> 0.98: +506 / -15. USP17L 486, TBC1D3 14, others 6.
- 0.98 -> 0.97: +370 / -7. USP17L 333, NPIPA 12, GOLGA 10, NPIPB 6, others 9. Without USP17L: +37 / -7.
- 0.97 -> 0.95: +52 / -12. NPIPA 15, NPIPB 8, NBPF 6, GOLGA 5, RGPD 5, others 13; 9 more false pairs.

Reading:
- By the registered bar 0.97 and 0.95 are candidates. But 819 of the 876 pairs gained between 0.99 and 0.97
  are ONE array, USP17L, whose region has 26 primary alignments (row 2114): the figure rises because the same
  few molecules are placed at more copies. Precision rises for the same reason (more true pairs in the
  numerator, the false pairs hardly change: 61, 67, 72, 81).
- Outside USP17L, 0.98 gains about 20 pairs over 0.99, 0.97 about 30 more, 0.95 about 40 more with 9 more false.
- False pairs do not grow much down to 0.95, so for the FAMILY TABLE (which loci belong together) a wider
  seeding is cheap on this sample. For the ASSEMBLY (which copies are expressed) it models copies with no read
  of their own, which is why 0.99 and the own pool were adopted (2026-11-27 / 12-01).
- One sample. Not run: any other sample; the cost for the assembly's chain precision at 0.97 / 0.95.
