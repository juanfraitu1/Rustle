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
Registered; jobs submitted 2026-12-04. No count yet.
