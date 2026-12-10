# Row 2245: one read plus junction and frame evidence as the minimum for the final GTF (2026-12-09)

Step 0: `docs/STEP0_one_read_minimum_2026-12-09.md` (chimpanzee testis, orangutan testis, WTC11 r3: the one-read models
of the existing rule add +7.1% / +6.6% / +3.0% exact RefSeq chains at -0.0056 / -0.0013 / -0.0062 precision). Those three
samples are development data for this row. User 2026-12-09: pre-register it; the default is switched if the bars hold.

## The change (fixed before the runs)

`RUSTLE_ONEREAD` unset = 1: `PREFIX.final.gtf` also holds the models of `PREFIX.oneread.gtf` (`tools/oneread.py`, rule
S3b of row 1766, unchanged: one read has the chain and no read contains it; every junction also in another read; more
than 0.05 of the reads on each junction colinear with it; ORF >= 900 nt without an early stop), tagged `oneread "1"`.
`RUSTLE_ONEREAD=0` = the final GTF of before. Nothing else changes.

## Test (final GTF without against with the models; today's defaults otherwise)

- mouse ES library with its SIRV spike-ins (the library on which the two-read floor was chosen, row 1850) and mouse cortex;
- planted sets 2243 E and S.

Bars:
- B1 SIRV contigs: no wrong multi-exon chain is added and the correct ones are not fewer.
- B2 mouse ES and cortex (outside the SIRV contigs): exact annotated chains higher, precision not lower by more than 0.01.
- B3 planted: copies found and isoform recall not lower, false copies not higher, isoform precision not lower by more
  than 0.005.

Predictions: B1 holds (0-2 SIRV models pass the 900 nt frame, none wrong; this is the bar most likely to fail);
B2 holds (+2% to +6% chains at -0.002 to -0.008); B3 holds (0-5 models, scores unchanged).
If every bar holds the default is switched and the driver tests rerun; if one fails, nothing is switched and it goes
back to the user.

## Outcome (2026-12-09)

Final GTF, exact annotated chains / multi-exon transcripts (precision):

| data | without | with the one-read models | change |
|---|---|---|---|
| mouse ES (outside SIRV) | 17,716 / 52,804 (0.3355) | 17,862 / 53,933 (0.3312) | +146 (+0.8%), -0.0043 |
| mouse cortex | 15,647 / 31,448 (0.4976) | 15,946 / 32,970 (0.4837) | +299 (+1.9%), -0.0139 |
| SIRV in mouse ES | 48 / 50 | 48 / 50 | no SIRV model admitted |
| planted 2243 E / S | 129 copies, 0 false / 67, 26 | the same | no model admitted |

B1 holds, B3 holds, B2 FAILS on mouse cortex (precision -0.0139 against the bar of 0.01; ES holds). Prediction for B2
wrong on cortex: 0.13 / 0.20 of the admitted models are annotated on mouse ES / cortex against 0.21-0.40 on the three
development samples. NOT switched: `RUSTLE_ONEREAD` stays opt-in. (The first submission of the mouse jobs failed on a
wrong BAM path of mine and wrote nothing; rerun.)

Side observation, not part of this row: the SIRV final GTF now holds 2 wrong chains (48 correct / 2 wrong against
48 / 0 in row 1850); both carry `rescued "frac"`: they come from the fraction rescue of row 2244 (default since today), not from seeding and not from this row. Without the rescued lines the SIRV set is 48 / 0. Mouse effect of the rescue: see row 2244's addendum.
