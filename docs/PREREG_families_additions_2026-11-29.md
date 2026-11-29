# PREREG: do the transcripts added after the assembly belong in the families stage? (row 1996, 2026-11-29)

Found on 2026-11-29 (row 1995): the families stage reads `PREFIX.families.gtf`, written by the assembler; the clean one-read
chains (row 1990), the second models (row 1993) and the moved ends (row 1992) exist only in `PREFIX.gtf`. My "families
identical" checks of rows 1990 and 1992-1994 were empty. The user asked for the real test.

## Test
Opt-in `RUSTLE_FAMILIES_ADDITIONS=1`: the one-read chains and second models are also appended to `PREFIX.families.gtf`
(ends are not carried over). WTC11 r1 and r2 (human, Compara truth through CAT) and gorilla KB3781; `all --to families`
with the switch off and on; `bench/denovo_eval/pairscore.py` (coding pairs, level simiiformes) and the family tables.
- **Q1:** pair precision and pair recall are each not lower by more than 0.005 on every library.
- **Q2:** at least 99% of the families (>= 2 copies) of the run without the switch are contained whole in one family of the
  run with it (unchanged or grown); none is lost.
- **Q3 (reported):** families and copies gained, and how many added transcripts become a copy of a family.
Prediction: Q1 holds with changes under 0.002 either way; Q2 holds; a few tens of one-read loci join families.

## Result (job 4521898)
| library | added transcripts given to the families stage | pair precision off -> on | pair recall off -> on | hits / false | families >= 2 copies | copies |
|---|---|---|---|---|---|---|
| WTC11 r1 | 2,456 | 0.740 -> 0.750 | 0.454 -> 0.464 | 154 / 54 -> 159 / 53 | 171 -> 172 | 751 -> 754 |
| WTC11 r2 | 1,921 | 0.669 -> 0.708 | 0.426 -> 0.484 | 109 / 54 -> 138 / 57 | 177 -> 176 | 789 -> 796 |
| gorilla KB3781 | 2,806 | 0.366 -> 0.366 | 0.227 -> 0.227 | 15 / 26 -> 15 / 26 | 260 -> 264 | 724 -> 737 |
(The truth pairs grow with the switch on WTC11, 339 -> 343 and 256 -> 285: more genes count as expressed.)
- **Q1 HOLDS, better than predicted on human:** precision and recall rise on both WTC11 libraries (+0.010 / +0.010 and
  +0.039 / +0.058) and do not move on the gorilla.
- **Q2 FAILS on WTC11 by its bound (99%):** families of the run without the switch kept whole 167 of 171 (97.7%) and 171 of
  177 (96.6%); KB3781 259 of 260, and that one only changed a locus boundary. What happened to the others: WTC11 r1 one
  family split in two, three lost one locus; WTC11 r2 one split, one lost a locus, two two-copy families gone, two only
  changed a locus boundary.
- **Q3:** added transcripts that become a copy row of a family: 2, 10, 10. The effect comes less from new members than from
  loci and their representatives changing where a one-read chain or a second model is added.
State: opt-in `RUSTLE_FAMILIES_ADDITIONS=1`; default off (user's call). Not tested: planted families, the label stage and
the family mode with the switch on; ends are still not carried into `PREFIX.families.gtf`.
