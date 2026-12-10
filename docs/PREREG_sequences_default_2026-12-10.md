# PREREG row 2311: is the sequence count among tied copies fit to be a default (2026-12-10)

Registered before either run. User 2026-12-10 ("let's do that and see how it performs"), after row 2306: the one
candidate default is the existing opt-in `RUSTLE_O2_SEQUENCES=1` (IsoCon's test ported, row 1926). Two checks were
named: a mouse tissue, and the gorilla lookup again at today's defaults. Workspace `~/ws/r2311_sequences_default`.

## Current state
RUN 2026-12-10 (job 4595419, 468 s). M1, M3, K2 HOLD; M2 and K1 FAIL. NOT a candidate default: `RUSTLE_O2_SEQUENCES` stays opt-in. See "Outcome". (Registered first as row 2307; another session had taken 2307-2310 minutes earlier, the first job was cancelled before any result and the row renumbered.)

## Seen / not seen
Seen: HG002 twice (rows 1931 / 1933, 2306: nowhere on either haplotype 0.14-0.15, count equal 0.85-0.86); KB3781 on
2026-11-23 (rows 1928-1930: 47 of 107 non-reference sequences nowhere on either haplotype = 0.44, never resolved).
Not seen: the test on any mouse library; KB3781 at today's defaults.

## Runs
- **Mouse testis** (ENCFF211PZS, adult male C57 = the reference strain; `reads/MMU/MMU_testis_mm.bam`, GRCm39,
  GENCODE vM27): `all --no-flag` through the driver with `RUSTLE_O2_SEQUENCES=1`, today's defaults otherwise. An inbred
  animal of the reference strain has no second allele: a kept non-reference sequence is an artefact or a copy the
  reference lacks; a group with more sequences than copies cannot be alleles.
- **Gorilla KB3781** (fibroblast, the T2T individual): the test on the row 2219 run (today's defaults), lookup
  `explain.py` and count check `hap_score.py` of rows 1930 / 1928 unchanged, against KB3781 maternal and paternal.
- `expressed.py` (row 2306) on both tables.

## Bars (mine)
- M1 the stage finishes with the table and the report column; the sequence step adds <= 20 % to the wall of `all`.
- M2 mouse: groups with a non-reference sequence <= 0.15 of the groups with a kept sequence.
- M3 mouse: groups with more sequences than copies <= 0.05.
- K1 gorilla: non-reference sequences nowhere on either haplotype <= 0.20 (judged with >= 50).
- K2 gorilla: count equal to the haplotypes' >= 0.80 of loci x isoforms.
Candidate for a default = all five hold; the switch itself stays the user's decision. Any failure = stays opt-in,
with the failing sample named in the driver's header.

## Predictions (mine)
M1 holds. M2 FAILS (0.15-0.30: collapsed arrays of GRCm39 and residual artefacts). M3 holds. K1 FAILS (0.30-0.45,
as on 2026-11-23: editing and errors were already ruled out then). K2 holds narrowly. So: stays opt-in.

## Limits
One mouse tissue, one gorilla library. The mouse has no assembly of its own here: M2 cannot tell an artefact from a
copy GRCm39 lacks. The strain is "C57" in the ENCODE record; substrain differences from the reference are possible
and would count against M2.

## Correction (2026-12-10, tool fault, statements only)
Same fault of `expressed.py` as in row 2306 (isoform index without the locus read at). Recomputed: **M2 mouse groups
with a non-reference sequence 64 of 275 = 0.233 (in any cell of the group 70 = 0.255): still FAILS.** M3 4 of 275:
still holds. Mouse 320 sequences on 1,082 copies, 271 `at_most_copies`; gorilla 109 on 275, 89 `at_most_copies`. Off
chrY 43 of 151 = 0.285; 39 of the 64 groups keep no reference sequence in their largest cell. SUPERSEDED figures
below: 66 of 275 = 0.240, 357 and 114 sequences, 45 of 151, 36 of the 66. K1, K2 and M1 do not use the tool.
Open items checked the same day (CD99 confirmed, kinds of mouse sequences, count-only default):
`docs/HAPLOTYPES_ON_FAMILY_GRAPHS.md`, "Open items, checked".

## Outcome (2026-12-10; the statement counts are SUPERSEDED by the correction above)
| bar | result | |
|---|---|---|
| M1 stage finishes, table and report column, <= 20 % wall | `all` exit 0, 468 s on 44 threads beside the gorilla jobs; the sequence step 7 s (1.5 %); `tied_sequences` in the report | HOLDS |
| M2 mouse groups with a non-reference sequence <= 0.15 | 66 of 275 = 0.240 | FAILS |
| M3 mouse groups with more sequences than copies <= 0.05 | 4 of 275 = 0.015 | HOLDS |
| K1 gorilla nowhere on either haplotype <= 0.20 | 31 of 70 = 0.443 (best hit 31, lower place 2, partly 6) | FAILS |
| K2 gorilla count equal to the haplotypes' >= 0.80 | 116 of 127 = 0.913 (over 11, under 0); purity 141 of 141 | HOLDS |

Mouse: 368 groups, 509 sequences kept; 357 sequences on 1,082 copies in the 275 groups with a kept sequence; 271
`at_most_copies`. Gorilla: 152 groups, 270 kept; 114 on 275 copies in 93 groups; 89 `at_most_copies`.

Predictions: all five as predicted (M2 0.240 inside 0.15-0.30, K1 0.443 inside 0.30-0.45).

## Reading
The count of sequences is stable everywhere (the number of sequences agrees with the haplotypes' at 0.86-0.91 on HG002
and the gorilla; almost no group shows more sequences than copies), and the step costs seconds. What a NON-REFERENCE
sequence is, is not stable: an inbred mouse of the reference strain shows one in a quarter of its groups, and on the
gorilla 0.44 of them are on neither assembled haplotype, exactly as on 2026-11-23. Today's defaults did not change
that. Fit for a default: the count; not fit: reporting non-reference sequences as the individual's variants.
Not done (deviation from the registration): the failing samples are not named in the driver's header; the driver is a
shared file and was not touched. Not examined: what the 66 mouse groups are (substrain, collapsed arrays, artefacts).

## Looked at after the outcome (2026-12-10, no bar, post hoc)
- Gorilla, by locus (`kb/where.tsv`): X (NC_073247.2) at 11.9 Mb 20 nowhere + 4 partly; X at 62.2 Mb 8 nowhere;
  everywhere else best hit 31, lower place 2, partly 2, nowhere 3 = 0.079 of 38. `ADVISOR_QUESTIONS.md` N4 recorded on
  2026-11-25 that the 0.44 of rows 1929 / 1930 sat at CD99 (pseudoautosomal: one assembled sequence, two alleles in the
  male) and X:62.25 Mb. The 62.2 Mb locus matches; that 11.9 Mb is CD99 was checked afterwards: it is (RefSeq CD99 at 11,949,041-11,999,977). My sentence "never
  resolved" in the "Seen" section above is wrong in that respect.
- Mouse: 124 of 275 groups are on chrY, 21 with a non-reference sequence; off chrY 45 of 151 = 0.298: not a Y effect.
  36 of the 66 groups keep no reference sequence.
Living document for rows 2304, 2305, 2306, 2311: `docs/HAPLOTYPES_ON_FAMILY_GRAPHS.md`.
