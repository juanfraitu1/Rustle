# PREREG row 2105: why the family headline dropped, and what dropping the exon-sharing rule costs (2026-12-04)

Follows row 2104 (`docs/PREREG_family_transfer_2026-12-04.md`). User: "lets figure out what is wrong with the
headlines, also we might need to drop the exon sharing rule". Registered before any run of this row. No default
changes with this row: a default is the user's call.

## Part A: the headline
Row 2104 gave A119b 0.848 / 0.763 where the headline says 0.902 / 0.808 and the run row 2067 scored on 2026-12-02
(`r1920_mono_from_primaries/real_a1`, made 2026-11-23) gives 0.883 / 0.819. Found in the records, before any run:
that run was assembled with `--seed-pool good`; since 2026-11-27 `all` seeds the main assembly from the `own` pool
(row 1984, a precision rule for the assembly; cutoff 0.99 since 2026-12-01). Row 2104's run has 64,061 loci and 1,023
families against 70,255 and 1,321. Row 1984 itself recorded fewer silent copies and a lower thin-copy recall.

Test: `all --seed-pool good --to families` at HEAD on A119b and WTC11 r1, scored as row 2104.
- **A1.** A119b returns to within 0.02 of 0.883 / 0.819 (both numbers).
- **A2.** On both samples recall is higher with `good` than with `own` (row 2104) by at least 0.03.
Holds = the seeding pool is the cause. A1 fails = something else changed too, and the row says how much is left.
Prediction: both hold.

## Part B: the edge rule
Row 2104: the exon-sharing gate drops about 10% of the truth pairs on A119b and 24-37% elsewhere, and the pairs it
drops are older relatives. History that goes with the question: exon sharing replaced the coverage rule after rows
1591 and 1593 (HG002 held out: precision +0.37 at equal recall on edges, families 0.703 / 0.355 against 0.719 / 0.321).

Arms, the `families` stage rerun on row 2104's seven assemblies (copies of the run directories; nothing of row 2104
is rewritten), SEDEF BED as there:
- **S** = row 2104 (share >= 0.5, inflation 2.0), not rerun.
- **C** = `RUSTLE_FAMILY_EDGE_RULE=coverage` (the rule before 2026-11-09: coverage 0.60, inflation 2.8).
- **N** = no edge rule: `RUSTLE_MIN_EXON_SHARE=0.0`, coverage gate off, inflation 2.0.

Claim per arm, on the six samples other than A119b, 5 of 6:
- **B1 (C), B2 (N).** recall >= S + 0.03 and precision_wide >= S - 0.02.
An arm that holds is a CANDIDATE to replace the rule (to be confirmed, then the user's call). An arm that fails is
reported with its trade (true pairs gained per false pair added).
Prediction: both fail on precision; N gains recall on every sample, C on few.

## Limits
Same samples as row 2104 (no sample is unseen); gorilla on the protein-hit truth; one run per arm; N is a relaxation
of a gate (a class closed on A119b and HG002 before), run here because the user asks what dropping the rule costs.

## Current state
Run 2026-12-04 (jobs 4545841, 4545842, 4545843; about 2.2 node-hours). Every arm's log shows its own edge rule.

**A1 HOLDS, A2 FAILS (predicted: both hold; wrong on A2).**

| sample | seeding | pred pairs | hit | false | precision | recall |
|---|---|---|---|---|---|---|
| A119b | `own` (row 2104) | 1633 | 1385 | 248 | 0.848 | 0.763 |
| A119b | `good` | 1977 | 1726 | 251 | 0.873 | 0.804 |
| WTC11 r1 | `own` (row 2104) | 199 | 146 | 53 | 0.734 | 0.453 |
| WTC11 r1 | `good` | 194 | 142 | 52 | 0.732 | 0.407 |

A119b with `good` seeding is within 0.02 of 0.883 / 0.819 (0.010 and 0.015 below). The seeding change explains
most of the drop on A119b (+341 true pairs for +3 false). On WTC11 r1 the same change gives nothing: recall
0.407 against 0.453 (the truth denominator grows, the hits do not). So the seeding is an A119b effect, not the
reason the other samples are low. HG002 with `good` seeding was not run: its earlier 0.912 / 0.734
(`r1931`) against 0.749 / 0.425 is NOT explained by this row.

**B1 FAILS (on recall; predicted to fail on precision: wrong reason). B2 FAILS (2 of 6; as predicted).**

precision_wide / recall, and hit / false counts:

| sample | S share (row 2104) | C coverage | N no rule |
|---|---|---|---|
| A119b | 0.853 / 0.763 (1385 / 248) | 0.880 / 0.700 (1272 / 175) | 0.698 / 0.788 (1431 / 661) |
| HG002 | 0.770 / 0.425 (182 / 61) | 0.774 / 0.313 (134 / 43) | 0.574 / 0.650 (278 / 234) |
| WTC11 r1 | 0.764 / 0.453 (146 / 53) | 0.796 / 0.363 (117 / 35) | 0.479 / 0.624 (201 / 258) |
| WTC11 r2 | 0.744 / 0.496 (139 / 56) | 0.831 / 0.482 (135 / 37) | 0.435 / 0.657 (184 / 290) |
| WTC11 r3 | 0.767 / 0.494 (156 / 54) | 0.802 / 0.399 (126 / 36) | 0.517 / 0.636 (201 / 217) |
| OR6737 | 0.276 / 0.520 (229 / 600) | 0.274 / 0.414 (182 / 490) | 0.261 / 0.639 (281 / 849) |
| KB3781 | 0.287 / 0.440 (95 / 243) | 0.340 / 0.389 (84 / 172) | 0.279 / 0.630 (136 / 408) |

- C (coverage rule): recall is LOWER than exon sharing on all seven samples, precision equal or a little higher.
  It is not a way to recover recall.
- N (no rule): recall rises by 0.12 to 0.23 on the six samples, to 0.62 - 0.66 everywhere. Precision falls by
  0.20 to 0.31 on the four human samples and by 0.01 to 0.02 on the two gorillas (which pass both bars).
  True pairs gained per false pair added: HG002 96 / 173, WTC11 55 / 205, 45 / 234, 45 / 163, OR6737 52 / 249,
  KB3781 41 / 165, A119b 46 / 413.

Reading: the exon-sharing rule is what holds the recall down off A119b, and it is also what holds the human
precision up. Dropping it is not a candidate. Nothing between "half the exons" and "none" was tested here
(thresholds are a closed class without a held-out design).

Not checked: HG002 with `good` seeding.

## After the fact (2026-12-04, descriptive, from the files of rows 2104 / 2105; no bar)
**Where the `good` seeding gain on A119b comes from.** 343 true pairs gained, 2 lost. By gene name: TSPY 222,
GAGE 48, SPDYE 35, CT45 / CT47 20, VCX 4, PRR 4, PAGE 3. These are testis-expressed tandem arrays; their copies
get a model only when a secondary alignment may seed a locus (members with secondary records only that have a
model: 10 with `own`, 28 with `good`; 26 of the 28 are placed). The A119b headline difference is therefore a
few big arrays of a testis sample, mostly one (TSPY).
**Why WTC11 r1 gains nothing.** Its `good` run gains 6 pairs (NBPF, RGPD) and loses 10 (NPIPB, NPIPA); 3 more
secondary-only members get a model (6 -> 9). Truth pairs in reach rise from 322 to 349, and all the new ones
stop at the exon-sharing gate (`low_share` missed 98 -> 128). An iPSC line does not express the testis arrays.
**What the pairs added by dropping the rule (arm N) are.** Added false pairs / of which related at some level
(Compara any level, same HGNC group or same symbol) / of which older relatives at the wide level:
A119b 413 / 281 / 22; HG002 173 / 130 / 11; WTC11 205 / 144 / 13, 234 / 94 / 16, 163 / 91 / 10;
OR6737 249 / 178 / 14; KB3781 165 / 128 / 14. So 40 - 78% of the added false pairs are related genes that the
truth level does not count as one family, 5 - 9% are older relatives by the wide level, the rest unrelated.
Thresholds between 0.5 and 0: row 2109.
