# PREREG row 2144: set aside families made of one interspersed repeat (2026-12-05)

User /goal (false pairs accounted for), step 1. Hand reading of the same day: on WTC11 r1 one stage family of 93
loci (MCL0) is a HERV-H / LTR7 family and gives a third of the sample's false pairs. Written before any other
sample is looked at with this tool. `bench/o2_truth/repeat_families.py` at the commit of this document; workspace
`r2144_repeat_families`; track = public `chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed` (md5 a08290b8...e5).

## Rule (frozen; fixed on WTC11 r1 only)
Repeat classes LINE, SINE, LTR, DNA, Retroposon. A member is REPEAT-MADE when one repeat family (RepeatMasker's
family column: ERV1, L1, Alu ...) covers >= 0.5 of its exon bases. A gene family of >= 3 members is SET ASIDE, whole,
when **at least a third of its members are repeat-made by the same repeat family**. No member is ever removed from
a family that stays (member filters are closed); the family tables are not changed, the rule writes a second table.
How the bar was set, openly: "most exon BASES of the family are one repeat" does not describe MCL0 (HERV-H + LTR7
are 0.34 of its exon bases: the transcripts start in the repeat and run on into unique sequence). On r1 the member
statistic is 1.00, 1.00, 1.00, 0.77, 0.60, **0.44 (MCL0)**, then 0.29, 0.25, 0.17 and 0 for the rest of the families
with >= 3 members; a third sits in that gap. MCL0 is the lowest family above it.
Development (r1, not evidence): 6 families set aside (156 members: MCL0 93, MCL1 44, both ERV1), false pairs
52 -> 36, true pairs 108 -> 108, precision 0.675 -> 0.750.

## Judged on WTC11 r2, r3 (gain) and A119b, HG002 (harm)
- **H1:** precision >= stage + 0.04 on WTC11 r2 and r3 (`pairscore.py`, default level). Predicted: holds.
- **H2:** no true pair lost on any of the four samples. Predicted: holds on WTC11; uncertain on A119b.
- **H3 (HERV-H checked directly):** on r2 and on r3 the family holding the nine-gene cluster (OR52A1, TFPI, TRDN,
  RPL39L ...) is set aside, its common repeat family is ERV1, and HERVH-int + LTR7 are the two repeat NAMES with
  most exon bases in it. Predicted: holds.
Headline = H1 and H2 and H3. Described: families set aside on A119b and HG002, with their repeat family.

## Limits stated beforehand
The bar comes from one cell line and the gain can only show on that line; A119b and HG002 can only show harm. Human
only (the track). A real gene family of repeat origin (a domesticated element) would be set aside too. Whether this
becomes an opt-in or a default is the user's call.

## Result (2026-12-05): headline FAILS on H2; H1 and H3 hold
| sample | precision stage -> rule | false pairs | true pairs | families set aside (members) |
|---|---|---|---|---|
| WTC11 r2 | 0.713 -> 0.766 | 56 -> 41 | 139 -> 134 | 11 (159) |
| WTC11 r3 | 0.711 -> 0.758 | 50 -> 39 | 123 -> 122 | 11 (185) |
| A119b | 0.883 -> 0.884 | 235 -> 232 | 1779 -> 1764 | 88 (521) |
| HG002 | 0.912 -> 0.917 | 67 -> 63 | 694 -> 694 | 29 (248) |
- **H1 holds** (+0.053, +0.047). **H3 holds**: on r2 and r3 the cluster's family is MCL0 (97 / 103 loci), set aside
  (share 0.485 / 0.427, ERV1); its exon bases by repeat name: HERVH-int 92 kb / 130 kb, LTR7 30 kb / 33 kb, next 4 kb / 6 kb.
- **H2 FAILS** on three of four samples. True pairs lost: r2 5 (ZNF595 / 141 / 718 / 732), r3 1 (ZNF737 / ZNF66),
  A119b 15 (POTEB / C / D / E / G / H / M 10, CSAG1 / 2 / 3 3, TPTE / TPTE2, ZNF676 / ZNF728), HG002 0.
  I predicted H2 "uncertain on A119b": it fails there and on WTC11 too, which I predicted would hold.
Reading: the HERV-H family is found and removed as intended, but the bar of a third also catches real gene families
whose exons carry one repeat (KRAB zinc fingers, POTE, CSAG). On A119b the rule sets 88 families aside (62 by L1) for
three false pairs and fifteen true ones. A higher bar would spare them and lose MCL0 (0.43 - 0.49), the one family the
rule was for; so the rule as a general filter is not offered. What stands: one family per WTC11 run, named by its
repeat (HERVH-int + LTR7), holds 15 / 11 of 56 / 50 false pairs. Not tested: setting aside by repeat NAME (HERV-H
only), which would be a rule written for one cell line.
