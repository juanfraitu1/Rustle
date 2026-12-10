# Row 2247: looser sub-chain collapse ratio and retained-intron ratio on today's defaults (2026-12-09)

User 2026-12-09: try to improve the sub-chain collapse and the retained-intron ratio (after row 2246: each of the two
rules drops 4 true SIRV isoforms). Both ratios were set on earlier defaults: sub-chain 0.3 in row 1810 (0.7 before),
retained-intron 10 kept in row 1745 (relaxing failed its cost bar). Asked for again by the user, on today's defaults
(no-cut seeding, fraction rescue 0.2).

## Arms (whole `assemble` runs through the driver, one switch each)

| arm | switch |
|---|---|
| base | nothing set (sub-chain 0.3, retained-intron 10) |
| I2 | `RUSTLE_POLISH_ISM_RATIO=0.2` (a contained chain is kept from 0.2 x its container's reads) |
| I1 | `RUSTLE_POLISH_ISM_RATIO=0.1` |
| R20 | `RUSTLE_POLISH_RETAINED_RATIO=20` (dropped only when the retained intron has 20 x the reads) |
| R50 | `RUSTLE_POLISH_RETAINED_RATIO=50` |

Samples: mouse ES with SIRV, mouse cortex, WTC11 r3, chimpanzee testis. None is unseen; an arm that passes would still
need a confirming run before any default changes, and the default is the user's call.

Bars, per arm against base on `PREFIX.final.gtf`:
- S1 SIRV: more correct spliced chains, no wrong chain.
- S2 each of the four samples: exact annotated chains not fewer, precision not lower by more than 0.005.

Predictions: I2 and I1 gain 1-3 SIRV chains but fail S2 (the rule's drops are 1-2% annotated, so every chain let back
costs precision; I1 by more than 0.02). R20 and R50 hold S2 (the rule drops few chains) and gain 0-2 SIRV chains: the
four dropped SIRV isoforms have 18-396 reads beside introns with thousands, so a ratio of 20 may free one or two and 50
most; R50 is the arm most likely to pass both bars.

## Outcome (2026-12-09)

Final GTF, exact annotated chains / multi-exon transcripts (precision); SIRV = correct / wrong (the cortex library
carries SIRV too):

| arm | mouse ES | mouse cortex | WTC11 r3 | chimpanzee testis | SIRV ES | SIRV cortex |
|---|---|---|---|---|---|---|
| base | 17,343 / 44,859 (0.3866) | 15,566 / 30,207 (0.5153) | 25,832 / 44,857 (0.5759) | 20,468 / 47,441 (0.4314) | 48 / 0 | 44 / 0 |
| I2 sub-chain 0.2 | 17,391 (0.3861) | 15,605 (0.5150) | 25,885 (0.5744) | 20,479 (0.4287) | 48 / 0 | 44 / 0 |
| I1 sub-chain 0.1 | 17,495 (0.3858) | 15,650 (0.5143) | 25,943 (0.5719) | 20,479 (0.4251) | 48 / 0 | 44 / 0 |
| R20 retained 20 | 17,417 (0.3822) | 15,612 (0.5039) | 25,893 (0.5693) | 20,484 (0.4274) | 50 / 0 | 46 / 0 |
| R50 retained 50 | 17,556 (0.3720) | 15,657 (0.4882) | 25,945 (0.5560) | 20,502 (0.4229) | 51 / 0 | 48 / 0 |

- I2: S1 FAILS (no SIRV chain gained); S2 holds (+0.05% to +0.3% chains, precision -0.0003 to -0.0027).
- I1: S1 FAILS; S2 FAILS on chimpanzee (-0.0063).
- R20: S1 holds (+2 SIRV chains in both libraries, none wrong); S2 FAILS on cortex (-0.0114) and WTC11 r3 (-0.0066).
- R50: S1 holds (+3 / +4); S2 FAILS on all four (-0.0085 to -0.0271).

No arm passes both bars. Predictions wrong in both directions: the sub-chain ratio frees no SIRV isoform even at 0.1
and is cheaper than predicted; the retained-intron ratio frees the SIRV isoforms as predicted but costs more precision
than predicted (it lets back 500-1,900 chains per sample that are 3-10% annotated). Nothing changed.
