# Pre-registration: read-end rescue without internally primed ends (register 2262, 2026-12-09)

Workspace `r2262_end_rescue_depth`. Follows row 2255 (`docs/PREREG_end_rules_sirv_2026-12-09.md`).

## Why
The 12-sample page rerun showed that rule A of the read-end rescue (default since today) keeps 2,100 to 4,800
chains on fibroblast / cell-line samples, nearly none annotated, at -0.007 to -0.014 RefSeq precision.

## Step 0 (seen: HG002, PTR_AG18354, PPY_AG05252; mouse heart / adrenal / testis; WTC11 r1)
Scripts `bins.py`, `side.py`. Own reads (5 to 50+) and the share of the container's reads do not separate
annotated from unannotated chains. The side does: on the three deep samples 4,000 of 4,700 / 2,160 of 2,190 /
2,050 of 2,075 kept chains have their 3' end inside the container's intron, and most of those (3,798 / 1,655 /
1,801) are followed in the genome by >= 12 A in the next 20 nt, i.e. internal priming at an A-rich stretch
(annotated: 22 / 4 / 4). Every SIRV chain the rescue recovers (7 on the three mouse tissues) has its 5' end
in the intron and is untouched. On the mouse tissues and WTC11 r1 the A-rich class is small (2, 34, 0, 8 chains).

## Rule tested
A' = rule A, except: a chain whose 3' end lies >= 20 bp inside the container's intron and has >= 12 A in the
20 genome nt after that end (transcript strand) is not rescued. Rule B unchanged. Thresholds fixed here.

## Test (unseen for this rule: PPA_PR00251, GGO_KB3781, PAB_AG06213, A119b; mouse ES, cortex; SIRV of heart / adrenal / testis rerun through the tool)
- P1: A' removes >= 60% of the chains rule A adds on each of PPA_PR00251, GGO_KB3781, PAB_AG06213.
- P2: with A' + B the RefSeq precision loss against no rescue is <= 0.004 on each of the four unseen ape / human samples.
- P3: SIRV found / wrong unchanged on mouse heart, adrenal, testis (48 / 51 / 44, none wrong).
- P4: of the annotated chains rule A adds, A' loses <= 30% summed over the four unseen samples.
Bar: P1, P2, P3 hold -> A' is proposed to the user as the default form of the rescue; P4 is reported either way.

## Outcome (2026-12-09, job 4591372, `r2262_end_rescue_depth/t/*/score.txt`)

Distinct multi-exon chains / RefSeq matches / precision; none = no read-end rescue, A = today's default, A' = with the filter.

| Sample | none | A | A' | rule-A chains A -> A' |
|---|---|---|---|---|
| PPA_PR00251 | 71,191 / 19,398 / 0.2725 | 73,836 / 19,422 / 0.2630 | 71,459 / 19,404 / 0.2715 | 2,612 -> 235 |
| GGO_KB3781 | 57,427 / 24,341 / 0.4239 | 58,720 / 24,361 / 0.4149 | 57,837 / 24,352 / 0.4210 | 1,258 -> 375 |
| PAB_AG06213 | 54,418 / 23,168 / 0.4257 | 55,325 / 23,191 / 0.4192 | 54,800 / 23,189 / 0.4232 | 885 -> 360 |
| A119b | 152,114 / 35,840 / 0.2356 | 154,882 / 35,922 / 0.2319 | 152,903 / 35,915 / 0.2349 | 2,759 -> 780 |
| mouse ES | 44,859 / 17,343 / 0.3866 | 45,301 / 17,480 / 0.3859 | 45,291 / 17,475 / 0.3858 | 435 -> 425 |
| mouse cortex | 30,207 / 15,566 / 0.5153 | 30,284 / 15,601 / 0.5152 | 30,253 / 15,590 / 0.5153 | 78 -> 47 |
| mouse heart | 21,394 / 12,990 / 0.6072 | 21,427 / 13,008 / 0.6071 | 21,425 / 13,007 / 0.6071 | 34 -> 32 |
| mouse adrenal | 23,283 / 14,218 / 0.6107 | 23,384 / 14,261 / 0.6099 | 23,350 / 14,246 / 0.6101 | 103 -> 69 |
| mouse testis | 28,049 / 10,257 / 0.3657 | 28,117 / 10,277 / 0.3655 | 28,117 / 10,277 / 0.3655 | 71 -> 71 |

- P1 FAILS on one sample: removed 91% (PPA_PR00251), 70% (GGO_KB3781), 59% (PAB_AG06213; bar 60%).
- P2 holds: precision loss against no rescue 0.0010, 0.0029, 0.0025, 0.0007 (bar 0.004; with A it was 0.0095, 0.0090, 0.0065, 0.0037).
- P3 holds: SIRV heart 48, adrenal 51, testis 44, cortex 47, none wrong, identical to A.
- P4 holds: annotated chains added by A on the four unseen samples 149, by A' 113 (24% lost; mouse adrenal loses 15 of 43).
- Also seen: on mouse ES rule A itself (with or without the filter) adds 6 SIRV chains and one wrong one (55 / 54); ES was a design sample of row 2255.

By the registered bar (P1, P2, P3) the rule does not pass: P1 misses by under one point on one sample. The precision
claim it was built for (P2) holds on all four. Whether A' becomes the default form is the user's call.
Tool: `tools/end_rescue.py --fasta GENOME.fa` (not wired into the driver yet).

## DEFAULT (user, 2026-12-09)
The filter is part of the read-end rescue by default: `final_end_rescue` passes `--fasta`; `RUSTLE_END_RESCUE_PRIMED=1`
gives the form of row 2255 (no filter).

## Side check: the same signal on one-read models (row 2250), `onepa.py`
One-read models at score >= 0.15, annotated share by A count in the 20 nt after the 3' end: mouse heart 0.29 (< 6 A)
v 0.46 (>= 12 A), adrenal 0.29 v 0.32, testis 0.32 v 0.50, gorilla testis 0.34 v 0.33. No separation: internal
priming does not explain the precision cost of one-read models. Not pursued.

Driver check (job 4591405, mouse adrenal, defaults): 69 sub-chain + 3 retained-intron chains kept, 23,350 chains / 14,246 matched / 0.6101, SIRV 52 / 51: identical to the test. Driver tests 31 + 10 + 41 pass.
