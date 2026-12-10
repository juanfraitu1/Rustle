# Row 2255: read-end rules that spare chains from the sub-chain and retained-intron rules (2026-12-09)

User goal 2026-12-09: empirical rules that add the lost SIRV isoforms without giving up much precision, for the
retained-intron and sub-chain rules; work backwards from the reads.

## Step 0 (row 2248, workspace `r2248_sirv_backwards`; `trace.py`, `feat.py`, `tab.py`)

Mouse ES: of 60 spliced SIRV chains 12 are missing. Read back from the primary reads:

| isoform | own exact reads | what stops it |
|---|---|---|
| SIRV107 | 29 | two non-canonical splice sites (CT-AC, CT-AG): junction gate |
| SIRV511 | 392 | donor 6 bp from SIRV506's: never a candidate (junction merge within 10 bp) |
| SIRV503 | 1 | no reads of its own: it differs from longer isoforms only by its two ends |
| SIRV303 | 716 | layered sub-chain rule; the model start (most extended read, 1946) is 18 bp outside the true start (1964, also the median read start) and so looks like the container's start (1944) |
| SIRV405, 506 | 88, 330 | sub-chain rule; ends in container exons, reads end on the true ends |
| SIRV606, 608 | 180, 178 | sub-chain rule; first exon starts inside an intron of the container (not a truncation) |
| SIRV204, 501, 607, 611 | 18, 111, 396, 220 | retained-intron rule; 607 and 611 are short isoforms whose last exon covers an intron of the long one |

Eleven of twelve have full-length reads: the assembler can form them and a rule removes them; only SIRV503 cannot be
formed from full-length reads.

Read-end features of what the two rules drop (development: mouse ES, mouse cortex, WTC11 r3, chimpanzee testis;
annotated / dropped):

| rule and feature | SIRV ES | SIRV cortex | ES | cortex | WTC11 r3 | chimpanzee |
|---|---|---|---|---|---|---|
| sub-chain, all | 4 / 159 | 4 / 19 | 0.06 | 0.09 | 0.02 | 0.01 |
| sub-chain, A: end >= 20 bp inside a container intron, >= 5 exact reads, >= 0.8 of them ending within 10 bp at the shorter side | 3 / 3 | 1 / 1 | 133 / 432 | 35 / 77 | 44 / 178 | 7 / 188 |
| sub-chain, >= 20 exact reads, >= 0.9 tight | 4 / 5 | 0 / 0 | 47 / 210 | 13 / 72 | 12 / 81 | 0 / 49 |
| retained-intron, all | 4 / 5 | 4 / 4 | 0.07 | 0.05 | 0.06 | 0.02 |
| retained-intron, B: >= 20 exact reads, >= 0.9 of them starting AND ending within 10 bp of the commonest start / end | 3 / 4 | 2 / 2 | 5 / 11 | 0 / 0 | 0 / 6 | 0 / 0 |

## Rules (fixed before the test runs)

- A (sub-chain): a chain the sub-chain rule dropped is kept when its end on a side where it is shorter than its
  strongest container lies >= 20 bp inside an intron of that container, it has >= 5 exact primary reads, and >= 0.8 of
  them end within 10 bp of the commonest end on every side where it is shorter.
- B (retained intron): a chain the retained-intron rule dropped is kept when it has >= 20 exact primary reads and
  >= 0.9 of them start and end within 10 bp of the commonest start and end.
Kept chains are appended to the final GTF unless already in it. Arms: A, and A + B.

## Test (unseen for these rules; runs of row 2250, today's defaults)

Mouse heart, adrenal, testis (each with SIRV), gorilla testis OR6737, WTC11 r1.

Bars:
- E1 SIRV: more correct chains in at least two of the three libraries; arm A adds no wrong chain, arm A + B at most one
  per library.
- E2 each of the five samples: exact annotated chains not fewer, precision not lower by more than 0.003.

Predictions: A adds 1-3 SIRV chains per library and none wrong; on real chains +0.1% to +0.8% at -0.000 to -0.002.
A + B adds 2-3 more SIRV chains and one wrong chain in one library; on real chains almost nothing more (0-11 chains).
Not covered by any rule here: SIRV107 (junction gate), SIRV511 (junction merge), SIRV303 (model start), SIRV503.

## Amendment 1 (2026-12-09, written before the runs): the three isoforms no rule above covers

Formation checks on the SIRV-only reads (`r2248_sirv_backwards/form/`): SIRV107 is formed with
`RUSTLE_JUNCTION_MAJORITY=1` (non-canonical sites allowed); SIRV511 is formed with `RUSTLE_POLISH_JUNCTION_RATIO=0` or
`=30` (default 20: a junction within reach of one with 20 x its reads is removed; here 9,549 against 392 reads = 24 x);
the junction merge (`RUSTLE_POLISH_JUNCTION_SNAP=off`) changes nothing. SIRV303 is formed and then removed by the layered
sub-chain rule because its model start is the most extended read.

Arms (whole assemblies, one switch each, against `base` of row 2247; mouse ES + SIRV, mouse cortex + SIRV, WTC11 r3,
chimpanzee testis; all four seen before):
- J30 `RUSTLE_POLISH_JUNCTION_RATIO=30`
- MAJ `RUSTLE_JUNCTION_MAJORITY=1`
- TSS `RUSTLE_POLISH_TSS_END=median` (model 5' end = median read start, register 1487)

Bars per arm: SIRV more correct chains in at least one library and no wrong chain added; each sample: exact chains not
fewer and precision not lower by more than 0.003.
Predictions: J30 gains SIRV511 in ES (the ratio differs per library, so maybe not in cortex) and costs little
(-0.000 to -0.002); MAJ gains SIRV107 but fails the precision bar (non-canonical junctions are mostly errors on real
reads); TSS: uncertain whether SIRV303 returns (the layered rule compares ends within 10 bp; the median start is 20 bp
inside), precision within the bar.

## Outcome (2026-12-09)

Rules A and B (workspace `r2255_end_rules`; final GTF, exact annotated chains / multi-exon transcripts (precision);
SIRV = correct / all spliced chains emitted):

| sample | base | A | A + B | SIRV base | SIRV A | SIRV A + B |
|---|---|---|---|---|---|---|
| mouse heart | 12,990 / 21,394 (0.6072) | 13,008 / 21,427 (0.6071) | 13,008 / 21,427 (0.6071) | 45 / 45 | 46 / 46 | 48 / 48 |
| mouse adrenal | 14,218 / 23,283 (0.6107) | 14,261 / 23,383 (0.6099) | 14,261 / 23,384 (0.6099) | 46 / 47 | 49 / 50 | 51 / 52 |
| mouse testis | 10,257 / 28,049 (0.3657) | 10,277 / 28,117 (0.3655) | 10,277 / 28,117 (0.3655) | 41 / 41 | 44 / 44 | 44 / 44 |
| gorilla testis OR6737 | 24,792 / 60,306 (0.4111) | 24,796 / 60,732 (0.4083) | 24,796 / 60,742 (0.4082) | | | |
| WTC11 r1 | 25,413 / 43,185 (0.5885) | 25,453 / 43,371 (0.5869) | 25,453 / 43,377 (0.5868) | | | |

E1 holds for both arms (SIRV +1 / +3 / +3 with A, +3 / +5 / +3 with A + B; no wrong chain added; the one wrong chain in
adrenal is in the base). E2 holds for both arms on all five (largest loss -0.0029, gorilla, where rule A keeps 426
chains of which 4 are in RefSeq). Predictions right; no wrong SIRV chain came with B, against my expectation of one.
Wired as OPT-IN `RUSTLE_END_RESCUE=1` (`tools/end_rescue.py`, driver step `final_end_rescue`, tags `rescued "ends_ism"`
/ `"ends_ret"`); through the driver on mouse heart it gives the test's result (34 + 2 chains, SIRV 48 / 48); driver
tests 31 + 10 + 41 pass. Default = the user's call.

## Amendment 1, outcome

| arm | mouse ES | mouse cortex | WTC11 r3 | chimpanzee | SIRV ES | SIRV cortex |
|---|---|---|---|---|---|---|
| base | 17,343 / 44,859 (0.3866) | 15,566 / 30,207 (0.5153) | 25,832 / 44,857 (0.5759) | 20,468 / 47,441 (0.4314) | 48 / 48 | 44 / 44 |
| J30 junction ratio 30 | 17,373 (0.3837) | 15,581 (0.5121) | 25,926 (0.5743) | 20,512 (0.4309) | 49 / 51 | 45 / 46 |
| MAJ non-canonical allowed | 17,345 (0.3715) | 15,583 (0.4973) | 25,893 (0.5675) | 20,501 (0.4246) | 48 / 49 | 44 / 45 |
| TSS median start | 17,315 (0.3870) | 15,547 (0.5158) | 25,809 (0.5766) | 20,458 (0.4325) | 48 / 48 | 44 / 44 |

All three FAIL. J30 gains SIRV511 but adds two wrong SIRV chains in ES and one in cortex, and costs -0.0032 on cortex.
MAJ costs -0.007 to -0.018 and gains no SIRV chain in the whole library. TSS does not bring SIRV303 back and loses
10-28 exact chains. So SIRV107, SIRV511 and SIRV303 can each be formed (the switch is known) but not at an acceptable
cost; SIRV503 has no read of its own.

## DEFAULT (user, 2026-12-09)

`RUSTLE_END_RESCUE` unset = 1 (rules A + B); `=0` = off. The one-read rule of row 2250 stays opt-in (user, same day).

## Addendum 2026-12-09: twelve-sample rerun for the comparison page (after the default switch)

Not a pre-registered test; a by-product of rerunning the 12 page samples with the read-end rescue on.
The rescue keeps 126 to 4,787 chains per sample (HG002 4,787; A119b 2,772; PPA_PR00251 2,772;
PPY_AG05252 2,648; testis apes 126 to 435). Precision against RefSeq falls by 0.001 to 0.004 on the
testis samples and A119b, and by 0.007 to 0.014 on the fibroblast / cell-line samples (HG002 0.3081 ->
0.2950, PTR_AG18354 0.4202 -> 0.4066, PPY_AG05252 0.3801 -> 0.3669), which is larger than the <= 0.003
measured in the test of row 2255. Against CAT: +25 to +489 matched chains, precision down by up to 0.006.
Table: workspace `artifact_merge_2026-12-09/report.v1_v2.txt`. The default is unchanged; whether it stays
on deep samples is the user's call.
