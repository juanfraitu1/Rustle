# PREREG: the 12 SIRV spike-ins Rustle does not report (row 2220, 2026-12-08; first written as 2219, a number another session took the same hour)

User question: 48 of the 60 spliced SIRV spike-ins of the mouse ES library are reported, none false. Which rule removes the other 12,
and can a rule be loosened to find them, or is it a trade against false transcripts?

Workspace `r2220_sirv_missing`. Written after step 0 and before any whole-library run.

## Step 0 (done, SIRV contigs only; the SIRV-only run reproduces the whole-library chains, 50 in `x.gtf`, 48 in `x.final.gtf`)

First cause per missing chain (`bench/rival_missing/why_missing.py`, truth as the rival):
retained-intron filter 4 (SIRV204, 501, 607, 611); sub-chain rule 3 (SIRV405, 606, 608); junction gate 1 (SIRV107, one intron refused);
junction snap 1 (SIRV511); final layers 2 (SIRV303, 506); one read 1 (SIRV503).

Arms on the SIRV contigs, `x.gtf` chains / correct / false: base 50 / 50 / 0; `RUSTLE_POLISH_RETAINED_RATIO` 20: 52 / 52 / 0; 50: 53 / 53 / 0;
200 or 0 (off): 54 / 54 / 0; `RUSTLE_POLISH_ISM_RATIO` 0.2: 51 / 50 / 1; 0.1: 55 / 53 / 2; 0.05: 58 / 53 / 5; 0: 63 / 53 / 10;
junction snap off: 50 / 50 / 0 (SIRV511 not recovered).

## Test

Arms: R10 (default), R50, R0 = `RUSTLE_POLISH_RETAINED_RATIO` 10 / 50 / 0, stage `assemble`, everything else default.
Datasets (`r1880_ranked_vs_rivals/sets.tsv`): fly and mouse simulated, mouse ES, mouse heart, gorilla OR6737.
Measure: multi-exon intron chains of `x.final.gtf` and `x.gtf`, reported / correct / precision (curve.load, as row 1880).

Claims, for R0 and R50 against R10 on `x.final.gtf`:
- C1 the SIRV gain carries over: correct chains do not fall on any dataset.
- C2 no trade: precision falls by at most 0.002 on every dataset.
- C3 on the three real libraries the added chains are annotated at least as often as the arm's whole output (added precision >= R10's precision).
An arm is a candidate default only if C1, C2 and C3 hold; otherwise the answer is "a trade", with its size.

Known limit, stated before the run: the simulated reads contain no retained introns, so the simulated sets can only show that the
filter is not needed there; the cost side rests on the real libraries, where "wrong" means unannotated.

Prediction (mine): C1 holds; C2 fails on the real libraries (retained introns are common in real reads); C3 fails.

The sub-chain rule is not re-tested here: its ratio was set by rows 1793 / 1800 / 1810 (0.3 default, 0.1 the non-primate choice);
step 0 shows 0.1 finds three more spike-ins and two false ones.

## Result (2026-12-08, job 4565142, all 15 assemblies exit 0; `score.py`)

`PREFIX.final.gtf`, distinct multi-exon chains; R10 = default, R50 = ratio 50, R0 = filter off.

| dataset | arm | reported | correct | precision | added v R10 | of them correct | lost (correct) |
|---|---|---|---|---|---|---|---|
| fly, simulated | R10 | 6,938 | 6,762 | 0.9746 | | | |
| | R50 | 6,954 | 6,777 | 0.9745 | 16 | 15 | 0 |
| | R0 | 6,955 | 6,778 | 0.9746 | 17 | 16 | 0 |
| mouse, simulated | R10 | 25,826 | 25,141 | 0.9735 | | | |
| | R50 | 26,436 | 25,728 | 0.9732 | 612 | 588 | 2 (1) |
| | R0 | 26,488 | 25,777 | 0.9732 | 664 | 637 | 2 (1) |
| mouse ES, real | R10 | 41,631 | 17,092 | 0.4106 | | | |
| | R50 | 43,987 | 17,306 | 0.3934 | 2,373 | 215 (0.091) | 17 (1) |
| | R0 | 44,807 | 17,322 | 0.3866 | 3,196 | 231 (0.072) | 20 (1) |
| mouse heart, real | R10 | 21,167 | 12,949 | 0.6118 | | | |
| | R50 | 21,402 | 12,997 | 0.6073 | 235 | 48 (0.204) | 0 |
| | R0 | 21,429 | 12,999 | 0.6066 | 262 | 50 (0.191) | 0 |
| gorilla OR6737, real | R10 | 57,859 | 24,311 | 0.4202 | | | |
| | R50 | 59,425 | 24,385 | 0.4103 | 1,582 | 77 (0.049) | 16 (3) |
| | R0 | 59,812 | 24,396 | 0.4079 | 1,969 | 88 (0.045) | 16 (3) |

- **C1 HOLDS**, both arms: correct chains rise on every dataset (+15 to +636).
- **C2 FAILS** on the three real libraries: precision falls 0.017 / 0.024 (ES), 0.005 / 0.005 (heart), 0.010 / 0.012 (gorilla) for R50 / R0; within 0.0003 on the simulated sets.
- **C3 FAILS** on the three real libraries: the added chains are annotated at 0.05 to 0.20, against 0.41 to 0.61 for the default output.
- Not a candidate default. The prediction held on all three claims. `PREFIX.gtf` gives the same picture.

Answer to the question: finding the four spike-ins the retained-intron filter removes is a trade. On real libraries each annotated chain
gained costs about 4 (heart), 10 (ES) or 20 (gorilla) unannotated ones; on simulated reads, which have no retained introns, relaxing the
filter is nearly free (mouse: +587 correct for +23 wrong). The sub-chain rule's three spike-ins come with false SIRV chains already on the
spike-ins themselves (ratio 0.1: +3 found, +2 false). Not tested: the junction gate (SIRV107) and junction snap off does not recover SIRV511.
"Unannotated" on real libraries is not proof of wrong.
