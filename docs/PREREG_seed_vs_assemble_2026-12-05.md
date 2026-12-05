# PREREG row 2143: one rule for seeding loci, another for assembling transcripts

2026-12-05. Workspace `r2143_seed_vs_assemble`. Written before any arm was run; the census below was seen first.

## Why

User (/goal): do seeding loci and assembling transcripts need different rules? Proposal: every primary with mapping
quality > 40 seeds, every completely tied multimapper seeds; is there another signal in the secondary alignments?

## Seen before writing (descriptive, step 0)

- Primaries with mapping quality > 40: OR6737 99.3%, KB3781 99.3%, HG002 99.2%, A119b 97.9%. Mapping quality 0 is an exact
  `ms` tie in 96-99%. So the proposal differs from "all primaries + exact ties" (pool `msgap:0`, rows 1951 / 1958 / 2003)
  by the primaries at 1-40 only (0.6% to 1.6% of primaries).
- Origin truth, primary right of decidable reads by mapping quality (HG002; KB3781): 0: 0.41 [32]; 0 of 2. 1-20: 0.88
  [242]; 46 of 49. 21-40: 0.989 [660]; 728 of 728. 41-59: 0.991 [548]; 88 of 89. 60: 0.9998; 22,842 of 22,842. "Several
  copies fit" share (HG002): 0.99, 0.83-0.85 (1-20), 0.40-0.49 (21-40), 0.26 (41-59), 0.002 (60). The break is at 20, not 40.
- Transcripts of the labelled assembly (`g.o2.gtf`, runs of row 2087) by the primaries that carry their chain, share of
  spliced transcripts that are an annotated chain: OR6737 strong (> 40) 0.350 of 69,636; exact ties without a strong
  primary 0.312 of 474; weak only 0.128 of 845; no carrying primary 0.066 of 2,272. At equal read count OR6737 shows no
  difference (2 reads: 0.164 / 0.287 / 0.160; 3-5: 0.244 / 0.320 / 0.228; 6+: 0.529 / 0.684 / 0.400); A119b does (2 reads:
  0.060 / 0.047 / 0.032; 3-5: 0.085 / 0.064 / 0.031; 6+: 0.248 / 0.144 / 0.102). Loci of OR6737's main assembly that rest
  on weak primaries only: 75 of 19,502.

## Arms (stage `assemble`, one snapshot of today's driver, tools and binaries, defaults otherwise)

- **P** `--seed-pool primary`. **T** `--seed-pool own` = today's main assembly of `all` (secondaries at >= 0.99 of the best
  AS, only where a primary lies and with its introns).
- **M0** `pool_bam.py --rule msgap:0` + `--seed-pool all`: all primaries and exact ties.
- **Q1** `seedrule_bam.py --mode strict`: the proposal as ONE rule (primaries > 40 and exact-tie records; nothing else).
- **Q2** `seedrule_bam.py --mode two`: the proposal as TWO rules: Q1's records seed; every other primary, and secondaries at
  >= 0.99 of the best AS, are kept as support where a seed lies and with a seed's introns.

## Data (all used before; said)

Real: OR6737, KB3781 (gorilla, RefSeq), WTC11 r1 (human on CHM13, RefSeq). Score = distinct multi-exon intron chains of
`x.final.gtf`, exact RefSeq chains, precision (`artifact_refresh_2026-12-01/score.py`). Planted: seeds 1951-1953, scenarios
E and S of row 1942 (`bench/o2_families/score.py`, `units_score.py` on `x.gtf`). A119b and HG002 are not run (compute budget).

## Claims (Q2 against T)

- **C1** precision of Q2 >= T on 3 of 3 real samples. Prediction: holds, by under 0.003.
- **C2** Q2 has >= 0.998 x T's exact chains on 3 of 3 real samples. Prediction: FAILS on at least one.
- **C3** planted: copies of silent units with a transcript (false copies, S sets) not above T in 3 of 3, and expressed
  copies found and isoform recall not below T in 6 of 6. Prediction: the first half FAILS (ties seed twins of silent units).
- **C4** (the cut alone) Q1 against M0: precision higher on 3 of 3 AND >= 0.998 x M0's exact chains on 3 of 3.
  Prediction: precision holds, exact chains FAIL.

## Decision rule

The proposal is a candidate for the main assembly only if C1, C2 and C3 hold. A mapping-quality cut is worth a rule of its
own only if C4 holds. Otherwise the answer to the goal is: the split that exists (primaries seed, secondaries support = `own`)
stays, and no mapping-quality rule is added. Defaults are the user's call either way.

## Limits

RefSeq-exact cannot see a right chain on the wrong copy; planted reads equal the reference; the census was seen before
the claims were written; samples and seeds are all used ones; one human sample of small depth.

## Outcome (2026-12-05, job 4549915, 41 min on one node)

**C1 HOLDS, C2 HOLDS (predicted to fail), C3 FAILS on both halves, C4 FAILS. The proposal is not a candidate; no mapping-quality rule.**

Real, distinct chains / exact RefSeq chains / precision:

| arm | OR6737 | WTC11 r1 | KB3781 |
|---|---|---|---|
| P primaries | 57,859 / 24,311 / 0.4202 | 41,847 / 25,048 / 0.5986 | 53,175 / 23,406 / 0.4402 |
| T today (`own`) | 58,164 / 24,361 / 0.4188 | 41,964 / 25,074 / 0.5975 | 53,321 / 23,421 / 0.4392 |
| M0 primaries + exact ties | 57,986 / 24,347 / 0.4199 | 41,908 / 25,063 / 0.5980 | 53,245 / 23,413 / 0.4397 |
| Q1 proposal, one rule | 57,603 / 24,240 / 0.4208 | 41,725 / 25,015 / 0.5995 | 53,040 / 23,361 / 0.4404 |
| Q2 proposal, two rules | 57,953 / 24,317 / 0.4196 | 41,885 / 25,049 / 0.5980 | 53,186 / 23,389 / 0.4398 |

- C1: Q2 - T = +0.0008, +0.0005, +0.0006. C2: Q2 / T exact = 0.9982, 0.9990, 0.9986.
- C4: Q1 - M0 precision +0.0009, +0.0015, +0.0007; Q1 / M0 exact = 0.9956, 0.9981, 0.9978 (two under 0.998).
- What moves (OR6737; WTC11): exact ties seeding anywhere (M0 against P) +140 chains, 38 exact; +66, 16 exact. The cut at 40
  (Q1 against M0) removes 453 chains, 116 exact; 231, 59 exact. Q2 against T: loses 279 (69 exact), gains 68 (25 exact);
  loses 112 (27 exact), gains 33 (2 exact).
- C3, planted (seeds 1951 / 1952 / 1953), T -> Q2: expressed copies found E 129 / 129 / 129 -> 125 / 123 / 122 of 133,
  S 67 / 67 / 66 -> 62 / 61 / 63 of 70; isoform recall E 0.83 -> 0.70-0.74, S 0.76-0.85 -> 0.70-0.72; false copies S
  31 / 27 / 27 -> 33 / 29 / 32. Q1 is lower still (copies E 118-119). In planted families the primaries at 1-40 carry real
  copies: young copies a few edits apart get neither 60 nor an exact tie.

SAY: seeding and assembling already follow different rules in the main assembly (primaries seed, secondaries only
support: `own`), and that split is the one that measures best. Replacing "every primary seeds" by "mapping quality > 40
or exact tie" changes 0.1-0.4% of real chains for +0.0005 to +0.0008 precision and loses family copies on planted reads.
Exact ties are the one class of secondaries worth seeding with (rows 1951, 1954, 2003, here +38 / +16 exact chains at 24-27%).
Do not re-offer a mapping-quality cut for seeding. Not run: A119b, HG002 (compute budget).
