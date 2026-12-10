# Row 2239: a unit that holds two genes keeps a protein for each (2026-12-09)

User, 2026-12-09: "what is missing to find all members?" -> "yes lets do that" (the group "filed under another gene").

## Step 0 (A119b, HG002; default of row 2237)
Of the known pairs whose two genes are expressed, the default misses 514 (A119b) and 152 (HG002). 107 and 59 of
them hold a gene that has coding transcripts but no protein unit. Cause: a protein unit keeps ONE protein, the
longest, and the unit holds transcripts of two or more genes: a stage locus over neighbouring genes (BOLA2 with
SMG1P6 / SULT1A, TCP11X with NXF2, SERF1A with SMN1) or a stretch of overlapping coding pieces outside the stage
(ZNF766 with ZNF480, HSPA1A with HSPA1B, CYP4X1 with CYP4Z1, the protocadherin clusters). The shorter gene is lost.

## The change (`PF_UNIT_SPLIT=1`, opt-in)
After the longest protein of a unit, every further transcript of the unit (longest protein first) whose coding
pieces share no base with a protein already kept gives one more protein unit (`UNIT#2`, ...), which goes into the
alignments like any other. Needs no annotation.

## Run
Default form (identity 50, cover 0.35, components, repeat filter, unit naming of row 2237) with and without the
change, on all 13 scored samples (step 0 looked at A119b and HG002 only).

## Claims
- **S1: wide recall not lower in any sample, and higher in at least 8 of 13.**
- **S2: unrelated false pairs at most 1.10 times the default's in every sample.**
- **S3: the largest protein family at most 1.10 times the default's in every sample (no new chain).**
- **S4: on A119b at least 30 of the 107 pairs of step 0 are found.**

## Verdict rule
All hold -> offered to the user as a default. S2 or S3 fails -> opt-in, with what the extra proteins are.

## My predictions
S1 holds (+0.005 to +0.02). S4 holds. S3 holds. S2 fails on one or two deep samples: a second, short open frame in
the untranslated part of a long transcript also passes as "a second gene".

## Limits
An amino-terminal and a carboxy-terminal fragment of one gene also become two units. Reference numbers are those
of row 2237.

## Outcome (run 2026-12-09, job 4578268)
Default of row 2237 -> with `PF_UNIT_SPLIT=1`.

| sample | wide recall | known pairs found | unrelated false pairs | extra protein units |
|---|---|---|---|---|
| A119b | 0.798 -> 0.804 | 2,033 -> 2,049 | 3,381 -> 5,009 (1.48 x) | 1,038 |
| human testis | 0.812 -> 0.818 | 2,339 -> 2,357 | 3,819 -> 6,118 (1.60 x) | 1,093 |
| HG002 | 0.808 -> 0.810 | 638 -> 640 | 5,174 -> 6,267 (1.21 x) | 375 |
| WTC11 r1 / r2 / r3 | 0.812 -> 0.815 / 0.803 -> 0.803 / 0.792 -> 0.792 | +2 / 0 / 0 | 1.30 / 1.01 / 2.20 x | 67 / 35 / 72 |
| gorilla testis / OR6737 / KB3781 | 0.831 -> 0.833 / 0.714 -> 0.718 / 0.827 -> 0.829 | +3 / +3 / +1 | 1.81 / 1.10 / 1.08 x | 220 / 156 / 119 |
| mouse testis / adrenal / cortex / heart | 0.683 -> 0.683 / 0.885 -> 0.886 / 0.915 -> 0.924 / 0.846 -> 0.847 | +3 / +2 / +15 / +1 | 1.07 / 1.01 / 1.01 / 1.02 x | 33 / 25 / 40 / 18 |

- **S1 HOLDS**: recall never lower, higher in 10 of 13 (by 0.001-0.009).
- **S2 FAILS** in 7 of 13 samples (1.21-2.20 times; A119b +1,628 unrelated false pairs). Predicted.
- **S3 HOLDS**: largest family at most 1.03 times.
- **S4 FAILS**: 16 of the 107 pairs found on A119b (ZNF709 with twelve zinc fingers, HSPA1A / HSPA1B, TCP11X1 /
  TCP11X2, TIMM23 / TIMM23B); none lost. Predicted to hold.
A thousand extra proteins on a deep sample buy 16 known pairs and 1,600 unrelated false ones: most second proteins
of a unit are not a second gene. Why the other 91 pairs stay missed was not examined.
Verdict: not offered as a default. `PF_UNIT_SPLIT=1` stays in the script, off.
