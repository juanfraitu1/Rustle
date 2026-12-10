# Row 2231: open frames inside repeats get no protein unit (2026-12-08)

User, 2026-12-08: "I am trying to have a good framework for the families, recent ones are visible at the DNA / RNA
level, and diverged should still resemble at the protein level"; asked to remove the mega-families at their cause
(not by size, row 2229) and to mark both tiers on the joined graph.

## Step 0 (description, HG002 only)
Share of each unit's coding bases that are lowercase (repeat-masked) in CHM13: family of 1,530 units median 0.96,
0.93 of units >= 0.5; families of 217 and 171 (ribosomal DNA) all >= 0.5; family of 377 (the zinc fingers) median
0.17, 0.05 of units >= 0.5; families of 2-100 and single units 0.09 >= 0.5.

## The rule (fixed before the run)
`PF_MASK_FASTA=GENOME` (opt-in) in `bench/pan_graph/protein_families.py`: a transcript whose coding bases are
>= 0.5 lowercase in the soft-masked genome is not a candidate for its unit's protein. No size limit. Genomes:
CHM13 v2.0 and the gorilla assembly as they are on disk (both soft-masked); mouse = UCSC mm39 soft-masked
(`genomes/MMU_softmasked/`, same coordinates as the assembly used).

## Samples
Test: WTC11 r1 / r2 / r3, A119b, human testis, gorilla OR6737 / KB3781 / testis, mouse testis. HG002 = step 0, reported apart.

## Claims
- **F1 (the chain goes): union-table predicted pairs at most a tenth of the unfiltered table's on A119b and human testis.**
- **F2 (nothing real is lost): wide recall >= unfiltered - 0.02 in at least 8 of the 9 test samples.**
- **F3 (real large families stay): mouse testis wide recall >= unfiltered - 0.02.**
- **F4 (the graph builds): with the filtered tables and no size limit the joined graph ends within 30 min on A119b
  and human testis, and its gene table's wide recall is >= the filtered union table's - 0.04 on both.**
Description: largest protein family per sample; default-level scores; the tier labels on the graphs (`joined_graph.py label`).

## Verdict rule
F1-F3 hold -> candidate for the protein tier's default filter (the user's call). F4 adds: the joined graph needs no size limit.

## My predictions
F1, F2, F3 hold. F4: builds; recall holds on both.

## Limits
Needs a soft-masked genome. Soft-masking also covers low-complexity sequence; a real gene whose coding sequence is
mostly low-complexity or derived from a transposon loses its protein unit (the stage still holds it by DNA).
The threshold was read from one sample.

## Outcome of the first run (job 4577349)
- **F1 FAILS**: pairs 0.17 (A119b) and 0.16 (human testis) of the unfiltered table (bar 0.10).
- **F2 FAILS**: within 0.02 in 1 of 8 (WTC11 -0.16 / -0.09 / -0.14, A119b -0.04, human testis -0.03, gorilla -0.04 / -0.05 / -0.01).
- **F3 not run**: the mouse job stopped on a contig name the masked genome lacks.
- **F4 HOLDS**: builds in 452 / 484 s; gene table -0.020 / -0.015.
All predictions but F4 wrong. Cause, checked on WTC11 r1: the 21 zinc-finger members that were left out have no
interspersed repeat in their coding sequence at all (median share 0.00); the genome's soft-mask also covers tandem
repeats, and a zinc-finger array is one. The lost pairs are zinc fingers (50-93 per human sample), NBPF, NPIP.

## Amendment 1 (2026-12-08, before its run): transposable elements only
`PF_MASK_BED` replaces the soft-masked genome: RepeatMasker intervals of class LINE, SINE, LTR, DNA, RC,
Retroposon and rRNA (`genomes/rmsk/{hs1,ggo,mm39}.te.bed`, from the public UCSC tables of the three assemblies);
tandem, simple and low-complexity repeats and satellites do not count. Threshold 0.5 unchanged. Same claims F1-F4
under the names F1'-F4'. All human and gorilla samples have now been seen with the first rule; unseen for this
question: mouse testis, adrenal, cortex, heart (F3' = all four within 0.02).
Prediction: F2', F3', F4' hold; F1' fails again (the zinc-finger family alone is some 70,000 pairs).

## Outcome of Amendment 1 (job 4577417; first run kept in `first/`)
| sample | wide recall, unfiltered | filtered | pairs, unfiltered | filtered | largest protein families after |
|---|---|---|---|---|---|
| WTC11 r1 | 0.803 | 0.801 | 70,871 | 65,290 | 367, 29, 15 |
| WTC11 r2 | 0.798 | 0.793 | 50,434 | 49,204 | 314, 29, 16 |
| WTC11 r3 | 0.782 | 0.781 | 67,537 | 63,614 | 361, 28, 15 |
| A119b | 0.804 | 0.798 | 570,302 | 104,584 | 421, 183, 96 |
| human testis | 0.816 | 0.811 | 657,409 | 113,440 | 422, 190, 123 |
| gorilla OR6737 | 0.715 | 0.714 | 77,307 | 73,004 | 389, 21, 17 |
| gorilla KB3781 | 0.829 | 0.827 | 72,410 | 65,766 | 371, 23, 16 |
| gorilla testis | 0.832 | 0.831 | 87,674 | 81,842 | 389, 66, 26 |
| mouse testis | 0.683 | 0.683 | 19,710 | 19,610 | 375, 169, 90 |
| mouse adrenal / cortex / heart | 0.884 / 0.907 / 0.827 | same | 32,911 / 43,662 / 34,168 | 32,901 / 41,731 / 34,166 | 249 / 292 / 262 |
| HG002 (step 0) | 0.799 | 0.786 | 393,864 | 90,281 | 377, 171, 130 |

- **F1' FAILS** (0.18 and 0.17 of the pairs; predicted): the bar was badly set, the zinc-finger family of 421 / 422
  units alone gives some 70,000 pairs. The families of 3,972 and 4,180 units no longer exist.
- **F2' HOLDS**: 12 of 12 test samples within 0.006.
- **F3' HOLDS**: four mouse tissues within 0.000 (one pair in testis).
- **F4' HOLDS**: joined graph without a size limit in 984 s (A119b) and 1,132 s (human testis); gene table -0.013
  and -0.008 against the filtered union table.
Lost pairs: PNMA / MOAP on most samples (genes derived from a transposable element: the named limit), 12 of 428
zinc-finger pairs on the deep samples, 8 zinc-finger pairs with unnamed genes on HG002.
Not examined: the families of 171-190 and 123-130 units on the deep samples (not named here).
Tier labels (`joined_graph.py label`, A119b / human testis): gene families 2,672 / 2,810; one multi-copy family and
nothing else 684 / 772; one multi-copy family plus older members 137 / 160; two or more multi-copy families joined
by protein 45 / 50; protein level only 1,806 / 1,828.
Verdict: F2'-F4' hold, F1' fails on a bar that measured the wrong thing. `PF_MASK_BED` is opt-in; making it the
protein tier's default filter is the user's call.

Large protein families left after the filter (description, A119b / HG002): 421 / 377 units, 235 / 217 on chr19 =
the zinc fingers; 96 / 171 units on the short arms of chr13 / 21 / 15 / 22, nearly all inside stage families = open
frames in ribosomal DNA (the rRNA class of the table does not cover them); 183 / 130 units spread over all
chromosomes, median protein 136 aa, 20 / 10 of them in a stage family = not identified.

## Amendment 2 (2026-12-08, before its run): simple and low-complexity repeats count too
The unidentified family (130 units on HG002) is open frames read out of simple repeats: proteins that are runs of
S / L / F / P, transposable-element share of the coding sequence median 0.39. Change: the intervals also include
the RepeatMasker classes Simple_repeat and Low_complexity (`genomes/rmsk/*.te_simple.bed`); a zinc-finger array is
neither. Threshold 0.5. Tables only (no graph build).
- **F2'': wide recall >= unfiltered - 0.02 in at least 11 of the 12 test samples.**
- **F3'': the four mouse tissues within 0.02.**
- **F5: no protein family above 100 units other than the largest one (the zinc fingers; in mouse the two largest) on A119b, human testis and HG002.**
Prediction: F2'', F3'' hold; F5 fails on the ribosomal DNA family (96-171 units), which no class covers.

## Outcome of Amendment 2 (job 4577500; transposable-element-only tables kept in `te_only/`)
- **F2'' HOLDS** (12 of 12; recall identical to Amendment 1 on every sample). **F3'' HOLDS** (mouse unchanged).
- **F5 FAILS** as predicted: A119b 421, 96; human testis 422, **120**; HG002 377, **171**. The second family is
  the ribosomal DNA open frames in all three. The simple-repeat family is dissolved (183 -> 71 and 69; 130 -> 30).
Lost pairs unchanged (PNMA / MOAP; 12 of 428 zinc-finger pairs on the deep samples). Predicted pairs: A119b
103,811, human testis 112,385, HG002 74,125.
Form to offer as the default filter: transposable elements + rRNA + simple + low-complexity classes, 0.5.
Left: ribosomal DNA open frames (a stage family; no coding pair involved).

## DEFAULT (user, 2026-12-08: "yes lets use that default filter")
Stage `proteins` of `tools/rustle_pipeline.sh` sets `PF_MASK_BED` from `FASTA.protein_repeats.bed` (else
`FASTA.repeats.bed`); `RUSTLE_PROTEINS_REPEATS=BED` names another, empty = off; without a table it runs unfiltered
and says so. Sidecars placed for CHM13, gorilla and mouse (`genomes/rmsk/*.te_simple.bed`). Driver test extended.
End to end on WTC11 r1 (`default_check/`, job 4577531): default leaves out 833 open frames, largest protein
families 366 / 29 / 15; switched off 365 / 96 / 87.
**Side effect, not scored:** the strict family table (opt-in) changes with the filter: loci flagged by the protein
veto 122 -> 71, loci leaving their family 83 -> 38 on WTC11 r1.
`PF_MAX` (row 2229) stays opt-in and off.

## Per family on A119b (description; `families/`, jobs 4577575, 4577580; user: "try some gene family that we had incomplete recall earlier")
Wide-level truth pairs found, stage alone -> two tiers with the filter (joined graphs): zinc fingers 30 -> 416 of
445 (413); SPDYE 56 -> 91 of 91 (67); NPIPB 75 -> 88 of 88; NBPF 37 -> 55 of 55; POTE 39 -> 45 of 45; CT47A 10 -> 15
of 15; PRR 6 -> 11 of 11; PRAMEF 6 -> 10 of 10; APOL 0 -> 6 of 15; CEACAM / PSG 0 -> 8 of 12. Whole sample: recall
0.547 -> 0.798. Complete in the stage already: TSPY, GOLGA, TBC1D3, SSX, AMY, CT45A, DAZ, RGPD.
Still incomplete, by cause (`why.py`; the "no protein unit" class is approximate inside tandem arrays, where one
unit spans several genes):
- no open frame of 100 amino acids (`MIN_AA = 100` in `tools/transcript_proteins.py`): DEFB 15 of 15, SPANXN 9 of 10;
- both proteins present, identity under 50 or no alignment kept: TCEAL 32 of 36 (identity 30-43), APOL 9 of 15
  (25-32), GAGE / PAGE / XAGE 90 of 319 (32-43);
- left out by the repeat filter: PNMA 9 of 10, GAGE10 25 pairs;
- partial proteins (alignment under 0.35 of the longer): SPDYE 12, all tied by the stage as DNA.
The joined graph's SPDYE shortfall (67) = the protein-tied pairs alone: stage pairs whose loci minimap2 does not
align as whole loci are not tied in the graph (the 0.70 of member pairs tied on deep samples).
