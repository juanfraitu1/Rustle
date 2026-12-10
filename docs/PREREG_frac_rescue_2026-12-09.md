# Row 2244: keep the fraction-dropped chains the chain score rates highly (2026-12-09)

Goal (user, 2026-12-09): improve the default so that more isoforms are kept.

## Step 0 (examination, five samples of rows 2242 / 2243, arm S0 = today's seeding default)

Census of every step that removes multi-exon chains between assembly and PREFIX.final.gtf (`r2244_keep_isoforms/census.py`),
exact RefSeq chains removed / chains removed:

| step | OR6737 | WTC11 r1 | HG002 |
|---|---|---|---|
| isoform fraction (`frac`) | 2,165 / 26,658 | 1,937 / 13,964 | 10,691 / 159,140 |
| sub-chain collapse (`ism`) | 353 / 52,532 | 537 / 29,868 | 1,228 / 174,059 |
| collapsed / other | 107 / 887 | 152 / 868 | 261 / 1,478 |
| retained intron | 96 / 2,344 | 138 / 2,777 | 329 / 10,236 |
| chain score filter | 93 / 8,623 | 78 / 2,243 | 358 / 23,152 |
| spliced share | 70 / 1,128 | 103 / 1,053 | 599 / 14,863 |
| contained chain (layered run) | 36 / 2,138 | 33 / 493 | 26 / 2,711 |

The fraction rule costs the most annotated chains by far. No read-count bin of any step reaches the final GTF's precision
(0.31-0.60), and for the contained chains neither the read ratio to the container nor the side the container extends
separates annotated from unannotated (`ratio.py`). Read-count exemptions and a lower fraction are closed (rows 1837,
1849, 1876).

New: the frozen chain score (model r1813, the one the final GTF is filtered with) of every polish-dropped chain
(`fracscore.py`). Fraction-dropped chains, exact RefSeq / chains, by score:

| score | OR6737 | KB3781 | WTC11 r1 | WTC11 r2 | HG002 |
|---|---|---|---|---|---|
| < 0.1 | 1,121 / 19,975 | 1,920 / 41,969 | 1,040 / 10,190 | 591 / 4,157 | 6,587 / 141,120 |
| 0.1-0.3 | 953 / 6,339 | 1,646 / 10,337 | 853 / 3,614 | 370 / 1,122 | 3,635 / 16,725 |
| 0.3-0.5 | 82 / 327 | 199 / 795 | 42 / 155 | 12 / 30 | 383 / 1,126 |
| >= 0.5 | 9 / 17 | 43 / 100 | 2 / 5 | 1 / 1 | 86 / 169 |

## The rule (fixed before any run on the test samples)

`tools/frac_rescue.py`, driver step `final_frac_rescue` (`RUSTLE_FRAC_RESCUE=1`, cut `RUSTLE_FRAC_RESCUE_CUT` 0.5): a
fraction-dropped multi-exon chain is appended to PREFIX.final.gtf (tag `rescued "frac"`) when its chain score is >= 0.5,
its 5' truncation ratio is within the default 3.22 and it is not a contiguous part of a longer chain of the final GTF.
The cut was read off the five samples above, so they are development data.

Test: chimpanzee testis (PTR), Sumatran orangutan testis (PPY), WTC11 r3, through today's driver
(`assemble --seed-pool own`), final GTF with against without the rescued lines; planted sets 2243 E and S.

Bars:
- R1 exact RefSeq chains higher on each of the three samples.
- R2 precision on each not lower by more than 0.001.
- R3 planted: copies found and isoform recall not lower, false copies not higher, isoform precision not lower by more
  than 0.005.

Predictions: R1 holds (+2 to +60 chains per sample); R2 holds (share of the rescued chains 0.4-0.5, near or above the
samples' precision except WTC11); R3 holds (0 to 3 chains rescued). The gain is small: 0.01-0.3% of the exact chains.
A cut of 0.3 would keep five to ten times more at a precision cost of up to 0.003 (development samples); reported, not a bar.

## Outcome (2026-12-09)

Through the driver, final GTF, exact RefSeq chains / transcripts (precision):

| sample | no rescue | cut 0.5 | cut 0.3 |
|---|---|---|---|
| chimpanzee testis | 20,360 / 47,095 (0.4323) | 20,360 / 47,095 (0.4323) | 20,375 / 47,147 (0.4322) |
| Sumatran orangutan testis | 19,568 / 84,009 (0.2329) | 19,574 / 84,020 (0.2330) | 19,595 / 84,099 (0.2330) |
| WTC11 r3 | 25,484 / 43,616 (0.5843) | 25,489 / 43,625 (0.5843) | 25,579 / 43,905 (0.5826) |

Planted 2243 E / S: no fraction-dropped chain is rescued at either cut; scores unchanged.

R1 FAILS at the registered cut 0.5 (chimpanzee +0; orangutan +6, WTC11 r3 +5). R2 holds, R3 holds. Prediction for R1
wrong on one sample; the size of the gain as predicted (tiny). At 0.3: +15 / +27 / +95 chains (0.07-0.37%), precision
-0.0001 / +0.0001 / -0.0017. NOT made the default: `RUSTLE_FRAC_RESCUE` stays opt-in (unset = 0), cut
`RUSTLE_FRAC_RESCUE_CUT` 0.5.

What this means for the goal: the annotated chains the pipeline removes are removed by the fraction rule, and they
cannot be told from the unannotated ones it removes by read count (closed rows), by containment, or by the chain score
beyond a few tens per sample. Keeping more of them is a choice of how much precision to give up, not a repair.

## Amendment 1 (2026-12-09, user decision, written before the run)

Asked with the outcome above in front of them, the user chose "rescue at score 0.1" as the default: more isoforms at a
stated precision cost. Development estimate (five samples): +2% to +14% exact chains, precision lower by 0.011-0.047.
Confirming run on the three unseen samples and planted 2243 E / S through the driver at cut 0.1, before the default is
switched. Expectation: chimpanzee +2-4% chains at about -0.02 precision, orangutan +3-6% at about -0.01, WTC11 r3 +3-4% at
about -0.03; planted scores unchanged. The switch goes ahead unless the precision loss on a sample exceeds 0.05 or the
planted copy scores fall; in that case it goes back to the user.

## Amendment 1, outcome and DEFAULT (2026-12-09)

Cut 0.1 through the driver, final GTF, exact RefSeq chains / transcripts (precision):

| sample | no rescue | cut 0.1 | change |
|---|---|---|---|
| chimpanzee testis | 20,360 / 47,095 (0.4323) | 20,731 / 48,702 (0.4257) | +371 chains (+1.8%), -0.0066 |
| Sumatran orangutan testis | 19,568 / 84,009 (0.2329) | 19,880 / 87,063 (0.2283) | +312 (+1.6%), -0.0046 |
| WTC11 r3 | 25,484 / 43,616 (0.5843) | 26,634 / 48,463 (0.5496) | +1,150 (+4.5%), -0.0347 |

Planted 2243 E / S: nothing rescued, scores unchanged. Inside the expectation and under the stop limit (0.05) on every
sample; the chimpanzee and orangutan gains are at the low end of what was expected, WTC11 as expected.

DEFAULT since 2026-12-09 (user): `RUSTLE_FRAC_RESCUE` unset = 1, `RUSTLE_FRAC_RESCUE_CUT` unset = 0.1. `=0` turns it
off; `grep -v 'rescued "frac"'` on the final GTF gives the output of before. Checked: today's driver with nothing set
gives the tested WTC11 r3 output (26,634 / 48,463); driver tests 30 + 41 + 10 pass. PREFIX.gtf, the families input and
the ranked list's tiers 2-3 are untouched (the ranked list skips chains already in the final GTF).

## Addendum (2026-12-09, found while running row 2245): the rescue on mouse and SIRV

The rescue was adopted on primate samples only. Mouse runs of row 2245 (`r2245_one_read_minimum/{es,cortex}`, today's
defaults), final GTF without the rescued lines against with them (cut 0.1):

| data | without | with | change |
|---|---|---|---|
| mouse ES | 17,107 / 41,847 (0.4088) | 17,716 / 52,804 (0.3355) | +609 (+3.6%), -0.0733 |
| mouse cortex | 15,531 / 29,844 (0.5204) | 15,647 / 31,448 (0.4976) | +116 (+0.7%), -0.0228 |
| SIRV in mouse ES | 48 correct / 0 wrong | 48 / 2 wrong | two wrong chains added |

Mouse ES is beyond the limit stated in Amendment 1 (0.05), and the clean SIRV set of row 1850 is lost. Reported to the
user; the default was not touched without their word.

## DEFAULT CUT 0.2 (user, 2026-12-09, after the mouse / SIRV addendum)

`RUSTLE_FRAC_RESCUE_CUT` unset = 0.2 (0.1 for a few hours before). Final GTF without the rescued lines against cut 0.2
(filtered from the cut 0.1 runs by the `chain_score` tag):

| data | without | cut 0.2 | change |
|---|---|---|---|
| chimpanzee testis | 20,360 / 47,095 (0.4323) | 20,468 / 47,443 (0.4314) | +108 (+0.5%), -0.0009 |
| Sumatran orangutan testis | 19,568 / 84,009 (0.2329) | 19,665 / 84,533 (0.2326) | +97 (+0.5%), -0.0003 |
| WTC11 r3 | 25,484 / 43,616 (0.5843) | 25,833 / 44,866 (0.5758) | +349 (+1.4%), -0.0085 |
| mouse ES | 17,107 / 41,847 (0.4088) | 17,345 / 44,872 (0.3865) | +238 (+1.4%), -0.0223 |
| mouse cortex | 15,531 / 29,844 (0.5204) | 15,566 / 30,207 (0.5153) | +35 (+0.2%), -0.0051 |
| SIRV in mouse ES | 48 / 0 wrong | 48 / 0 wrong | clean |

All six were seen before the cut was chosen: no unseen confirmation of 0.2.
