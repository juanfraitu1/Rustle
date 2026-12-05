# PREREG row 2139: one reference haplotype per family, chosen by how the reads fit

Written 2026-12-05 before any per-family number was computed. Workspace `r2139_family_reference`. User request after
the literature comparison of 2026-12-05 (rpvg, Sibbesen 2023: infer which haplotype versions the sample carries from the
read fit, then quantify on those). Reduced form tested here: per family, pick the ONE assembly of a panel that the
family's reads fit best and take the read placements on it.

## Data (reused, all seen genome-wide in rows 2096-2099)
`r2096_reference_choice/*.tsv`: HG002 Kinnex reads on 17 references (CHM13 + 16 HPRC haplotypes of 8 humans), one row per
read with its family, class against the truth by place (HG002's own haplotypes), `de` and the `ms` lead of the primary.
Row 2096 asked the genome-wide question (mean `de` against accuracy over references, Spearman -0.20, fails). The
per-family choice was not computed. No unseen individual with a truth exists: this is a test on one individual.

## Definitions
- Scored read: class RIGHT / WRONG / ABSENT / UNMAPPED; right = RIGHT (as `readstat`).
- Common reads of a family: scored on every one of the 17 references. A family counts with >= 50 common reads.
  Everything below is computed on common reads, so every reference is judged on the same reads.
- Fit of family f on reference R, from the BAM alone: arm D = mean `de`; arm C = share of reads whose lead is <= 10 `ms`.
  Choice = the reference with the lowest value; ties go to the first in the fixed order (CHM13, then alphabetical).
- W(x) = wrong reads summed over families when each family uses the reference x names for it.
  Oracle = per family the reference with the fewest wrong reads. Random = the mean over the pool's references.

## Bars, per arm
| bar | pool | holds when |
|---|---|---|
| P1 | all 17, against CHM13 for every family | W(CHM13) - W(choice) >= 0.30 x (W(CHM13) - W(oracle)) |
| P2 | the 16 HPRC haplotypes, against random | W(random) - W(choice) >= 0.30 x (W(random) - W(oracle)) |
| P3 | the 16 HPRC haplotypes | W(choice) <= W of the best single haplotype used for every family |

An arm HELPS when P1 holds, or P2 and P3 both hold. Otherwise it does not.

## Prediction (mine)
P1 fails for both arms: CHM13 is already the most accurate reference genome-wide (0.9946) and the gene models are
CHM13's. P2 holds weakly for arm D (a wrong placement raises `de`). P3 fails: one good haplotype for everything does as
well. So: does not help.

## Described, no bar
Families where the choice differs from CHM13 and wins or loses; the oracle's gain (the ceiling of any per-family choice).

## Result (2026-12-05)
114 families, 85,724 reads scored on all 17 references. Wrong reads:

| choice | 17 references | 16 haplotypes |
|---|---|---|
| CHM13 for every family | 315 | |
| best single haplotype (HG02148 paternal) | | 200 |
| random haplotype per family | | 686 |
| arm D (lowest mean `de`) | 603 | recovers 0.14 of random -> oracle |
| arm C (lowest contested share) | 552 | 703 |
| oracle per family | 77 | 80 |

P1, P2, P3 FAIL for both arms: **does not help.** Prediction right on P1 and P3, wrong on P2 (expected arm D to pass).
Arm D moves 60 families off CHM13: 10 worse, 4 better. Biggest loss HLA-DRB (15 -> 362 wrong), biggest win F343
(163 -> 1). The ceiling is large (315 -> 77) but read fit does not find the right reference.
Full output: workspace `r2139_family_reference/result.txt`.
