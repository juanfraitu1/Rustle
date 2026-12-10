# PREREG row 2219: O2 and O3 on today's defaults, and what blocks calling them attained (2026-12-08)

User goal of 2026-12-08 (steps 0-6). Written before any number of steps 1-4. No default is changed. Workspace
`r2219_o2_o3_attainment`. Cost: three jobs, about 4 node-hours together.

## Step 0: what exists on today's defaults (seeding `--seed-metric ms --seed-ties all`, 320fe0d0; `RUSTLE_O2_PSV` on, 3cb315e2)

| table | where | on today's defaults? |
|---|---|---|
| tool comparison, planted reads (rows 1917, 1918) | `r1917_ragged_reads`, `r1918_rerun_ragged`; `O2_FAMILY_BENCHMARK.md` | NO. `bench/o2_families/run_tools.sh` names the seed pool (`primary`, `good`) itself, so it never took the path the default changed; the Rustle arms there are the rules before |
| tool comparison, real reads (rows 1859-1869) | `r1859_family_by_family`, `r1869_multicopy_stage` | NO (2026-11-21/22) |
| seeding arms on planted seeds 1951-1953 (row 2204) | `r2204_ms_metric` | Rustle arms only, other tools not scored |
| per-copy test on real reads (row 2206) | `r2206_copy_base_test` | labels of today's rule, but on an `o2` run of before the seeding change (`r2092_switches_real/hg`); HG002 only |
| O3 null and positive rates (rows 2004, 2010, 2186, 2194) | `r2004_o3_real_removal`, `r2194_o3_same_tissue` | NO, all on assemblies of before 2026-12-07 |
| O3 second-individual label | driver, `RUSTLE_PLACED_SECOND_BAM` (row 2190) | ALREADY WIRED as an opt-in of stage `placed`; nothing to wire |

`RUSTLE_O2_PSV` adds a table and two report columns and changes no GTF, so it moves no number of the tool comparison.
Other tools' outputs do not depend on Rustle's defaults and are reused.

## Step 1: tool comparison once on today's defaults
- Planted: the existing sets (same reads, same BAMs, same truth): human E and S and gorilla E and S of row 1917; depth
  3 / 5 / 10 / 20 reads per copy (E) and the half-silent set `yag` (E, S) of row 1918. New arm = `rustle_pipeline.sh all
  --no-flag` at defaults (`RUSTLE_HAPLOTYPES=0` only to save time; it changes no GTF): `today_assembly` = `PREFIX.gtf`,
  `today_o2` = `PREFIX.o2.gtf`. All arms, old and new, are scored again with today's `score.py` / `units_score.py`, so
  "before" and "now" come from one scorer.
- Real: A119b and gorilla OR6737, `all --no-flag` at defaults, `bench/denovo_eval/toolcompare.py` with the other tools'
  GTFs of `r1847_family_benchmark` and the Rustle GTFs of before. The four other ape samples are not rerun.
- No bar (a reporting step). Predictions: T1 copies / units found by `today_o2` within 2 of `mode+em` in every set;
  T2 isoform precision of `today_o2` not more than 0.02 under `mode+em` (row 2204 saw 0.658 against 0.670 for the seeding
  arms alone); T3 on real reads annotated copies with a spliced transcript not fewer than before.

## Step 2: the per-copy test on a real sample that did not build it
Row 2206 was designed on planted seeds 2138-2140 and A119b chrX and judged on planted seeds 2206-2208 and HG002.
**Gorilla KB3781 was not used**, has the origin truth of row 1785 (`r1785_truth_repair/kb/reads.tsv`, 35,311 reads), and
is the individual its reference was built from. Run: `all --no-flag` at defaults, `PSV_RULE=3 psv_labels.py label`,
`score-hg` on all loci and on tie-only loci (the scoring of row 2206, unchanged).
**Bars (those of row 2206's real-data check): P1 supported loci are expressed >= 0.9; P3b expressed loci called
not_carried <= 0.05.** P2 / P3a reported when >= 20 loci.

## Step 3: how much weaker `supported` is on another individual
HG002 on CHM13, `all --no-flag` at defaults, the same labelling and scoring against `r1785_truth_repair/hg/reads.tsv`.
The number = P1 on KB3781 (own reference) minus P1 on HG002 (another human's reference); before: HG002 0.602 (row 2206).
Stated beforehand: the two differ in species, tissue and depth as well, so the difference is an upper bound on the
effect of the individual, not a clean measure. A clean measure needs one sample on its own and on another reference
with the same truth; HG002 on its own paternal assembly has no row-1785 truth, so that is not run.
Prediction: KB3781 P1 >= 0.9 and at least 0.2 above HG002.

## Step 4: O3 on today's defaults
The removal test of rows 2004 / 2010 on gorilla KB3781 again, on the `all` run of step 2: copies of three parts removed
from the reference (`hide_real.py`), their reads re-aligned, rule L (`linked_divergence.py --merged --rule 1,20,0`).
Reported: removed copies called (recall), and the false-call rate = null groups called, by depth class (20-99, 100-499,
500+ primaries). Before: null 76 of 1,843 = 0.041, removed copies 32 of 82 (row 2010); HG002 0.023 (row 2194).
Prediction: null rate between 0.02 and 0.06; recall between 0.3 and 0.5. KB3781 was the development sample of rule L,
so this is a rerun on new defaults, not a new test. The default stage `flag` has no removal truth of this kind and is
not rerun; that is stated in the status page.
Second-individual label: already an opt-in (`RUSTLE_PLACED_SECOND_BAM`); the evidence for the user's decision is rows
2186 (other animal, other tissue: 15 of 19 against 5 of 16), 2190 (alleles confirmed 5 of 13) and 2194 (same tissue:
FAILS, 25 of 59, closed as "detects, not specific"). Nothing is wired or unwired here.

## Step 5: read agreement at family sites, is it closed?
Answered from the register, no run: see the result section.

### Note added during step 1 (2026-12-08, after the planted scores, before the label scores)
`PREFIX.o2.gtf` of `all` keeps every locus and LABELS it (`o2_status` expressed / shared / homology_only); the benchmark's
`mode+em` arm REMOVES the loci the EM leaves under 2 reads. Scored raw, `today_o2` therefore carries the false units the
labels are there to mark (half-silent sets: 25, 176, 24 false units against 4, 3, 3 for `mode+em`). Added, with the
existing scripts: arm `today_o2_kept` = `PREFIX.o2.gtf` without the `homology_only` transcripts, and `label_score.py`
on `PREFIX.o2.gtf` (row 1911's scoring). This is post hoc and marked so.

## RESULT (2026-12-08; jobs 4565234 planted 172 s, 4565235 real 1.73 node-hours, 4565236 truth + removal 2.23 node-hours, labels job < 0.05; 4.0 node-hours against "about 4")

### Step 1, planted reads (all arms scored by today's `score.py` / `units_score.py`)
`primary+em`, `mode+em` = the benchmark's Rustle arms of before (rows 1917 / 1918); `today_assembly` = `PREFIX.gtf`,
`today_o2` = `PREFIX.o2.gtf` of `all` at defaults, `today_o2_kept` = the same without `homology_only` transcripts (post hoc).

| set | tool | copies found / expressed | false copies | false units | isoforms found / planted | transcripts wrong | isoform precision |
|---|---|---|---|---|---|---|---|
| human, all expressed | primary+em | 128 / 133 | 0 | 0 | 195 / 239 | 45 | 0.812 |
| human, all expressed | mode+em | 128 / 133 | 0 | 0 | 196 / 239 | 110 | 0.641 |
| human, all expressed | today_assembly | 129 / 133 | 0 | 0 | 197 / 239 | 61 | 0.764 |
| human, all expressed | today_o2 | 129 / 133 | 0 | 0 | 197 / 239 | 65 | 0.752 |
| human, all expressed | today_o2_kept | 127 / 133 | 0 | 0 | 194 / 239 | 62 | 0.758 |
| human, all expressed | stringtie | 133 / 133 | 0 | 0 | 160 / 239 | 47 | 0.773 |
| human, all expressed | flair | 132 / 133 | 0 | 0 | 195 / 239 | 68 | 0.741 |
| human, all expressed | isoquant | 125 / 133 | 0 | 0 | 141 / 239 | 32 | 0.815 |
| human, all expressed | bambu | 129 / 133 | 0 | 0 | 178 / 239 | 108 | 0.622 |
| human, half silent | primary+em | 66 / 70 | 17 | 3 | 98 / 124 | 54 | 0.645 |
| human, half silent | mode+em | 66 / 70 | 18 | 4 | 99 / 124 | 73 | 0.576 |
| human, half silent | today_assembly | 67 / 70 | 29 | 11 | 101 / 124 | 78 | 0.564 |
| human, half silent | today_o2 | 67 / 70 | 43 | 25 | 101 / 124 | 105 | 0.490 |
| human, half silent | today_o2_kept | 66 / 70 | 16 | 2 | 99 / 124 | 54 | 0.647 |
| human, half silent | stringtie | 70 / 70 | 28 | 10 | 82 / 124 | 59 | 0.582 |
| human, half silent | flair | 70 / 70 | 28 | 10 | 91 / 124 | 80 | 0.532 |
| human, half silent | isoquant | 64 / 70 | 26 | 8 | 70 / 124 | 53 | 0.569 |
| human, half silent | bambu | 67 / 70 | 26 | 8 | 88 / 124 | 104 | 0.458 |
| gorilla, all expressed | primary+em | 1293 / 1328 | 0 | 0 | 1922 / 1965 | 100 | 0.951 |
| gorilla, all expressed | mode+em | 1269 / 1328 | 0 | 0 | 1887 / 1965 | 183 | 0.912 |
| gorilla, all expressed | today_assembly | 1272 / 1328 | 0 | 0 | 1896 / 1965 | 124 | 0.939 |
| gorilla, all expressed | today_o2 | 1272 / 1328 | 0 | 0 | 1896 / 1965 | 124 | 0.939 |
| gorilla, all expressed | today_o2_kept | 1268 / 1328 | 0 | 0 | 1890 / 1965 | 124 | 0.938 |
| gorilla, all expressed | stringtie | 1173 / 1328 | 0 | 0 | 1667 / 1965 | 46 | 0.973 |
| gorilla, all expressed | flair | 1327 / 1328 | 0 | 0 | 1851 / 1965 | 81 | 0.958 |
| gorilla, all expressed | isoquant | 1117 / 1328 | 0 | 0 | 1600 / 1965 | 26 | 0.984 |
| gorilla, all expressed | bambu | 1179 / 1328 | 0 | 0 | 1773 / 1965 | 662 | 0.728 |
| gorilla, half silent | primary+em | 690 / 712 | 68 | 3 | 1034 / 1060 | 131 | 0.888 |
| gorilla, half silent | mode+em | 686 / 712 | 76 | 3 | 1028 / 1060 | 152 | 0.871 |
| gorilla, half silent | today_assembly | 690 / 712 | 111 | 38 | 1033 / 1060 | 190 | 0.845 |
| gorilla, half silent | today_o2 | 690 / 712 | 250 | 176 | 1033 / 1060 | 400 | 0.721 |
| gorilla, half silent | today_o2_kept | 688 / 712 | 76 | 3 | 1030 / 1060 | 142 | 0.879 |
| gorilla, half silent | stringtie | 631 / 712 | 86 | 22 | 895 / 1060 | 123 | 0.879 |
| gorilla, half silent | flair | 712 / 712 | 110 | 39 | 1006 / 1060 | 166 | 0.859 |
| gorilla, half silent | isoquant | 605 / 712 | 69 | 17 | 866 / 1060 | 91 | 0.905 |
| gorilla, half silent | bambu | 635 / 712 | 84 | 20 | 955 / 1060 | 453 | 0.678 |
| human set 2, all expressed | primary+em | 128 / 133 | 0 | 0 | 195 / 239 | 44 | 0.816 |
| human set 2, all expressed | mode+em | 128 / 133 | 0 | 0 | 196 / 239 | 108 | 0.645 |
| human set 2, all expressed | today_assembly | 129 / 133 | 0 | 0 | 197 / 239 | 65 | 0.752 |
| human set 2, all expressed | today_o2 | 129 / 133 | 0 | 0 | 197 / 239 | 65 | 0.752 |
| human set 2, all expressed | today_o2_kept | 117 / 133 | 0 | 0 | 174 / 239 | 61 | 0.740 |
| human set 2, all expressed | stringtie | 133 / 133 | 0 | 0 | 161 / 239 | 44 | 0.785 |
| human set 2, all expressed | flair | 132 / 133 | 0 | 0 | 196 / 239 | 70 | 0.737 |
| human set 2, all expressed | isoquant | 124 / 133 | 0 | 0 | 143 / 239 | 32 | 0.817 |
| human set 2, all expressed | bambu | 129 / 133 | 0 | 0 | 179 / 239 | 116 | 0.607 |
| human set 2, all expressed | isocon | 129 / 133 | 0 | 0 | 162 / 239 | 119 | 0.640 |
| human set 2, half silent | primary+em | 68 / 70 | 15 | 3 | 101 / 124 | 53 | 0.656 |
| human set 2, half silent | mode+em | 68 / 70 | 16 | 3 | 101 / 124 | 83 | 0.549 |
| human set 2, half silent | today_assembly | 68 / 70 | 36 | 19 | 101 / 124 | 101 | 0.500 |
| human set 2, half silent | today_o2 | 68 / 70 | 41 | 24 | 101 / 124 | 111 | 0.476 |
| human set 2, half silent | today_o2_kept | 68 / 70 | 16 | 3 | 101 / 124 | 60 | 0.627 |
| human set 2, half silent | stringtie | 70 / 70 | 29 | 13 | 79 / 124 | 56 | 0.585 |
| human set 2, half silent | flair | 69 / 70 | 33 | 16 | 97 / 124 | 76 | 0.561 |
| human set 2, half silent | isoquant | 65 / 70 | 23 | 9 | 75 / 124 | 43 | 0.636 |
| human set 2, half silent | bambu | 67 / 70 | 25 | 11 | 90 / 124 | 96 | 0.484 |
| human set 2, half silent | isocon | 69 / 70 | 24 | 12 | 85 / 124 | 100 | 0.519 |
| 3 reads per copy | primary+em | 81 / 133 | 0 | 0 | 81 / 239 | 5 | 0.942 |
| 3 reads per copy | mode+em | 120 / 133 | 0 | 0 | 155 / 239 | 46 | 0.771 |
| 3 reads per copy | today_assembly | 113 / 133 | 0 | 0 | 146 / 239 | 30 | 0.830 |
| 3 reads per copy | today_o2 | 128 / 133 | 0 | 0 | 165 / 239 | 65 | 0.717 |
| 3 reads per copy | today_o2_kept | 125 / 133 | 0 | 0 | 163 / 239 | 62 | 0.724 |
| 3 reads per copy | stringtie | 95 / 133 | 0 | 0 | 74 / 239 | 28 | 0.725 |
| 3 reads per copy | flair | 45 / 133 | 0 | 0 | 42 / 239 | 3 | 0.933 |
| 3 reads per copy | isoquant | 79 / 133 | 0 | 0 | 75 / 239 | 5 | 0.938 |
| 3 reads per copy | bambu | 80 / 133 | 0 | 0 | 76 / 239 | 5 | 0.938 |
| 5 reads per copy | primary+em | 109 / 133 | 0 | 0 | 135 / 239 | 17 | 0.888 |
| 5 reads per copy | mode+em | 117 / 133 | 0 | 0 | 159 / 239 | 87 | 0.646 |
| 5 reads per copy | today_assembly | 127 / 133 | 0 | 0 | 177 / 239 | 56 | 0.760 |
| 5 reads per copy | today_o2 | 129 / 133 | 0 | 0 | 178 / 239 | 70 | 0.718 |
| 5 reads per copy | today_o2_kept | 127 / 133 | 0 | 0 | 177 / 239 | 60 | 0.747 |
| 5 reads per copy | stringtie | 121 / 133 | 0 | 0 | 125 / 239 | 26 | 0.828 |
| 5 reads per copy | flair | 107 / 133 | 0 | 0 | 102 / 239 | 16 | 0.864 |
| 5 reads per copy | isoquant | 110 / 133 | 0 | 0 | 115 / 239 | 12 | 0.906 |
| 5 reads per copy | bambu | 114 / 133 | 0 | 0 | 122 / 239 | 18 | 0.871 |
| 10 reads per copy | primary+em | 127 / 133 | 0 | 0 | 173 / 239 | 31 | 0.848 |
| 10 reads per copy | mode+em | 127 / 133 | 0 | 0 | 188 / 239 | 96 | 0.662 |
| 10 reads per copy | today_assembly | 129 / 133 | 0 | 0 | 191 / 239 | 61 | 0.758 |
| 10 reads per copy | today_o2 | 129 / 133 | 0 | 0 | 191 / 239 | 62 | 0.755 |
| 10 reads per copy | today_o2_kept | 127 / 133 | 0 | 0 | 188 / 239 | 58 | 0.764 |
| 10 reads per copy | stringtie | 132 / 133 | 0 | 0 | 152 / 239 | 31 | 0.831 |
| 10 reads per copy | flair | 126 / 133 | 0 | 0 | 154 / 239 | 27 | 0.851 |
| 10 reads per copy | isoquant | 125 / 133 | 0 | 0 | 137 / 239 | 23 | 0.856 |
| 10 reads per copy | bambu | 128 / 133 | 0 | 0 | 164 / 239 | 35 | 0.824 |
| 20 reads per copy | primary+em | 127 / 133 | 0 | 0 | 188 / 239 | 47 | 0.800 |
| 20 reads per copy | mode+em | 127 / 133 | 0 | 0 | 193 / 239 | 100 | 0.659 |
| 20 reads per copy | today_assembly | 129 / 133 | 0 | 0 | 196 / 239 | 57 | 0.775 |
| 20 reads per copy | today_o2 | 129 / 133 | 0 | 0 | 196 / 239 | 58 | 0.772 |
| 20 reads per copy | today_o2_kept | 128 / 133 | 0 | 0 | 195 / 239 | 55 | 0.780 |
| 20 reads per copy | stringtie | 132 / 133 | 0 | 0 | 158 / 239 | 35 | 0.819 |
| 20 reads per copy | flair | 131 / 133 | 0 | 0 | 186 / 239 | 38 | 0.830 |
| 20 reads per copy | isoquant | 126 / 133 | 0 | 0 | 143 / 239 | 28 | 0.836 |
| 20 reads per copy | bambu | 129 / 133 | 0 | 0 | 168 / 239 | 86 | 0.661 |

Labels of `today_o2` (`label_score.py`): silent units with a transcript labelled `homology_only` 23 of 25, 173 of 176,
21 of 24; expressed units labelled `homology_only` 0 to 3 per set.
- T1 (units within 2 of `mode+em`): holds in 8 of 10 sets; at 3 and 5 reads per copy today finds MORE (103 v 95, 104 v 100).
- T2 (isoform precision not more than 0.02 under `mode+em`): raw `today_o2` FAILS in the three half-silent sets (0.490 v
  0.576, 0.721 v 0.871, 0.476 v 0.549) and at 3 reads (0.717 v 0.771), because `PREFIX.o2.gtf` keeps and labels what
  `mode+em` removed. With the labels applied it holds everywhere except 3 reads per copy (0.724 v 0.771), and is 0.07 to
  0.12 HIGHER in the all-expressed human sets (0.758 v 0.641), the effect of the seeding default.
- Reading: the benchmark's wording stands on today's defaults only for the output read WITH its labels.

### Step 1, real reads (`toolcompare.py`, ALL row: annotated copies with a spliced model / junction precision / spliced transcripts)
| sample | annotated | today_assembly | today_o2 | before, assembly | before, multi-copy mode | StringTie | FLAIR | IsoQuant | Bambu |
|---|---|---|---|---|---|---|---|---|---|
| A119b | 133 | 118 / 0.53 / 937 | 126 / 0.52 / 978 | 93 / 0.56 / 699 | 126 / 0.49 / 1089 | 107 / 0.47 / 958 | 98 / 0.35 / 1291 | 85 / 0.65 / 258 | 61 / 0.78 / 94 |
| OR6737 | 49 | 26 / 0.58 / 111 | 36 / 0.67 / 160 | 25 / 0.61 / 97 | 34 / 0.66 / 170 | 28 / 0.59 / 155 | 23 / 0.55 / 116 | 23 / 0.56 / 83 | 18 / 0.68 / 36 |

T3 holds (126 v 126, 36 v 34). "Modeled" is a spliced model on an annotated copy, not a copy shown expressed.

### Step 2: per-copy test on KB3781 (not used to build it): P1 FAILS
supported loci expressed by the origin truth **29 of 48 = 0.604 (bar >= 0.9) -> FAILS**; P3b expressed loci called
not_carried 0 of 75 -> HOLDS; P2, P3a and all tie-only bars too few (< 20). Labels: 811 loci, supported 223,
not_carried 7, identical 207, unconfirmed 374; 134 loci have truth.

### Step 3: the other individual is NOT weaker
HG002 on CHM13: supported expressed **236 of 391 = 0.604** (0.602 before the seeding default, row 2206); P3b 1 of 418.
Difference to the reference individual: 0.000. Prediction (KB3781 >= 0.9 and 0.2 above HG002) FAILS.
The planted-to-real gap (0.98-0.99 against 0.60) is therefore not explained by the sample being another individual.
Not separated by this run: (a) the label is wrong on real reads, or (b) the truth undercounts (a locus is "silent" when
>= 2 decidable reads have a candidate there and none originates there; the truth holds 35,311 / 42,770 reads, and the
label may rest on reads outside them). Smallest next step (PROPOSED, not run): for the 19 + 155 supported loci the truth
calls silent, count the label's carrying reads that are in the truth table and where the truth puts them.

### Step 4: removal test on KB3781, rule L, today's defaults
| part | removed copies called | groups with nothing removed called | 20-99 primaries | 100-499 | 500+ |
|---|---|---|---|---|---|
| 0 | 15 of 46 | 36 of 826 | 12 / 304 | 6 / 299 | 18 / 223 |
| 1 | 17 of 40 | 39 of 897 | 13 / 268 | 8 / 290 | 18 / 339 |
| 2 | 20 of 39 | 30 of 723 | 8 / 263 | 6 / 238 | 16 / 222 |
| all | **52 of 125 = 0.416** | **105 of 2,446 = 0.043** | 33 / 835 = 0.040 | 20 / 827 = 0.024 | 52 / 784 = 0.066 |

Both predictions hold (0.02-0.06; 0.3-0.5). Before: 0.041 and 32 of 82 (row 2010). Of the 157 calls of this set-up 52
are removed copies (0.33); "nothing removed" calls may be alleles or copies the reference lacks, so 0.043 is an upper
bound of the false-call rate. The default stage `flag` has no removal truth and no figure on today's defaults.
Second-individual label: already the opt-in `RUSTLE_PLACED_SECOND_BAM` of stage `placed` (row 2190): it adds the columns
`second_reads` and `second_individual` (confirmed / not_confirmed / not_judged) to the calls and removes nothing.
Evidence: row 2186 other animal and tissue 15 of 19 against 5 of 16; row 2194 same tissue FAILS (25 of 59 = 0.42 against
0.33). The driver's help text cites only row 2186; adding row 2194 there is a text change awaiting the user.

### Step 5: read agreement at family sites
NOT closed as such. Rows 2179-2192 closed caller evidence, window alleles, indels, the third haplotype, WhatsHap,
longcallR and Clair3-RNA; none counted, per site inside a family, linking reads that agree against those that disagree
(row 2215's rule, tested outside families only). Closest: row 2179 feature `link` (AUC 0.627 alone), row 2210 (CT47A:
variants not linked at 0.8 were real copies of other people, not errors). Proposal only: step 0 on the planted sets of
this row, sites of tied reads, share of linking reads that agree for true copy differences against planted errors.

## AMENDMENT 1 (2026-12-08, written before its numbers): step 4 by stratum, the default stage, and the second individual as a filter
Step 4 above gave the false-call rate by depth only and only for the opt-in rule L. O3 as restated is stratified by whether
a missing copy's reads have anywhere to go. Cost: one job, about 1.5 node-hours. No default changed.
- **A1 strata of the removed copies** (existing files of parts 0-2): a removed copy with >= 10 primaries is ORPHANED when
  >= half of its reads are unmapped on the reduced reference, else ABSORBED. Reported: copies per stratum and, per stratum,
  copies with >= 10 of their reads in a rule-L call. Prediction: under 0.1 of the removed copies are orphaned (they are
  family members, so their reads have a place); rule L can only see absorbed copies.
- **A2 the default stage `flag`** on today's KB3781 run with nothing removed (`all` again without `--no-flag`): flagged
  loci of scanned loci, split by locus in a family of >= 2 copies or not. The sample is the reference individual, so every
  flag is a false call or a haplotype difference: an UPPER bound of the false-flag rate. No recall of `flag` is measured
  (it would need the whole BAM re-aligned to each reduced reference). No bar; prediction: under 0.05 in both classes.
- **A3 the second individual used as a filter** (row 2186's flow on today's parts 0-2, second individual = gorilla OR6737,
  another animal and tissue; `second_individual.py --bar 0.5,5,0`): removed-copy calls and nothing-removed calls
  confirmed, so the user sees what keeping only confirmed calls would change. Prediction from row 2186: removed copies
  confirmed more often than nothing-removed calls by at least 0.3. The same-tissue case is row 2194 (fails), not rerun.

### RESULT of amendment 1 (job 4565979, 0.58 node-hours against "about 1.5")
- **A1 strata.** 98 removed copies with >= 10 primaries (2 more under 10): **orphaned 0, absorbed 98**; rule L calls 43 of
  the 98 absorbed copies (0.44). Prediction holds. A removed family copy's reads always find another copy, so the ORPHANED
  stratum is empty in this test and has NO figure on real reads; its only figures are the simulated excisions of
  2026-08-19 (orphaned 33.3 %), and its detector is the opt-in stage `candidates`, not rerun.
- **A2 default stage `flag`**, KB3781 on its own reference, nothing removed (upper bound of the false-flag rate):
  | loci with reads | flagged `reference_absent_candidate` | under 20 reads | 20-99 | 100-499 | 500+ |
  |---|---|---|---|---|---|
  | in a family (reads have another place) | 10 of 631 = 0.016 | 0 / 54 | 3 / 213 | 2 / 224 | 5 / 140 |
  | not in a family | 74 of 15,562 = 0.005 | 14 / 867 | 26 / 3,231 | 15 / 5,633 | 19 / 5,831 |
  Other verdicts (scattered, contamination, RNA editing): 26 and 218. Prediction holds. Recall of `flag` not measured.
- **A3 second individual (OR6737) as a filter on today's calls.**
  | | all calls | confirmed | where the second individual has >= 10 reads |
  |---|---|---|---|
  | removed copies called | 52 | 33 (0.63) | 32 of 45 (0.71) |
  | nothing-removed groups called | 105 | 28 (0.27) | 19 of 54 (0.35) |
  Prediction holds (difference 0.37). Keeping only confirmed calls: 157 calls -> 61; share that are removed copies
  0.33 -> 0.54; removed copies found 52 of 125 (0.416) -> 33 of 125 (0.264); nothing-removed groups called 0.043 -> 0.011.
  This is the other-animal, other-tissue case; with a same-tissue second individual the label FAILS (row 2194).

## AMENDMENT 2 (2026-12-08, user: "lets try the small check"; written before its numbers): is `supported` wrong on real reads, or is the truth blind?
Steps 2 / 3 left two readings of P1 = 0.604. Check, on KB3781 and HG002: the labelling is run again with `PSV_DUMP`
(new opt-in: writes each read that carries a locus; labels unchanged, checked against the tables of step 2). For every
`supported` locus the truth calls silent (19 and 155) and, as a control, every one it calls expressed (29 and 236), each
carrying read is placed in the truth table of row 1785: absent from the table; present but not decidable; decidable with
its origin at this locus; decidable with its origin elsewhere. A locus is
- **CONTRADICTED** when >= half of its carrying reads are decidable with their origin elsewhere (the label is wrong by the truth);
- **TRUTH-BLIND** when fewer than 2 of its carrying reads are decidable (the truth judged it on other reads);
- **MIXED** otherwise.
Readings fixed beforehand: >= 0.7 of the silent supported loci CONTRADICTED on both samples = the label is wrong on real
reads; >= 0.7 TRUTH-BLIND = the truth undercounts, and P1 is reported again without those loci (bar >= 0.9 as before);
anything between = both, stated as such. Prediction: at least half are TRUTH-BLIND. Cost: under 0.2 node-hours.

### RESULT of amendment 2 (job amend2, 122 s; labels identical to step 2 with the dump on)
| sample | supported loci the truth calls silent | TRUTH-BLIND | CONTRADICTED | their carrying reads: absent from the truth table / not decidable / decidable |
|---|---|---|---|---|
| KB3781 | 19 | 19 | 0 | 479 / 4 / 0 |
| HG002 | 155 | 155 | 0 | 6,394 / 57 / 1 |

Reading fixed beforehand: >= 0.7 TRUTH-BLIND on both = **the truth undercounts**; it is 1.00 on both. The row-1785 table
holds 35,311 / 42,770 reads and almost none of the reads the label rests on, so "silent" there means "no decidable read
of the table originates here", not "no read". P1 without those loci is 29 of 29 and 236 of 236, which is NOT a pass: the
expressed supported loci are truth-blind too (27 of 29, 204 of 236), so the truth never judged the label's own reads.
**P1 = 0.604 is withdrawn as a measure of the label; `supported` on real reads is UNTESTED, not failed.**
Post hoc, the few carrying reads the truth does decide: origin at the labelled locus 345 of 383 = 0.90 on HG002, 6 of 9
on KB3781 (all on loci the truth calls expressed; too few and not a registered measure).
What would test it (PROPOSED, not run): the origin of the carrying reads themselves by row 1785's method (their
alignments to the maternal and paternal assemblies), about 900 reads on KB3781 and 22,000 on HG002.

## AMENDMENT 3 (2026-12-08, user: "can we check for that and document"; written before its counts): why the label's reads are not in the truth table
The row-1785 table was built from reads with a primary on an annotated member of a Compara paralog family
(`neutral_truth.py select`), capped per class (clear lead 30,000 of 95,499 on KB3781 and of 118,354 on HG002; near ties
and exact ties all). Each carrying read of a `supported` locus that has truth is put in one class: (a) never selected
(no primary on an annotated truth-family member); (b) selected, then dropped by the cap; (c) in the table. No bar.
Prediction: (b) is the largest class, because a carrying read has a clear best place and that class was sampled at about 0.3.

### RESULT of amendment 3 (login node, name lists only)
| sample | carrying reads of `supported` loci | never selected for the truth | selected, dropped by the cap | in the table |
|---|---|---|---|---|
| KB3781, all 223 supported loci | 17,154 | 16,100 (0.94) | 29 | 1,025 |
| KB3781, the 19 loci the truth calls silent | 483 | 479 | 0 | 4 |
| HG002, all 966 supported loci | 55,575 | 52,614 (0.95) | 202 | 2,759 |
| HG002, the 155 loci the truth calls silent | 6,452 | 6,381 | 13 | 58 |

Prediction FAILS: the cap is not the cause (29 and 202 reads). The cause is the selection: the truth was built only from
reads whose primary lies on an ANNOTATED member of a Compara paralog family (same strand, an exon base shared), 100,810
and 136,074 reads. The label works on the de novo loci of the tie table, and 0.94-0.95 of its carrying reads have their
primary outside that annotated panel. A locus then "has truth" only because a few panel reads have a candidate on it.
Consequences: (1) `psv_labels.py score-hg` on the row-1785 table measures the panel's reach, not the label; its P1 is
not to be quoted (row 2206's 0.602 on HG002 included). (2) The truth needed is not a larger sample of the same panel but
the origin of the carrying reads themselves: `neutral_truth.py score` takes any BAM of re-aligned reads, so the reads of
`PSV_DUMP` (17,154 and 55,575) can go through it without `select`. PROPOSED, not run.
