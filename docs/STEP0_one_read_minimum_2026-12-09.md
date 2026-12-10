# Row 2245, step 0: one read "and a bit more" as the minimum (2026-12-09)

User question (2026-12-09): could one read plus some further evidence be accepted as the bare minimum? Measurement of
products the pipeline already writes, on today's defaults (no-cut seeding, fraction rescue 0.1); no rule fixed, no bar.
Samples = the three of row 2244 (prefixes `r2244_keep_isoforms/c01/*/x`, stage `oneread` run on them); workspace
`r2245_one_read_minimum` (`cuts.py`, `run.sbatch`).

Final GTF, exact RefSeq chains / multi-exon transcripts (precision):

| arm | chimpanzee testis | Sumatran orangutan testis | WTC11 r3 |
|---|---|---|---|
| today | 20,731 / 48,702 (0.4257) | 19,880 / 87,063 (0.2283) | 26,634 / 48,463 (0.5496) |
| + one-read models of the existing rule (`RUSTLE_ONEREAD=1`, `PREFIX.oneread.gtf`) | 22,197 / 52,838 (0.4201) | 21,190 / 93,364 (0.2270) | 27,440 / 50,499 (0.5434) |
| + best 2% of the ranked one-read tier | 21,273 / 51,327 (0.4145) | 20,421 / 92,593 (0.2205) | 26,930 / 49,717 (0.5417) |
| + best 10% | 23,225 / 61,827 (0.3756) | 21,773 / 114,714 (0.1898) | 27,909 / 54,734 (0.5099) |
| + all of it | 30,747 / 179,961 (0.1709) | 26,426 / 363,580 (0.0727) | 33,284 / 111,173 (0.2994) |

The existing rule (`tools/oneread.py`, row 1766 rule S3b: one read has the chain, none contains it, every junction also in
another read, more than 0.05 of the reads on each junction colinear, ORF >= 900 nt without an early stop) adds
+1,466 / +1,310 / +806 exact chains (+7.1% / +6.6% / +3.0%) at -0.0056 / -0.0013 / -0.0062 precision; 0.35 / 0.21 / 0.40 of
what it adds is annotated. The ranked tier at any share is worse on both counts than this rule. Not checked here: SIRV
(the floor of 2 was chosen for 48 correct / 0 wrong, row 1850), planted families, mouse.
