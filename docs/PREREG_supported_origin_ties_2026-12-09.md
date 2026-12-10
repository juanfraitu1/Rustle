# PREREG row 2256: `supported` on real reads, tied origins resolved at the bases that distinguish the haplotype places (2026-12-09)

User goal 2026-12-09, following row 2252 (`docs/PREREG_supported_label_origin_2026-12-09.md`: not judged, 0.73 / 0.49 of
the label's carrying reads are ties on the individual's own assemblies). No default changes; nothing is committed.

## Why a tie arises in row 1785's truth (read from `neutral_truth.py score` before writing this)
The read's haplotype hits are compared with slack 0 (fewest differences, aligned length >= 0.98 of the best). A reference
placement "lands" on every haplotype hit within 2 differences of its own best one. A read is a tie when two or more
placements land where the read has a best hit: either the read fits two haplotype places equally, or two reference
placements, a few bases apart, both land on the read's one place.

## Rule (fixed before any number)
For a read of status `tie` only; every other status keeps its row-2252 value. For each tied placement, its haplotype
places = its landings with slack 0 (fewest differences per assembly, near-perfect as before). The read's differences at a
placement = the fewest differences among the read's own hits at those places (same-place test and aligned length >= 0.98
of the read's best, as in row 1785; no such hit = none). Origin = the tied placement with the fewest differences ALONE;
equal fewest = still tied. Both alignments cover the same read bases, so a difference in the count is a difference at the
bases where the tied haplotype places differ: the label's rule (row 2206), on the individual's assemblies.
Inputs: `r2252_supported_origin/{kb,hg}/{reads.tsv,reads.fa,placements.fa}`, labels and carrying reads of row 2219
(`r2219_o2_o3_attainment/{kb,hg}.{psv,carry}.tsv`), judged by row 2252's `judge.py` unchanged. Check inside the tool: the
slack-2 rule recomputed from the new alignments gives row 2252's tied set for >= 0.99 of the tied reads, or the run is void.

## Bars (KB3781 and HG002, each)
- reach: `supported` loci with >= 2 decided carrying reads >= 0.5, or the sample is NOT JUDGED;
- R: decided (locus, carrying read) pairs originating at the labelled locus >= 0.90;
- L: judged loci with >= 2 carrying reads originating there >= 0.90;
- C: judged loci where >= half of the decided carrying reads originate elsewhere <= 0.05.
`supported` holds on real reads when both samples are judged and R, L, C hold on both; otherwise stated as failed or not
judged with the figures.

## Prediction
About half of the ties resolve. Reach holds on both (HG002 near 0.55, KB3781 near 0.5). R holds on both. L holds on
KB3781 and fails narrowly on HG002. C fails on both (above 0.05). So: judged, and the label FAILS on C.
Limits known beforehand: reads the two assemblies cannot tell apart stay undecided; a copy the individual lacks is
"outside"; the rule was designed after seeing row 2252's status counts (not its per-locus outcomes); one human, one gorilla.

Workspace `r2256_supported_origin_ties` (`resolve.py`, `run.sbatch`).

## RESULT (2026-12-09, jobs 4584112 kb 211 s, 4584113 hg 274 s): KB3781 JUDGED, FAILS ON C; HG002 NOT JUDGED
Check: the slack-2 rule recomputed from the new alignments reproduces row 2252's tied set for 12,579 of 12,579 and
27,291 of 27,291 tied reads (run valid).

| | KB3781 | HG002 |
|---|---|---|
| tied reads: resolved / still tied | 10,551 / 2,028 (0.84 resolved) | 9,255 / 18,032 (0.34 resolved; 4 with no read hit at a strict place) |
| carrying reads decided, of all | 11,040 of 17,328 | 13,437 of 56,021 |
| reach (bar 0.5) | 113 of 223 = 0.507: judged | 403 of 966 = 0.417: NOT JUDGED |
| R (bar 0.90) | 10,855 of 10,994 = 0.987: holds | 12,245 of 13,361 = 0.916 |
| L (bar 0.90) | 105 of 113 = 0.929: holds | 360 of 403 = 0.893 |
| C (bar 0.05) | 9 of 113 = 0.080: FAILS | 60 of 403 = 0.149 |

- **Verdict as registered: `supported` does NOT hold on real reads.** KB3781 is judged, R and L hold, C fails (9 of 113
  loci have at least half of their decided carrying reads originating elsewhere). HG002 is not judged (reach 0.417); its
  figures are for 0.42 of the loci and are not the label's accuracy there.
- Against row 2252 on KB3781: reach 0.143 -> 0.507, R 0.945 -> 0.987, L 0.906 -> 0.929, C 0.156 -> 0.080.
- Predictions: "about half of the ties resolve" WRONG both ways (0.84 and 0.34). Reach: right on KB3781 (0.507, predicted
  near 0.5), WRONG on HG002 (0.417, predicted near 0.55). R holds: right. L holds on KB3781: right; L under the bar on
  HG002 (0.893): as predicted, on a sample that is not judged. C above the bar: right on KB3781 (and 0.149 on HG002).
- What stays undecided on HG002: 18,032 reads the two assemblies do not tell apart at slack 0, 16,794 with no near-perfect
  hit (cause NOT examined), 5,144 with an unlocatable competitor.
- Not examined: the 9 contradicted KB3781 loci one by one (a wrong label, or a place of the individual that differs from
  the reference); why HG002's ties resolve so much less often than KB3781's (KB3781 is the reference individual).
- No default changed, nothing committed, `docs/THESIS_OBJECTIVES.md` not edited: its "`supported` on real reads untested"
  is now out of date for KB3781 and is the user's to change.
