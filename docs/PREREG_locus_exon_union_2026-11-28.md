# PREREG: a read goes to the locus by the UNION of its exons (row 1994, 2026-11-28)

User decision after row 1993: fix the label stage (option 1), not hide the second models from it.

## The flaw
`tools/eq_classes.py` (labels, tie table, EM, member discovery, copy verdicts) gives a read to the locus sharing the most
exon bases with it. The bases were summed over the locus's exon LINES, so an exon shared by three models counted three
times. A locus with more models outweighed an overlapping neighbour whatever the read looked like. Row 1993: 44 gorilla loci
lost every read when a neighbour got a second model of the same chain.
## The change
`load_loci` merges each locus's exons into their union; every base counts once. `RUSTLE_LOCUS_EXON_UNION=0` = the rule
before. The cached tie table carries the rule in its signature (v2), so an old table is rebuilt.
## Test (old rule against union; today's default pipeline otherwise)
Planted families, fresh seeds 2002 / 2003, 3 and 60 reads, E and S; gorilla KB3781 through the label stage.
- **L1:** in every planted set, the expressed copies with a transcript labelled `expressed` are not fewer by more than 1 and
  the silent copies with one are not more by more than 1.
- **L2:** on KB3781 at most 1% of the loci change status (reported by direction).
- **L3 (the reason for the change):** under the union rule KB3781's labels are IDENTICAL with and without
  `RUSTLE_ALT_ENDS=1`, and the families too.
- **L4:** no warning or failed stage; the whole cargo test passes.
If L1-L4 hold the union rule stays the default (the user asked for the fix). The user's earlier instruction then applies to
row 1993: second models become the default if their family-mode check passes, which is L3 together with L4.
Prediction: L1 holds with no change at all, L2 holds (a few hundred loci, mostly toward `expressed` for the neighbours of
multi-isoform loci), L3 holds, L4 holds.

## Result (job 4520396; `judge.py` in the workspace)
- **L1 HOLDS, with no change at all:** in all eight planted sets the transcripts labelled expressed, the mode and the three
  label counts are identical under the two rules (planted families have no overlapping multi-model loci).
- **L2 FAILS by its bound:** on KB3781 527 of 18,316 loci change status (2.9%; bound 1%): 521 `homology_only` ->
  `expressed`, 3 `expressed` -> `homology_only`, 3 `homology_only` -> `shared`. Labels 17,176 / 1,085 / 55 -> 17,694 / 564 /
  58: almost half of the loci called homology_only under the old rule were loci whose reads a neighbour had taken.
  The 521: median 9 reads placed under the union rule; 45 with one read, 152 with 2-5, 154 with 6-20, 170 with more than 20.
  Haplotype truth: 50 lie on truth families, 8 hold a read the truth decides, all 8 a read truly from the locus (62 reads
  from there, 0 from elsewhere); loci expressed under both rules 282 of 282.
  My bound of 1% was a guess at the size; the direction is the predicted one and far larger.
- **L3 HOLDS:** under the union rule KB3781's labels are identical with and without second models (0 loci change status,
  0 change their placed count) and the 260 families are the same.
- **L4 HOLDS:** no warning; cargo test 1,591 passed.
Because L2 missed its bound the default was put back to the user with these numbers.

## Decision (user, 2026-11-28): the union rule is the default; with it, second models (row 1993) are the default too
`RUSTLE_LOCUS_EXON_UNION` unset = 1 (0 = the counting before); `RUSTLE_ALT_ENDS` unset = 1 (0 = off).
Check (job 4520558, fly through the whole `all`): no warning, 13 second models, labels written; `RUSTLE_ALT_ENDS=0`
reproduces the previous default's `PREFIX.gtf` byte for byte; a second run redoes nothing; cargo test 1,591 passed.
Labels made before this date used the old counting (KB3781: expressed 17,176 -> 17,694, homology_only 1,085 -> 564).
