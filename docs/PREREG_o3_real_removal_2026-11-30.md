# PREREG: copies the reference lacks, on real reads (register 2004, 2026-11-30)

User goal: test the missing-copy engine; compare the individual the T2T genome was made from with another individual;
remove copies by hand and see whether the secondaries keep a print that can be rescued into the missing part.

Engine = `bench/o2_families/locus_sequences.py` as committed (rows 1983 / 1986), unchanged. Judged count: `--count conflicts`;
`sequences` is reported beside it. Loci by today's rule (`RUSTLE_LOCUS_EXON_UNION` default). New scripts, frozen before
the judged parts: `bench/o2_families/hide_real.py`, `bench/o2_families/missing_real.py`. Workspace `r2004_o3_real_removal`.

Samples: KB3781 (gorilla fibroblast, the individual of the reference `GGO.fa`; run `r1928_real_haplotypes/kb`) and OR6737
(another gorilla, testis; run `r1920_mono_from_primaries/real_or`).

## Part B: real copies removed (KB3781 on its own reference)
One expressed copy (>= 30 reads, span overlapping no other family copy) per multi-copy family is set to N; the families
are dealt into three disjoint parts. Part 0 = development (scripts are debugged on it); parts 1 and 2 = judged, pooled,
run once. Every read with any alignment on a removed span is re-aligned to the reduced reference with the original
options; all other reads keep their alignments. A read belongs to a removed copy when its original primary has half its
aligned bases there. The detector reads the family loci and every place those reads land.

- R1 (print): of the groups receiving >= 10 reads of removed copies, flagged >= 0.50.
- R2 (false flags): the same groups' other reads on the full reference flagged <= 0.10, AND groups with >= 20 primaries
  and no removed-copy read flagged <= 0.10.
- R3 (rescue): of removed copies with >= 20 placed reads that add >= 1 difference per kb where they land, >= 0.50 are
  seen as a sequence of their own (>= 5 reads, >= 80% the copy's). For each, the representative read is written out with
  its identity to the removed copy and to the landing place.
- Described, no bar: unmapped and clipped shares; share landing where the read already had a secondary; AUC of
  differences per kb, clip and number of secondaries for removed-copy reads against the other reads of their groups.

## Part A: the reference's individual against another
The detector on the family loci of each run. A1: OR6737's share of flagged groups (>= 20 primaries), re-weighted to
KB3781's groups per depth bin (20-99, 100-499, 500+), is >= 1.5 x KB3781's.

## Predictions (mine, before any run)
R1 holds near 0.55. R2 fails: real reads carry recurrent non-reference sequences (row 1928), baseline near 0.15.
R3 fails near 0.4 (rows 1983 / 1986: the most diverged copies are found least). A1 fails, ratio near 1.3.
Unmapped under 2%; at least 0.8 of the reads land where they had a secondary; no read feature above AUC 0.75.

## Limits stated beforehand
An N block is not a collapse. The assembly is not re-run on the reduced reference: reads landing where the original
assembly has no locus are not read (their share is reported). Part A compares two tissues and depths; depth is
re-weighted, tissue is not controlled. The origin label is the original primary, itself an alignment. Re-alignment uses
minimap2 2.30, the original 2.31.

## Development part (part 0, job 4524384; not judged)
42 copies removed, 60,168 reads of theirs: unmapped 0.003, clipped by 100+ bases 0.47, landed where the read already had a
secondary 0.998, at a locus the detector reads 0.96. Positive groups flagged 18 of 44 (conflicts); the same groups on the
full reference 10 of 38; groups without removed-copy reads 187 of 777. Copies adding >= 1 difference per kb seen 29 of
33, but the pure cluster holds a median 0.056 of the copy's reads. AUC removed-copy read v other read: differences per
kb 0.887, clip 0.879, secondaries 0.292. One part took 3.5 h (the detector's serial pass, twice per BAM).
Change made after it, before freezing: the scorer also prints the cluster's share of the copy's reads and the number of
positive groups with no other read. Bars and predictions unchanged. Scripts frozen: `r2004_o3_real_removal/frozen.md5`.

## Outcome (judged parts 1 and 2 pooled, job 4524647, 2026-11-30; scripts verified against frozen.md5)

Judged count `conflicts`; count of sequences in brackets.

| bar | result | verdict | predicted |
|---|---|---|---|
| R1 groups receiving >= 10 removed-copy reads flagged >= 0.50 | 33 of 82 = 0.402 (36 = 0.439) | FAILS | hold, about 0.55: WRONG |
| R2 same groups on the full reference <= 0.10 | 18 of 74 = 0.243 (20 = 0.270) | FAILS | fail, about 0.15: right, and worse than predicted |
| R2 groups without removed-copy reads <= 0.10 | 480 of 1843 = 0.260 (509 = 0.276) | FAILS | |
| R3 removed copies (>= 20 placed reads, >= 1 added difference per kb) seen >= 0.50 | 54 of 65 = 0.831 | HOLDS | fail, about 0.4: WRONG |
| A1 OR6737 flagged share, re-weighted, >= 1.5 x KB3781 | 0.208 v 0.182, ratio 1.14 (1.19) | FAILS | fail, about 1.3: right |

Other predictions: unmapped under 2%: right (370 of 55,922 = 0.007). At least 0.8 land where the read had a secondary:
right (0.990). No read feature with AUC above 0.75: WRONG (differences per kb 0.905 in part 2 and 0.773 in part 1; clip
0.692 / 0.674; number of secondaries 0.382 / 0.707, so unstable).

Reading. The flag does not tell a removed copy from the background: groups that took a removed copy's reads are flagged
0.40, groups that took none 0.26, and the reference individual on its own complete reference 0.18 of groups (0.54 of
groups with 500 or more primaries). 19 of the 74 groups with a baseline are newly flagged. The other individual is not
flagged more than the reference individual once depth is matched. What does work is the sequence itself: 83% of removed
copies that differ from where their reads land come out as a sequence of their own, and the reads land almost always
(0.99) on a place they already had as a secondary. The cluster that is purely the removed copy is small: a median
0.060 (part 2) and 0.125 (part 1) of the copy's placed reads.

Limits, unchanged: an N block is not a collapsed assembly; origin of a read = its original primary; OR6737 is testis
and KB3781 fibroblast at three times the depth, so A1 is confounded by tissue; "seen" needs the truth to name the
cluster, and no test here says which of the many flagged sequences in a group is a missing copy; no re-assembly of the
rescued sequences into a transcript was scored.
