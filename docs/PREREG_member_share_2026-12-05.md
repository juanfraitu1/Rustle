# PREREG row 2136: a member against its whole family (own exon share) (2026-12-05)

User /goal: better family definition by graph-to-graph comparison, fewer false positives. Written before the
held-out samples are run. `bench/o2_truth/member_share.py` at the commit of this document; workspace
`r2136_member_share`. A post-filter on the default stage's `fam.copies.tsv`; the stage is not touched.

## Why
Row 2135's addendum: the stage's false pairs concentrate on one gene per family (182 of 249 on A119b), a long
partner gene beside a real family (PKD1 in NPIP, USP6 in TBC1D3). The stage's exon-sharing rule is pairwise and
asks half of the exons of the locus with FEWER exons, so the long partner passes through small neighbours.
**Rule:** an exon of a spliced member is shared when half of it aligns to ANY other member of its family (row
2035's exon alignment); own share = shared exons / exons; a member under **0.5** leaves.
Near a closed class, said openly: rows 2023 - 2030 (base share on a variation graph as a fusion LABEL), 2116
(core exons of pan-graph copy rows), register H (reciprocal coverage per PAIR, broke NPIP). This is none of the
three (member against the family union, on the stage's families), but it is a share bar: 0.5 is the stage's own
bar, the only value tried, and is not to be tuned.

## Development (seen: A119b, HG002, WTC11 r1; not evidence)
Precision / recall stage -> filtered: 0.883 / 0.819 -> 0.930 / 0.749; 0.912 / 0.734 -> 0.956 / 0.709;
0.675 / 0.384 -> 0.843 / 0.324. False pairs 235 -> 123, 67 -> 31, 52 -> 17. Members removed 1140 of 4117,
444 of 1372, 241 of 477 judged (coding and non-coding loci).

## Judged on WTC11 r3 and r2 (stage tables of rows 2016 / 2104, exon alignments of row 2135)
`pairscore.py` default level. Both must hold for a claim to hold.
- **F1:** false pairs <= 0.6 x the stage's. Predicted: holds.
- **F2:** precision >= stage + 0.04. Predicted: holds.
- **F3:** recall >= stage - 0.07. Predicted: uncertain (development -0.070, -0.025, -0.060); fails on one.
Headline = F1 and F2 and F3. Described, not judged: which genes leave (named partner genes; true members lost).

## Limits stated beforehand
Both held-out samples are WTC11. Members the stage split into parts, single-exon members and loci without an exon
alignment are never removed. A true member with many extra exons of its own (long isoforms, a copy with a private
3' end) leaves: that is the expected recall cost. Nothing becomes a default.

## Result (2026-12-05): F1 HOLDS, F2 HOLDS, F3 FAILS on WTC11 r3 (as predicted: fails on one); headline FAILS
| stage -> filtered | WTC11 r3 | WTC11 r2 |
|---|---|---|
| false pairs (of them related) | 50 (39) -> 21 (21) | 56 (32) -> 24 (20) |
| precision | 0.711 -> 0.822 | 0.713 -> 0.839 |
| recall | 0.441 -> 0.348 | 0.496 -> 0.446 |
| true pairs | 123 -> 97 | 139 -> 125 |
| members removed of judged | 280 of 557 | 231 of 507 |

F1 0.42, 0.43 of the stage's false pairs. F2 +0.111, +0.126. F3 -0.093 (bar -0.07), -0.050.
All false pairs left on r3 are "related" (older relatives / HGNC group): every unrelated false pair is gone there
(11 -> 0; r2 24 -> 4).
True member genes lost: r3 CCDC74A / B, CSAG1 / 2 / 3, GTF2IRD2 / 2B, MT1G / H, PCDH11X / Y, TYW1 / TYW1B,
ZNF33A / B, six other ZNF, GOLGA8A, NBPF9, NPIPB6; r2 ANKRD36B / C, BTN3A2 / 3, EIF5A / EIF5AL1, MT1G / H,
PCDH11X / Y, CSAG1, GOLGA2, ZNF718. Many are two-gene families (both leave together), not partner genes.

Say: set against the whole family, own exon share removes more than half of the stage's false pairs and all or
nearly all unrelated ones, +0.11 to +0.13 precision, on two held-out runs; it costs 0.05 - 0.09 recall, more than
the registered tolerance on one. Not a candidate default as it stands. Do not tune 0.5.
Not checked: why real two-gene families fail the share (missing exon alignment against a real difference in exon
structure); non-WTC11 held-out samples; apes; the removed non-coding members.

## After the row: are the removals an artefact? (2026-12-05; description on samples already seen, no claim)
Of 280 members removed on r3, 239 have an own share of exactly 0: no exon alignment record with any other member
(15 of 24 two-locus families where both leave have none; exons there are repeat-masked or too diverged for the
exon alignment, the stage linked them by locus span). Variant "no exon alignment = not judged" (now the script's
behaviour; `SHARE_UNALIGNED=remove` gives the registered rule). Precision / recall, stage -> variant:
A119b 0.883 / 0.819 -> 0.924 / 0.773; HG002 0.912 / 0.734 -> 0.944 / 0.715; WTC11 r1 0.675 / 0.384 -> 0.710 / 0.331;
r3 0.711 / 0.441 -> 0.762 / 0.391; r2 0.713 / 0.496 -> 0.761 / 0.479 (false pairs 235 -> 138, 67 -> 40, 52 -> 38,
50 -> 34, 56 -> 42). Files `synonymous_step0_2026-12-05/share2/`.
Reading: the unaligned members were not only an artefact; they carried about half of the precision gain (families
held by span similarity alone, such as the unrelated cluster on WTC11 r1). Both variants trade roughly one point of
recall for one to two of precision; neither removes false pairs for free. Whether that trade is wanted is the
user's decision; no further variant should be tried on these five samples (all seen now).

## Read witness for members (2026-12-05; development samples only, description, not registered)
A member stays only if it shares multimapping reads (row 2070's candidate pairs) with another member of its family
(`synonymous_step0_2026-12-05/reads/read_witness.py`). Precision / recall stage -> rule: A119b 0.883 / 0.819 ->
0.866 / 0.567; HG002 0.912 / 0.734 -> 0.786 / 0.174; WTC11 r1 0.675 / 0.384 -> 0.741 / 0.356. Worse on both axes on
two of three: row 2070's pairs are candidates for missing members, not a complete record of shared reads, so most
true members have no pair. Not a candidate; no held-out run. A fair read test would need shared-read counts for
every locus pair of the stage (a new read pass), not tried.

## Read share of a member (2026-12-05; development samples only, description, not registered)
The fair read test: `bench/o2_truth/member_reads.py` fetches the read names at every member locus of the stage's
table (seconds per sample, no full pass); read share = a member's reads also found at another member / its reads;
under 0.5 leaves. Precision / recall stage -> rule: A119b 0.883 / 0.819 -> 0.886 / 0.780; HG002 0.912 / 0.734 ->
0.918 / 0.723; WTC11 r1 0.675 / 0.384 -> 0.713 / 0.363 (false pairs 235 -> 217, 67 -> 61, 52 -> 41). True and
false pairs leave in nearly the stage's proportion on the two large samples. Not a candidate; no held-out run.
Files `synonymous_step0_2026-12-05/mreads/`.
With this the member-level filters on the stage's families are closed in three forms (exon share, candidate-pair
witness, read share).
