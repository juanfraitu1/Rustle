# Pre-registration, row 2163: gene family and multi-copy gene family as two tiers of one all-against-all (2026-12-05)

Goal of 2026-12-05 (user): improve the family definition so that fewer false members are included, and "maybe it is
important to distinguish between gene family and multi-copy gene family". Written before the run.
Workspace `r2163_family_tiers`, script `bench/denovo_eval/family_tiers.py`; inputs = the runs of row 2104 (one recipe,
seven samples), nothing is re-run.

## Why this and not another gate
The stage's "false" pairs are mostly real relatives older than the truth level (rows 2144 / 2145: counted as true,
precision is 0.88 to 0.97), and every member filter and gate change on this line is closed (rows 2105, 2109, 2131,
2135 - 2137, 2141, 2144). What the record lacks is a statement of WHICH family is meant. No document separates a
gene family (relatives of any age) from a multi-copy gene family (copies made recently, the thesis's subject), and
no row reports precision or recall by the age of a pair.

## Definition under test
- **Gene family** = the stage's family as it is (all-against-all of locus spans, exon-sharing edge, MCL).
- **Multi-copy gene family** = inside a gene family, the loci joined by alignments (the stage's own gated records)
  at an identity of at least T; identity = 1 - gap-compressed divergence of the pair's best record. A locus joined
  to nothing at T is a single-copy member of the gene family at that tier.
- T is not tuned. It is the sequence divergence between human and the outgroup of a clade, so that a tier holds the
  copies made since that clade's ancestor: 0.97 (gibbon: copies made in the apes, the headline tier), 0.935
  (macaque: catarrhines), 0.90 (marmoset: simiiformes, also the customary floor of a segmental duplication).
Truth for a tier = Compara paralogue pairs dated to that clade or younger (`pairscore.py --level`): apes = Homo
sapiens, Homininae, Hominidae, Hominoidea.

## Claims (five human samples: A119b, HG002, WTC11 r1 - r3; a claim holds on at least 4 of 5)
Headline tier 0.97 against the ape-level truth:
- H1 (fewer false pairs). Precision of the tier's pairs is at least the stage's precision on the same truth + 0.20.
- H2 (no recent copy lost). Recall of the tier is at least the stage's recall on the same truth - 0.05.
- H3 (unrelated pairs). The share of the tier's pairs that are related by no source (not Compara at any level, not
  one HGNC group, not one symbol) is at most half of that share among the stage's pairs.
Reported without a bar: the same three figures for tiers 0.935 and 0.90 against their clades; the stage's recall by
age class of the truth pair (the table that does not exist yet); loci without a stored record; the two gorillas.

## Predicted
H2 holds everywhere. H1 holds on four (the stage's precision at the ape level is low because most of its pairs are
older). H3 holds on A119b and HG002 and fails on WTC11, where the repeat-made family (HERV-H) is nearly identical
copies and stays in the tier.

## Reading
All three hold: the two tiers are proposed to the user as the definition (a column in the family table, no change
to the family itself). H2 fails: identity on whole loci loses recent copies and the tier is not a definition.
H1 or H3 fails with H2 holding: the tier is a label of age, not a cleaner family.

## Result (2026-12-06, job 4553173, `r2163_family_tiers/*.{ape,cat,sim,classes}.txt`)
Headline tier 0.97 against the ape-level truth, stage -> tier (A119b, HG002, WTC11 r1, r2, r3):

| claim | A119b | HG002 | r1 | r2 | r3 | result |
|---|---|---|---|---|---|---|
| H1 precision | 0.694 -> 0.897 | 0.601 -> 0.789 | 0.568 -> 0.875 | 0.538 -> 0.842 | 0.595 -> 0.847 | HOLDS, 4 of 5 (HG002 +0.188) |
| H2 recall | 0.897 -> 0.736 | 0.568 -> 0.436 | 0.677 -> 0.629 | 0.677 -> 0.619 | 0.749 -> 0.665 | FAILS, 1 of 5 |
| H3 pairs related by no source | 0.068 -> 0.055 | 0.091 -> 0.070 | 0.095 -> 0.008 | 0.123 -> 0.070 | 0.062 -> 0.031 | FAILS, 2 of 5 |

By the registered reading the tier is **not a definition**: an identity floor on the stored records loses recent
copies (pairs Compara dates to Hominidae or Hominoidea fall from 0.92 / 0.62 to 0.45 / 0.01 on A119b). My predictions:
H2 wrong (I expected it to hold), H1 right, H3 wrong in which samples. Tier 0.935 on A119b at the ape level:
0.856 / 0.798; tier 0.90: 0.738 / 0.812. Gorillas: the tier lowers precision at every level (0.162 -> 0.148,
0.204 -> 0.217), no gain. Loci without a stored record: 4 to 208 per sample.

**The table that did not exist: recall of the STAGE by the age of the truth pair** (pairs found / truth pairs):

| duplication dated to | A119b | HG002 | WTC11 r1 | r2 | r3 |
|---|---|---|---|---|---|
| human | 772 / 836 (0.923) | 93 / 142 (0.655) | 64 / 93 (0.688) | 65 / 91 (0.714) | 68 / 91 (0.747) |
| Homininae | 269 / 305 (0.882) | 45 / 102 (0.441) | 44 / 65 (0.677) | 35 / 55 (0.636) | 48 / 64 (0.750) |
| Hominidae | 55 / 60 (0.917) | 3 / 5 | 1 / 2 | 3 / 4 | 4 / 5 |
| Hominoidea | 43 / 69 (0.623) | 5 / 8 | 4 / 7 | 2 / 5 | 5 / 7 |
| Catarrhini | 143 / 204 (0.701) | 27 / 71 (0.380) | 18 / 51 (0.353) | 20 / 47 (0.426) | 18 / 52 (0.346) |
| Simiiformes | 108 / 349 (0.309) | 9 / 100 (0.090) | 15 / 104 (0.144) | 14 / 78 (0.179) | 13 / 97 (0.134) |
| Haplorrhini, Primates | 2 / 151 (0.013) | 1 / 92 | 1 / 73 | 1 / 66 | 0 / 66 |
| older, to Eutheria | 6 / 582 (0.010) | 4 / 270 | 5 / 243 | 5 / 234 | 5 / 280 |

Reading of the table (not a registered claim): the stage finds copies made in the apes and catarrhines and nearly
nothing older than the simiiform ancestor (about 0.01). What it produces is a **multi-copy gene family** in the
sense of recent duplicates; it is not a gene family in the wide sense, and the customary score at the simiiform
level mixes a class it finds (apes, 0.90 on A119b) with one it mostly misses (simiiformes, 0.31). The stage's
precision at the ape level is 0.54 to 0.69: its extra pairs are older relatives, as rows 2144 / 2145 found by hand.
