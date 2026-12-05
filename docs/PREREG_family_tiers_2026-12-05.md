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
