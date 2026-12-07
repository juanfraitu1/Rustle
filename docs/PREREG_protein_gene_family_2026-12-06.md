# Pre-registration, row 2164: the gene family as the protein-level family, the multi-copy family as the stage's (2026-12-06)

> **Read first (2026-12-07, row 2201).** The result numbers in this file were made before the unit fix of row 2199 (a gene with a single coding transcript had no unit in the protein rule) and are kept as the record of what was run. The valid numbers and verdicts are in the section "Result on the fixed units" of this file; every section marked SUPERSEDED holds pre-fix numbers and, for every claim, in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

Goal of 2026-12-05 (user): fewer false members, more members recalled, and the distinction between a gene family and
a multi-copy gene family. Written before the run. Workspace `r2164_protein_gene_family`,
script `bench/denovo_eval/protein_tier.py`; assemblies and stage families of row 2104 (A119b, HG002, WTC11 r1).

## Why
Row 2163: the stage (all-against-all of locus DNA) recalls 0.88 to 0.92 of pairs duplicated in the great apes on
A119b and about 0.01 of pairs older than the simiiform ancestor. DNA does not align across old paralogues; protein
does. The literature the thesis follows defines gene families on proteins (Yoo 2025, Makova 2024: blastp, 50 %
identity over 35 % of the longer protein, transitive closure) and multi-copy or ampliconic families on DNA identity.
The repository already has both pieces (`tools/transcript_proteins.py`, `bench/pan_graph/protein_families.py`;
description of 2026-12-04 and row 2125: protein-only pairs do not align as DNA), but never scored the protein
families against the truth, by age.

## Definition under test
- **Multi-copy gene family** = the stage's family (unchanged).
- **Gene family** = the protein family: an all-against-all of the proteins of the assembled transcripts (one protein
  per coding unit), Yoo's rule, connected components.
- **Union** (reported) = loci joined by either.
Proteins come from the assembled transcripts; the reading frame is carried over from an overlapping annotated gene
where one exists, else the longest open frame. So the gene-family tier is annotation-assisted in its frames; the
variant without open frames is reported beside it.

## Claims (three samples; a claim holds on at least 2 of 3). Truth = Compara pairs, `pairscore.py`
- G1 (older members recalled). Recall of pairs dated Simiiformes or older, up to Eutheria, in the protein families is
  at least the stage's + 0.30.
- G2 (not bought with unrelated pairs). Precision of the protein families against the wide truth (Eutheria, column
  `precision_wide`) is at least 0.80.
- G3 (the tiers nest). Of the truth pairs dated to the apes that the stage puts in one family, at least 0.80 are
  also in one protein family.
Reported without a bar: recall by age class for stage, protein families and union; precision at the ape, simiiform
and wide levels; the variant without open frames; the largest protein family.

## Predicted
G1 holds (protein recall of old pairs 0.4 to 0.6). G2 fails narrowly (single linkage chains large families: the
largest held 547 units on 2026-12-04). G3 fails narrowly (pair agreement was 0.78).

## Reading
G1 and G2 hold: the two-tier definition is proposed to the user (gene family = protein tier, multi-copy family =
stage), G3 saying whether the second sits inside the first. G1 holds, G2 fails: the protein tier recalls old members
but needs a clustering other than single linkage before it is a definition. G1 fails: proteins of assembled
transcripts do not reach old paralogues either, and the wide gene family is out of reach of this data.

## Result on the fixed units (2026-12-07, row 2201): the valid numbers
CORRECTION 2026-12-07 (row 2201; the unit bug of row 2199 is fixed, every table rebuilt and rescored): G1 HOLDS (3 of 3; before HOLDS, 2 of 3); G2 FAILS (0 of 3; before FAILS, 0 of 3); G3 FAILS (1 of 3; before FAILS, 0 of 3). No ruling changes. Numbers above are pre-fix; per-sample numbers in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

| claim | bar | sample | pre-fix (superseded) | on the fixed units | verdict |
|---|---|---|---|---|---|
| G1 | old-pair recall, stage -> protein families, >= +0.30 | A119b | 0.107 -> 0.415 | 0.107 -> 0.555 | holds |
| G1 | old-pair recall, stage -> protein families, >= +0.30 | HG002 | 0.030 -> 0.613 | 0.030 -> 0.721 | holds |
| G1 | old-pair recall, stage -> protein families, >= +0.30 | WTC11 r1 | 0.050 -> 0.336 | 0.050 -> 0.764 | holds |
| G1 | old-pair recall, stage -> protein families, >= +0.30 | **VERDICT (needs 2 of 3)** | 2 of 3 | 3 of 3 | **HOLDS** |
| G2 | precision_wide of the protein families >= 0.80 | A119b | 0.021 | 0.022 | fails |
| G2 | precision_wide of the protein families >= 0.80 | HG002 | 0.007 | 0.008 | fails |
| G2 | precision_wide of the protein families >= 0.80 | WTC11 r1 | 0.006 | 0.007 | fails |
| G2 | precision_wide of the protein families >= 0.80 | **VERDICT (needs 2 of 3)** | 0 of 3 | 0 of 3 | **FAILS** |
| G3 | stage's ape-dated hit pairs also in one protein family >= 0.80 | A119b | 746 of 1134 (0.658) | 957 of 1134 (0.844) | holds |
| G3 | stage's ape-dated hit pairs also in one protein family >= 0.80 | HG002 | 86 of 146 (0.589) | 101 of 146 (0.692) | fails |
| G3 | stage's ape-dated hit pairs also in one protein family >= 0.80 | WTC11 r1 | 47 of 113 (0.416) | 73 of 113 (0.646) | fails |
| G3 | stage's ape-dated hit pairs also in one protein family >= 0.80 | **VERDICT (needs 2 of 3)** | 0 of 3 | 1 of 3 | **FAILS** |

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Result (2026-12-06, job 4553216, `r2164_protein_gene_family/*.{ape,sim,old,wide,classes}.txt`)
Deviation: the first run (job 4553178, kept in `nocds/`) was given an annotation without coding lines, so no frame
was carried over and only family transcripts got a protein; it could not test the claim and is not a result. I saw
its scores before finding the fault. Rerun with the RefSeq annotation of the earlier protein runs
(`annot_dl/refseq.gff3.gz`); claims and bars unchanged.

| claim | A119b | HG002 | WTC11 r1 | result |
|---|---|---|---|---|
| G1 recall of old pairs (Simiiformes to Eutheria), stage -> protein families | 0.107 -> 0.415 | 0.030 -> 0.613 | 0.050 -> 0.336 | HOLDS, 2 of 3 (r1 +0.286) |
| G2 precision of the protein families against the wide truth (bar 0.80) | 0.021 | 0.007 | 0.006 | FAILS |
| G3 the stage's ape-dated hit pairs that are also in one protein family (bar 0.80) | 746 / 1,134 (0.658) | 86 / 146 (0.589) | 47 / 113 (0.416) | FAILS |

Registered reading: **the protein tier recalls old members but single linkage is not a definition.** One component
holds 372 units on A119b (the zinc-finger genes around chr19:37 Mb; 370 and 271 on the other samples) and makes
69,000 of the 69,731 predicted pairs. Of the pairs outside the wide truth, 68,511 of 68,890 are related by another
source (an older Compara node, one HGNC group, one symbol): pairs related by no source are 0.005 of all. So the
tier's error is chaining and the narrowness of the bar's truth together; the bar still fails as written.
G3 fails because many stage loci carry no protein (1,313 units on stage loci against 4,341 loci on A119b).
My predictions: G1 right, G2 "narrowly" wrong by far, G3 wrong by more than expected.

**Recall by the age of the duplication** (stage / protein families / either):

| dated to | A119b | HG002 | WTC11 r1 |
|---|---|---|---|
| human | 0.923 / 0.646 / 0.932 | 0.655 / 0.507 / 0.852 | 0.688 / 0.376 / 0.806 |
| Homininae | 0.882 / 0.774 / 0.954 | 0.441 / 0.324 / 0.667 | 0.677 / 0.231 / 0.785 |
| Catarrhini | 0.701 / 0.711 / 0.853 | 0.380 / 0.620 / 0.789 | 0.353 / 0.569 / 0.745 |
| Simiiformes | 0.309 / 0.450 / 0.665 | 0.090 / 0.690 / 0.770 | 0.144 / 0.462 / 0.663 |
| Haplorrhini, Primates | 0.013 / 0.728 / 0.735 | 0.011 / 0.880 / 0.924 | 0.014 / 0.521 / 0.575 |
| older, to Eutheria | 0.010 / 0.313 / 0.335 | 0.015 / 0.493 / 0.515 | 0.021 / 0.226 / 0.288 |

The two rules are complementary: locus DNA finds the recent copies, protein finds the old relatives, and either
together recalls more than each at every age (wide recall 0.547 -> 0.738, 0.237 -> 0.705, 0.238 -> 0.549). What is
missing for a definition is a clustering of the protein tier that does not chain (next row).
