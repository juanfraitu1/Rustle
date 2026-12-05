# Pre-registration, row 2164: the gene family as the protein-level family, the multi-copy family as the stage's (2026-12-06)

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
