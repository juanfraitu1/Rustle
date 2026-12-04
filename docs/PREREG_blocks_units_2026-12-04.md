# PREREG row 2107: duplicated blocks coupled with the all-against-all and the family graphs, four ideas (2026-12-04)

User, 2026-12-04, after row 2103's block labels: "what can we do to couple this idea with the minimap2 all by all or
the variation graph comparisons?" and, to the four ideas offered, "yes, lets do all 4 and see what helps". Written
before any of the four was computed. Nothing here changes the family definition (SD edges, gates and cuts are closed
classes); every part is a label or a report on top of the `families` stage.

Data: the six uniform testis runs of row 2087 (`r2087_pan_family_splicing/TAG/g.*`), their own all-against-all
(`g.fam.loci.gated.paf`, the alignments the stage kept after its exon gate) and family table (`g.fam.copies.tsv`);
row 2082's sequence-defined members and classes (`age/`); row 2103's alignments. Workspace `r2107_blocks_units`,
`bench/pan_graph/blocks_units.py` (self-test passes).

## Part 1: block labels from the stage's own alignments
Per member locus of a family of >= 2: partners = other loci aligned to it with identity >= 0.90 (1 - `de`) over
>= 1,000 bases (the usual definition of a segmental duplication); the nearest partner, its identity, the share of
the locus aligned; `in_block` = a partner exists.
- **B1 (it is a duplication label):** on human, `in_block` agrees with "at least 1 kb of the locus lies in a SEDEF
  duplication" for >= 0.85 of the member loci. Predicted: holds, 0.85-0.92.
Helps = B1 holds: the label can stand in for a duplication track in the five apes that have none here.

## Part 2: duplication units across families
Families A and B (stage families of >= 2) form a UNIT when >= 2 loci of A each have a locus of B within 50 kb, >= 2
loci of B are so paired, and the paired A loci are not all within 200 kb of each other (one tandem neighbourhood is
not a unit).
- **U1 (the published unit):** stage families holding row 2082's MAPKBP1 members and those holding its SPTBN5 members
  are called a unit in >= 2 of gorilla, chimpanzee, bonobo, counting the species where both have >= 2 loci in
  different families. Predicted: holds in 2 of 3 (few of these copies are transcribed in testis).
- **U2 (not chance):** units called >= 5 x the mean of 100 shuffles of the family labels over the same loci, on >= 5
  of the six samples. Predicted: holds.
- **U3 (it explains outsiders):** of row 2103's outsider genes found by the locus arm and not by the isoform arm,
  >= 0.70 lie within 50 kb of a member of that family in that genome. Predicted: holds, about 0.8.
Helps = U1 and U3 hold (U2 is the guard).

## Part 3: one graph per unit, genes as paths inside it
The MAPKBP1 - SPTBN5 unit in six species: one locus per copy from the MAPKBP1 member to its SPTBN5 member (within
200 kb), one graph (`gene_graph.build`), the annotated transcripts of both genes as paths.
- **G1 (the copies merge):** graph size <= 1.5 x the longest unit. Predicted: holds.
Description: per copy, which genes of the unit are present, their reading frames against human, assembled
transcripts, row 2082's class. Helps = G1 holds and the table gives per copy what took four hand checks today.

## Part 4: block identity as the age label
Stage member loci laid on row 2082's members (largest span overlap), all eleven families of `age/`, six samples.
- **A1:** the identity to the nearest partner (part 1) is higher for copies classed `specific` (younger than every
  split) than for `shared`: AUC >= 0.70, read only with >= 30 copies in each class. Predicted: holds, about 0.75.
Helps = A1 holds: one genome's own alignments order the copies by age without a second species.

## Limits stated beforehand
The stage aligns expressed loci only, and its gated file drops alignments without exon overlap: a silent or
intronic block is not seen. Human truth for B1 only. One known unit for U1 and part 3. Row 2082's classes come from
transcript sequence and nearest copies, no tree. Seven to eleven hand-picked families, one tissue.

## Result
Pending.
