# PREREG row 2108: units called on annotated members; the unit graph with its third gene and a second unit (2026-12-04)

User, 2026-12-04, after row 2107: "lets for now keep the unit graph and the table. Can we also try the calling of
units on annotated members, and the second unit for the graph / third gene". Written before anything was computed.
Workspace `r2108_annotation_units`; `bench/pan_graph/blocks_units.py annunits` and `unit` (self-test passes).

## What is run
1. Two more families by row 2082's sequence rule (`copy_age.py`, seeds human DOK7 and HGFAC), six species, into
   `age2/` (the cached transcript table of `r2087_pan_family_splicing/age` is linked, not rebuilt).
2. **Units on annotated members.** Row 2107's rule UNCHANGED (families A and B are a unit in a species when >= 2
   loci of A each have a locus of B within 50 kb, >= 2 loci of B are so paired, and the paired A loci are not all
   within 200 kb), applied to the annotated members of the 13 sequence-defined families (row 2082's eleven + DOK7,
   HGFAC) in each of the six species. Silent copies are seen here; the stage's families did not hold them.
   A gene that the sequence rule puts in two families does not pair with itself.
3. **Unit graphs** (`gene_graph.build`, as row 2107 part 3), anchor family + partner families; a partner's members
   inside the unit (or the nearest within 200 kb) join it:
   - MAPKBP1 with SPTBN5 and JMJD7-PLA2G4B (the published three-gene unit; the third gene lies between the two);
   - LRPAP1 with DOK7 and HGFAC (Yoo 2025's second gorilla expansion: the ancestral locus plus nine copies).
   Per copy: genes present, reading frames against the human unit, assembled transcripts, row 2082's class.

## Claims
- **V1 (published units are called):** of 12 expected (pair, species) calls - MAPKBP1 / SPTBN5 / JMJD7-PLA2G4B
  pairwise in gorilla, chimpanzee and bonobo (9), LRPAP1 / DOK7 / HGFAC pairwise in gorilla (3) - at least 10.
  Predicted: holds for the nine; the gorilla LRPAP1 three are the doubt (DOK7 and HGFAC copies may be too partial to
  be members by the sequence rule): 9-12.
- **V2 (and little else):** of all other (pair, species) combinations of the 13 families at most 0.05 are called.
  GOLGA8 with GOLGA6L is set aside and reported (the two share the chromosome 15 breakpoint clusters). Predicted:
  holds, but the 358-member JMJD7-PLA2G4B family may pair with several families.
- **W1 (both unit graphs merge):** graph size <= 1.5 x the longest unit, for each of the two graphs. Predicted: holds.
- **W2 (the published gorilla ORFs):** in gorilla at least 6 units carry a JMJD7-PLA2G4B-family member with a frame
  >= 0.7 of the human unit's (Yoo: every copy of MAPKBP1 and JMJD7-PLA2G4B has a valid reading frame). Predicted:
  holds, 6-9.
Description: the per-copy tables of both units; LRPAP1 units in gorilla with all three genes against the published
ten; species other than gorilla.

## Limits stated beforehand
Annotated members only (an unannotated copy, such as the bonobo MAPKBP1 place of row 2103, is not in the tables);
thirteen hand-picked families, so V2 is a small null; frames are the longest frame of an annotated transcript, not
a protein alignment, and Yoo's criterion differs (>= 75% of the best protein hit); the distances of the rule were
fixed in row 2107 and are not changed here.

## Result
Pending.
