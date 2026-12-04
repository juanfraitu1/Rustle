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

## Result (job 4545956, 4 min; `r2108_annotation_units/{age2,unit_MAPKBP1,unit_LRPAP1}`, tables `unit_*/units.tsv`)
- **V1 HOLDS: 12 of 12** published (pair, species) calls are made, the three gorilla LRPAP1 / DOK7 / HGFAC pairs
  included (new members by the sequence rule: DOK7 gorilla 5, human 1, chimpanzee 1; HGFAC gorilla 8, one elsewhere).
- **V2 HOLDS: 0 of 450** other combinations called (0 of 268 where both families have >= 2 members). GOLGA8 with
  GOLGA6L, set aside, is called in all six species. On annotated members the rule that failed on the stage's families
  (row 2107) returns exactly the published units and nothing else: the limit there was the stage seeing only
  transcribed loci, not the rule.
- **W1 FAILS by the second graph:** MAPKBP1 + SPTBN5 + JMJD7-PLA2G4B 246 kb for a longest unit of 224 kb (1.10);
  LRPAP1 + DOK7 + HGFAC 152 kb for 100 kb (1.52, bar 1.5). I predicted both would hold.
- **W2 HOLDS at the bar:** 6 of 10 gorilla units carry a JMJD7-PLA2G4B-family frame >= 0.7 of the human unit's.

Per-copy table of the three-gene unit (units | frame >= 0.7: MAPKBP1, SPTBN5, JMJD7-PLA2G4B | all three | with an
assembled transcript: MAPKBP1, SPTBN5, JMJD7-PLA2G4B):
human 1 | 1, 1, 1 | 1 | 1, 1, 1; chimpanzee 11 | 2, 1, 8 | 1 | 7, 2, 10; bonobo 6 | 1, 1, 3 | 1 | 3, 2, 6;
gorilla 10 | 7, 2, 6 | 2 | 2, 7, 10; each orangutan 1 | 1, 1, 1 | 1 | 1, 1, 1.
- The third gene is the one that stays a gene: JMJD7-PLA2G4B has a transcript in 26 of the 27 units of gorilla,
  chimpanzee and bonobo and a near-full frame in 17. Yoo report six PLA2G4B-JMJD7 copies in chimpanzee and three in
  bonobo; here 8 and 3 by the frame measure.
- Every partner is present in all 30 units: the unit is copied whole, then genes decay unevenly inside it.
- Row 2107's table had paired one gorilla unit across 148 kb; anchors are now taken in genomic order (graph 316 kb
  -> 246 kb). The species counts of row 2107 for MAPKBP1 and SPTBN5 are unchanged.
Second unit (LRPAP1 | with DOK7 and HGFAC | frames LRPAP1, DOK7, HGFAC): gorilla 14 | 5 | 11, 1, 3; the other
species 1-2 LRPAP1 members with at most one complete unit. Yoo list the ancestral locus plus nine copies in gorilla;
by annotated members only 5 of 14 LRPAP1 copies have both neighbours, and four are LRPAP1 alone on 20 kb. The gorilla
ancestral DOK7 is not a member by the sequence rule (limit of the rule, not checked further).

**What helps.** Calling units on annotated members works as hoped and the unit graph takes a third gene without
growing (1.10). The second unit shows the table generalises, with a looser graph (partial units of different extent).
Not done: units on every annotated family genome-wide (only 13 families here), unannotated copies in the tables,
Yoo's Table VIII.38 as copy-level truth.
