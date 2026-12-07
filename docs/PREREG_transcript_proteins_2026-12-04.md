# PREREG row 2123: a protein on every transcript of a family, checked on Yoo's protein-supported copies (2026-12-04)

> **Read first (2026-12-07, row 2201).** The result numbers in this file were made before the unit fix of row 2199 (a gene with a single coding transcript had no unit in the protein rule) and are kept as the record of what was run. The valid numbers and verdicts are in the section "Result on the fixed units" of this file; every section marked SUPERSEDED holds pre-fix numbers and, for every claim, in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

User goal (2026-12-04): "every assembled transcript of a multi-copy family carries its coding region and protein
under the same ID, with a column saying where the frame came from", so the RNA families can be compared copy by
copy with the protein-based families of Yoo and Makova; step 3 of it: "test it on a truth before trusting it".
Written before the tool has run on any ape. Workspace `r2123_transcript_proteins`; `tools/transcript_proteins.py`
and `bench/pan_graph/yoo_proteins.py` at the commit of this document.

## Seen (human only, not evidence)
ORFanage alone on the human testis run of row 2087: a CDS on 0.67 of the transcripts outside a family, 0.30 of
the 20,504 inside one. Of the 14,324 without: 2,808 share a locus with a transcript that has one, 4,519 sit in a
family with a coding locus elsewhere (611 loci), 6,997 in a family with none. The tool was written on this run:
family transcripts annotated 6,180, sibling 3,104 (median 0.77 of the sibling's protein length), open frame
5,241 (median 139 aa: many will be chance frames of non-coding RNA), none 5,979. 129 s.

## Rule (frozen; the header of the tool is the full statement)
`frame_source` per transcript: `annotated` (ORFanage, the species' own RefSeq annotation as template) else, for
family transcripts, `sibling` (miniprot of the family's annotated proteins on the transcript, first ATG to the
stop of the window holding the hit) else `open_frame` (longest ATG-to-stop, at least 100 aa) else `none`.

## Truth
Yoo 2025 Table VIII.38, chimpanzee, bonobo, gorilla (the testis runs of row 2087, never given to this tool).
A copy = one gene row. Marked = `***` (over 80 % homologous to the human copy) or `XXX` (ancestral): 27 copies
(JMJD7-PLA2G4B / PLA2G4B 18, LRPAP1 9). Unmarked gene rows = the contrast (MAPKBP1, SPTBN5, DOK7, HGFAC, some
JMJD7-PLA2G4B, LRPAP1-9; about 74). A copy's transcripts overlap its interval by half of the shorter; its protein
is the longest among them; `full` = at least 0.90 of the longest human RefSeq protein of the row's gene.

## Claims
- **P1:** at least 0.50 of the 27 marked copies yield a full protein. Predicted: FAILS, 0.30 to 0.50 (a copy needs
  a full-length transcript in testis; the readthrough gene is long).
- **P2:** the unmarked copies yield a full protein at most half as often as the marked ones (shares over all
  copies of each kind). Predicted: holds.
- **P3:** of the marked copies with at least one transcript, at least 0.60 yield a full protein. Predicted: holds
  narrowly (0.55 to 0.75).
Description, not judged: by species and gene; the frame source of the full proteins, and the copies that are full
only through `sibling` or `open_frame` (what the tool adds over the annotation); the counts of each source per
species; run time.

## Cost
Three species in one job, limit 40 min (human: 129 s). Reaching it = FAILS as not runnable.

## Limits stated beforehand
Length against the human protein is not identity: a long chance frame would count (unlikely at these lengths, not
excluded). 27 marked copies, two families, one tissue. The ape annotation already holds most of these copies, so
the test mostly checks that the frame is carried over, less the sibling route. The half-overlap rule lets a
readthrough transcript count for a neighbouring gene row. `***` was assigned by Yoo against the human copy; an
unmarked copy can still code for a shorter protein.

## Result (2026-12-04, job 4548887, 103 s): P1 FAILS, P2 holds, P3 FAILS
- **P1 FAILS, below my range:** 7 of 27 marked copies yield a full protein = 0.26 (bar 0.50; predicted 0.30 to 0.50).
- **P2 holds as predicted:** unmarked 2 of 74 = 0.03 against 0.26.
- **P3 FAILS, prediction wrong:** 7 of the 25 marked copies with a transcript = 0.28 (bar 0.60; predicted 0.55 to
  0.75). Transcripts are there (25 of 27 copies, 1 to 15 each); the full-length protein is not.

Description. The two families split completely: LRPAP1 (357 aa) 7 of 9 full (6 annotated, 1 sibling; one copy
without a transcript, one sibling protein of 201 aa); JMJD7-PLA2G4B / PLA2G4B (1,012 / 781 aa) 0 of 18, best
proteins 104 to 853 aa (median about 540), 17 of 18 from `annotated`. Against PLA2G4B alone (781 aa) two gorilla
copies (853 aa) would pass; the reference choice is not the cause. Not checked: whether the short proteins come
from transcripts that are not full length or from copies whose annotated protein is itself shorter.
What the tool adds over the annotation here: one full copy (LRPAP1-3, sibling) and two partial ones.
Family transcripts by source, GGO / PPA / PTR: annotated 3,737 / 2,455 / 2,374; sibling 496 / 337 / 349; open
frame 405 / 363 / 281; none 470 / 440 / 480. The apes' own annotations cover far more family transcripts (0.73
to 0.68) than RefSeq projected on CHM13 did for human (0.30).

Reading: the continuity itself works (same ID from transcript to coding region to protein, source stated, a
minute per species) and marked copies get full proteins ten times as often as unmarked ones, but a "full-length
protein per protein-supported copy" is not delivered for a long gene: 0 of 18. The limit is upstream of the frame
(what the assembled transcripts span), not the frame carrying.

## Result on the fixed units (2026-12-07, row 2201): the valid numbers
The corrected figures cited above (1,412 / 1,035 protein families outside the RNA families, pair agreement 0.78 / 0.72) predate the unit fix of row 2199. On the fixed units: 1,740 / 1,595 and 0.76 / 0.73; full table in `docs/PREREG_rule_ages_2026-12-04.md`.

The judged result of this row (P1, P2, P3: proteins on transcripts against annotated proteins) does not use the family units and is unchanged.

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): After the row (description, not judged; 2026-12-04)
**SUPERSEDED in part (2026-12-05):** the family counts below used a gene_id as the unit outside the RNA
families, which made families of one gene with itself. Corrected figures (1,412 protein families outside the RNA
families, pair agreement 0.78) and the whole thread: `docs/PROTEIN_AND_RNA_FAMILIES.md`,
`docs/PREREG_rule_ages_2026-12-04.md`.

**Yoo's family rule on our proteins** (`bench/pan_graph/protein_families.py`, human testis run, workspace
`protein_families_step4_2026-12-04`, 171 s): one protein per locus of an RNA family or per gene outside them;
edge = blastp hit of at least 50 % identity over at least 35 % of the longer protein; single linkage. Proteins
from `annotated` + `sibling` (with `open_frame` added in brackets):
- 1,003 RNA families: 160 with one transcribed locus, 508 (214) with fewer than two protein loci = cannot be
  compared, 335 (629) comparable. Of the comparable: all protein loci in one protein family 220 (319), some
  linked 52 (143), none linked 63 (167). Pairs of loci in one RNA family, both with a protein: 2,190 of 2,867 =
  0.76 (9,933 of 12,574 = 0.79) are also in one protein family.
- 2,988 (3,134) protein families: 131 (224) inside one RNA family, 144 (141) one RNA family plus genes outside
  any, 41 (106) joining two or more RNA families, **2,672 (2,663) made only of genes outside every RNA family**.
  The largest protein family has 547 units and joins 34 RNA families (single linkage chains old families).
Reading: where both rules can speak they mostly agree (three quarters of RNA family pairs), but they answer
different questions. The protein rule finds about 2,700 families of older paralogs that the RNA rule does not
call and chains dozens of RNA families into one; the RNA rule calls 508 families the protein rule cannot see
(no protein on two loci). Not checked: the 63 comparable RNA families with no protein link one by one; one HSP
per pair, not chained; the proteins are those of assembled transcripts, often partial (this row).

**Driver stage** `proteins` (opt-in, never in `all`): `tools/rustle_pipeline.sh proteins --bam B --fasta G --gff
ANNOT --out PREFIX` -> `PREFIX.proteins.{gtf,faa,tsv}`. Run end to end on the bonobo run (60 s). Not a default.
