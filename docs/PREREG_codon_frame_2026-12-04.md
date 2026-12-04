# PREREG row 2117: the reading frame of a copy, read on the family graph (2026-12-04)

User idea: "a phase-expanded splice / variation graph with a 64 x 21 translation matrix T", as a protein layer on
the family graph (the earlier protein layers, rows 1589, 1590, 1480, were protein SIMILARITY as a family rule and
stay closed; this one labels copies inside a family already defined on DNA). Step 0 of the same day (no row) ran on
the seven graphs of row 2087. Written before any graph of this row is built. Workspace `r2117_codon_frame`;
`bench/pan_graph/codon_graph.py` at the commit of this document.

## Rule (frozen; the header of the script is the full statement)
The family graph of `family_splicing.py`: one path per annotated member locus of the six genomes. A member is walked
along the coding positions of its REFERENCE = the nearest other protein-coding member whose annotated coding sequence
is one open frame (row 2082's distance; the member itself is left out). The reference's coding bases give the graph
positions a phase (index mod 3); where the member leaves the reference and rejoins it, the codons are compared
through T (64 codons x 20 amino acids + stop): synonymous, missense, nonsense, frameshift, in-frame indel.
`intact` = at least 0.90 of the reference coding bases reached, at most 0.05 of them walked out of phase, no stop
before 0.95 of the protein; `not_comparable` = under 0.50 reached; else `broken`.

## Seen and unseen
Step 0 set this rule on CT47A, LRPAP1, MAPKBP1, SPATA31, SPTBN5, TBC1D3, XAGE (three corrections after looking: the
reference per member instead of one human frame; bases out of phase instead of the count of frameshift events; half
a base charged for an indel inside an exon, because a tandem repeat folded by the graph gave a false insertion).
On them: coding 178 intact / 21 broken, pseudogene 6 / 28, "low quality protein" 14 / 33. Not evidence.
**Judged here: GOLGA8, GOLGA6L, NPIP.** No graph of them exists (row 2087 left them out for size).

## Truth
The human members only, by the RefSeq label of the human annotation (`protein_coding` against `*pseudogene`):
the human pseudogenes of these families are named, curated genes (GOLGA8CP, GOLGA6L17P, PKD1P1 ...), while the ape
labels come from the automatic pipeline, which itself calls a pseudogene from a broken frame. Counted before the
run, labels only: coding 21 + 28 + 21, pseudogene 6 + 3 + 5, lncRNA 6 + 2 + 1 (GOLGA8 and GOLGA6L share members; a
member counts once, under the first of GOLGA8, GOLGA6L, NPIP that holds it).

## Claims (human members of the three families pooled; `codon_graph.py score HSA`)
- **H1:** of the comparable protein-coding members, at least 0.80 are `intact`. Predicted: FAILS, 0.60 to 0.80
  (GOLGA6L and NPIP carry tandem repeats of variable length inside coding exons; a copy-number difference that is
  not a multiple of three, or a folded repeat, reads as a frameshift).
- **H2:** of the comparable pseudogene members, at least 0.70 are `broken`; needs at least 10 comparable, else not
  readable. Predicted: holds if readable; several of the 14 may be fragments and fall out as not comparable.
- **H3:** at most 0.20 of the coding and pseudogene members are `not_comparable`. Predicted: holds.
Description, not judged: each family alone; the five ape species; lncRNA members; the labels of CHM13 GENCODE for
the same human members; nonsense codons per copy and missense / synonymous counts by label; the build time.

## Cost
Three graphs built side by side in one job, 72 cores, limit 1 h 30 (row 2087: seven families up to 89 members in
550 s; the pairwise step is quadratic, the largest family here has 240 members: about 30 to 60 min expected).
Reaching the limit = the row FAILS as not runnable at this size.

## Limits stated beforehand
The frame comes from an annotation (the reference member), so this is a guided label, not a de novo one. One
reference per member: a copy that codes with other exons or in another frame reads as broken. Exon ends of the
member are taken ungapped across an intron (no splice-site check). The truth is small (14 pseudogenes at most) and
one species. Missense / synonymous is a count ratio, not dN / dS. Nothing here feeds the family definition.
