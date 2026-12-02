# PREREG r2008: unspliced loci joined to spliced families through junction-spanning alignments (2026-11-30)

## Current state
Registered before any run. User goal: improve the family definition so that unspliced and spliced members mingle (other
graph concepts or interval trees welcome). Today (A119b, run of 2026-11-23): 1,320 families of >= 2 loci, 148 made only of
single-exon loci, 42 mixed. The stage aligns locus SPANS; an intronless copy meets its spliced relative exon by exon, with
the introns between.

## Not this (closed)
Row 1736: all-vs-all of spliced sequences as family edges, 7 or more new false pairs per new true one (older relatives
and domain-sharing genes align as well). Rows 1962, 1995 link check: read-given labels / links. This row uses neither
coverage edges nor reads.

## Rule R
- U = loci whose transcripts are all single-exon; S = the most-reads spliced transcript of every other locus, exons joined.
- Each U sequence against all S sequences, `minimap2 -x asm20 -c -N 50`. An alignment SPANS a junction of S when it covers
  15 bases on both sides of it with no insertion / deletion >= 10 bases there: the intron is absent in U, which a DNA copy
  of the gene would not show. Edge when >= J junctions are spanned and identity >= 0.80; U overlapping S's own span is skipped.
- Graph: bipartite U x S. Each U keeps ONE edge, the one with most junctions spanned, then highest identity, and becomes a
  leaf of that S locus's family (a new family when S has none). U never links two S: no existing family can merge or split.
- Registered setting J = 2; J = 1 and 3 reported.

## Judge
`annot_related/chm13.related.{gtf,relations.tsv}` (human only). A locus takes the annotated gene with most exon overlap
(interval lookup). RELATED = the two genes are `pseudogene_of`, `same_source`, `paralog_recent`, or in one `related_group`.
Development A119b (`r1920_mono_from_primaries/real_a1/g`); check WTC11 r1 and r2 (`r1996_families_additions/wtc{1,2}.on/x`),
which have few single-exon loci (456, 541): a thin check, no other human testis sample exists.

- B1 precision: of attachments whose U and S both sit on annotated genes, >= 0.80 RELATED, on all three samples.
- B2 reach: truth pairs (single-exon locus on a gene, spliced locus on a RELATED gene, both assembled): share attached to
  a related S >= 0.50 AND >= 2 x today's same-family share, on A119b.
- Reported: attachments on nothing annotated (unjudged), U already in another family.
- Prediction: B1 holds at J = 2 (fails at J = 1); B2 holds.

## Result
See register row 2008 and `docs/UNSPLICED_MEMBERS_2026-11-30.md`.
