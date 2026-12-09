# PREREG row 2272: junction ends matched through alignment columns (`graph_compare.py --by-column`, opt-in) (2026-12-09)

## Current state
Registered after the code, its self-test and one look at the design data (the globin graph of row 2270: the rule adds
HBB-HBD to HBA1-HBA2 and HBG1-HBG2), before it ran on any other graph. Outcome: see the end of this file.

## Why
Rows 2270 / 2271: the family graph joins recent copies only. seqwish joins IDENTICAL aligned bases, so two copies that
differ at the base where an exon ends share no junction there (HBB `GCTGCT` v HBD `ATTACT` at the start of exon 2);
looser aligner settings do not help. User 2026-12-09: "lets try number 2" (an opt-in rule that uses the stored
alignments to match junction ends when the bases differ, with a registered test including row 2264's wrong-join check).

## The rule (docstring of `bench/pan_graph/graph_compare.py`)
`--by-column` (implies junctions by position): an intron end is also the same end as the position it is aligned to in
another copy, match or substitution, in a plus-strand record of `loci.paf` (the alignments the graph was built from).
Ends joined through a third copy are one end. A junction is carried to copy B at the positions its ends are aligned to
or that lie on its graph bases. Nothing else changes; without the flag the output is as before.

## Data
- Families: the 47 family graphs of rows 2260-2265 (11 first + 36 panel). They are seen for the other junction rules;
  this rule was not run on them and is not changed after looking. Silent-copy scores on the 36 panel families (hidden
  RefSeq models, scorer of row 2249).
- Names: 120 fresh HGNC groups (`r2272_by_column/names/panel.tsv`: the next 120 in md5 order after row 2270's genes
  and the 47 graphs are excluded; 611 member genes, 610 matched controls, 24 mixed graphs of human loci). The globin
  batch is in the panel file again as the design example, outside the claims.

## Claims (`--by-column` against the default, by position)
- K1: without the flag, g2g / g2s of the 36 panel families are byte-identical to the stored by-position outputs.
- K2: every distinct intron of `tx.gtf` is a junction of its copy (47 graphs).
- K3: junction pairs that one alignment record lays on each other are one junction in >= 0.99 (47 graphs).
- K4: silent copies against the hidden models, 36 families pooled: precision >= position - 0.02, recall >= position.
- K5: the rule's additions (pairs it makes one junction that by position are two), sample of 3,000 over the 47 graphs
  (seed 2272): the same site by row 2264's local-alignment test in >= 0.90, gates direct pairs >= 0.95 and swapped
  <= 0.05. Split into additions that are direct pairs and additions through a third copy: description.
- K6 (names, 24 graphs): pairs joined by column share an HGNC group >= 0.90 (under 20 joined pairs = not judgeable,
  count given); unrelated pairs joined <= 0.001. Share of the pairs spliced alignment joins that by column joins,
  against by position: description.

## Predictions (mine)
K1-K3 hold (K3 near 1.0 by construction). K4 holds: recall up by 0.01-0.03, precision within 0.01. K5 holds at 0.95
or more, because most additions are direct pairs; the third-copy part alone I expect at 0.5-0.7. K6: precision 1.0
and no unrelated pair, but few joined pairs (5-15 of about 27 that spliced alignment joins), so "not judgeable" is
likely: old families have no DNA alignment between loci at all, and a rule on the stored alignments cannot reach them.

## Outcome
Run 2026-12-09 (job 4592133, 15 min; workspace `r2272_by_column`: `score.{pos,column}.txt`, `own.txt`, `extra.txt`,
`names.txt`).

| | by position (default) | by column |
|---|---|---|
| silent copies v hidden models, 36 families: precision | 0.737 | 0.739 |
| the same, recall | 0.464 | 0.479 |
| nearest copy uses / carried | 0.819 | 0.814 |
| direct junction pairs given one junction (47 graphs) | 0.9145 | 1.0000 |
| names, 24 fresh graphs (1,195 loci): pairs joined / in one HGNC group | 24 / 24 | 24 / 24 (the same pairs) |
| unrelated pairs joined (of 28,462) | 0 | 0 |
| of the 64 pairs spliced alignment joins | 24 | 24 |

- K1 HOLDS (36 of 36 byte-identical). K2 HOLDS (23,770 of 23,770). K3 HOLDS (1.0000). K4 HOLDS (0.739 / 0.479
  against 0.737 / 0.464).
- K5 FAILS: 2,578 of 3,000 sampled additions are the same site (0.859; bar 0.90; gates 0.990 and 0.003). Additions
  that are direct pairs 2,825 of 3,000 (0.942); additions through a third copy 2,421 of 3,000 (0.807), and outside the
  repeat-built genes that the test cannot judge (NBPF 1,849 of 1,862, ANKRD36, DAZ) they are mostly wrong: GOLGA6L 116
  of 450, TBC1D3 4 of 75, JMJD7-PLA2G4B 3 of 68. My prediction (0.95 or more) was wrong: I underrated how many
  additions come through a third copy.
- K6 HOLDS and is judgeable this time: 24 joined pairs, all in one HGNC group; no unrelated pair in 28,462. But by
  column joins exactly the pairs by position joins: no gain on names. On the globins it adds HBB-HBD (3 v 2 of the 11
  pairs spliced alignment joins).
- Side result for row 2270 on this fresh panel, by position (the default): joined pairs in one group 24 of 24, nearest
  locus in the same group 25 of 25, unrelated 0 of 28,462: the names bars N1 / N2 that were not judgeable there hold
  here. Spliced alignment of transcripts joins 64 pairs, the graph 24 (0.375). Protein intron positions: 0.495 for
  same-group pairs not joined in DNA (1,017 pairs) against 0.026 unrelated.
- Ruling: NOT a candidate. It fails the wrong-join bar, gains 0.015 recall on silent copies and nothing on names. It
  stays in the tool as an opt-in flag. Reading: the stored locus alignments exist only where the graph joins already;
  the pairs the graph misses and spliced alignment finds (40 of 64) have no locus-to-locus alignment at all, so no
  rule on `loci.paf` reaches them. Reaching them means aligning exons or transcripts, not loci: a different builder,
  not tried. Do not re-offer column / near-end variants.
