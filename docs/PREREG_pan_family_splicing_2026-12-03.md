# PREREG row 2087: family copies of six apes in one graph; does splicing follow the copy's lineage (2026-12-03)

User, 2026-12-03, after row 2082: "yes lets try that" (run the multi-copy labels on the other testis samples so that
a transcript means the same in six species, then every family's copies in one six-species graph and splicing compared
between orthologous and paralogous copies). Written while the six label jobs were queued; no output seen.

## What is run (workspace `r2087_pan_family_splicing`)
1. `labels.sbatch TAG`, six jobs: assemble + families + o2 at today's defaults, one recipe for the six testis samples
   (A119b, OR6737, PTR, PPA, PPY, PAB; no SEDEF BED for any, as in row 2054). `evidence.gtf` = the transcripts of
   `g.o2.gtf` not labelled `homology_only`.
2. `copy_age.py` (row 2082, Amendment 1) again with `evidence.gtf` -> `age/`.
3. `bench/pan_graph/family_splicing.py` (self-test passes): per family one graph (`gene_graph.build`: each copy's
   locus a path, seqwish over pairwise minimap2 asm20, `vg rna` lays the evidence transcripts on it), a junction = a
   graph edge. similarity(a, b) = junctions both use / junctions either uses whose site both loci have.
   Seven families of <= 100 members: CT47A, XAGE, LRPAP1, MAPKBP1, SPTBN5, SPATA31, TBC1D3 (NPIP, GOLGA8, GOLGA6L,
   JMJD7-PLA2G4B left out of this panel: 152-358 members, the pairwise step is quadratic).

## Gates
- G0: six label jobs end with exit 0 for the three stages; the graph job ends within 1 h 30.
- G1 (the graph puts homologous splice sites on the same nodes): pooled over the seven families, >= 0.80 of the
  junctions a spliced copy uses have their site in its nearest spliced copy. Fails -> the similarities are not read.
- G2 (enough to read): >= 20 lineage comparisons with a difference (higher + lower), pooled.

## Test
P1: for a copy and another species X, the similarity to its nearest copy in X is higher than the mean similarity to
X's other spliced copies in >= 0.60 of the comparisons with a difference (both sides are the same sample, so depth
does not favour either). Predicted: holds, weakly (0.60-0.70); most comparisons equal.
P1 holds = on this panel splicing follows the copy's lineage beyond family membership; fails = no such signal found
here (not a proof of absence: binary junction use from one sample).

## Description (no pass / fail)
- D1: spliced copies per family and species; graph size against the longest locus.
- D2: row 2082's D2 again with evidence transcripts: share of copies with a transcript by class, seven human
  mainstays. Predicted: within 10 points between `specific` and `shared` + `single`, as in row 2082.
- D3: similarity to the nearest same-species copy against the nearest other-species copy. Depth and sample differ
  between the two sides (human has ~8-20 x the reads of the other apes): not read as biology.

## Limits stated beforehand
Nearest copy in X stands for the ortholog (no reconciliation; gene conversion); annotated copies only; junction use is
binary and from one individual and one tissue per species; a hand-picked panel of seven families.

## Result (label jobs 4537631-4537636, graph job 4537647: `age/`, `graphs/`; 12 min for the seven graphs)
- G0 holds (18 stage exits 0; human 2 h 20). G1 PASSES: 2,536 of 2,638 used junctions have their site in the nearest
  spliced copy (0.961; lowest LRPAP1 92 of 120). G2 PASSES: 664 comparisons with a difference.
- P1 HOLDS: nearest copy more similar in 424, less in 240, equal in 58 = 0.639 (predicted 0.60-0.70). By family:
  SPTBN5 24 / 4, SPATA31 141 / 63, TBC1D3 232 / 146, MAPKBP1 18 / 15, CT47A 8 / 8, LRPAP1 1 / 4, XAGE none.
  Two families (TBC1D3, SPATA31) give 582 of the 664 comparisons, and one copy enters several comparisons.
  Post hoc, one vote per copy (majority of its comparisons): 111 lean to the lineage, 36 against, 22 split (0.755).
- D1: spliced copies 163 of 295; graph against longest locus 8.6 / 26.8 kb CT47A (the graph is SMALLER than one
  locus: tandem units inside a locus are folded onto each other), 37.7 / 11.1 XAGE, 88 / 41 LRPAP1, 97 / 64 MAPKBP1,
  72 / 55 SPTBN5, 113 / 37 SPATA31, 332 / 102 TBC1D3.
- D2: transcript at `specific` copies 314 of 401 (0.78), `shared` + `single` 243 of 280 (0.87), seven human
  mainstays: 8.5 points, within the predicted 10. All eleven: 0.59 against 0.76. With the labelled runs the
  African-ape copies of SPTBN5 are no longer all silent (row 2082: 0 of 30; here 10 spliced copies in gorilla,
  chimpanzee and bonobo).
- D3 (not read as biology): nearer to the same-species copy 97, to the other-species copy 51, equal 22.

## Follow-up description (2026-12-03, user: "lets do that"; written before the list was made)
`bench/pan_graph/lineage_junctions.py` on TBC1D3 and SPATA31: lineage = copies linked by reciprocal nearest copies
between species; a junction is listed when in >= 2 species a copy of the group uses it and a spliced copy of the same
species outside the group has the site without using it; `strict` = that outside copy uses another junction at the
same donor or acceptor. No pass / fail. Predicted: 10-40 junctions listed per family, under half of them strict in
>= 2 species, few in >= 3 species.

## Result of the follow-up description (`graphs/lineage_junctions.tsv`, 147 rows)
- TBC1D3: 89 copies in 37 groups (11 with > 1 copy); 55 of 221 junctions listed, 48 strict in >= 2 species, 19 in
  >= 3 species. SPATA31: 73 copies in 21 groups (10 with > 1 copy); 17 of 80 listed, 15 strict in >= 2, 3 in >= 3.
  Predictions WRONG for TBC1D3 (more junctions than 10-40, most of them strict, 19 in >= 3 species); SPATA31 as
  predicted in number, not in the strict share.
- The TBC1D3 family found by sequence contains USP6 (one copy per species, its own group): 21 rows are USP6's own
  junctions, used in up to six species where TBC1D3 copies have the site and splice differently. Row 2087's P1
  without USP6 comparisons, TBC1D3: 187 higher, 119 lower (0.61; with them 232 / 146).
- Many groups are a Sumatran - Bornean orangutan pair only (two species ~1 My apart): junctions listed beyond such a
  pair are counted in the register line.
- Coordinates are of the first occurrence of the two nodes on a copy's path: check an intron in a browser before
  showing it (the SPATA31C1-lineage junction spans 1.1 kb in chimpanzee and bonobo, 4.5 kb in human, 6.8 kb in
  the orangutans).
