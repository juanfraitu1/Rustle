# PREREG row 2260: folding in the family graphs — seqwish settings and the effect on junctions (2026-12-09)

## Current state
Registered before any arm was built or any junction measure was read. Outcome: see the end of this file.

## Why
Advisor: "the variation graph loses information". Step 0 of the same day (`bench/pan_graph/graph_information.py` on the
eleven graphs of rows 2087 and 2249, workspace `step0_graph_information_2026-12-09/all.tsv`): every input sequence is
spelled back by its path and >= 0.9996 of the identical aligned base pairs share a graph base, but a copy visits the
same graph base more than once at 0.01-0.11 of its bases in the small families and 0.21-0.60 in GOLGA6L, GOLGA8, NPIP,
JMJD7-PLA2G4B and CT47A (exon bases alike). User: test different k, check whether folded exon bases change any
junction, look closer at JMJD7-PLA2G4B.

## Data
The eleven graph folders as they are (`r2087_pan_family_splicing/graphs/*`, `r2249_graph_compare/conf/*`): `loci.fa`,
`loci.paf`, `tx.gtf` unchanged; only `seqwish` is rerun. All eleven families have been seen; a pass makes a candidate
setting to confirm on other families, not a default.

## Arms
`seqwish -k K` for K = 0 (today), 4, 8, 11, 16, 23, 47; and `seqwish -r 1` at K = 0 (seqwish's own switch against a
sequence entering one graph base twice; my addition, the user asked for k only).

## Measures (per graph and pooled over the eleven, counts summed)
`folded_exon`, `aln_kept`, and per copy the distinct introns of `tx.gtf` as pairs of graph bases:
`changed` = (introns merged with another intron of the same copy + introns whose two bases follow each other on their
own copy) / introns; `shared` = direct_in_graph / direct_pairs (pairs of introns of two copies that one alignment
record lays on each other, both ends, and that the graph puts on the same pair of graph bases).

## Claims
- G0 (gate): the K = 0 arm gives the same `folded`, `aln_kept` and graph size as the existing graphs.
- J1: today's graphs change few junctions: `changed` <= 0.02 pooled and <= 0.05 in every graph.
- J2: today's graphs keep the junction pairs of direct alignment: `shared` >= 0.95 pooled.
- K1: some K > 0 has pooled `folded_exon` <= half of today's AND pooled `aln_kept` >= 0.95 AND pooled `shared`
  >= 0.95 x today's.
- R1: `-r 1` meets the three bars of K1 and its pooled `changed` is not above today's.

## Predictions (mine)
G0 holds. J1 FAILS (CT47A tandem units and the GOLGA repeats merge introns; pooled 0.03-0.10). J2 holds (~0.97; a
mismatch at the boundary base is the known miss). K1 FAILS: folding comes from long matches between repeat units, and
at 5-9 % divergence K >= 11 drops more than 5 % of the aligned pairs. R1 holds pooled.

## Described, no bar
`intron_touched`, `graph_pairs` beside `direct_pairs`, graph size, `private`. JMJD7-PLA2G4B: fold share per copy,
visits per graph base, what the folded stretches are, the ten copies that share a node set.

## Outcome
Run 2026-12-09 (job 4590833, 2 min; tables `r2260_graph_folding/{ARM}.tsv`, `pooled.tsv`).

| arm | folded exon bases | aligned pairs kept | introns changed | junction pairs shared | introns touched |
|---|---|---|---|---|---|
| k 0 (today) | 0.273 | 0.9998 | 0.043 | 0.896 | 0.227 |
| k 4 | 0.225 | 0.996 | 0.027 | 0.896 | 0.155 |
| k 8 | 0.173 | 0.983 | 0.022 | 0.886 | 0.089 |
| k 11 | 0.157 | 0.969 | 0.022 | 0.867 | 0.077 |
| k 16 | 0.134 | 0.935 | 0.021 | 0.833 | 0.073 |
| k 23 | 0.107 | 0.874 | 0.014 | 0.667 | 0.050 |
| k 47 | 0.062 | 0.647 | 0.012 | 0.345 | 0.033 |
| -r 1 | 0 | 0.728 | 0 | 0.810 | 0 |

- G0 HOLDS (rebuilt graphs equal the existing ones on every measure).
- J1 FAILS: 466 of 10,799 introns (first written as 392 of 9,799, a summing slip of mine; the share 0.043 and the per-graph counts were right) merged or lost inside their copy (0.043); per graph CT47A 8 of 28, GOLGA8 206 of 3,212,
  JMJD7-PLA2G4B 117 of 1,040, NPIP 70 of 1,013; none in LRPAP1, MAPKBP1, SPTBN5, XAGE. Predicted.
- J2 FAILS: 0.896 (prediction wrong). Not checked base by base; the misses sit in the diverged families (GOLGA6L,
  GOLGA8, NPIP, TBC1D3) and do not move from k 0 to k 4, which fits a different base at the intron end (the
  shortcut named in `gene_graph.py`) rather than folding.
- K1 FAILS: no k meets the three bars (k 16 halves the folded exon bases at 0.935 of aligned pairs; k 11 keeps 0.969
  and reaches 0.157 against the bar 0.136). Predicted.
- R1 FAILS: `-r 1` removes all folding and every changed intron but keeps 0.728 of aligned pairs (JMJD7-PLA2G4B 0.305,
  CT47A 0.690, NPIP 0.774). Prediction wrong.
- Described: k 4 to 8 costs 0.4-1.7 % of aligned pairs and removes most intron ends on folded bases (0.227 to 0.089)
  and 137 of GOLGA8's 142 lost introns; it does not touch CT47A (tandem units, long matches).
- JMJD7-PLA2G4B (358 copies: 153 gorilla, 102 chimpanzee, 84 bonobo, 11 human, 8 orangutan; median 7 kb): 109
  one-base nodes carry 0.49 of all path bases; one 373 kb copy passes one graph base 115,425 times; 272 copies have
  more than half their bases folded, 36 under 0.05; 4,153 of 82,007 alignment records are reverse-strand; the collapse
  stays at k 47 (folded 0.30). Ten copies in four groups walk the same node set; one pair is identical in sequence, the
  others are different sequences that only path order tells apart. The same one-base collapse carries 0.10-0.14 of
  path bases in GOLGA6L, GOLGA8, NPIP and under 0.03 in the seven small graphs. Cause not traced further.
- Reading: with paths the graph is lossless; by nodes it is not, and in tandem or large mixed families the loss reaches
  junctions (1 intron in 23 pooled). No seqwish setting repairs it without dropping alignments. No default changes.

### Addendum, same day (user: "lets check for the cause of the 0.896 junction-pair figure"; description)
`r2260_graph_folding/miss_cause.py` -> `miss_cause.tsv`, today's graphs. Of 27,347 missed pairs (262,344 direct pairs),
27,327 have a different base in the two copies at an intron end: the last exon base only 6,242, the first base of the
next exon only 19,675, both 1,410. Twenty have equal end bases that the graph did not join. In 24,024 of the misses
(0.88) the bases one step further into both exons are on one graph base: the site is there, one base off. Nearly all
in GOLGA8 (12,199), GOLGA6L (10,169), NPIP (2,455), TBC1D3 (2,360). So J2's miss is the shortcut named in
`gene_graph.py` (a substitution at the exon's end base makes two nodes), not folding; it applies to node pairs and to
`--by-position` alike. Not tried: an end that tolerates one differing base.
