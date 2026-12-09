# PREREG row 2264: "the graph loses information" on unseen families; extra joins; headline figures; JMJD7-PLA2G4B (2026-12-09)

## Current state
Registered before any graph of the unseen panel was built and before parts B, C, D ran. Outcome: see the end.

## Why
User /goal 2026-12-09: settle the advisor's objection with evidence that holds on unseen families. Rows 2260, 2261,
2263 were all on eleven seen graphs, and row 2263's carrying rule was amended after a first look.

## Part A: the two flags, unchanged, on an unseen panel
Panel, fixed by rule before any graph: families with 20-200 members in the stored member lists of rows 2116-2146
(`age2`-`age9`), ordered by md5 of the name, first 16: VCX, PMS2, RGPD, SSX, ANKRD36, PAGE, CT45A, FOXD4, HSFX, TRIM49,
RBMY, NXF, NUTM2, SPDYE, CCL3L, NBPF. Their copy tables were seen in those rows; no splice graph of them was ever
built. Graphs and hidden models as row 2249 (`family_splicing.py`, six testis assemblies, `truth.py`, `score.py`).
Arms: `old` (row 2249's own copy of the tool), `node` (today's tool, no flag), `pos` (`--by-position`), `near`
(`--near-ends`, the committed rule of commit 4f081f4a = Amendment 1 of row 2263). A family whose graph does not build in the
job is reported, not replaced; the test needs >= 10 graphs.
- A1: `node` is byte-identical to `old` (`g2g.tsv`, `g2s.tsv`) on every graph.
- A2: every distinct intron of `tx.gtf` is a junction of its copy, for `pos` and `near` (`own.py`).
- A3: junction pairs that one alignment record lays on each other (row 2260's definition) are one junction with
  `near` in >= 0.97, pooled (`pairs.py`).
- A4: silent copies against the hidden models, pooled: for `pos` and for `near`, precision >= `node` - 0.02 and
  recall >= `node`.
No rule changes after looking.

## Part B: pairs that `--near-ends` joins beyond direct alignment (`extra.py`)
Eleven seen graphs (39,259 such pairs in row 2263), 3,000 sampled, seed 2264. Test of a pair: at each end the 50
bases around the exon's end base of one copy are aligned end to end with those of the other (parasail, 2 / -3, gaps
5 / 2); the end agrees when the two end bases share a column and identity is >= 0.7; a pair is a real shared site
when both ends agree. The identity bar was set on the two smallest graphs (XAGE, CT47A) while debugging, where 0.8
failed real pairs; those two are in the sample and are also given apart.
- B0 (gates): 3,000 direct pairs pass in >= 0.95; 3,000 pairs with one intron swapped for an unjoined intron of the
  same copy pass in <= 0.05.
- B1: sampled extra pairs pass in >= 0.90.
The same on the unseen panel: description.

## Part C: headline figures with junctions by position
`gene_graph.py` writes its junction table by position under `PAN_JUNCTIONS=position | near` (calls
`graph_compare.junction_table`); `headline.py` applies that function to the seven stored graphs of row 2087 and
recomputes its lineage figure with `family_splicing.compare`, unchanged.
- C0 (gate): the stored node table gives row 2087's 424 higher / 240 lower / 58 equal.
- C1: by position and with near ends the lineage share (higher / (higher + lower)) stays above 0.5, sign test p < 0.05.
Row 2249's "copies splice alike" by position is rows 2261 / 2263's 0.822 / 0.820 against 0.821; the unseen panel adds a
second set. Both old and new figures go into `docs/PAN_FAMILY_SPLICING.md`.

## Part D: JMJD7-PLA2G4B, where 109 one-base nodes carry 0.49 of the path bases
Same loci and alignments, seqwish rerun on: all records (today); no reverse-strand records; one record per pair (most
matching bases); both; and the 57-member list of row 2147 (`ageY`, the unit's copies), with and without reverse
records. Measure: share of path bases on graph bases passed more than 5 times per copy (`collapse_look.py`).
- D1: the 57-member graph has that share <= 0.05.
Cause = the smallest removal that brings the share under 0.05 on the 358 members: description.

## Predictions (mine)
A1, A2 hold. A3 holds (>= 0.99). A4: `pos` holds; `near` holds narrowly or fails on recall by under a point (the
amended rule was fitted on seen families). B0 holds; B1 holds, 0.90-0.97. C0 holds; C1 holds, 0.62-0.66. D1 holds;
cause = reverse-strand records together with several records per pair, neither alone.

## Outcome
Run 2026-12-09 (jobs 4591530, 4591531; workspace `r2264_graph_objection`: `score.{old,node,pos,near}.panel.txt`,
`own.panel.tsv`, `pairs.panel.tsv`, `extra.{seen,panel}.txt`, `headline.txt`, `jmjd7.collapse.txt`, `info.panel.tsv`).

### Part A, sixteen unseen families (all sixteen graphs built)
| pooled | node | by position | near ends |
|---|---|---|---|
| own junctions of spliced copies | 5,415 | 8,969 | 8,969 |
| nearest copy uses / carried | 3,578 / 4,349 (0.823) | 3,943 / 4,774 (0.826) | 4,001 / 4,857 (0.824) |
| silent copies v hidden models, precision | 0.757 | 0.741 | 0.742 |
| the same, recall | 0.437 | 0.448 | 0.457 |
| direct junction pairs given one junction | | 98,767 / 103,937 (0.950) | 103,875 / 103,937 (0.9994) |

- A1 HOLDS (sixteen of sixteen byte-identical). A2 HOLDS (8,969 of 8,969 for both; the node rule shows 5,415).
- A3 HOLDS (0.9994). A4 HOLDS for both flags (precision bar 0.737; recall above 0.437). No rule was changed.
- Described: the graphs spell back 1,142 of 1,142 sequences, keep >= 0.992 of aligned pairs; a copy passes one graph
  base more than once at 0.02-0.56 of its bases (RBMY 0.56, ANKRD36 0.41, NBPF 0.29, SPDYE 0.28, PMS2 0.26), exon
  bases 0.01-0.44. An intron is found again at its own place from its junction in 6,204 (position) / 6,353 (near) of
  8,969: where a copy folds irregularly, its own junction cannot be placed on itself.

### Part B, pairs joined beyond direct alignment
- B0 HOLDS: direct pairs pass 2,959 of 3,000 (0.986); swapped pairs 0 of 2,989.
- B1 FAILS: 1,795 of 3,000 sampled extra pairs pass (0.598). Per graph: GOLGA6L 1,037 / 1,589, GOLGA8 591 / 936,
  NPIP 73 / 117, JMJD7-PLA2G4B 57 / 219, TBC1D3 14 / 116, SPATA31 19 / 19, CT47A 4 / 4. Prediction wrong.
- Not split by rule: with one base per end the graph already joins 27,955 pairs beyond direct alignment on these
  graphs (262,952 - 234,997, row 2263's table); the near-ends rule adds the rest of the 39,259.
- Unseen panel (description): 349,045 extra pairs, 340 thousand of them in ANKRD36 and NBPF; 2,926 of 3,000 pass
  (0.975), controls 0.9997 and 0.010. The test compares 50 bases at each end, so it cannot tell two repeat units of
  one gene apart: in families built of repeated exons a pass means "a like site", not "the same site".

### Part C, row 2087's lineage figure (seven families, stored graphs)
| junctions | higher / lower / equal | share | sign test |
|---|---|---|---|
| node pairs (as published in row 2087) | 424 / 240 / 58 | 0.639 | 8.9e-13 |
| by position | 407 / 247 / 61 | 0.622 | 4.2e-10 |
| near ends | 419 / 232 / 64 | 0.644 | 2.1e-13 |
- C0 HOLDS, C1 HOLDS. Site kept (G1): 0.961 / 0.945 / 0.952. CT47A becomes 2 / 0 / 31 (was 8 / 8 / 17) and SPATA31
  120 / 87 (was 141 / 63): where copies fold, part of the node figure was the folding.
- Row 2249's "copies splice alike": 0.821 node, 0.822 by position, 0.820 near ends (four families); unseen panel
  0.823 / 0.826 / 0.824.

### Part D, JMJD7-PLA2G4B
| graph | copies | share of path bases on bases passed > 5 times per copy | folded |
|---|---|---|---|
| all 358 members (today) | 358 | 0.488 | 0.587 |
| no reverse-strand records | 358 | 0.477 | 0.573 |
| one record per pair | 358 | 0.432 | 0.531 |
| both | 358 | 0.421 | 0.517 |
| no locus above 50 kb / above 20 kb (after the run, description) | 348 / 312 | 0.413 / 0.401 | |
| the 57 copies of the unit (row 2147's list) | 57 | 0.022 | 0.047 |
- D1 HOLDS. Cause (prediction wrong): not a kind of alignment record and not the long loci; it comes with the 301
  listed members that are not copies of the unit. In the annotations 157 of them are "putative uncharacterized
  protein FLJ..." genes and 102 "uncharacterized LOC" genes (108 pseudogene, 102 protein-coding, 78 lncRNA), spread
  over many chromosomes: another, repeat-like family that the 19 gorilla seeds pulled in (already seen in rows
  2124 / 2146 as "mostly another family"). Not checked against a repeat annotation. Use the 57-member list for this
  family; the 358-member graph of row 2249 is a stated exception.

### Reading
With paths the graph is lossless on 27 graphs. Read by nodes it hides 4 in 10 of a copy's own junctions on unseen
families; `--by-position` restores them and `--near-ends` also restores the shared junctions lost to one differing
base, without lowering precision on hidden models. Two things stay open and are stated, not repaired: the graph joins
junction pairs that direct alignment does not, and on the seen families 4 in 10 of a sample of those are not the same
site by local alignment; and an irregularly folded copy cannot place 3 in 10 of its own junctions back on itself.
No default changes.

### Addendum to part B, same day (user: "split the failures first"; description, the same 3,000 sampled pairs)
`r2264_graph_objection/split.py`, `split2.py` -> `split.seen.txt`.
| how the pair is joined | pass | share |
|---|---|---|
| one base per end already joins them (the graph itself, any junction rule) | 1,532 of 2,128 | 0.720 |
| joined only by the near-ends rule | 263 of 872 | 0.302 |
- Near-ends only, per graph: TBC1D3 2 of 104, JMJD7-PLA2G4B 1 of 129, GOLGA6L 170 of 464, NPIP 20 of 49, GOLGA8 58 of
  114, SPATA31 12 of 12.
- The 1,205 failures: acceptor end only 669, donor end only 328, both 208. Where the failing end lands in the local
  alignment: on the other copy's end base but with under 0.7 identity around it 439; acceptor 3 bases off 354 (6
  bases off 25); donor 3 or 5 bases off about 65; one base off 45; in a gap 100; the rest scattered.
- Same species 464 of 766, two species 1,331 of 2,234: no difference. Copies with no alignment record between them
  53 of 67.
- Reading: two separate things. (1) The graph itself puts different acceptors 3 bases apart on one base where an
  exon starts in a 3-base repeat (GOLGA6L, GOLGA8), and joins some ends whose surroundings differ; this is in every
  junction rule, node pairs included. (2) The near-ends rule's own additions beyond direct alignment are mostly not the
  same site (0.30): joining ends through a third copy reaches too far. Its 28,000 repairs of direct pairs (row 2263)
  are unaffected. Not tried: near ends without joining through a third copy.
