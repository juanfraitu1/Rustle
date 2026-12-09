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
