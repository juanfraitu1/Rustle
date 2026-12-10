# PREREG row 2337: differential isoform usage by comparing the locus graphs of two conditions

## Current state (2026-12-10)
RUN 2026-12-11. **Not better than the easier methods: B1, B2, B3 fail; the null half of B4 holds.** Comparing the two conditions' graphs by presence finds nothing. Reads on one graph's branch points (G) = the junction test plus one more alternative per site: it recovers retained-intron / alternative-end switches the junction test cannot see, never beats the transcript test, and on tissue adds 5 % calls with a noisier null. The bars are my proposal and the user may move them.

User /goal 2026-12-10: "see if we can improve the differential isoform usage analysis by comparing variation graphs of
the same loci in different conditions, is this better than the easier method that other tools do?"
Workspace `r2337_graph_usage`. Script `bench/dtu/graph_usage.py`. Follows rows 2307-2310, 2323, 2334
(`docs/DIFFERENTIAL_USAGE.md`).

## What "the graph of a locus in a condition" is here
On one genome, the variation graph of one locus with its transcripts laid on as paths (`gene_graph.build`: seqwish +
`vg rna`) has the locus cut into nodes at every exon boundary and two kinds of edges: a junction edge (an intron) and a
continuation edge (the next base of the genome). A condition's graph is this graph with the condition's reads on its
edges. A check on 20 planted genes compares the real `vg rna` graph with the script's sites (C0, no bar: it must agree
or the arms below are not called "graph").

Two ways to compare the graphs of two conditions:
- **P, graph against graph (presence):** each condition's graph keeps the edges its pooled reads support; an edge with
  >= 5 reads in one condition and none in the other is a difference. No replicates enter.
- **G, one graph, the libraries' reads on it (branch points):** unit = an edge at a branch point, tested against the
  other edges of the same branch point (same side of the same exon boundary): its introns and the continuation.
  Test = `usage_test.py` (satuRn's model), the same as for the other arms.

The easier methods, both already in the repository:
- **T, transcripts:** `utilities sample-counts` (default split) -> `usage_test.py`.
- **J, junctions:** introns sharing a donor or acceptor (rMATS / leafcutter style unit, rows 2309 / 2323). Here made
  from the same read pass as G, so J = G without the continuation edges and the two differ in nothing else.
Not run: exon bins (DEXSeq's original unit).

Counting for J, G, P: primary alignments only, introns of the GTF only, a read continues across a boundary when one
aligned block covers 10 bases on both sides. Read strand is not used.

## Data
**Planted, 3 v 3, two sets (seeds 2337 and 2338; neither looked at; nothing is tuned between them).**
`sim_truth.py pick` 1,500 genes with >= 3 distinct intron chains from the pooled ENCODE assembly
(`r2334_usage_tools/x.final.gtf`, CHM13); `plant.py --from-run`, scenario E, a pool of reads on two isoforms per gene;
`graph_usage.py sim` draws six libraries from the pool: per gene and library, depth = Poisson(60 x f), f log-uniform in
0.5-2; share of isoform 1 ~ Beta(mean m, concentration 30). m = 2/3 in every library of condition A. In B: 1,200 genes
2/3 (null), 150 genes 1/3 (strong switch), 150 genes 1/2 (weak switch). The pool is mapped once (`minimap2 -x
splice:hq`), libraries are read-name subsets of that BAM. All arms use the source GTF (with the genes' other, silent
transcripts), so the arms differ in the unit, not in the assembly.
Sample = reference; reads are full or 5'-cut, no intron retention noise, no pre-mRNA. Switches are between two
isoforms with distinct intron chains.

**Real, 2 v 2:** the four ENCODE libraries of row 2334 on its pooled GTF: T = lung v atrium, N = swapped labels.

## Measures (gene level, planted)
A gene is called by an arm when one of its units is a call (FDR <= 0.05, the front-end's column, and |usage
difference| >= 0.1). recall = switched genes called / 300; false share = null genes called / genes called.
Second test, read beside: DEXSeq on the same tables (FDR <= 0.05 and the same difference).
Registered split, no bar: recall by class of the planted pair: "two-sided" (each isoform has an intron the other
lacks) and "one-sided" (the introns of one are a subset of the other's: retained intron, alternative end).

## Bars
- **B1 graph better than junctions:** on both sets recall(G) >= recall(J) + 0.03 and false share(G) <= 0.05.
- **B2 graph better than transcripts:** on both sets recall(G) >= recall(T) + 0.03 and false share(G) <= 0.05.
- **B3 graph-against-graph presence works:** recall(P) >= 0.50 with false share <= 0.05 on both sets.
- **B4 real libraries:** with DEXSeq (the port is silent at 2 v 2, rows 2308 / 2323), G's calls on swapped labels
  <= 0.005 of its tests, and G's tissue calls >= 1.1 x J's. The second half is a count without truth.
"Better than the easier method" = B1 and B2 and the null half of B4.

## Predictions
- B1 fails: G within 0.03 of J in total (most planted pairs are two-sided and seen at a junction). In the one-sided
  class G above J.
- B2: G and J above T by a little; I expect it to fail the +0.03 too.
- B3 fails, recall near 0: both isoforms are present in both conditions, so the two graphs have the same edges.
- B4: null half holds; G has more tissue calls than J (continuation units = intron retention), which says nothing
  about whether they are real.

## Results
Jobs 4599727 (s2337), 4599728 (s2338), 4599729 (real), 4599781 (DEXSeq on the site tables + C0). Uncommitted.

**C0:** 20 of 20 loci: the real seqwish + `vg rna` graph has exactly the script's boundaries and one junction edge per intron.

**Planted, gene level (300 switched, 1,200 null per set). recall / false share:**

| test | arm | set 2337 | set 2338 |
|---|---|---|---|
| port, empirical FDR (registered) | T | 0.327 / 0.000 | 0.203 / 0.000 |
| | J | 0.280 / 0.012 | 0.093 / 0.000 |
| | G | 0.250 / 0.013 | 0.160 / 0.000 |
| | P | 0.000 (0 genes called) | 0.000 (1 gene called, false) |
| DEXSeq (read beside) | T | 0.437 / 0.022 | 0.563 / 0.133 |
| | J | 0.403 / 0.040 | 0.507 / 0.156 |
| | G | 0.423 / 0.023 | 0.560 / 0.147 |
| port, plain FDR (read beside) | T | 0.457 / 0.021 | 0.443 / 0.007 |
| | J | 0.423 / 0.059 | 0.330 / 0.000 |
| | G | 0.473 / 0.066 | 0.380 / 0.009 |

One-sided switches (retained intron / alternative end; 29 and 38 genes), DEXSeq: T 8 + 22, J 0 + 0, G 6 + 18. Port: T 7 + 6,
J 0 + 0, G 2 + 5. J has no unit in 36 + 41 switched genes, G in 7 + 14, T in none.

- **B1 FAILS:** G - J = -0.030 on set 2337, +0.067 on set 2338 (needed +0.03 on both).
- **B2 FAILS:** G - T = -0.077 and -0.043.
- **B3 FAILS:** recall 0; 0 and 2 of 41,000 edges are in one condition's graph only.
- **B4:** null half HOLDS (DEXSeq, swapped labels: G 55 of 30,533 = 0.0018; J 0 of 13,657). Tissue half FAILS: G 1,890
  calls v J 1,792 (1.05 x); 210 of G's are continuation units, and 29 of its 55 swapped-label calls are too.

**Predictions:** B1 right in the total (wrong in direction on set 2338, where G was clearly above J); one-sided class
right; B2 wrong in direction (I expected J and G a little above T; T is the best arm under every test); B3 right; B4
null half right, tissue gain smaller than I expected.

**What it does not show.**
- The planted switches are 2:1 against 1:2 or 1:1 between two expressed isoforms. A switch where an isoform is absent
  in one condition is what P could see; not planted.
- All recalls are low (weak switches are mostly missed at 3 v 3 with this noise); the port's empirical step costs half
  of the recall here because a fifth of the genes are switched. The DEXSeq false share on set 2338 (0.13-0.16, all
  arms) is above its nominal 0.05: do not quote DEXSeq recalls from that set as clean.
- Sample = reference, one genome. The graph here carries no sequence variation, so it is the splice graph. Where the
  conditions differ in sequence (alleles, copies) is the `haplotypes` stage and row 2310, not this row.
- J here is counted from primary alignments (13,657 units on ENCODE); row 2323's J had 16,956 with its tie rule.
- Exon bins (DEXSeq's own unit) were not run. Continuation edges ignore read strand.
