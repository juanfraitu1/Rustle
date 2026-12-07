# PREREG: a protein layer from the isoforms alone, without blastp or HMMs, and a protein graph (register 2195, 2026-12-06)

> **Read first (2026-12-07, row 2201).** The result numbers in this file were made before the unit fix of row 2199 (a gene with a single coding transcript had no unit in the protein rule) and are kept as the record of what was run. The valid numbers and verdicts are in the section "Result on the fixed units" of this file; every section marked SUPERSEDED holds pre-fix numbers and, for every claim, in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

## Current state
Registered before any arm was run. Workspace `r2195_isoform_protein_layer`. RUN 2026-12-07: row 2195 E2, E4 hold, E1 fails on
edges, E3 fails; row 2196 R1, R2 fail; row 2198 G1 fails; ROW 2199 (a bug fix in the unit step) F1-F3 HOLD and changes
the numbers of every row before it: read the last section first.

## Question (user /goal, 2026-12-06)
"For the comparison of transcripts, isoforms at different loci, could it be possible to make an extra layer of protein
similarity that does not require blastp or HMMs but uses the spliced isoforms, that should be ready to be translated
into an ORF anyway, produce proteins, and we could extend the vg to those? Maybe that way we can also find older more
divergent members."

## What exists and is not repeated
- The protein tier (rows 2164 / 2165, adopted as the gene-family tier): proteins of the assembled transcripts, Yoo's
  blastp rule (identity >= 50 %, alignment >= 35 % of the longer protein, components). It recalls old pairs the stage
  misses (0.05 -> 0.24-0.61). Two dependencies: blastp, and an input annotation for the frames (`--gff`; without it only
  transcripts of multi-copy families get a frame, so the tier is empty of old genes).
- Longest open frames + DIAMOND as a family EDGE inside the stage's clustering: closed (rows 1589, 1590). Not reopened:
  here the protein layer is a second tier beside the stage, as adopted, never an edge in it.
- Removal rules, coverage floor, MCL on the protein tier: closed (rows 2166-2175).

## What is new
1. Frames from the isoform itself: `transcript_proteins.py --open-all` gives EVERY transcript its longest ATG-to-stop
   frame (>= 100 aa), no annotation.
2. Similarity without blastp or HMMs: `PF_ALIGN=sw` in `protein_families.py` aligns every pair of proteins by exact
   Smith-Waterman (parasail, BLOSUM62, gaps 11 / 1): no seeds, no database, no e-value. A pair counts at score >= 112
   (the raw score an e-value of 1e-5 means for a 400-residue protein against 6 million residues; fixed here, not
   tuned), then the same identity and cover rule.
3. A graph over proteins: `bench/pan_graph/protein_graph.py` aligns a protein family's members by partial order
   alignment (abPOA, amino acids); node = residue in a column, member = path, every node tied to its codon on the genome.

## Arms (samples of row 2165: WTC11 r2 and r3 judged, gorilla OR6737 reported; truth and scoring of row 2165 unchanged)
- B: row 2165's protein tier (annotated frames, blastp). Its tables are reused.
- X: the same proteins, exact Smith-Waterman.
- O: open frames of all transcripts, no annotation, exact Smith-Waterman.
- O30: O with the identity floor at 30 % (score floor and cover unchanged).

## Claims (each on both WTC11 replicates)
- E1 (exact alignment replaces blastp): X has >= 0.95 of B's edges, and X's recall of pairs dated Simiiformes to
  Eutheria is >= B's - 0.02.
- E2 (no annotation needed): O's recall of those old pairs is >= B's - 0.05, and >= 0.95 of O's protein-family gene
  pairs are related by a truth source (row 2165's K1: hit + related over predicted pairs, Eutheria level).
- E3 (older members): O30's old-pair recall is >= O's + 0.10 with the related share still >= 0.95.
- E4 (protein graph, WTC11 r2, arm O): among protein families of 3 to 80 units made only of genes outside any RNA
  family (the old ones; row 2125: 0.935 of such pairs do not align as DNA at all), in >= 0.80 the median member has
  >= 0.50 of its residues on a node shared with another member.
Reported without a claim: counts of units, edges, the largest family, wide recall of stage-or-protein, the gorilla,
and how many units in O have no protein in B (loci the annotation gives no frame).

## Readings fixed in advance
- E1 and E2 hold: the gene-family tier can be built from the isoforms alone with an exact aligner; `--gff` and blastp
  are no longer needed for it. Whether it becomes the tier's default is the user's call.
- E1 holds, E2 fails: exact alignment can replace blastp, the frames still need the annotation.
- E3 holds: lower identity reaches older members at no cost in relatedness. Fails on the related share: the reach is
  bought with unrelated pairs (the zinc-finger family grows), as every looser rule so far.
- E4 holds: a protein graph carries the old members that the DNA graph cannot hold; it is a second graph tied to the
  first by codon positions, not an extension of the same graph.

## My prediction
E1 holds. E2 holds on recall, related share holds. E3: recall rises by 0.10, the related share fails. E4 holds.

## Cost
One job of about 30 minutes on one node (0.5 node-hours).

# Second part, registered 2026-12-07 BEFORE the output of row 2195 was read

## Row 2196: substitution matrices (user, 2026-12-07: "I remember using the BLOSUM and Grantham matrices to deem a change
## as radical; is there anything we can do with those or with PAM matrices as well?")
Two uses fit the protein layer; both are run on arm O's proteins (open frames, no annotation, exact Smith-Waterman).
1. Radical against conservative changes inside the family rule. Identity counts a conservative change (leucine to
   isoleucine) the same as a radical one. `PF_MEASURE=similar` counts a position as agreeing when its substitution
   scores above zero in BLOSUM62, so only radical changes and gaps count against a pair. Arm OS: similarity >= 50 % in
   place of identity >= 50 %, everything else as arm O. (Grantham's distance would give the same kind of split from
   chemistry instead of observed substitutions; it is not in the aligner and is left for the per-copy use below.)
2. A matrix made for older relatives. BLOSUM62 is built from blocks at 62 % identity; BLOSUM45 and PAM250 are the
   matrices for distant relatives. The score floor of 112 belongs to BLOSUM62, so these arms take the floor from the
   data (`PF_SW_SCORE=decoy`: the lowest score that at most one in a million pairs with a reversed protein reaches).
   Arms at identity >= 30 %: D62 (BLOSUM62, 11 / 1), D45 (BLOSUM45, 15 / 2), DP (PAM250, 14 / 2).
Claims (both WTC11 replicates; truth and scoring of row 2195):
- R1: OS's recall of pairs dated Simiiformes to Eutheria is >= O's + 0.05 with >= 0.95 of its pairs related.
- R2: D45 or DP has old-pair recall >= D62's + 0.03 with a related share not more than 0.01 lower.
Readings fixed in advance: R1 holds = conservative changes should not count against a pair; the measure is the better
rule for the gene-family tier. R2 holds = the matrix for distant relatives reaches further. Both fail = the rule's
floors decide what is reached, not the matrix.
Not in this row (named so it is not lost): the share of radical changes (Grantham > 100) of a copy against its nearest
coding relative as a per-copy sign of lost constraint. Prior: weak (row 2120: curated pseudogenes keep an open frame;
the radical / conservative ratio is known to be confounded by composition). Taken up only if asked.
My prediction: R1 gains the recall and fails on the related share. R2 fails.
Cost: one job of about 20 minutes (0.3 node-hours).

# Results (2026-12-07)

## Result on the fixed units (2026-12-07, row 2201): the valid numbers, rows 2195 / 2196
CORRECTION 2026-12-07 (row 2201; the unit bug of row 2199 is fixed, every table rebuilt and rescored): E3 FAILS (0 of 2; before FAILS, 0 of 2). No ruling changes. Numbers above are pre-fix; per-sample numbers in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`. CORRECTION 2026-12-07 (row 2201; the unit bug of row 2199 is fixed, every table rebuilt and rescored): R1 FAILS (0 of 2; before FAILS, 0 of 2); R2 FAILS (0 of 2; before FAILS, 0 of 2). No ruling changes. Numbers above are pre-fix; per-sample numbers in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`. The isoform-only layer was judged on WTC11 r2 / r3 and one gorilla; on A119b, HG002 and human testis it builds one family of 1,530-4,180 units from open frames inside LINE-1 copies (related share 0.36).

| claim | bar | sample | pre-fix (superseded) | on the fixed units | verdict |
|---|---|---|---|---|---|
| E3 | identity 30 %: old-pair recall >= +0.10, related share >= 0.95 | WTC11 r2 | recall 0.198 -> 0.241, related 0.997 -> 0.169 | recall 0.709 -> 0.833, related 0.980 -> 0.099 | fails |
| E3 | identity 30 %: old-pair recall >= +0.10, related share >= 0.95 | WTC11 r3 | recall 0.359 -> 0.411, related 0.995 -> 0.167 | recall 0.702 -> 0.856, related 0.973 -> 0.089 | fails |
| E3 | identity 30 %: old-pair recall >= +0.10, related share >= 0.95 | **VERDICT (needs 2 of 2)** | 0 of 2 | 0 of 2 | **FAILS** |

| claim | bar | sample | pre-fix (superseded) | on the fixed units | verdict |
|---|---|---|---|---|---|
| R1 | positives as agreement: old-pair recall >= +0.05, related share >= 0.95 | WTC11 r2 | recall 0.198 -> 0.238, related 0.997 -> 0.409 | recall 0.709 -> 0.828, related 0.980 -> 0.293 | fails |
| R1 | positives as agreement: old-pair recall >= +0.05, related share >= 0.95 | WTC11 r3 | recall 0.359 -> 0.393, related 0.995 -> 0.432 | recall 0.702 -> 0.835, related 0.973 -> 0.394 | fails |
| R1 | positives as agreement: old-pair recall >= +0.05, related share >= 0.95 | **VERDICT (needs 2 of 2)** | 0 of 2 | 0 of 2 | **FAILS** |
| R2 | BLOSUM45 or PAM250 against BLOSUM62 (decoy floor): old-pair recall >= +0.03, related share not > 0.01 lower | WTC11 r2 | BLOSUM45 recall 0.204 -> 0.196, related 0.995 -> 0.995; PAM250 recall 0.204 -> 0.204, related 0.995 -> 0.991 | BLOSUM45 recall 0.664 -> 0.664, related 0.996 -> 0.997; PAM250 recall 0.664 -> 0.664, related 0.996 -> 0.991 | fails |
| R2 | BLOSUM45 or PAM250 against BLOSUM62 (decoy floor): old-pair recall >= +0.03, related share not > 0.01 lower | WTC11 r3 | BLOSUM45 recall 0.289 -> 0.287, related 0.998 -> 0.998; PAM250 recall 0.289 -> 0.309, related 0.998 -> 0.997 | BLOSUM45 recall 0.580 -> 0.578, related 0.991 -> 0.991; PAM250 recall 0.580 -> 0.594, related 0.991 -> 0.991 | fails |
| R2 | BLOSUM45 or PAM250 against BLOSUM62 (decoy floor): old-pair recall >= +0.03, related share not > 0.01 lower | **VERDICT (needs 2 of 2)** | 0 of 2 | 0 of 2 | **FAILS** |

Row 2198 (graph recruit) was repeated on the fixed units in row 2200 below (G1' fails on related share). Isoform-only layer on every sample, before and after: `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Row 2195 (job 4556553, 494 s)
| | WTC11 r2 | WTC11 r3 | gorilla |
|---|---|---|---|
| E1 blastp edges also found by exact alignment | 0.437 (3,902 of 8,934) | 0.400 (7,020 of 17,543) | 0.397 |
| old-pair recall B / X | 0.243 / 0.243 | 0.406 / 0.400 | 0.385 / 0.384 |
| predicted pairs B / X | 18,959 / 18,670 | 37,251 / 35,738 | 55,910 / 54,935 |
| E2 old-pair recall O (related share) | 0.198 (0.997) | 0.359 (0.995) | 0.359 (0.988) |
| E3 old-pair recall O30 (related share) | 0.241 (0.169) | 0.411 (0.167) | 0.433 (0.311) |
| wide recall, stage or protein: B / O | 0.476 / 0.434 | 0.579 / 0.547 | 0.573 / 0.540 |
| units of O whose protein the annotated arm lacks (in a family of two or more) | 121 (24) | 191 (47) | |

E1 FAILS on its edge half, holds on recall. E2 HOLDS. E3 FAILS (both halves). E4 HOLDS: 82 of 91 old families (0.90);
graphs and codon tables in `r2195_isoform_protein_layer/graphs_wtc2/`. Prediction: E1 wrong on edges, the rest right.
Largest family: B 189 units, O 188, O30 740. Exact alignment reaches the same families from fewer than half the edges;
why the edges differ was not checked (the optimal local alignment may run on through weak regions and fall under 50 %
identity where blastp ends its segment early).

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Row 2196 (job 4556579, 1,052 s)
| arm | old-pair recall r2 / r3 | related share r2 / r3 | pairs r2 |
|---|---|---|---|
| O (identity >= 50 %, score >= 112) | 0.198 / 0.359 | 0.997 / 0.995 | 16,949 |
| OS (conservative changes agree) | 0.238 / 0.393 | 0.409 / 0.432 | 87,044 |
| D62 (identity >= 30 %, reversed-protein floor) | 0.204 / 0.289 | 0.995 / 0.998 | 20,309 |
| D45 | 0.196 / 0.287 | 0.995 / 0.998 | 20,473 |
| DP (PAM250) | 0.204 / 0.309 | 0.991 / 0.997 | 21,583 |

R1 FAILS, R2 FAILS. Predictions right. Design flaw: the floor from reversed proteins is 755 to 1,639, because repeat
proteins score high against reversed repeat proteins; the D arms therefore sit at a far stricter floor than 112 and say
nothing about the matrices at a comparable floor. Post hoc only: under that strict score floor an identity floor of
30 % keeps 0.99 of pairs related.

# Third part, registered 2026-12-07 after rows 2195 / 2196 were read and before the row below was run

## Row 2198 (registered here as 2197; renumbered because another session wrote a register row 2197): does the protein
## GRAPH itself find older members?
Row 2195's graph was built on families the pairwise rule had already made. Here the graph is used to recruit: a protein
outside a family that has any exact alignment to a member (score >= 112) is aligned to its best member and read against
the family's graph through that member. A position agrees when ANY member carries its residue in that column (a node
of the graph). It joins when agreeing positions are >= 50 % of the alignment and the alignment covers >= 35 % of the
longer of the two: the pairwise rule with identity to one protein replaced by a node of the graph
(`protein_graph.py recruit`; families of 2 to 80 units recruit, joined families merge). A smoke run on the first 400
units of WTC11 r2 (50 proteins read, none joined) was made to see that the code runs; nothing else was looked at.
Arm G = arm O of row 2195 after recruiting. Samples, truth, scoring as row 2195.
Claim, on both WTC11 replicates:
- G1: G's recall of pairs dated Simiiformes to Eutheria is >= O's + 0.03 with >= 0.95 of its pairs related.
Reading fixed in advance: holds = the graph reaches older members that no single pairwise comparison reaches; it is the
part worth developing. Fails on recall = reading a protein against the graph adds nothing over the pairwise rule.
Fails on the related share = it recruits domain sharers, like every looser rule.
My prediction: recall gain under 0.03; related share holds.

## Run with it (no claims)
- Why exact alignment finds 0.40-0.44 of blastp's edges (row 2195, E1): blastp edges missing from the exact table are
  classed as: pair in the exact table with identity < 50 % / with cover < 35 % / not in the table (score < 112).
- The protein graphs of arm O for WTC11 r3 and the gorilla, with row 2195's E4 count.
- The `proteins` stage of the pipeline run end to end on WTC11 r2 with `RUSTLE_PROTEINS_OPEN_ALL=1 PF_ALIGN=sw` and no
  `--gff`, on a copy of the run's prefix.
Cost: one job of about 20 minutes (0.3 node-hours).

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Row 2198 (job 4556607, 156 s; workspace `r2198_graph_recruit`)
| | WTC11 r2 | WTC11 r3 | gorilla |
|---|---|---|---|
| outside proteins read against a family graph / joined | 27,366 / 92 | 50,549 / 184 | 65,030 / 215 |
| old-pair recall O -> G | 0.198 -> 0.198 | 0.359 -> 0.359 | 0.359 -> 0.362 |
| related share O -> G | 0.997 -> 0.945 | 0.995 -> 0.964 | 0.988 -> 0.971 |

G1 FAILS on recall (no old pair gained) and on the related share on r2. Prediction: recall right, related share wrong.
By the reading fixed in advance: reading a protein against the graph adds nothing over the pairwise rule, and what it
adds are domain sharers.
Run with it:
- Edge loss of row 2195: the blastp edges the exact table lacks are pairs whose optimal local alignment meets the cover
  and falls under 50 % identity (r2 4,948 of 5,032; r3 10,376 of 10,523; gorilla 17,044 of 17,323). blastp reports a
  shorter, more identical segment of the same pair. Families and recall are the same because one edge per member is
  enough for a component.
- Protein graphs, old families with the median member sharing half its residues: r2 82 of 91, r3 133 of 148, gorilla
  178 of 212.
- `proteins` stage end to end on WTC11 r2 (`RUSTLE_PROTEINS_OPEN_ALL=1 PF_ALIGN=sw`, no `--gff`, no blastp): exit 0 in
  120 s, gene-family tier written to `r2198_graph_recruit/e2e/x.proteins.pf.union.copies.tsv`.

## Answer to the goal
A protein layer from the spliced isoforms alone, with no blastp, no HMM and no annotation, exists and holds the older
members the stage misses (wide recall of stage or protein 0.43-0.55 against 0.24-0.25 for the stage alone), 0.045 under
the annotated blastp tier in old-pair recall. A graph over those proteins can be built and tied to the genome by
codons. Neither the graph, a looser identity, a conservative-change measure nor another matrix reaches members beyond
the pairwise rule without bringing in unrelated proteins.

# Fourth part, 2026-12-07: two descriptions, no claims (written before either was run)
1. Why an old pair is missed (`bench/denovo_eval/missed_old_pairs.py`, arm O, WTC11 r2 / r3 and gorilla): every truth
   pair dated Simiiformes to Eutheria gets one class: joined / a gene has no protein / best exact alignment under 50 %
   identity / cover under 35 % / both / no alignment reaching score 112. This says where older members could still
   come from: the frames, the rule's floors, or nothing a pairwise alignment sees.
2. The protein graph in nucleotides (`protein_graph.py --genome`): per family a GFA whose nodes are codons and whose
   paths are the members' coding sequences, loaded with odgi to show it is an ordinary variation graph. WTC11 r2.

# Results of the fourth part (2026-12-07, job 4556646 and two small checks; `r2198_graph_recruit/`)
- Codon graphs: 108 of 108 families of WTC11 r2 load in odgi (`codon_wtc2/`; largest 3,532 nodes, 5 paths, 10,596 bases).
- Missed old pairs, arm O (r2 / r3 / gorilla): of 378 / 443 / 610 truth pairs, joined 75 / 159 / 219; a gene has no
  protein in the layer 281 / 256 / 327; aligned under 50 % identity 14 / 14 / 39; cover or both 1 / 4 / 8; no alignment
  at score 112: 7 / 10 / 17. The similarity method is not what limits the reach.
- Why no protein: 97 of 113 such genes on r2 (76 of 94 on r3) HAVE a protein in the FASTA; 14 / 15 have only a frame of
  50-99 aa. Both genes in one unit: 3 / 6 pairs only.
- CAUSE, a bug: `protein_families.py` gives a unit only to transcripts whose coding pieces overlap another transcript's
  (the sweep calls `find` on overlap only). A gene with ONE coding transcript gets no unit and its protein never enters
  the family step. WTC11 r2: 26,858 of 32,500 proteins have a unit in arm O, 28,278 of 33,278 in the blastp tier.
  In the script since commit 56cf8e72 (2026-12-05): rows 2125 (amendment), 2164-2176, 2195-2198 and the strict table
  were all computed without these genes.

# Fifth part, registered 2026-12-07 before the fixed script was run

## Row 2199: the protein layer with every coding transcript in a unit
Fix: one call (`find(t)` for a transcript that opens a new stretch), nothing else. Arms rerun with it on WTC11 r2, r3
and the gorilla: B' (annotated frames, blastp, as row 2165) and O' (open frames of all transcripts, exact
Smith-Waterman, as row 2195). Truth and scoring unchanged.
Claims, on both WTC11 replicates:
- F1: O' has old-pair recall (Simiiformes to Eutheria) >= O + 0.10.
- F2: >= 0.95 of O's' protein-family gene pairs are related by a truth source.
- F3: O' stays within 0.05 of B' in old-pair recall (row 2195's E2 on the fixed script).
Reported: B against B', wide recall of stage-or-protein, units, the largest family, and the missed-pair classes again.
Reading fixed in advance: F1 and F2 hold = the older members were being dropped by the script, not missed by the
method; the fixed layer is the answer to "find older members", and the rows listed above understate the protein tier.
The strict table (row 2170) was built on the same units and must be rerun before it is cited again; that is not done
here.
My prediction: F1 holds (about +0.15), F2 holds, F3 holds.
Cost: one job of about 20 minutes (0.3 node-hours).

## Row 2199 (job 4556852, 645 s; workspace `r2199_singleton_units`)
| old-pair recall (related share) | WTC11 r2 | WTC11 r3 | gorilla |
|---|---|---|---|
| stage alone | 0.053 | 0.041 | 0.069 |
| B: blastp tier, before the fix | 0.243 (0.987) | 0.406 (0.997) | 0.385 (0.994) |
| B': blastp tier, fixed | 0.757 (0.991) | 0.747 (0.997) | 0.633 (0.979) |
| O: isoform-only layer, before the fix | 0.198 (0.997) | 0.359 (0.995) | 0.359 (0.988) |
| O': isoform-only layer, fixed | 0.709 (0.980) | 0.702 (0.973) | 0.570 (0.932) |
| wide recall, stage or protein: B' / O' | 0.828 / 0.798 | 0.811 / 0.782 | 0.750 / 0.715 |

F1 HOLDS (+0.511 / +0.343). F2 HOLDS (0.980 / 0.973). F3 HOLDS (0.048 / 0.045 under B'). Prediction right in direction;
I expected +0.15.
Missed old pairs after the fix, arm O' (r2 / r3 / gorilla): of 378 / 443 / 610, joined 268 / 311 / 348; no protein
44 / 52 / 63; under 50 % identity 42 / 49 / 119; no alignment at the score floor 17 / 23 / 51; cover or both 7 / 8 / 29.
What remains for older members is now the rule's identity floor (about a tenth of old pairs on human, a fifth on
gorilla) and genes without a frame, in that order. Rows 2195 (E3), 2196 and 2198 tested looser rules on the units
WITHOUT single-transcript genes; their verdicts on the related share are unlikely to turn, their recall numbers are
stale.

## Answer to the goal (replaces the one above)
A protein layer from the spliced isoforms alone, with no blastp, no HMM and no annotation, finds the older members:
0.70 of paralog pairs dated Simiiformes to Eutheria against 0.05 for the stage, 0.97-0.98 of its pairs related, within
0.05 of the annotated blastp tier. It is exact (every pair aligned), runs in minutes, and gives a graph per family in
residues and in codons that odgi loads, with paths named by genome position.

# Sixth part, registered 2026-12-07 after row 2199 was read and before the row below was run

## Row 2200: the protein layer in vg, on the fixed units
The graphs of rows 2195 / 2198 were built before the unit fix and were only loaded in odgi. Here, on arm O' of row 2199
(WTC11 r2; r3 for the recruit claim):
1. Every protein family of 3 to 80 units is written as a codon graph (`protein_graph.py --genome`) and passed through
   vg itself (`vg convert -g`, `vg validate`).
2. Counted: multi-copy (stage) families whose graph now also carries older relatives as paths, that is protein
   families with a unit on a stage locus and at least one unit outside that stage family.
3. Can vg PLACE a member on its family's graph? Leave one out (`protein_graph.py holdout`): the family's codon graph is
   built without the member, the member's coding sequence is mapped with `vg map` (k = 11), and the share of its bases
   matched on the graph is read. Up to 300 members of families of 3 to 20 units, drawn with a fixed seed. A smoke run of
   two cases was seen (0.43 and 0.03).
4. Row 2198's recruiting repeated on the fixed units (arm G').
Claims:
- V1: of the held-out members that are genes outside the stage families (the old ones), >= 0.50 have >= 0.35 of their
  coding bases matched on the graph.
- G1' (both WTC11 replicates): G' has old-pair recall >= O' + 0.03 with >= 0.95 of its pairs related.
Reported: the same for held-out stage copies, the count of point 2, vg's validation count.
Readings fixed in advance: V1 holds = the vg can recognise an older member by its nucleotides once the family graph
exists; membership can then be extended inside vg. V1 fails = the graph in vg HOLDS older members (they are paths, tied
to the genome) but does not FIND them: old members are too far apart as nucleotides, so finding stays with the protein
alignment that builds the graph. G1' as row 2198.
My prediction: V1 fails (about a fifth), stage copies place well. G1' fails.
Cost: one job of about 30 minutes (0.5 node-hours).

### Result of row 2200 (2026-12-07, job 4557038, 4,129 s; `r2200_vg_protein_graph/run.4557038.out`, `graphs.tsv`, `holdout.tsv`)
- vg itself: 374 codon graphs (every protein family of 3 to 80 units, WTC11 r2, fixed units), 374 pass `vg convert -g` and
  `vg validate`, 0 fail.
- Stage families extended: 144 stage families have a protein unit; for 55 of them the protein family's graph also holds
  genes outside any stage family as paths (4,367 such genes in those families); 27 are joined with another stage family.
- Leave one out with `vg map`: held-out stage copies 30 of 32 placed (0.938, mean matched share 0.858); held-out genes
  outside the stage families 41 of 268 (0.153, mean matched share 0.164). vg failed on none.
- Recruit on the fixed units (old-pair recall / related share): WTC11 r2 0.709 / 0.980 -> 0.749 / 0.885; r3 0.702 / 0.973
  -> 0.736 / 0.901.
- V1 FAILS (0.153, bar 0.50). G1' FAILS: the recall bar is met on both (+0.040, +0.034) but the related share falls under
  0.95 on both. My prediction: V1 fails at about a fifth (right), stage copies place well (right), G1' fails (right; I did
  not expect the recall bar to be met).
Reading, as fixed in advance: the graph in vg HOLDS older members (paths in codons, tied to genome positions, valid in
vg, 55 stage families carry relatives the stage does not have) but vg does not FIND them by nucleotides. Recent copies
are found by vg (0.94), old ones are not (0.15). Finding old members stays with the protein alignment that builds the
graph. Not done: joining these codon graphs to the DNA family graphs of the pan-graph line as one graph; the common
key (genome positions in the path names) exists, the join was not built or tested.
