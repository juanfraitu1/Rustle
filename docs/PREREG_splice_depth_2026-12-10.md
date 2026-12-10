# PREREG: lineage-specific splicing told from expression depth (row 2317, 2026-12-10, user goal)

Written before any graph of this row is built. Uses the six runs of row 2316 (today's defaults); their GTFs were
not opened before this file was written.

## Question
On a graph of orthologs or of a family's copies in six apes, a junction one species uses and another does not is
either a splicing difference or a matter of depth (row 2270: ortholog agreement 0.908 when both species show as many
junctions, 0.559 when the other shows fewer). Can the two be told apart with the copy's own reads?

## Tool
`bench/pan_graph/splice_depth.py` on directories of `gene_graph.build` (junctions by position, the default of row
2269; `graph_compare.Graph`, no new graph rule). Evidence transcripts = `g.o2.gtf` without `homology_only`.
For a junction j that copy A uses and that is carried to copy B (one intron on B):
- site present in B = the carried intron has GT / GC .. AG in B's sequence;
- share of j in A = reads of A's transcripts that use j / reads of A's transcripts that span its intron;
- depth of B at j = reads of B's transcripts whose span contains the carried intron;
- EXPECTED reads E = share x depth: the reads B would show on j if it used it as A does.
B is JUDGED at j when the site is present and E >= E0; it then USES j or LACKS it. Below E0 nothing is said.

## Step (b): calibration on single-copy orthologs
The 212 control genes of row 2270 (`r2270_graph_names/controls.txt`), one six-species graph each, rebuilt with the
runs of row 2316. Unit = (junction, using species A, other species B) with the junction carried to B and the site
present. Genes are split by the md5 of the gene name (even last hex digit = calibration, odd = test).
E0 = the smallest value in 1, 2, 3, 5, 8, 12, 20, 30 at which the share of judged units where B uses j is >= 0.95 on
the calibration half (if none, 30). Then on the test half:
- **D1** agreement of judged units >= 0.95.
- **D2** judged units are >= 0.25 of the carried units with the site present.
- **D3** agreement of the units below E0 is lower than D1's by >= 0.10 (depth is what the rule removes).
Under 200 judged test units: D1 not judged.

## Step (c): families
Seven families of row 2087 (CT47A, XAGE, LRPAP1, MAPKBP1, SPTBN5, SPATA31, TBC1D3; seen) and FRESH families:
ordered by md5 of the name among ANKRD36, CCL3L, CT45A, FOXD4, HSFX, NBPF, NUTM2, NXF, PAGE, PMS2, RBMY, RGPD, SPDYE,
SSX, TRIM49, VCX (graphs of rows 2264 / 2265, never compared between species), the first six whose member list
(`copy_age.py`, seed expression `^NAME`) has 4 to 100 members; at least four must build, else the next in order.
Per junction and species: USES (a copy uses it), LACKS (no copy uses it and at least one copy is judged, with the
share taken as the median over the using copies of the other species), else NOT JUDGED.
A junction PASSES as a lineage-specific difference when at least two species use it and at least one lacks it.
`paralog_specific` marks a passing junction where a using species also has a judged copy that lacks it (the
difference may then be which copies a species has, not how it splices; per-copy orthology is not attempted, row 2193).
- **F1** sister agreement: over junctions where both chimpanzee and bonobo are judged-or-using, and the same for the
  two orangutans, the two sisters have the same state in >= 0.80.
- **F2** sister agreement is higher than the agreement of non-sister pairs (a Pan species with a Pongo species) by
  >= 0.05: the calls follow the tree.
- **F3** description: per family the junctions that pass, with intron coordinates; share of raw differences (site
  present, not used) that are not judged = differences depth alone can explain. Two examples drawn with `locus_view.py`.
F1 / F2 are judged on the fresh families (under 50 junctions with both sisters judged: not judged); seen ones beside.

## Predictions (stated first)
E0 = 5. D1 holds narrowly (about 0.95-0.96), D2 holds (about 0.35), D3 holds. F1 holds (about 0.85), F2 holds for
Pan, uncertain for the orangutans (their tissue is unconfirmed). About two thirds of raw differences are not judged.

## Limits fixed in advance
One library per species: a judged difference is a difference between these libraries (tissue, individual), not yet
between species. Reads of near-identical copies can be counted at more than one copy. No per-copy orthology inside
multi-copy families (row 2193 failed; not re-offered).

## Not reopened
Copy grouping by clustering, abPOA graphs, aligner presets, column / near-end junction variants, codon links on
multi-copy family graphs.
