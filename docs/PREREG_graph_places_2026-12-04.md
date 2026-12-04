# PREREG row 2103: a family graph aligned back to the genome, against single sequences (2026-12-04)

User, 2026-12-04: "we saw that variation graphs are able to represent gene families ... could we use this to align a
graph back to the genome to find similar but still unknown genes?", then "yes lets register and run it". Written
before any alignment of this row was made. Unparks the pan-graph line (`docs/PAN_FAMILY_SPLICING.md`) for this row.

## Question
Row 2038 found unexpressed family members by aligning member isoforms to the genome, one sequence at a time. Does the
family's GRAPH, aligned to the genome, find members that no single sequence finds (a graph walk may switch between
copies), and at what cost in unrelated genes?

## What is run (workspace `r2103_graph_places`, `bench/pan_graph/graph_places.py`, self-test passes)
Row 2087's material: six apes, the seven families of its panel (CT47A, XAGE, LRPAP1, MAPKBP1, SPTBN5, SPATA31, TBC1D3;
295 annotated members), their loci and pairwise alignments, plus the six single-copy controls of row 2082 (graphs built
here with `family_splicing.py`). No read is used: queries and truth are the annotations.

Three arms, the same rule for each:
- **I, isoforms** (row 2038's route): every annotated transcript of every member, `minimap2 -x splice:hq -c -N 500 -p 0.1`
  (row 2038 used `-p 0.5`; 0.1 here so that the arms keep weaker hits alike).
- **L, loci**: every member's locus (the paths of the graph), `minimap2 -x asm20 -c -N 500 -p 0.1`.
- **G, graph**: the genome regions any locus touches (>= 500 aligned bases, merged within 2 kb, padded 2 kb) aligned to
  the family graph with GraphAligner (`-x vg`).

A record (one alignment line) is CALLED when it covers >= half of its query (I, L) or when the nodes of its graph walk
hold >= half of the bases of one member path (G). A gene of the target genome is FOUND by an arm when ONE called record
covers >= half of its exon bases.

**Judged fold = leave one species out.** For target species T the queries and the graph hold the members of the other
five species only (the graph is rebuilt by seqwish from the same pairwise alignments without T's loci); T's annotated
members are the hidden truth. This is the "new genome" case and is harder than hiding one member (a same-species
sister copy would find it trivially); hiding one member is reported for I and L as description (`notself`).
Outsider = a found gene that is not a member and does not overlap a member's span (overlapping genes are set aside and
counted). Precision = members found / (members found + outsiders), in genes.

## Gate
Controls: 36 folds (six single-copy genes x six species). An arm that finds < 30 of the 36 hidden orthologs is limited
by the one-record rule on long loci, and C2 / C4 are then not read as statements about graphs.
Predicted: I 36; L and G pass narrowly or lose FOXP2 / CFTR (loci of 190-600 kb in one record).

## Claims (pooled over the seven families, fold leave-one-species-out)
- **C2, the graph adds members over single loci:** (found by G - found by L) / hidden >= +0.05.
  Predicted: FAILS, the two within 3 points.
- **C3, without a cost in unrelated genes:** precision G >= precision L - 0.02. Predicted: holds.
- **C4, the graph is at least the working route:** found by G >= found by I. Predicted: fails narrowly (I ahead by
  1-5 points: a spliced record jumps the introns where a locus record breaks); I's precision the highest of the three.

## Description (no pass / fail)
- D1: members found by G and by neither L nor I (candidate mosaics). Predicted: <= 5 of 295.
- D2: per family and per hidden species; the top outsider genes of each arm.
- D3: hiding one member only (I, L).
- D4: fold `all` (every member as query, the use case): called places on no annotated exon per species and arm, and
  how many carry an assembled transcript of row 2087's runs. A list of candidates, not a count of new genes.

## Limits stated beforehand
- G's candidate regions come from the L alignments: G can add a place only where some locus aligns in part.
- Whole-locus sequences recruit the duplicated segment, not the gene (row 2023): outsiders are expected for L and G.
- With the Bornean orangutan present, hiding the Sumatran one is nearly the same-species case (and the reverse).
- Members are annotated genes that passed row 2082's sequence rule; an annotated family pseudogene that failed it
  counts as an outsider here.
- Seven hand-picked families; a result on this panel, never genome-wide.

## Result
Pending. NOT RUN: the Fritz compute budget ran out on 2026-12-04 (jobs 4545627 and 4545636 were cancelled while
pending, no alignment or output exists). Resume: `sbatch /anvme/workspace/v138da13-rustle/r2103_graph_places/run.sbatch`
(expected under an hour; the scripts are snapshotted in `snap/` there), then fill this section and register row 2103.
