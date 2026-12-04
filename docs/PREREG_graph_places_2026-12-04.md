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

## Result (job 4545761, `r2103_graph_places/out/summary.tsv`, `candidates.tsv`; 5 min of alignments, 4 min of graphs and scoring)
Two earlier jobs stopped before any result (a Python without pysam; a temporary-file option of seqwish); the rule and
the bars were not touched.
- **Gate:** hidden orthologs of the controls found: I 36, L 36, **G 27 of 36 (below 30)**. G loses FOXP2 (5 of 6), CFTR
  (2), BRCA2 and MLH1 (1 each): GraphAligner breaks a long locus into several records. As registered, C2 and C4 are
  therefore not read as statements about graphs, only about this way of aligning a genome to one.
- **C2 FAILS:** of 295 hidden members I finds 280, L 289, G 262; (G - L) / hidden = -0.092 (bar +0.05). Predicted a
  tie within 3 points: WRONG, the graph arm is worse. G finds 1 member L does not; L finds 28 G does not.
- **C3 holds:** precision G 0.695, L 0.666 (I 0.698); outsider genes 115 / 145 / 121.
- **C4 FAILS:** G - I = -18 members (predicted 1-5 points behind; it is 6). Also against my prediction, single loci
  (289) find more than isoforms (280): isoforms miss 8 of 14 gorilla LRPAP1 copies.
- D1: members found by the graph and by neither single-sequence arm: **0**. No mosaic copy on this panel.
- D2: most outsiders are relatives by description that failed row 2082's member rule (X antigen family member 3-like
  and 5-like, ubiquitin carboxyl-terminal hydrolase 6-like, USP32, CT47C1, TBC1 domain family member 29 / 3G-like), so
  the precisions are lower bounds; L and G also bring neighbours of the duplicated segment (FAM106C-like, SRP68-like,
  HEATR6-like, EHD4). The 28 members L finds and G does not: TBC1D3 14, SPATA31 5, MAPKBP1 3, SPTBN5 4, LRPAP1 2.
- D3: hiding one member only: I 287, L 292 of 295.
- D4 (every member as query): called places on no annotated exon: I 82 (27 with an assembled transcript), L 30 (12),
  G 322 (25; mostly fragments, 11 overlap an I place). The I and L lists are the candidates worth a look; not checked.

**Reading.** On this panel a single member sequence already finds 95-98% of another species' members; the graph
found nothing the single sequences did not. What limits the search is not recombination between copies but which
genes count as the family (precision about 0.7 for every arm). Not shown: that a graph could not help with a proper
genome-to-graph aligner on long loci, or in older families.

## Follow-up description: the candidate places (2026-12-04, user: "could we check those 27?"; written before the check)
`bench/pan_graph/candidate_check.py` on the isoform arm's places on no annotated (RefSeq) exon, fold `all`; the 27
with an assembled transcript in detail, the other 55 as counts. Per place, from its called records: the best record
(most matching bases; source member, share of the isoform covered, identity, exon blocks); whether an exon of the
second annotation (CAT; human: the CHM13 GENCODE / CAT set) lies on its blocks; the RefSeq gene whose span holds it,
if any; the assembled transcripts on its blocks, their reads, and whether one shares an intron with a family record.
Classes, fixed here:
- `expressed, family-spliced`: an assembled transcript shares >= 1 intron with a family record (an intronless place:
  the transcript covers >= half of the best record's blocks);
- `transcript, other structure`: an assembled transcript lies on the blocks without that.
Each with or without an exon of the second annotation. A place with no second-annotation exon and a family-spliced
transcript is a candidate unannotated expressed member; nothing here proves a new gene (one tissue, one individual,
primary and secondary alignments behind the assembled transcripts). No pass / fail.

**Outcome of the follow-up** (`r2103_graph_places/out/candidates.checked.tsv`, 82 places; 46 s). Counted on the best
record's blocks, 26 places carry an assembled transcript (27 when every record of the place counts).
- **Human, 18 places: all 18 have an exon of the second annotation** (CHM13 GENCODE / CAT). They are gaps of the
  RefSeq projection, not unknown genes. 7 carry a transcript, 6 of them family-spliced.
- **Apes, 64 places: 6 have a CAT exon, 58 are in neither annotation.** Of the 58: 5 `expressed, family-spliced`,
  12 `transcript, other structure`, 41 without a transcript (13 of those at identity >= 0.9).
- Of the 5 family-spliced ape places only 2 are close copies: bonobo MAPKBP1 `NC_073262.2:15313562-15329908` (the
  whole isoform at 0.982, 19 exon blocks, 15 introns shared with 8 assembled transcripts of 1-5 reads) and bonobo
  TBC1D3 `NC_073268.2:26755362-26762145` (0.59 of the isoform at 0.941, 1 shared intron, 3 reads; inside the span
  of a puromycin-sensitive aminopeptidase-like gene, the known TBC1D3 readthrough neighbourhood). The other three
  (orangutans, TBC1D3) are gapped alignments at 0.66-0.85.
- Identity here is matching bases over the alignment with its gaps; under 0.9 the place is a partial or old
  relative at best. 37 of the 58 ape places are under 0.9.
Reading: the search does reach places no annotation has, but on this panel the well-supported unannotated,
expressed members are one or two (both bonobo), and in human every candidate was already in the other annotation.
Not checked: the reads themselves at the two bonobo places (IGV), and the 13 silent close copies.

**The two bonobo places seen** (2026-12-04; no display on the cluster: `bench/pan_graph/locus_view.py` draws coverage,
reads and tracks to a PNG; `r2103_graph_places/view/PPA.NC_073262.2.png`, `PPA.NC_073268.2.png`; windows = place + 2 kb).
- MAPKBP1 place: the reads carry the family's exon structure exon for exon, coverage about 100, no exon of either
  annotation under it. But of 596 alignments in the window 563 are SECONDARY and 32 primary (one primary spans the
  whole structure). A copy by sequence and structure; its own expression is shown by a few primaries only.
- TBC1D3 place: the three-exon family structure is carried by secondary alignments (102); the 54 primaries are
  mostly reads of a longer transcript through the window that share one or two of the exons.
So neither is yet an "expressed" unannotated member: both are unannotated COPIES whose reads mostly have their
primary elsewhere. Not done: which copy holds those primaries, and base differences that would tell the copies apart.

**Where the reads of the two bonobo places have their primaries** (2026-12-04, user asked; description;
`bench/pan_graph/place_primaries.py`, `r2103_graph_places/view/{mapkbp1,tbc1d3}.reads.tsv`).
- MAPKBP1 place (`NC_073262.2:15313562-15323300`): 480 reads are secondary here. Their primaries are spread over the
  family: MAPKBP1 itself 83 (`NC_073265.2` 31.0 Mb), and seven further MAPKBP1-like / uncharacterized loci with
  67, 42, 27, 25, 20, 12, 10. They fit there better by a median of 41 edits (quartiles 20 / 41 / 81) and 398 score
  points; none is an exact tie. So base differences DO separate this copy from the others, and those 480 reads are
  not its own. 26 reads have their primary here, all at MAPQ >= 20; about 5 of them follow the family structure
  across the place (two with 2 edits in 2.7 kb), leading their next-best place by 93-225 score points.
  Reading: an unannotated copy, expressed at a low level by a handful of its own reads.
- TBC1D3 place (`NC_073268.2:26756500-26759700`): 102 reads are secondary here; primaries at the neighbouring
  TBC1D3D genes 100 kb away (41), TBC1D3G-like loci (30) and NPEPPS (12). 43 primaries here, but they are reads of
  transcripts spanning 26.69-26.77 Mb that pass through; one read starts at the place's first exon.
  Reading: an unannotated copy fragment inside a longer transcribed unit; no transcript of its own shown.
Block counts come from pysam (small deletions split blocks), so "follows the family structure" was judged by span
and edits, not by a count. One individual, one tissue.

**Are the two places unannotated pseudogenes?** (2026-12-04, user asked; description, inline script, not kept as a
tool.) The place's sequence joined along each family record's exon blocks, longest ATG-to-stop frame, against the
same measure on the isoform that aligned.
- TBC1D3 place: at most 126 aa against 293-549 aa in the isoforms (ratio median 0.25, max 0.43), and only 0.5-0.6
  of an isoform aligns: a truncated copy without the frame. Pseudogene-like.
- MAPKBP1 place: 382 aa against 805 aa of its best-matching relative (the bonobo MAPKBP1-like gene, whole isoform
  aligned); at most 435 aa (against 677 aa of a chimpanzee MAPKBP1-like isoform); 386 aa against about 1,550 aa of
  MAPKBP1 itself, of which 0.64-0.67 aligns. Ratio median 0.27. The frame is about half that of its nearest
  relatives: a partial duplicate with a broken or shortened frame, pseudogene-like, though a shorter protein is not
  excluded. The relatives it resembles are annotated protein-coding in RefSeq.
Both keep their introns, so neither is a processed pseudogene. Not located: where the frame breaks (stop, shift or
missing exon). With the reads: the MAPKBP1 place is a transcribed (about 5 own reads), probably non-coding partial
copy; the TBC1D3 place is a fragment with no transcript of its own.

**Are the places part of the published expansions, and are the expansions' copies valid genes?** (2026-12-04, user
asked after the ThesisVault notes on Yoo 2025 and Guitart 2024; description, inline script.) Longest reading frame of
every annotated family member (best of its RefSeq transcripts) against the human gene's (MAPKBP1 1,514 aa; TBC1D3
610 aa, the longest human isoform frame; USP6 left out of TBC1D3).

| family | species | members | RefSeq protein-coding | frame >= 0.7 of human | 0.4-0.7 | < 0.4 | with an assembled transcript |
|---|---|---|---|---|---|---|---|
| MAPKBP1 | human / chimpanzee / bonobo / gorilla / orangutans | 1 / 11 / 6 / 10 / 1, 1 | 1 / 6 / 3 / 8 / 1, 1 | 1 / 2 / 1 / 7 / 1, 1 | 0 / 4 / 4 / 2 / 0 | 0 / 5 / 1 / 1 / 0 | 1 / 7 / 3 / 2 / 1, 1 |
| TBC1D3 | human / chimpanzee / bonobo / gorilla / orangutans | 11 / 6 / 9 / 13 / 22, 22 | 9 / 5 / 7 / 12 / 20, 19 | 8 / 4 / 5 / 12 / 20, 19 | 2 / 1 / 2 / 0 / 2, 1 | 1 / 1 / 2 / 1 / 0, 2 | 11 / 5 / 5 / 11 / 21, 19 |

- MAPKBP1: Yoo 2025 describe the gorilla chr1 expansion (8 units, valid frames) and note the unit is "duplicated in
  other chromosomes in chimpanzees and bonobos". Our numbers agree for gorilla (7 of 10 near-full frames) and show
  that the chimpanzee and bonobo copies are mostly PARTIAL (2 of 11 and 1 of 6 near-full; in bonobo only MAPKBP1
  itself). The bonobo place of this row (382 aa, on a further chromosome arm, its borrowed reads' primaries spread
  over the annotated copies) fits as one more, unannotated copy of that Pan duplication. Not verified against Yoo's
  Table VIII.38 (the workbook is not on this cluster).
- TBC1D3: most annotated copies keep a near-full frame in every species (68 of 83). Guitart 2024: chimpanzee and
  bonobo have 1-2 copies at cluster 2 and none at cluster 1, and in human one paralogue carries most expression,
  the others being "inactive pseudogenes or genes-in-waiting". The bonobo place (126 aa, 100 kb from the TBC1D3D
  genes) is a fragment beside that cluster, not a new expansion.
A frame is not a valid gene: this is the longest frame of an annotated transcript, with no protein alignment, and
"assembled transcript" includes transcripts built with shared reads.

## Follow-up description: duplicated blocks from the existing alignments (2026-12-04, user: "yes lets do the
no-download one first"; written before the table was made)
No SD track is fetched. `bench/pan_graph/block_labels.py` reads the locus alignments of this row (`L.TAG.paf`: every
member locus of six species against every genome) and labels every annotated member and every isoform-arm candidate
place of the seven families:
- same-species partners: member loci of the same species (not the place's own gene) aligning over >= 500 bases of it;
  the nearest = lowest gap-compressed divergence among records covering at least half of the widest overlap; its
  identity, the share of the place it covers and the share of the partner's locus that aligns;
- the nearest partner of another species, same rule; `nearer` = within the species or across;
- `in_block` = a same-species partner covers >= 1,000 bases;
- MAPKBP1 and SPTBN5 only: distance to the nearest place of the other family (same contig), as a sign that the
  published three-gene unit was copied together (JMJD7-PLA2G4B is not in this panel).
Limits known beforehand: queries are loci with 2 kb flanks, so a block cannot be seen beyond a member's locus; the
partner is the nearest ANNOTATED copy, not the true source; identity over the aligned part only. Description.

**Outcome of the block labels** (`r2103_graph_places/out/blocks.tsv`, 295 members + 82 candidate places; 3 s).
- Check of the label: the 8 members that are alone in their species are in a block 0 of 8; of the 287 others 269.
- The published unit is copied whole: every MAPKBP1 place has an SPTBN5 place 19-25 kb away in every species (chimpanzee
  11 of 11, bonobo 7 of 7 with the candidate place, gorilla 10 of 10, one at 116 kb), the same spacing as at the single
  ancestral locus of human and orangutan. The family tables of MAPKBP1 and SPTBN5 count the same duplicated blocks.
- Gorilla copies are nearer to another gorilla copy than to any copy of another species (MAPKBP1 10 of 10, SPTBN5 10
  of 10, CT47A 10 of 10, LRPAP1 11 of 14; identity 0.992-0.995): duplications inside the gorilla lineage, as
  published. Chimpanzee and bonobo are mixed (MAPKBP1 7 within / 4 across and 3 / 3; SPTBN5 9 / 4 and 4 / 6; identity
  0.989-0.992): part of the Pan copies have their counterpart in the other Pan species, so they predate that split.
  Orangutan CT47A and SPATA31 copies are nearer across the two orangutans (0.945-0.954 within a species).
- The bonobo MAPKBP1 place: in a block with 6 bonobo partners, the nearest (LOC117975333) at 0.989 over the whole
  place and the whole partner locus; nearer still (0.992) to a chimpanzee copy that IS annotated (LOC112208025); an
  SPTBN5 place 18.6 kb away. So: a whole unit of the Pan duplication, older than the chimpanzee - bonobo split,
  annotated in chimpanzee and missed in the bonobo annotation.
- The bonobo TBC1D3 place: nearest bonobo copy 0.976, and only 0.30 of that copy's locus aligns: a fragment.
- Candidates: the 5 family-spliced ape places are all in a block (median identity 0.976); of 41 ape places without a
  transcript 14 are; the human candidates sit near 0.89 (old relatives).
Limits as stated: blocks end at the 2 kb flanks; partners are annotated copies only; nearest copy, no tree.
