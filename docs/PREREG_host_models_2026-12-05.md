# Pre-registration: host gene models are not copies (row 2150, 2026-12-05)

Goal of 2026-12-04, criterion 4 (graph size). Follows row 2147 (`PREREG_candidate_rows_2026-12-05.md`), where the size
bar failed in two of five recent expansions because of gene models that are mostly not family sequence.

**Assumption, not a ruling.** Whether a gene model that hosts a family piece is a copy is the user's decision and is
still open. This row tests the answer "no" as an opt-in switch; nothing becomes a default.

## Rule (`famrows FAMILY@clean@units@own@host`)
A member is a host gene model when the rows built without its own genome touch its span (at least 1,000 bases) but
do not reach it (cover under half of it). A host stays a member for reach (counted as not reached), gets no row of
its own, does not name a row, and is left out of the graph's member set together with the gene models over several
copies (`claims.json` keys `hosts`, `models`). The family piece inside it is a row from the other genomes' queries
and is counted or listed by the usual kinds.

## Designed on (seen)
ARHGAP11 and GOLGA2P (the two failures): the switch flags ARHGAP11A-SCG5, ARHGAP11A-DT, ARHGAP11B-DT and the three
longest GOLGA2P models; graphs 1.43 and 1.50 (115,636 / 77,022, a hair over the bar). On 23 seen families it flags
45 of 925 members (FRG1 11, TPTE 5, UGT2B 5, NOTCH2NL 4). No parameter was tuned; 1,000 bases is the row rule's floor.

## Judged on
F8A, H2AB, DMRTC1, XKRY, RHOXF2: the strict recent expansions (at least 0.80 of dated copies lineage-specific) among
56 further families scanned after row 2147 (`r2147_candidate_rows/age11/`). Only member lists and age classes of
these were seen; no table and no graph. DMRTC1 has 2 dated copies, F8A and H2AB 6 each. Name expressions = the seed
expressions. Workspace `r2150_host_models/`.

## Claims
- **H1:** in each of the five, every graph part of three or more rows is <= 1.5 x its longest row.
- **H2:** in each graph >= 0.99 of the transcripts of the members in the graph's member set are paths.
- **H3:** members left out of the graph member set (hosts + gene models over several copies) <= 0.05 pooled.
- **H4:** members reached without their own genome >= 0.90 pooled (hosts count as not reached).

Predicted: H2 and H4 hold. H1 holds in at least four of five, so as written it is uncertain. H3 is uncertain: the
panel has about 70 members, so four left out already break it.
The same tables without `@host` are run alongside as the comparison (not a claim).
