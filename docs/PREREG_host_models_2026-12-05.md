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

## Result (2026-12-05, job 4550235)
| Claim | Measured | Outcome |
|---|---|---|
| H1 graph part <= 1.5 x longest row, each of five | DMRTC1 1.06, F8A 1.02, H2AB 1.03, RHOXF2 1.27, XKRY 1.11 | holds (5 of 5) |
| H2 member transcripts as paths | 124 of 124 | holds |
| H3 members left out of the graph | 0 of 71 | holds |
| H4 reach without the own genome | 64 of 71 (0.901); XKRY 6 of 10, H2AB 15 of 18 | holds, narrowly |

**The switch itself is NOT tested by this panel.** It flagged no member in any of the five families, and the tables
and graphs with and without `@host` are identical. What the panel shows is that the size bar holds on five more
recent expansions with the form of row 2147 unchanged; it holds because these member lists contain no host gene
model, not because the rule removed one. Predictions: H2, H4 right; H1 and H3, called uncertain, hold.

Size bar over all strict recent expansions judged unseen so far, without `@host`: 9 of 11 (NOTCH2NL; OTOA, REXO1L,
SMN; these five; not GOLGA2P, ARHGAP11). With `@host` the two failures become 1.43 and 1.50 (1.5013, over), but
that is on the families the switch was designed on.

Not checked: why XKRY (4 of 10) and H2AB (3 of 18, all Sumatran orangutan) members are not reached; XKRY's 61
candidate rows; a panel that actually contains host gene models.
