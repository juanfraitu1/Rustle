# Row 2246, step 0: can the retained-intron rule spare the SIRV isoforms it drops? (2026-12-09)

User question (2026-12-09). Mouse ES run of row 2245 (today's defaults). Of 60 spliced SIRV chains the final GTF has 48.
The 12 missing: retained-intron rule 4 (SIRV204 18 reads, SIRV501 111, SIRV607 396, SIRV611 220), sub-chain collapse 4
(SIRV405, 506, 606, 608), never a candidate 3 (SIRV107, 503, 511), lost in the final layers 1 (SIRV303). The rule drops
5 SIRV chains in all, 4 of them true.

What the rule drops on real samples, exact annotated / dropped (workspace `r2246_retained_intron/retclass.py`;
chain score from `r2244_keep_isoforms/f.*.tsv`):

| feature | SIRV (true / dropped) | real samples |
|---|---|---|
| all drops | 4 / 5 | 0.03-0.08 annotated on nine samples |
| retained intron only in a first / last exon | 1 / 1 | 0.05-0.15 |
| chain + the intron is a kept chain (classic retention) | 2 / 2 | 0.01-0.08 |
| internal exon, no such kept chain | 1 / 2 | 0.01-0.04 |
| chain score >= 0.2 | not scored | 0.04-0.06 (flat in the score) |
| reads >= 100 | 3 / 4 | HG002 11 / 261, KB3781 5 / 35, mouse ES 4 / 11, others 0 / 0-4 |

No feature marks the SIRV isoforms without also admitting real-sample chains that are 4-15% annotated; the SIRV isoforms
differ only by their depth (equimolar spike-ins beside a dominant spliced isoform). Relaxing the ratio is closed (row
1745). CLOSED as a default; `RUSTLE_POLISH_RETAINED_RATIO` stays the opt-in. No rule fixed, no bar.
