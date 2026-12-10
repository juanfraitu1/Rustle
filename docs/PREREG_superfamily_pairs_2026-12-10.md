# Row 2326: are the "unrelated" pairs of the gene-family table superfamily pairs the truth does not list?

Registered 2026-12-10, before any domain search or count (user 2026-12-10: "lets preregister possible superfamilies").
Row 2321 closed annotated frames as a default because the unrelated false pairs rose 1.47 x on mouse testis. A post
hoc motif count there (fingers only) failed its own criterion (0.698 of 0.80); reading the KRAB box by eye gave 0.87.
This row replaces the eye by a domain search, with the definition and the claims fixed first. A MEASURE on stored
tables: no pipeline run, no rule or default changed, and no verdict of rows 2302 / 2321 is changed by it.
Script `bench/denovo_eval/superfamily_pairs.py` (self-test), workspace `r2326_superfamily_pairs`.

## Definition, fixed
- A gene's protein: its longest annotated protein (human: NCBI RefSeq on CHM13, GCF_009914755.1 RS_2026_11; gorilla:
  RefSeq GCF_029281585.2; mouse: GENCODE M27), so the definition does not depend on the pipeline's frame call.
- A gene's domains: Pfam-A families found in that protein by `hmmsearch --cut_ga` (Pfam's own curated thresholds),
  each replaced by its Pfam clan when it has one. Download, said here first: `Pfam-A.hmm.gz` and `Pfam-A.clans.tsv.gz`
  from `ftp.ebi.ac.uk/pub/databases/Pfam/current_release` (public; nothing of the project is sent).
- Pair classes: `superfamily` = the two genes share a domain; `no shared domain` = both have domains, none shared;
  `not judgeable` = a gene has no annotated protein or no domain. Genes are matched by name.
- "Unrelated" is the scorer's flag as in the earlier checks: a predicted coding pair that Ensembl lists as paralogues
  at no level and that shares no gene group or name.
- Strict count = unrelated pairs minus superfamily pairs (not judgeable pairs stay in it: conservative).

## Samples and arms
The stored tables of rows 2301 / 2302 / 2321, nothing rerun: level A and six human samples (open frames v annotated
frames under today's link rule, arm `annsw`), three gorilla and four mouse samples (arms `iso` v `cand`).

## Claims
- U1, the reading by eye: on mouse testis at least 0.80 of the unrelated pairs the candidate adds are superfamily
  pairs (denominator: all new unrelated pairs, not judgeable included).
- U2, the bar recounted: on every one of the thirteen samples the candidate's strict count is at most 1.10 x the
  open frames' strict count.
- U3, the measure is not empty, per species: of the truth pairs the open-frame table finds (both genes with
  domains), at least 0.90 share a domain; of 1,000 random pairs of genes with domains (seed 1), at most 0.05 do.
  If U3 fails for a species, U1 and U2 mean nothing there and that is said.
Stated beside them: superfamily share by Pfam family without clans; the named superfamilies with the most new pairs
per sample (the list of "possible superfamilies"); level A as its own line.

## What follows, fixed now
Nothing becomes a default from this row. U1-U3 hold: the outcome says that the failed bar P2 of row 2321 is a limit
of the truth on that sample, and whether annotated frames are reopened as a default is the user's decision, with a
check on a dataset not used so far. U1 or U2 fails: the closure of row 2321 stands as it is.
This is a recount after the result of row 2321 was seen, on the same samples, and is to be quoted as such.

## My predictions
U3 HOLDS (truth 0.95 or more, random under 0.02). U1 HOLDS (0.85-0.92 on mouse testis: zinc finger C2H2 and KRAB
first). U2 FAILS narrowly on mouse testis (the 263 pairs of the three repeat-only genes and the not judgeable pairs
keep it near 1.15 x) and holds on the other twelve.

## Cost
Estimate 1.5 node-hours (three domain searches); the job is limited to 3 hours.

## Limits known before the run
A shared Pfam clan is deep homology (a P-loop or an immunoglobulin fold joins very distant genes), so `superfamily`
is weaker than "relative"; U3's random share shows how weak. One protein per gene. Gene names tie the tables to the
annotations. The truth's "unrelated" is Ensembl's paralogue table; domains are a second opinion, not a truth.

## Outcome
Run 2026-12-10 (jobs 4596100 and 4597364). **U1 HOLDS, U2 FAILS, U3 HOLDS.** By the rule fixed above, the closure
of row 2321 stands. No default changed; no verdict of rows 2302 or 2321 changes.

Deviation in cost only: the first job reached its 3 hour limit with the human and mouse searches complete and the
gorilla search at model 52,062 of 53,275; a second job searched gorilla against that model and the 1,213 after it
and ran the unchanged table and verdict steps (6 minutes). No table existed before the second job. Total about
3.1 node-hours against an estimate of 1.5 (Pfam release 39.0 holds 53,275 models).

| claim | result | verdict |
|---|---|---|
| U1 | mouse testis: 3,668 of 4,088 new unrelated pairs share a domain (0.897; 0.80 needed) | HOLDS |
| U2 | unrelated pairs without superfamily pairs, candidate over open frames: above 1.10 x on mouse testis (349 > 761, 2.18 x) and human HSA (9,009 > 9,974, 1.107 x) | FAILS |
| U3 | truth pairs sharing a domain 0.999-1.000, random pairs 0.015 (gorilla), 0.020 (human), 0.022 (mouse) | HOLDS |

Per sample. "New" = unrelated pairs of the candidate that the open-frame arm does not have. "Strict" = unrelated
pairs minus superfamily pairs. Arms: human `annsw` of rows 2301 / 2302, gorilla and mouse `cand` of row 2321.

| sample | unrelated, open frames | unrelated, candidate | new | superfamily | no shared domain | not judgeable | strict, open frames | strict, candidate | ratio | superfamilies with the most new pairs |
|---|---|---|---|---|---|---|---|---|---|---|
| gorilla GGO | 12,437 | 12,348 | 608 | 187 (0.308) | 259 | 162 | 1,935 | 2,100 | 1.085 | CCDC144C 28; C1q_TNF 24; GPCR_A 23; Peptidase_PA 16; KRAB 15 |
| gorilla or | 10,081 | 10,243 | 251 | 227 (0.904) | 19 | 5 | 403 | 388 | 0.963 | Concanavalin 66; GPCR_A 55; CCDC144C 21; Peptidase_PA 17; LRR 12 |
| gorilla kb | 8,100 | 8,206 | 146 | 137 (0.938) | 7 | 2 | 231 | 225 | 0.974 | P-loop_NTPase 80; C2H2-zf 14; Cyclophil-like 10; Sm-like 8 |
| human a1 | 22,658 | 18,097 | 1,885 | 1,106 (0.587) | 234 | 545 | 11,585 | 6,010 | 0.519 | GPCR_A 527; PKinase 295; Peptidase_PA 147; P-loop_NTPase 92 |
| human hg | 7,140 | 7,711 | 669 | 518 (0.774) | 14 | 137 | 1,884 | 1,965 | 1.043 | PKinase 279; P-loop_NTPase 143; GPCR_A 82 |
| human HSA | 20,187 | 21,879 | 2,258 | 776 (0.344) | 720 | 762 | 9,009 | 9,974 | 1.107 | PKinase 470; Peptidase_PA 115; P-loop_NTPase 92; GPCR_A 36; Ank 22 |
| human wtc1 | 10,246 | 8,647 | 339 | 252 (0.743) | 24 | 63 | 3,604 | 1,787 | 0.496 | P-loop_NTPase 228; EF_hand 13 |
| human wtc2 | 9,024 | 7,905 | 250 | 162 (0.648) | 33 | 55 | 2,575 | 1,308 | 0.508 | P-loop_NTPase 153 |
| human wtc3 | 8,284 | 8,231 | 472 | 405 (0.858) | 13 | 54 | 1,784 | 1,431 | 0.802 | PKinase 234; P-loop_NTPase 158 |
| mouse testis | 8,401 | 12,363 | 4,088 | 3,668 (0.897) | 126 | 294 | 349 | 761 | 2.181 | C2H2-zf 2,926; KRAB 2,619; Zn_Beta_Ribbon 1,198; RING 390; XPA_N 295; DUF10171 192 |
| mouse adrenal | 36,767 | 38,055 | 1,566 | 1,481 (0.946) | 72 | 13 | 1,185 | 1,258 | 1.062 | C2H2-zf 976; KRAB 965; Zn_Beta_Ribbon 490; RING 218; P-loop_NTPase 194 |
| mouse cortex | 45,847 | 46,799 | 1,581 | 1,552 (0.982) | 19 | 10 | 1,824 | 1,823 | 0.999 | C2H2-zf 1,119; KRAB 679; P-loop_NTPase 320; Zn_Beta_Ribbon 198 |
| mouse heart | 36,987 | 38,535 | 1,844 | 1,806 (0.979) | 23 | 15 | 1,902 | 1,923 | 1.011 | C2H2-zf 1,451; KRAB 1,136; Zn_Beta_Ribbon 470; P-loop_NTPase 176 |
| level A (own line, not in U2) | 75,225 | 76,172 | 1,020 | 251 (0.246) | 583 | 186 | 12,083 | 12,795 | 1.059 | P-loop_NTPase 108; EF_hand 76; SCYGR 17; bHLH 13 |

A pair is counted under every domain it shares, so the named counts of a sample can add to more than its
superfamily pairs. Counting by Pfam family without clans gives the same superfamily counts (hg 516 for 518).
Genes with an annotated protein: human 20,417 (19,493 with a domain), gorilla 22,272, mouse 22,370.

Predictions: U3 held (truth 0.999-1.000, random 0.015-0.022; I said under 0.02, so slightly high on mouse). U1
held inside the predicted range. U2 failed as predicted on mouse testis but far from narrowly (2.18 x, not 1.15 x),
and also on human HSA, which I did not predict.

In plain words. Most of what the truth calls unrelated is superfamily pairs: on every sample the strict count is a
small part of the unrelated count (mouse testis 349 of 8,401 with open frames). My reading by eye of mouse testis
was right: nine in ten of the new unrelated pairs there are superfamily pairs, zinc-finger genes first. The recount
still does not rescue the bar, for a reason the registered ratio makes plain: once the superfamily pairs are set
aside the base is small (349), so the 420 new pairs with no shared domain or no judgeable protein (126 + 294) more
than double it. The same 420 pairs are 0.034 of the candidate's 12,363 unrelated pairs. On human and gorilla
testis (HSA, GGO) only a third of the new unrelated pairs are superfamily pairs, so there the new pairs are not
explained by missing truth.

The possible superfamilies, by new pairs: mouse = C2H2 zinc finger, KRAB, zinc beta-ribbon, RING, P-loop NTPase;
human = protein kinase, P-loop NTPase, G-protein-coupled receptor class A, PA-clan peptidase, EF hand; gorilla =
G-protein-coupled receptor class A, concanavalin-like, CCDC144C, P-loop NTPase, PA-clan peptidase. P-loop NTPase
and protein kinase are deep clans; sharing them is weak evidence of a family (see Limits).

Not checked: the 294 (mouse testis) and 545-762 (human a1, HSA) not judgeable pairs, i.e. pairs with a gene that
has no annotated protein under the dump's name or no domain; what the 126 and 720 pairs with no shared domain are.

Recommendation, as fixed: row 2321 stays closed; annotated frames with today's link rule stay an opt-in setting.
Files: workspace `r2326_superfamily_pairs` (`*.table.tsv`, `verdict.txt`, `*.tblout`, `resume.sbatch`).
