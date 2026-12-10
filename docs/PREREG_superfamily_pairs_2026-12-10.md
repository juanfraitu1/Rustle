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
