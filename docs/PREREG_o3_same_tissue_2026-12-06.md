# Pre-registration, row 2194: a missing copy called by linked sites and confirmed in a second individual of the same tissue (2026-12-06)

User goal of 2026-12-06. Written before any read of the second individual was downloaded and before the reference
individual was run for this row. Follows rows 2004 (copies removed by hand), 2010 (rule L: linked sites), 2183 / 2186 (rule
X: a second individual; holds on one gorilla pair of DIFFERENT tissues, 35 judged groups).

## Samples (same species, same tissue: lymphoblastoid cell lines)
- Reference individual: HG002 (GM24385), PacBio Kinnex, on its OWN paternal assembly (`stage/hg002.pat.bam`,
  `home_moved/data/hg002/hg002.pat.fa`, contigs 1..22 and Y). Never used on the missing-copy line (rows 1982-2186 are gorilla
  or planted).
- Second individual: GM12878, ENCODE PacBio Sequel II, ENCFF417VHJ + ENCFF450VAU + ENCFF694DIE (6.35 M reads), pooled, mapped
  to the same assembly with the mapping line of row 2004.

## Recipe (nothing fitted here)
1. HG002: `rustle_pipeline.sh all --no-flag` at today's defaults -> `g.fam.copies.tsv`, `g.multicopy.gtf`.
2. Row 2004's part B for parts 0 and 1 of 3 (`hide_real.py --seed 2004`): one expressed copy per family set to N, its reads
   mapped again, `locus_sequences.py --count conflicts --dump`.
3. Rule L as frozen in row 2010: `linked_divergence.py --merged --rule 1,20,0`.
4. GM12878 onto each reduced reference by row 2186's recipe; rule X as frozen in row 2186: `second_individual.py --bar 0.5,5,0`.
A group is DETECTED when rule L calls it and rule X confirms it. Positive group = took reads of a removed copy; null group =
every other group. Parts pooled.

## Claims
Among called groups where GM12878 has >= 10 reads at the locus (row 2186's Y bars, now on one tissue):
- S1: positive called groups confirmed >= 0.60.
- S2: null called groups confirmed <= 0.40.
- S3: S1's share minus S2's share >= 0.25.
Over all groups (the detector as a whole):
- S4 recall: positive groups detected >= 0.25.
- S5 false calls: null groups detected <= 0.02.
- S6: of detected groups, positive >= 0.50.

## Predicted
S1 holds, S2 holds narrowly, S3 holds; S4 fails (rule L's recall of about 0.4-0.5 times a confirmation of about 0.6-0.7,
with groups GM12878 cannot judge counted as not detected); S5 holds; S6 fails (the nulls are fifteen times more numerous).

## Reading (fixed)
S1-S3 and S5 hold: the confirmation carries over to a same-tissue pair; the rule is built as an opt-in step (calls of one
sample + a second sample's dump -> confirmed calls), default the user's. S3 fails: the tissue difference was not the
limit; detection of missing copies from RNA reads is closed as "detects, not specific". S4 / S6 are reported as the
detector's reach and are not conditions for the opt-in (it sorts calls, it does not find copies).
Limits: copies removed by hand; one human pair; cell lines (immunoglobulin loci are hypervariable in B cells: groups on
the `--max-patterns` skip list are reported, not judged); HG002's maternal haplotype is not in the reference, so null
calls include its alleles by design.
Cost: one reference run (about 2-5 h on one node), one detection job (two parts, up to 12 h), 3 GB download.
