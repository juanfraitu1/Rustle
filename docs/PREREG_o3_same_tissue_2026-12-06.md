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

## Result (2026-12-07; jobs 4556277 and 4556864)
Pooled over parts 0 and 1 (124 copies removed, 192 positive groups, 19,055 null groups):

| claim | bar | part 0 | part 1 | pooled | verdict | predicted |
|---|---|---|---|---|---|---|
| S1 positive called groups confirmed | >= 0.60 | 14 of 30 | 11 of 29 | 25 of 59 = 0.424 | FAILS | holds (wrong) |
| S2 null called groups confirmed | <= 0.40 | 35 of 106 | 35 of 104 | 70 of 210 = 0.333 | holds | holds |
| S3 S1 - S2 | >= 0.25 | 0.137 | 0.043 | 0.090 | FAILS | holds (wrong) |
| S4 positive groups detected | >= 0.25 | 15 of 95 | 13 of 97 | 28 of 192 = 0.146 | FAILS | fails |
| S5 null groups detected | <= 0.02 | 39 of 9,662 | 38 of 9,393 | 77 of 19,055 = 0.004 | holds | holds |
| S6 detected groups that are positive | >= 0.50 | 15 of 54 | 13 of 51 | 28 of 105 = 0.267 | FAILS | fails |

Rule L alone: positive groups called 90 of 192 (0.469), null groups called 439 of 19,055 (0.023); of its 529 calls 0.17 are
removed copies.

Reading, as fixed: S3 fails, so the tissue difference was not what limited row 2186. A second individual of the same
tissue confirms a false call a third of the time and a real removed copy under half of the time; the confirmation does
not sort the calls. Detection of missing copies from RNA reads is CLOSED as "detects, not specific"; no opt-in step is
built. Row 2186's gorilla result (15 of 19 against 5 of 16) did not carry over to this human pair.

Deviations and limits of the run:
- `missing_real.py regions` wrote one BED line with start -1 (a copy at the start of a contig); samtools refused the file,
  and the first pass of part 1 ran without the family-region reads (259 null groups instead of 9,393). Fixed by clamping
  the start at 0 (a change to a script frozen at registration); part 1 was run again from that step (job 4556864), part 0
  reached the step after the fix. The invalid outputs are kept in `broken1/` and are not used.
- Not done: the groups on the `--max-patterns` skip list were not listed separately; why the positive confirmation is
  lower than on the gorilla pair was not examined (GM12878 is a B-cell line at 6.1 M reads, HG002 is not the same cell
  type; "same tissue" here means lymphoblastoid cell lines as registered).
- Cost: reference run 6,884 s; each part 7 to 14 h, because the family regions take in about 19 M reads (a 115-119 GB
  alignment file per part).
