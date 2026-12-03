# PREREG row 2073: transcript models on the placed sequences

2026-12-02. Workspace `r2073_placed_models`. Script `bench/o2_families/placed_models.py`. Written before any run.

## Question (user: model the copies the reference lacks as their own extra sequences; step 1 of five)

Row 2020: with a placed sequence (the genome around a cluster's linked sites with them written in) 0.89 of a removed copy's
reads have their primary on it. Never run: the assembler on those reads. Does it give the copy's transcripts?

## Test

HG002 on its paternal assembly, removal parts of row 2020 (one expressed copy per family set to N). Reads re-aligned to
reference + contigs (arm C, cached); the records on the placed contigs are assembled with `rustle_pipeline.sh assemble` at
today's defaults (snapshot of the code of 2026-12-02 in the workspace).

Truth for a removed copy = the transcripts the pipeline assembled at it on the full genome (run of row 2013); main
transcript = most reads. A truth transcript is REPRODUCED by a model on a contig of its copy with the same number of exons,
covering >= 95% of it and covered >= 95% by it (spliced sequences, minimap2 asm20). Baseline = the best transcript of the
absorbing locus under the same test: what the copy's reads were counted into without the placed sequence.

Part 0 = development. Part 1 = judged.

## Claims (part 1; removed copies with a contig of their own)

- **S1**: >= 80% of them get at least one model on a contig of theirs. Prediction: holds.
- **S2**: the main transcript is reproduced for >= 60% of the judged copies. Prediction: holds.
- **S3**: of the reproduced main transcripts, >= 80% are closer in sequence to the removed copy than the absorbing locus's
  best transcript is (fewer differences per kb; no passing absorber transcript counts as closer). Prediction: holds.

Reported without a claim: all truth transcripts reproduced; median differences per kb, model and absorber.

Step 1 is worth keeping (models written beside the placed sequences) if S1-S3 hold.

## Amendment after the first development run (part 0, job 4536997), before part 1 was run

Development: 29 of 31 removed copies with a contig got a model, but the main transcript was reproduced for 7 of 29. Cause,
seen in the alignments: the contig of row 2020 is cut at the cluster's linked sites +- 5 kb, and a gene whose sites lie in
a few exons loses the rest (a transcript of 11 exons over 40 kb had a 2-exon piece as its model). Fix before part 1: the
contig spans the linked sites AND the cluster reads' alignments (5th percentile of the starts to 95th of the ends, + 500
bases); `place_reassign.window`. This changes the placed sequence of row 2020, so its measures are repeated here with the
new contig: on part 0 as development, on part 1 as a repeat on data row 2020 already used (said with the numbers).
Claims S1-S3 unchanged.

## Limits

The truth is the pipeline's own assembly at the copy, not an annotation; a contig carries the absorbing locus's introns and
flanks and only the differences the reads show, so a model can match in structure and still differ in sequence; removed
copies only; one individual; `same number of exons` does not check intron positions (the two sequences have different
coordinates).

## Current state

Run. Outputs `r2073_placed_models/h{0,1}/{W.fa,W.tsv,W.new.bam,W.score.txt,w.gtf,wpm.copies.tsv}`.

## Outcome (judged: part 1, contig over the reads' span)

| claim | result | verdict |
|---|---|---|
| S1 removed copies with a contig that get a model | 36 of 37 | HOLDS |
| S2 main transcript reproduced | 4 of 33 (0.12; bar 0.60) | FAILS, my prediction wrong |
| S3 reproduced main transcripts closer than the absorbing locus's best | 3 of 4 | FAILS; four transcripts, not readable |

Any truth transcript of the copy reproduced: 12 of 33 copies; 58 of 189 truth transcripts. Median differences per kb of the
four: model 4.4, absorber 7.1. Development (part 0): main 7 of 29, any 9 of 29, 51 of 207.

Why, from the development part copy by copy (not counted on part 1):
- the absorbing locus shares only a part of the removed copy's transcript: 50-85% of each read is clipped on the contig
  (about 5 of 29 copies); a contig cut from that locus cannot hold the rest;
- the reads align in full but the best model covers 0.2-0.7 of the main transcript (about 8): a removed copy's reads scatter
  over several absorbing loci, a cluster holds part of its isoforms;
- a model covers >= 0.95 of the main transcript with another exon count (about 5).
Side check on part 0, not a claim: ONE read of the cluster taken as the model (row 2018's contig) reproduces a truth transcript
of its copy for 13 of 29.

Row 2020's measures with the wider contig, part 1 (data row 2020 already used): reads of the removed copies on a contig of
their copy 0.891 (unchanged), removed-copy clusters holding half their reads 41 of 48 (was 40), other reads of the absorbing
locus 1.5%, null clusters' reads on their contig 0.758 (was 0.612), AUC 0.907 (was 0.897). Part 0: 0.871, 0.802, 0.920.

Reading: the placed sequence built from the nearest known copy makes reads assignable; it does not give the transcripts of
the missing copy. For models, the sequence has to come from the reads (a consensus transcript); not built.
