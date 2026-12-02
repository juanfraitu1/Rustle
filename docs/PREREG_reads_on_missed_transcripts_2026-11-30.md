# PREREG r2007: do reads carry the missed chains when the genome alignment is set aside? (2026-11-30)

## Current state
Registered before any run. User, after rows 2005 / 2006: could a variation graph form something that explains the missed
chains without an explanation. What a family graph (copies merged where they are alike) or a spliced graph with transcript
paths adds over the genome alignment is one thing: a read may support a chain although its genome alignment is at another
copy, or has other introns. That is measured directly, without building a graph (rows 1943-1945 stay closed).

## Measure
Sequences of the annotated transcripts of ALL missed chains of row 2005 (`gffread -w`); every read (primary records) aligned
to them, `minimap2 -x map-hifi -c -N 100 -p 0.8`. A read CARRIES a chain when one alignment has identity >= 0.98, covers
every exon junction of the transcript by >= 8 bases on both sides, and has no insertion or deletion >= 3 bases within 8 bases
of a junction. Each carrying read is then looked up in the genome BAM: primary overlapping the chain's span = SAME LOCUS,
else OTHER LOCUS. Samples: WTC11 r2, KB3781. Script `bench/o2_truth/reads_on_transcripts.py`, workspace
`r2007_reads_on_missed_transcripts`.

## Control
Class `exact` of row 2005 (a primary read has the chain): >= 0.90 of its chains must have a carrying read, else the detector
is void.

## Claim
- V1 (a graph is worth another look): of the chains of classes `recombine`, `intron_second`, `part`, `none`, >= 5% have
  >= 2 carrying reads, on both samples.
- Prediction: V1 FAILS (under 2%); what is found is mostly SAME LOCUS on WTC11 and has a larger OTHER LOCUS share on KB3781.
