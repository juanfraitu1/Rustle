# PREREG row 2081: the other haplotype of the same individual as the close assembly, human and gorilla (2026-12-03)

Registered before any result. `bench/o2_truth/own_genome_sim.py select / otherhap` (self-test passes).
Workspace `~/ws/r2081_other_haplotype`.

## Why this design (user: option 1)
Row 2079's result (CHM13 places 99.4% of HG002's family reads where the own genome does) rests on one individual and one
species. Every ape sample with haplotype assemblies here is the individual its species' reference was built from, so "a
second individual on a close assembly" cannot be run. The two haplotypes of one individual are two genomes of the
species: for a read that comes from one of them, the other is a close assembly.

## Method (rules of rows 2078 / 2079, unchanged)
- Copies on each haplotype: the human family cDNAs of row 2078 aligned to it (cover >= 0.90, identity >= 0.90, half of
  the introns kept; >= 50 shared exon bases = one copy). On the gorilla the same human cDNAs are used.
- Reads: HG002 = the reads and haplotype alignments of row 2077. Gorilla KB3781 = the reads (>= 1,000 bases) whose
  primary on the gorilla reference shares >= 50 exon bases with a family copy, mapped to its maternal and paternal
  assemblies with row 2077's parameters.
- Origin of a read = the haplotype copy with fewer differences (NM + unaligned bases; equal = the first haplotype).
- Right = the read's primary on the OTHER haplotype is at the origin copy's place there (flank counterparts: copy level,
  array level, ABSENT, UNDEFINED left out). Reads on a chromosome the other haplotype lacks are counted apart (HG002:
  by chromosome name; the gorilla contigs carry accession names, so there such copies fall under UNDEFINED).

## Gates
- Per sample: >= 0.80 of the reads on a family copy are scored. Gorilla also: >= 1,000 copies found on each haplotype.

## Bars
- P1 (HG002): right on the other haplotype >= 0.98.
- P2 (HG002, calibration of the design): within 0.01 of row 2079's figure for CHM13 (0.994).
- Q1 (gorilla KB3781): right on the other haplotype >= 0.98.
- Reported: by difference lead between the haplotypes (0, 1-2, >= 3, one haplotype only), wrong v absent, the lowest
  families.

## Prediction
P1 holds (about 0.99), P2 holds. Q1 holds (0.985-0.995). The reads with a lead >= 3 are lower than the rest.

## Reading
Q1 holds -> in a second species, a genome of the same species at haplotype distance places the family reads as the own
genome does; with row 2079 this supports "a close assembly of the same species is enough for placement by place", still
without another individual of an ape. Q1 fails -> the human result does not carry over; the lowest families are listed.
Limits: haplotype distance, not another individual; human gene models on the gorilla; array level inside arrays; copies
without a defined counterpart left out.

## Current state (2026-12-03, job 4537538, 11 min)
Gates hold: HG002 scored 0.957; KB3781 scored 0.938, copies 1,480 (maternal) and 1,399 (paternal); 170,750 gorilla reads.

| | scored reads | right | wrong copy | absent | off a family copy | right on the other haplotype |
|---|---|---|---|---|---|---|
| HG002 | 113,249 | 110,130 | 1,522 | 1,337 | 260 | 0.9725 |
| KB3781 | 160,064 | 144,008 | 9,035 | 72 | 6,949 | 0.8997 |
- P1 FAILS (0.9725, bar 0.98). P2 FAILS (0.021 under CHM13's 0.994). Q1 FAILS (0.8997). All three predictions wrong.
- P2 is not like-for-like: row 2079 left 7.3% of reads out as ambiguous, this row scores every read (equal fit: origin =
  the first haplotype). By lead, HG002: 0 -> 0.947, 1-2 -> 0.984, >= 3 -> 0.992. KB3781: 0 -> 0.999, 1-2 -> 1.000,
  >= 3 -> 0.882.
Reading (registered): Q1 fails -> the human result does not carry over as an overall rate; the lowest families are listed.

Reported (after the bars):
| sample | family | reads | right | what goes wrong |
|---|---|---|---|---|
| KB3781 | HLA-A / B / C / G | 34,652 | 0.750 | 8,608 on a wrong copy |
| KB3781 | RHCE / RHD | 5,882 | 0.020 | 5,765 with the other haplotype's primary on no family copy |
| KB3781 | ASAH2 / ASAH2B | 1,352 | 0.304 | 941 the same |
| HG002 | SMN1 / SMN2 | 1,459 | 0.241 | 1,107 the same |
| HG002 | EIF3C / EIF3CL | 2,229 | 0.498 | 1,118 at a copy called absent on the other haplotype |
| HG002 | GTF2H2 / GTF2H2C | 1,368 | 0.817 | 221 off a family copy |
Without its three lowest families: KB3781 0.9941 of 118,178, HG002 0.9940 of 108,193. Families with >= 50 reads at
>= 0.98: KB3781 119 of 128, HG002 117 of 130.
NOT verified: HLA class I is the most polymorphic gene family, so a real difference between the two haplotypes is
expected there, but its copy models here span 85-98 kb (chained hits) and may be wrong; RHCE / RHD, ASAH2 and SMN look
like a copy model missing on one haplotype (the read's primary there is on no copy), which is the construction, not the
read. So the overall rates fail, and how much of the failure is biology is open.
Files: `~/ws/r2081_other_haplotype/hg.txt`, `kb.txt`.
