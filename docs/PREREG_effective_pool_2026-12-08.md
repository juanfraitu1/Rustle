# PREREG row 2211: the largest pool of secondaries that still helps (2026-12-08)

User goal of 2026-12-08, after row 2204 made `ms` + every exact tie the seeding default: (1) is it beneficial to keep the
exactly tied alignments for seeding and for counting; (2) is it beneficial to treat alignments within 3 `ms` of the best
as part of the tied set; (3) alignments further behind could contribute too, but the BAM holds secondaries down to 0.1 x
the best chain score (`minimap2 -N 50 -p 0.1`), many of them harmful (processed pseudogenes, junctions no other read
supports): what is the largest pool of secondaries for which the result still holds?
"3 units" is read as 3 units of `ms` (about one mismatch). Workspace `r2211_effective_pool`. Record to update:
`docs/MULTIMAPPER_SELECTION.md`. Stands on rows 2204 (arms T, M, U, W, X, V), 2043, 2002.

## Part A: seeding arms (stage `assemble`, snapshot of row 2204, same data and scorers)

Reference W = today's default, `ownties:ms:0.99:1:0` (gates at ms >= 0.99 x best + every exact tie). Arms:
- P    primaries only (`--seed-pool primary`)
- M    gates only, no ungated ties (row 2204, reused)
- X    exact ties only, no gate (row 2204, reused)
- W3   W + every secondary within 3 ms, ungated (`ownties:ms:0.99:1:0:3`)
- W10  W + every secondary within 10 ms, ungated (anchor; arm V of row 2204 on ms)
- G95, G90, G50, G10   W with the gate's ratio at 0.95, 0.90, 0.50, 0.10 (0.10 = every secondary the BAM holds, gated by
  a placed primary and its introns)
Data: planted seeds 1951-1953 E / S; OR6737, KB3781, WTC11 r1 on RefSeq chains (all seen).
"Not worse than W" for an arm = all of: exact chains on each real sample >= W's - 2; real precision not lower by > 0.001
on any sample; planted isoform precision (mean of six) not lower by > 0.01; planted copies found not lower; false copies
summed over the three S sets not higher by > 2.
- Q1 (ties help seeding): W against P gains >= 20 exact chains on each real sample and finds >= as many planted copies,
  with real precision not lower by > 0.001. Also read: W against M (known: +3 / 0 / 0 chains, planted -0.012).
- Q2: W3 is not worse than W AND gains >= 3 exact chains on at least one real sample. Prediction: FAILS on planted precision.
- Q3: the max effective gate = the smallest ratio whose arm is not worse than W. Prediction: 0.95 or 0.90 hold with a gain
  of a few chains; 0.50 and 0.10 fail on real precision.
New artefact measure for every arm (the user's concern), on the real samples: transcripts at a place where NO primary read
overlaps on the same strand ("secondary-only places"), and multi-exon chains absent from RefSeq whose every read support is
secondary cannot be counted from the GTF, so the measure is the count of secondary-only transcripts and how many of them
are exact RefSeq chains.

## Part B: truth by gap (HG002 on CHM13, KB3781 on its own assembly; `bench/o2_truth/pool_truth.py`)

Per judged read, every secondary place by its `ms` gap to the primary: share at a place the molecule can come from
(origin loci of row 1785). Counting: the read spread equally over P and the secondaries within G, against "equally over
its origin loci" (total variation, mean over reads).
- B1: at gap 0 the share at a true place is >= 0.90 on both samples.
- B2: at gap 1-3 it is >= 0.50 on both. Prediction: holds on KB3781, uncertain on HG002.
- B3: at gap 11-20 it is < 0.50 and above 50 it is < 0.05 on both: the far secondaries are not places of the molecule.
- B4 (counting, ties): among reads with an exact tie, "P + within 0" has a lower error than "primary only" on both.
- B5 (counting, within 3): over all reads, "P + within 3" is not above "P + within 0" by more than 0.002.
- The max effective pool for counting = the G with the lowest error over all reads (reported, no bar).
Limits known before the run: both truth samples and all part A data are seen; the truth judges a place per read, not a
transcript; `-p 0.1` is on the chain score, the ladder here is on `ms`; one site of a secondary place per locus (its best).
