# PREREG: correcting read errors inside a tied group with a family pileup or correlation clustering, no haplotypes in the method (register 2040, 2026-12-01)

## Current state
Registered before any result (43df32cf). Development on KB3781 done (job 4528680); setting FROZEN below before any HG002 score (cfce1a13). HG002 scored (jobs 4528681, 4528686): J1 holds, J2 holds, J3 FAILS as written. Script `bench/o2_truth/family_correction.py`, workspace `r2040_family_correction`.

## Question (user, after row 2039)
"Try again without the haplotypes; preregister a way to correct errors, maybe pileup, maybe correlation clustering."
On real data the sequence test keeps non-reference sequences that the animal's DNA does not confirm (KB3781: 47 of 107
nowhere; HG002: 98 of 689). Can the reads and the REFERENCE alone tell which read differences are errors and correct
them, so that the kept sequences are the real ones more often?

What is already known and is not repeated here:
- The tool already corrects: a difference seen in one read only is dropped (step 1 of `recurrence_test.py`), and a read
  takes the alleles of the sequence it is folded into. That is arm A0 below.
- Correlation clustering as the candidate step equals the folding and lowers purity (row 1932); IsoCon-style neighbour
  correction gained nothing on gorilla (row 1381). Reads that cover no separating site cannot be placed by any clustering.
- Base qualities did not beat the read's own error counts (row 1933).
- New since then (row 2039): on KB3781 a read difference at a column where some FAMILY MEMBER carries the same base was in
  the DNA for 0.72 of sites; outside every such column, 0.17. Row 2039 took the members from the haplotypes. Here they
  come from the reference genome only.

## Method (haplotypes are NOT used by any arm; they only judge)
- Reads, groups and the locus they are read at: the sequence test's own collection at today's defaults (its cache:
  KB3781 `r1928_real_haplotypes/kb/g.o2.sequences.cache`, HG002 the run of `r1931_hg002_sequences/hg`).
- Reference family columns: every exon of the locus read at is aligned to the REFERENCE genome (GGO.fa for KB3781,
  CHM13 for HG002) as in row 2039 (`minimap2 -c --cs -x asm20 -s 40 -m 20 -N 2000 -p 0.01`). The hit at the locus itself is
  dropped. A substitution is PSV-SUPPORTED when another hit has its alternative base in that column. Indels are never
  PSV-supported in this row.
- Arms. Each one gives, for every read, the differences it keeps. All others are set back to the reference base, and the
  sequence test (`decide`, unchanged) then runs on the corrected reads.
  - A0 (today): differences seen in >= 2 reads are kept.
  - P (family pileup): a PSV-supported substitution is kept when >= 2 reads carry it. Any other difference is kept when
    >= k reads carry it AND it is >= f of the reads covering it.
  - C (correlation clustering): `correlation_clusters` of row 1932 on A0's sites. Inside each cluster of >= 2 reads, a
    difference is kept for the cluster's reads when at least half of the cluster's reads covering it carry it. Reads in
    one-read clusters keep nothing.
  - PC: C run on P's sites.
- Development = KB3781 only. Grid for P and PC: k in {3, 5, 10}, f in {0.05, 0.10, 0.20}. The chosen setting is the one
  with the highest S (below) whose confirmed count is >= 0.90 of A0's. The setting and the chosen arm (P or PC) are
  written into this file before HG002 is scored. C has no free setting.
- Judged = HG002 (a different species from development; used before by rows 1931 and 2031-2033, never for this rule).

## Truth (judge only; the rule of rows 1929 and 1931: the read's best hit on each haplotype)
- A read-site is IN THE DNA when the read's base there matches its best maternal or paternal hit. It is NOT IN THE DNA
  when it matches neither.
- S = the share of kept non-reference sequences whose variants are in the DNA (>= 0.8 of their read-sites).
  N = the number of such confirmed sequences.
- E = the share of not-in-DNA read-sites an arm sets back. R = the share of in-DNA read-sites it sets back (real
  variation erased).

## Claims (HG002, chosen arm against A0, same script)
- J1: S >= A0's S + 0.10.
- J2: N >= 0.90 x A0's N.
- J3: R <= 0.05.
The correction counts as working only if all three hold. C is reported beside the chosen arm and counts as better only
with S at least 0.03 above it.
Not judged: E per arm. The not-in-DNA sites mix sequencing errors with row 1930's unexplained recurrent patterns, whose
origin is open: setting such a site back is NOT shown to be a correct correction.

## Why no planted test
Planted errors (`plant.py`) are independent per base. They never recur across reads, so A0 already removes nearly all
of them; a planted test would favour every arm (memory rule: favourable test seeds). The real errors that matter here are
the recurrent ones.

## Predictions (mine)
- J3 holds.
- J2 is the risk. Some real sample variants (a private SNP in one copy) sit at no PSV column. P sets them back unless
  they reach k reads, and I expect N to fall by 5-15%.
- J1 fails or barely holds (+0.05 to +0.10): about half of the unexplained sites ARE at PSV columns (row 2039: 0.48), so
  the family prior cannot remove them.
- C equals A0 within 0.02 (as in row 1932).

## Development (KB3781, job 4528680, `r2040_family_correction/kb/score.txt`); written before HG002 is scored
A0 reproduces rows 1929 / 1930: 107 kept non-reference sequences, 50 confirmed (S 0.467).

| arm | sequences | confirmed | S | E | R |
|---|---|---|---|---|---|
| A0 | 107 | 50 | 0.467 | 0.557 | 0.333 |
| C | 83 | 49 | 0.590 | 0.685 | 0.440 |
| P best (k 10, f 0.10) | 88 | 51 | 0.580 | 0.831 | 0.398 |
| **PC k 10, f 0.10 (CHOSEN)** | 77 | 53 | **0.688** | 0.874 | 0.482 |
| PC k 5, f 0.10 | 75 | 51 | 0.680 | 0.822 | 0.458 |
| PC k 3, f 0.10 | 77 | 52 | 0.675 | 0.781 | 0.448 |

Full grid in the score file; every P / PC setting keeps >= 0.98 x A0's confirmed sequences.
- **FROZEN for HG002: arm PC, k = 10, f = 0.10** (highest S with N >= 0.90 x A0, the registered selection rule).
- **J3 as registered cannot be met, found in development:** A0 itself sets back 0.333 of in-DNA read-sites. These are
  differences carried by one read of an isoform, which today's rule already drops. My bar (<= 0.05) wrongly assumed today
  sets back almost nothing real. J3 is NOT changed: it is scored as written and will fail. The rise in R over A0 is
  reported beside it (KB3781: +0.149 for the chosen arm). On KB3781 the gain comes from dropping unconfirmed sequences
  (107 -> 77) while confirmed ones rise 50 -> 53, at the cost of setting back more in-DNA read-sites.
- My prediction for C (= A0 within 0.02) was wrong in development: +0.123.

## Result (HG002, jobs 4528681 / 4528686, `r2040_family_correction/hg/score.txt`)
A0 agrees with row 1931 (S 0.663 here; 459 of 689 = 0.666 there). 630 loci read; 611 have reference family columns.

| arm | sequences | confirmed | S | E | R |
|---|---|---|---|---|---|
| A0 | 643 | 426 | 0.663 | 0.728 | 0.407 |
| **PC k 10, f 0.10 (frozen)** | 530 | 420 | **0.792** | 0.903 | 0.556 |
| C | 576 | 398 | 0.691 | 0.796 | 0.507 |

- **J1 HOLDS:** S +0.130 (bar +0.10).
- **J2 HOLDS:** confirmed 420 of A0's 426 (0.986; bar 0.90).
- **J3 FAILS** as written (R 0.556; bar 0.05; A0 itself 0.407). Rise over A0 +0.149, the same as on KB3781.
- By the registered rule (all three) the correction does NOT count as working. What the data show: the kept sequences
  are confirmed in the DNA more often (0.66 -> 0.79; 113 fewer sequences, 6 fewer confirmed), and in exchange a further
  15% of the in-DNA read differences are set back to the reference. Those erased real differences barely move the
  confirmed sequences, so they lie mostly in reads that make no kept sequence of >= 3 reads. NOT checked: which ones
  (low-expression copies? one-read isoforms?).
- C alone: +0.028 with 0.934 of the confirmed (development +0.123 did not transfer). My prediction "C equals A0" was
  wrong on KB3781 and nearly right on HG002. The gain is the family pileup combined with the clustering: neither alone
  reaches it (P alone was not scored on HG002).
- Predictions: J2 risk did not happen (0.986); J1 "fails or barely" was wrong (+0.130); J3 failed, but for the reason
  found in development (the bar was unattainable), not the one I predicted.
- Status: candidate, opt-in only if the user wants it wired; a default is the user's call. Before wiring: say what R
  means for the reads (`tied_sequences` is a count of sequences, and corrected reads are not written anywhere yet).
