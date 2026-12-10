# PREREG row 2252: `supported` on real reads, judged by the origin of its own carrying reads (2026-12-09)

User goal 2026-12-09: find a use of the `--eqx` CIGAR that serves the objectives. Survey first (register): every use of
= / X positions for PLACING a read or SORTING a site is closed (rows 1929, 2046, 2074, 2095, 2179-2192, 2216-2218); the
uses in place are the per-copy label (row 2206), linked sites (stage `placed`), haplotypes (row 2213), the sequence count
(row 1926). The one un-attained claim of O2 is that label on real reads: `supported` is UNTESTED because the row-1785
truth table holds almost none of the reads the label rests on (row 2219, amendments 2 / 3). The step proposed there and
not run is itself an = / X use: the carrying reads' own base-level alignments to the individual's two assemblies.

## Test (written before any number)
KB3781 (gorilla, on its T2T reference) and HG002 (on CHM13). Reads = every read of `PSV_DUMP` of row 2219
(`r2219_o2_o3_attainment/{kb,hg}.carry.tsv`: 17,154 and 55,575 reads, 223 and 966 `supported` loci), all their records
taken from the sample BAM, through `neutral_truth.py score` with `NT_REPAIR=1` and no cap, no `select`. Labels are those
of row 2219, not recomputed. A carrying read is decidable when the truth gives it one origin placement.
- **R (reads):** of decidable (supported locus, carrying read) pairs, the origin lies on that locus. Bar >= 0.90 on both.
- **L (loci):** of `supported` loci with >= 2 decidable carrying reads, those with >= 2 carrying reads originating there
  (the label's own meaning). Bar >= 0.90 on both.
- **C (contradicted):** loci where >= half of the decidable carrying reads originate elsewhere. Reported; bar <= 0.05.
- Reach, reported: share of supported loci with >= 2 decidable carrying reads. Under 0.5 on a sample = that sample is
  NOT JUDGED (the truth is still blind), whatever R and L are.
Outcome: R and L hold on both = `supported` holds on real reads (O2's label claim can be stated with these figures);
any bar fails = stated as failed with the figure; a default is the user's call either way.
Prediction: R about 0.90 (the 383 reads decided post hoc in row 2219 gave 0.90 on HG002), L holds on HG002 and is near
the bar on KB3781; reach above 0.5 on both. Limits known beforehand: the truth reads the reference copies' places on the
individual's assemblies, so a copy the individual lacks or has rearranged is "outside", not judged; one human, one gorilla.
Cost: two jobs, under 2 node-hours each expected (row 1785: 35-43 thousand reads in under 1.5 h).

Workspace `r2252_supported_origin` (`run.sbatch`, `judge.py`).

## RESULT (2026-12-09, jobs 4583875 kb 316 s, 4583876 hg 898 s): NOT JUDGED on both samples, as registered
| | KB3781 | HG002 |
|---|---|---|
| carrying reads by truth status: decidable / tie / no near-perfect hit / outside / competitor unlocatable | 489 / 12,579 / 3,558 / 538 / 164 | 4,182 / 27,291 / 16,794 / 2,610 / 5,144 |
| reach: supported loci with >= 2 decidable carrying reads (bar 0.5) | 32 of 223 = 0.143 | 236 of 966 = 0.244 |
| R, decidable pairs originating at the locus (bar 0.90) | 451 of 477 = 0.945 | 3,717 of 4,147 = 0.896 |
| L, judged loci with >= 2 reads originating there (bar 0.90) | 29 of 32 = 0.906 | 202 of 236 = 0.856 |
| C, judged loci contradicted (bar 0.05) | 5 of 32 = 0.156 | 43 of 236 = 0.182 |

- Reach is under half on both: **the samples are not judged; `supported` on real reads stays UNTESTED.** My prediction
  "reach above 0.5 on both" was WRONG. R and L came out where predicted (0.945 / 0.896; 0.906 / 0.856) but on a seventh
  and a quarter of the loci, and C is above its bar where it could be measured: these are not to be quoted as the label's
  accuracy.
- Why the truth is blind this time: not selection (row 2219 amendment 3) but TIES ON THE INDIVIDUAL'S OWN ASSEMBLIES.
  0.73 (KB3781) and 0.49 (HG002) of the carrying reads have two or more reference placements at their best haplotype hit;
  another 0.21 / 0.30 have no near-perfect hit.
- Post hoc (`posthoc_tie.py`, not registered): for tied carrying pairs the labelled locus is among the tied origins in
  11,331 of 12,520 (0.905, KB3781) and 27,004 of 27,172 (0.994, HG002); 0.87 / 0.72 of them are two-way ties. Reading: a
  read that "carries" one reference copy (fewest mismatches there alone) is, in most cases, a read the individual's own
  two assemblies do not put at one reference place. The label and this truth then answer different questions: the label
  reads the reference copies' bases, the truth asks for one place of origin. A "consistent with" share (label locus among
  the origins) would be 0.91-0.99, but it was not registered and a tie cannot contradict, so it is not a pass either.
- What is and is not found: the `=` / `X` alignment of the label's own reads to the individual's assemblies is the right
  instrument and costs minutes, but with the slack-0 origin rule of row 1785 it decides too few reads. Open, the user's
  call: a registered rerun in which a tied origin is resolved by the read's mismatches at the positions that distinguish
  the tied haplotype places (the label's own rule applied on the individual's assemblies instead of the reference).
