# Hand check of row 2063 (one-to-one matching, ambiguity margin) — 2026-12-02, POST HOC

User: "lets hand check the ambiguity and document this carefully". Everything here was done AFTER row 2063's result was
seen; it does not change the registered reading, it says how far that reading can be trusted. HG002 only. Uncommitted.

Files (workspace `r2063_extra_expression_1to1`):
- `gaps.tsv`: per extra locus, the smallest gap w(L, H) - w(L, X) over matched pairs (from `extra_expression_1to1.py gaps`).
- `fh_mingap.tsv`: the smallest gap per family-haplotype (the value the ambiguity rule tests).
- `perlocus.py`, `perlocus.tsv`: reads per haplotype locus with its role (matched CHM13 locus or EXTRA), for 9 families
  (F343, F242, F66, F110, F0, F84, F90, F234, F37).

## 1. The margin (0.002) sits in a continuum: no natural break

The gap over the 250 extra loci has min 0, q25 0, median 0.0008, q75 0.0074, max 0.20. Family-haplotypes called
ambiguous, by margin:

| margin | 0 | 0.0005 | 0.001 | **0.002** | 0.005 | 0.01 | 0.02 | 0.05 |
|---|---|---|---|---|---|---|---|---|
| ambiguous | 13 | 17 | 20 | **23** | 33 | 38 | 39 | 43 |

Exact ties (13) are real tandem arrays. Above that the count climbs steadily. Several evaluable cases sit just above 0.002:
F110 pat 0.0021, F0 pat 0.0029, F343 mat 0.0034, F84 pat 0.0038, F66 pat 0.0050, F242 mat 0.0052. At a margin of 0.005,
F110 pat, F0 pat, F343 mat and F84 pat would be ambiguous too. **So which cases are scored depends on an arbitrary
margin.** A gap of 0.003 is 0.3 % identity: a recent duplication can be that close to its source, so a small gap does not
by itself mean "the same place".

## 2. A flaw in the matching: CHM13 places without an annotated copy cannot be matched

The weight w(L, H) is only filled for CHM13 loci that are some copy's HOME (the locus of its best CHM13 hit). A CHM13 locus
that holds only a secondary hit (a place CHM13 has, but where no annotated copy of the family sits) gets no row. Its HG002
counterpart can then never be matched and is called EXTRA, although CHM13 has it. Non-home CHM13 loci in the 9 checked
families:

| family | CHM13 loci | homes | non-home (examples) |
|---|---|---|---|
| F343, F242, F37 | 2, 2, 4 | all | none |
| F66 | 4 | 2 | chr7:44.18 Mb, chr7:103.89 Mb |
| F110 | 5 | 3 | chr7:44.13 Mb, chr7:44.17 Mb |
| F0 | 26 | 22 | chr16:21.3, 29.3, 75.8 Mb; chr18:11.8 Mb |
| F90 | 9 | 4 | five on chr10 46.6-48.9 Mb |
| F84 | 8 | 3 | chr11:3.46, chr3:128.6, chr3:132.8, chr4:3.94, chr8:7.54 Mb |
| F234 | 3 | 2 | chr3:75.46 Mb |

Checked in the raw CHM13 PAF: e.g. F84's copy hits chr11:3.455 Mb (cover 0.93, identity 0.936), chr3:128.65 Mb (1.00 /
0.922), chr4:3.94 Mb (1.00 / 0.940); all pass the 0.80 / 0.90 filter, so CHM13 has these places. The "chr7:44 Mb extra
copies" of F66 and F110 (0 reads, gap 0.016-0.019) are likewise CHM13 places, not extras.

The same flaw is in row 2062 (its counterpart = a locus holding some copy's best hit), including its post hoc "clean" subset.
Row 2058's extra COUNT (haplotype loci > CHM13 loci, all loci counted) is not affected.

## 3. A second flaw: matching by identity alone ignores position

F234 pat: CHM13 chr3:132.83 Mb is matched to chr3_PATERNAL:75.46 Mb (weight 0.924, an old paralog; CHM13 has it too at
chr3:75.46 Mb) instead of its syntenic counterpart chr3_PATERNAL:133.06 Mb (identity 0.9945 but cover only 0.806, so a
low weight). The syntenic place, holding all 79 non-chr16 reads, was called EXTRA. F0 pairs CHM13 chr16:80.3 Mb with
chr18_MATERNAL:11.6 Mb and chr16_PATERNAL:29.7 Mb. Weight = cover x identity penalizes a partially aligned true counterpart
below a full-length paralog.

## 4. What the hand check gives, family by family (true extra count = haplotype loci - CHM13 loci, as row 2058)

| family | hap | CHM13 / hap loci | true extras | row 2063 said | hand check |
|---|---|---|---|---|---|
| F343 | mat | 2 / 3 | 1 | 0.217 evaluable | **stands**: 3 places with 2,324 / 993 / 1,260 reads; whichever is "the extra", at least 993 of 4,577 = 0.217 |
| F242 | mat | 2 / 3 | 1 | 0.134 evaluable | **stands**: 420 / 194 / 95 reads in a 3-unit tandem; the least expressed carries 95 of 709 = 0.134 |
| F66 | pat | 4 / 4 | 0 | 0.230 evaluable | **artefact**: no extra on pat; the 124 reads are on a counterpart |
| F66 | mat | 4 / 6 | 2 | ambiguous | 2 extras in the chr7 103.8-104.2 Mb tandem; the two least-expressed units carry 46 + 64 of 722 = 0.152 (bound, not registered) |
| F110 | pat | 5 / 6 | 1 | 0.041 evaluable | one extra in the tandem (112 reads, gap 0.0021, near the margin); 0.040 |
| F110 | mat | 5 / 10 | 5 | ambiguous | 5 extras in the tandem; the five least-expressed carry 316 of 1,225 = 0.258 (bound, not registered) |
| F234 | pat | 3 / 5 | 2 | 0.031 evaluable | extras are chr11_PAT:66.7 and chr4_PAT:9.9 Mb, 0 reads -> **0.000** |
| F234 | mat | 3 / 3 | 0 | (no extra, flagged chr3_MAT:75.38) | artefact |
| F84 | mat / pat | 8 / 9, 8 / 8 | 1, 0 | 0.000 / 0.000, 6 + 5 "silent" | the one real extra on mat is silent; 9 of the 11 "silent extras" are CHM13 places |
| F90 | pat | 9 / 9 | 0 | 0.000 evaluable | no extra on pat (5 flagged = CHM13 places) |
| F90 | mat | 9 / 11 | 2 | ambiguous | the tandem has a 95-read unit at gap 0.0000: count only |
| F37 | pat | 4 / 5 | 1 | ambiguous (gap 0.0007) | the extra sits in the chr17 46.8-48.1 Mb cluster (3 HG002 places, 168 / 195 / 126 reads, against 2 CHM13 places); the least-expressed there carries 126 of 645 = 0.195 (bound, not registered). The 27-read place at 66.4 Mb is clearly syntenic (w 0.9993), not interchangeable |

## 5. What may be said now

- Row 2063's registered reading ("3 of 8 -> real share") is **not valid as computed**: one of its three families (F66 pat)
  is an artefact of flaw 2, and the silent count (25 of 33) is inflated by the same flaw.
- Two families survive by hand, both small arrays where every CHM13 place is a home: **F343 (0.217) and F242 (0.134)**. In
  both, the share is also the LOWEST possible over any labelling (the extra-labelled place is the least expressed), so it
  does not depend on which place is called extra.
- Inside tandem arrays a label-free lower bound is possible: CHM13 lacks k places, so at least the reads of the k
  least-expressed units come from places CHM13 lacks. By hand: F66 mat 0.152, F110 mat 0.258, F37 pat 0.195. Not registered.
- Distant extras checked here (chr11, chr4 in F234; F84) are silent.

## 6. Fix for a rerun (not done; would be a new pre-registered row)

1. Number of extras per family-haplotype = haplotype loci - CHM13 loci (row 2058); never infer it from the matching.
2. Give every CHM13 locus a row in the matching, home or not: e.g. w(L, H) = max over copies hitting both of
   1 - |identity(copy, L) - identity(copy, H)| (identity profile), with synteny (same chromosome, flank match) first.
3. Replace "which place is extra" by the label-free bound inside an array (reads on the k least-expressed units) and say
   it is a lower bound; report distant extras separately by name.
4. Drop the 0.002 margin; ambiguity is handled by the bound.

## Follow-up
The fix was pre-registered and run as row 2066 (`docs/PREREG_extra_expression_fixed_2026-12-02.md`): the code reproduces every
hand value above (H0 8 of 8); lower bound >= 0.10 in 5 of 12 evaluable families.
