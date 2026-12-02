# PREREG r2059: drop putative new copies that are a parental version of their copy (2026-12-02)

User: "yes lets try 1" (option 1 after row 2058: 19 of the port's 24 putative calls sit in families with no extra copy).

## Panel
The 24 putative calls of row 2056's port run (`r2056_count_rule/run.putative.{tsv,fa}`), HG002 DNA from row 2057
(`r2057_dna_count/dna.bam`, ~16x HiFi on CHM13, copy exons kept), truth = row 2058 (`r2058_assembly_copies/result.txt`:
family has more copies on mat or pat than on CHM13). `bench/o2_truth/putative_af.py`, workspace `r2059_putative_af`.

## Rule (fixed here)
Consensus of the call aligned (minimap2 splice:hq --cs, primary) to its copy's CHM13 span +-5 kb; at every substitution with
DNA depth >= 8 (all reads, no base-quality filter), AF = share of DNA reads with the consensus base. KEEP iff 0.05 <= median
AF < 0.35 (a minority: a copy collapsed onto this one); median >= 0.35 = a parental version (het ~0.5, hom ~1), < 0.05 = a
base the individual lacks; no usable site = kept (abstains).

## Bar
A1: drops >= 0.80 of the 19 calls in no-extra families AND keeps >= 3 of the 5 in extra families. Tiny panel: 24 calls.
Described: AF per call, sites per call, F60's two calls (expect dropped, AF ~0.5).

## Prediction
Drop holds (most calls look like parental versions); keep is a coin toss: an extra copy that is not collapsed onto this copy
in CHM13 shows AF ~0 and is dropped. Leaning FAIL on keep.

## Current state (2026-12-02)
A1 FAILS narrowly: drop 0.789 of 19, keep 2 of 5. Calls split into parental versions (AF 0.4-0.7, ~8), sequence absent from the
individual's DNA at that copy (AF 0 at many sites, ~8: F81, F0, F25), and abstentions (4).
