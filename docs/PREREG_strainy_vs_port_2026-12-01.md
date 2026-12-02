# PREREG: does the Strainy tool group HG002 family reads by copy better than our port? (register 2051, 2026-12-01; test D of `CLUSTERING_FOR_ASSIGNMENT_2026-12-01.md`)

## Current state
Registered before any result. RUN 2026-12-01 (scored job 4532181): D1 FAILS on 3 qualifying families (median ARI Strainy 0.425 v port 0.797); see the register row for the deviations and the thin panel. DEVIATIONS before any score was seen (first job 4532115 produced none): (1) Strainy refuses `-b` with its default long-unitig splitting, so `--unitig-split-length 0` is added (input requirement, not tuning; it exited 0 on the refusal); (2) row 1823's `run.reads.tsv` lists only new-copy candidate clusters, so the port is RE-RUN with the same settings on the same reads (the two Fritz quarters, the 15 families) with `--dump`; a read's port cluster = the merged haplotype holding it. (3) Second job 4532167: Strainy put every read in ONE cluster because its SNP filter needs the variant on BOTH strands (alt > 2 forward and reverse, `build_data.py`), and oriented Iso-Seq reads (`-uf`) are all on one strand: 0 sites pass in F31 against 2,723 positions with a minor base >= 0.2. So a fixed half of the reads (md5 of the name) is reverse-complemented and aligned `splice:hq` without `-uf`; same sequence information, strand filter satisfied. The port failed in that job (minimap2 not on PATH); fixed. Still no score seen.

## Question (user, 2026-12-01: "install strainy to see how differently it behaves from our port")
Only our port of Strainy's logic (copy_phasing) was ever run (rows 1375-1377, 1823). Strainy 1.2 (bioconda, workspace
`strainy_env`) is now installed.

## Method
Strainy's own model (as SDA): all reads of a family collapsed onto ONE copy and split into strains. 15 of row 1823's
HG002 truth families (`goal_multicopy_dev/cc_all`), hash order, >= 2 copies, 50-2000 truth-decided molecules in the two
quarters on Fritz (`hg_seen`, `hg_held`). Reference = the copy holding most primaries, +-2 kb; reads = the family's net
reads, aligned `splice:hq -uf --secondary=no` to it (Strainy skips spliced gaps) and given with `-b`; `strainy -m hifi -s phase`
at its defaults. Port = row 1823's clusters (`run.reads.tsv`, `--clusterer cc --semi --guard --tie-ms 10`).
Scored on truth-decided reads that both tools cluster, label = the family copy at the origin: adjusted Rand index (ARI)
per family; oracle fix = reads with a wrong primary whose cluster's majority origin is their own (a ceiling: the
naming uses the truth). Families with >= 20 shared decided reads and >= 2 origin copies. Script `bench/o2_truth/strainy_vs_port.py`.

## Claims
- D1 Strainy groups reads by copy better: median ARI Strainy >= port + 0.10.
Described, no bar: oracle fixes, cluster counts, reads each tool leaves unclustered.

## Prediction
D1 FAILS: both are correlation clustering on the same read differences; collapsing onto one copy mixes copies that are
identical over the reads. Low confidence: the collapse could also help (all reads in one pileup).
Panel limit 1 h 30.
