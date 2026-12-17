# Module status — what is SHIPPED vs what was TRIED

Enforced by `module_status_tests` for the nine top-level modules of `src/family.rs` only: each must carry a
`//! **STATUS:** <TAG>` line and be named in the table below. The status column and the other crate modules (`bam`,
`genome`, `types`, `end_artifacts`, `sample_counts`, `guide`, `copy_phasing`, `sedef`) are kept by hand.

## Consolidated module registry (2026-10-05)

| module | status | note |
|---|---|---|
| `arms.rs` | **INFRASTRUCTURE** | Bulk-merged genome-projection, copy-graph, split, cache, and utility modules. |
| `bridge_regroup.rs` | **SHIPPED-DEFAULT** | Bridge-aware regrouping of assembled GTF. |
| `copy_assign.rs` | **SHIPPED-DEFAULT** | Copy assignment (PSV + junction likelihood); includes `em_copy_assign` and `copy_assign_pipeline`. |
| `denovo_pipeline.rs` | **SHIPPED-DEFAULT** | De-novo family detection driver; includes `denovo_assemble`. |
| `fam_from_gtf.rs` | **SHIPPED-DEFAULT** | `mcl_families --from-gtf` library (the driver's default `families` stage runs it; the module header says SHIPPED-DEFAULT); includes `annotation_families`, `family_container`, `family_relations`. |
| `family_hierarchy.rs` | **OPT-IN** | `mcl_families --emit-hierarchy` (2026-10-09): superfamily / family / expansion / duplicon layers, SD components, fusion loci, external families placed by containment (`docs/archive/2026-11/LEDGER_FAMILIES.md:2850 (PREREG_family_hierarchy_flag_2026-10-09.md)`). Annotation only. |
| `family_detect.rs` | **SHIPPED-DEFAULT** | Strand-aware de-novo family detection; includes `family_graph`, `family_split`, `mosaic`, `read_conflict`, `family_rescue`. |
| `missing_copy.rs` | **OTHER-BINARY** | missing RNA-only chain used by `missing_copy_flag` binary. |
| `candidates.rs` | **OPT-IN** | Candidate copies and reference-absent copy admission; used by `candidate_copies` binary. |

**Vendored crate, not a family module:** `src/sedef/` (sedef-rs, segmental duplications; vendored 2026-10-13 from
the user's sandbox) — OTHER-BINARY: `utilities sd-scan` and the driver's `sd` stage; an opt-in input of
`mcl_families --emit-hierarchy --sd-cache`. Scan v1 failed as the SD source (V1 FAIL), the SD98 source (V1b FAIL) and
the duplicon source (V2 FAIL): see `docs/archive/2026-11/LEDGER_FAMILIES.md:4038 (PREREG_sedef_rs_layers_2026-10-13.md)`.
Scan v4 (2026-12-15, SDSCAN4) passes SDSCAN2's held-out bar against SEDEF on CHM13 v2.0 chr1/9/15/16 (recall 0.807,
precision 0.979) but its `PREFIX.sd.bed` was no SD damping substitute. Scan v5 (SDSCAN5: merged rows, max_postings
1000, tandem cap) held-out: chr1/9/15/16 0.812 / 0.978 (pass); damping 7,970 of SEDEF's 10,169 SD-linked edges (bar
8,135: fail, narrow), 23 families lost (bar 25: pass); whole CHM13 recall 0.699 (bar 0.80: fail); 72 min (bar 34 min:
fail). Not adopted. Scan v5.2 (SDSCAN5 Amendment 3: pieces linked whatever their gap difference, 15 kb flanks seeded
through unmasked bases) held-out: chr1/9/15/16 0.833 / 0.970 (pass); families lost on four CHM13 family runs 15 / 61 /
56 / 12 (bars 25 / 68 / 71 / 25: pass; SEDEF >= 90% rows 20 / 58 / 61 / 15); whole CHM13 recall 0.733 (fail), 112 min
and 54.6 GB (fail); refining the largest blocks first: 47 min, 56.4 GB, identical output (bar 34 min / 48 GB: fail). Default since Amendment 5: masked-only blocks within 15 kb of an unmasked-seeded one are kept (`--upper-reach`): whole CHM13 recall 0.748 / precision 0.934, 56 min, 58 GB, families lost 15 / 55 / 53 / 12 (all pass). Since Amendments 6-7: pieces on one diagonal are merged and tandem blocks keep 128 pairs: SEDEF within-family pairs kept together r2316 0.990 (held-out; was 0.984, SEDEF >= 90% rows 0.993), r2087 0.990 (dev). Recall over SEDEF rows >= 20% unmasked is 0.94, under 1% unmasked (satellites) 0.09; since Amendment 8 a masked pass (BISER's masked-space search, pairs < 1 Mb with copies within 2x, rows put back in genome coordinates; `--no-masked-pass` skips it) is on by default: whole CHM13 BED recall 0.880 / precision 0.908, about 60 min and 60 GB on 8 threads; held-out r2316 pairs together 0.9905, families lost 12 / 43 / 9 on r2008 / r2316 / r2357 (SEDEF >= 90% rows 20 / 61 / 15). Adoption as RUSTLE_SEDEF_BED: the user's decision.

**Top-level module, not a family module:** `guide` (src/guide.rs, 2026-11-10) — OPT-IN: guided mode, `utilities guide`
(driver `assemble --guide ANNOT.gtf` or stage `guided` -> `PREFIX.guided.gtf`). A guide GTF applied to a finished de novo
assembly (register 1622, rule G1d): guide chains with a full-chain primary alignment are added, and since 2026-12-10 (register
2328, default; `RUSTLE_GUIDE_JUNCTIONS=0` = off) guide chains whose every intron is in a primary read and that a primary read fits
(`guide::gated`); with opt-in
`RUSTLE_GUIDE_PARTIAL=1` (register 2327) also guide chains that a primary read fits alone (`guide::fits`); de novo chains the guide
explains are dropped; a chain with a new intron beside guide introns needs 10 reads, any other chain outside the guide 3
(user-adopted floor, 2026-11-10; not tested on HG002). The de novo `PREFIX.gtf` and every later stage are unchanged.
Chain set identical to the prototype `bench/famcmp/guide_proto.py` on gorilla OR6737; tests in `tests/utilities_guide.rs`.

**Directory module, not a family module:** `src/copy_phasing/` (2026-10-24) — OTHER-BINARY: the `copy_phasing` binary
(source in src/copy_phasing_bin.rs), the Rust port of `bench/missing_graph/missing_port.py run` (Strainy/IsoCon side, slot matching,
certified / putative copies, copies `--semi` / `--guard`). Byte-identical to the Python on 122 golden cases
(`bench/missing_graph/missing_port_golden.sh`; register 1402). `--tie-structure` (same intron count + AS within 10) is OPT-IN in both ports
(register 1405). `--certify-all-records` (certificate must survive a slot matching over every family copy with any
record) is OPT-IN, not adopted (P22 FAIL, register 1415).
