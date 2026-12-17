//! **STATUS:** OTHER-BINARY — `utilities sd-scan` and the driver's `sd` stage; opt-in input of
//! `mcl_families --emit-hierarchy --sd-cache`. Scan v1 failed as the SD source (V1 FAIL), the SD98 source (V1b FAIL) and
//! the duplicon source (V2 FAIL): see `docs/archive/2026-11/LEDGER_FAMILIES.md:4038 (PREREG_sedef_rs_layers_2026-10-13.md)`.
//! Scan v5 (SDSCAN5) keeps v4's held-out pass against SEDEF and damps close to SEDEF's BED, at 4.3x v4's whole-genome
//! time; adopting `PREFIX.sd.bed` as a genome's SEDEF BED is the user's decision.
//!
//! Segmental duplications (SDs) of a genome with sedef-rs, a pure-Rust re-implementation of the SEDEF/BISER cascade
//! (seed -> chain -> refine -> decompose), vendored on 2026-10-13 from the user's sandbox
//! `/mnt/c/Users/jfris/Desktop/sd/sedef-rs` (docs/superpowers/specs/2026-10-13-families-layered-hierarchy-design.md). The
//! sandbox stays the place to experiment; changes are ported here deliberately and listed below.
//!
//! Vendored files (md5 of the sandbox copies): anchors.rs 4b31457182ff3b13547434ac20c2384d, chain.rs
//! eadd615dacc6da648ffc480114b8fc03, decompose.rs dcbf640590c583ae1d4ff6545230e0dd, fasta.rs
//! 7a364ba96b2c631ea224bd7a3d1e2a01, kmer.rs f56c0eedb15d36fe5455d4f19befb896, refine.rs
//! 67e9c83a01f7fc4763b204221083ff90, seed.rs 9d79d48c254691514d0672dd35711a19. The sandbox's main.rs (its four-stage
//! CLI) is not vendored.
//!
//! Changes against the sandbox, each with its test:
//! - every `crate::<module>` path reads `crate::sedef::<module>`.
//! - `chain::chain_and_merge` (pass 2) and `merge_blocks` join chains / blocks only within one chromosome pair: the
//!   sandbox merged by window coordinates alone, fusing blocks of different chromosome pairs under the names its
//!   HashMap met first (test `chains_and_blocks_of_different_chromosome_pairs_never_merge`).
//! - `seed::build_windows` keeps only each sketch's hashes (the sandbox kept the 2,000-hash buffer, 16 KB per window),
//!   and `seed::find_candidates` counts pairs in `SeedParams::count_shards` shards, releasing each sketch as its entries
//!   are written: the same candidates, bounded memory (tests `window_sketches_keep_only_their_hashes`,
//!   `sharded_counting_gives_the_one_map_candidates`, `counting_releases_every_sketch`).
//! - `decompose::dedup_segments` breaks ties of its order with (a1, b1, strand), so segments.tsv no longer follows
//!   HashMap order (test `dedup_orders_tied_representatives_by_their_ends_and_strand`).
//! - `decompose::families` joins the two endpoints of every segment (the module's documented intent; the sandbox
//!   joined only overlapping endpoints, so each copy was its own family), sums `span_bp` per chromosome, and keeps
//!   each family's distinct copies, which also break order ties
//!   (tests `a_segment_joins_its_two_copies_and_overlap_joins_further_copies`,
//!   `equal_families_are_ordered_by_their_copies`). families.tsv therefore differs from the sandbox's; chimp chr1:
//!   1,033 families (sandbox 3,316), largest 3,750 of 17,426 copies.
//! - `fasta::read_fasta` refuses sequence data before the first '>' (the sandbox glued it onto the first record, and read
//!   a file that is not FASTA as one garbage record); valid FASTA reads as before (test
//!   `sequence_before_the_first_header_is_refused`).
//! - `scan` (new) replaces the sandbox's main.rs: the four stages through files on a local thread pool,
//!   first-word sequence names, candidates ordered with window b's sequence as the last key, and the duplicon table
//!   `PREFIX.sd.duplicons.tsv` (tests in `scan` and tests/sd_scan.rs; chimp chr1 equality:
//!   bench/sedef/equivalence_chr1.sh).
//! - scan v4 (2026-12-15, SDSCAN4; log ws/sdscan_2026-12-15/SDSCAN4.md): refine joins chains across any gap under 10 kb
//!   and aligns it (SEDEF refine.cc), v3's chains kept as fallback; the 100-unmasked filter sums a duplication's pieces
//!   anywhere in the genome when the stretch between them is homologous window by window (`refine::genome_filter`,
//!   `gap_homologous`); `PREFIX.sd.bed` writes the ok pairs as SEDEF's final.bed (34 columns, CIGAR), which the
//!   pipeline's SEDEF BED readers parse (`bench/sedef/bed_compat.py`). Held-out CHM13 v2.0 chr1/9/15/16 against native
//!   SEDEF: recall 0.8073, precision 0.9787 (v3 0.8011 / 0.9804); dev gorilla 0.7968 / 0.9341; whole CHM13 0.654 / 0.962,
//!   whole gorilla 0.674 / 0.959. Not a substitute for SEDEF in SD damping (283 vs 10,169 SD-linked edges on a CHM13
//!   family run, 40 small families lost): long SDs come out as several pieces, none holding the locus (merging collinear
//!   pieces restores 19 of the 40); separately, duplications with more than ~100 near-identical copies seed nothing
//!   under `max_postings` 200. `--v3-refine` restores
//!   v3's joins and per-block filter (a long gap between anchors is still aligned, not counted as mismatches).
//! - scan v5 (2026-12-15, SDSCAN5; log ws/sdscan_2026-12-15/SDSCAN5.md): `PREFIX.sd.bed` has one row per collinear run
//!   of a `genome_filter` group's pieces, the stretches between aligned (`refine::merge_rows`); seeds pair in up to
//!   1000 windows (`max_postings`, was 200); a block whose sides overlap (a tandem array against itself) keeps its 8 (128 since
//!   the r2087 pair round: a chr15 tandem array lost links at 8) largest pairs; `genome_filter` runs per (chromosomes, strand) in parallel. Held-out (CHM13 v2.0): chr1/9/15/16
//!   0.8122 / 0.9784; SD damping on the r2008 family run 7,970 of SEDEF's 10,169 SD-linked edges, 23 families lost
//!   (SEDEF cut to >= 90% rows: 20); whole CHM13 0.6987 / 0.9613 in 4,325 s, 31.5 GB (v4 1,008 s). Bars missed: edges
//!   (8,135), whole-genome recall (0.80), time (2,016 s). `--max-postings 200` restores v4's seeding.
//! - scan v5.2 (2026-12-16, SDSCAN5 Amendment 3): `genome_filter` links pieces whatever their gap difference (a gene
//!   against its retrocopy); blocks are refined with 15 kb flanks (SEDEF's MAX_EXTEND, `block_pad`) seeded through
//!   unmasked bases only, the pad at most half the space between same-chromosome sides. Held-out: chr1/9/15/16
//!   0.8333 / 0.9695; families lost on CHM13 family runs r2008 15, r2087 61, r2316 56, r2357 12 (SEDEF >= 90% rows 20 /
//!   58 / 61 / 15; all within bar); whole CHM13 0.7326 / 0.9383 in 6,691 s, 54.6 GB (recall and time bars missed); with the 15 kb upper reach (default,
//!   Amendment 5) 0.7482 / 0.9341 in 3,384 s, 58 GB, families lost 15 / 55 / 53 / 12;
//!   refining the largest blocks first: 2,789 s, 56.4 GB, outputs identical (Amendment 4; bar 2,016 s).
//!   Pair round (Amendments 6-7): pieces on one diagonal merged, tandem blocks keep 128 pairs (held-out r2316 pairs
//!   together 0.984 -> 0.990). Masked pass (Amendment 8, default; `refine::unproject_row`): BISER's masked-space search
//!   adds SDs through nearly fully masked sequence (satellites; recall 0.09 on such SEDEF rows before): whole CHM13 BED
//!   0.880 / 0.908, about 60 min, 60 GB; r2316 0.9905, families lost 12 / 43 / 9 (r2008 / r2316 / r2357).

pub mod anchors;
pub mod chain;
pub mod decompose;
pub mod fasta;
pub mod kmer;
pub mod refine;
pub mod scan;
pub mod seed;
