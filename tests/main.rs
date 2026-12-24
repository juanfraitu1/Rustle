//! One test program for every file here (audit 2026-12-24): as 24 programs each linked the whole crate again.
//! One file: `cargo test --release pipeline_seed_pool::`
mod common;

mod as_table_ms;
mod candidate_augment;
mod candidate_copies;
mod copies_origin_resolve;
mod copy_assign_bridge_regroup;
mod copy_assign_families;
mod copy_assign_popfix;
mod copy_assign_xfam;
mod docs_catalog_provenance;
mod gw_family_catalog_from_genome;
mod gw_family_catalog_homology_primary;
mod gw_family_catalog_regression;
mod gw_family_catalog_same_chrom_supplement;
mod gw_family_catalog_seed_projection;
mod pipeline_driver_dispatch;
mod pipeline_driver_samples;
mod pipeline_driver_sd;
mod pipeline_driver_units;
mod pipeline_example;

mod pipeline_seed_pool;
mod sample_counts;
mod sd_scan;
mod usage;
mod utilities_guide;
