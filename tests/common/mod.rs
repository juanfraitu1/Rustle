//! Helpers the driver tests share (audit 2026-12-13: five copies of `driver`, three ways to find the checkout).
#![allow(dead_code)]
use std::path::PathBuf;

/// The checkout the tests run in. Read at run time (cargo sets CARGO_MANIFEST_DIR for `cargo test`): a test binary that a
/// shared build folder kept from another clone would otherwise test that clone's files (register 2355).
pub fn root() -> PathBuf {
    PathBuf::from(std::env::var("CARGO_MANIFEST_DIR").unwrap_or_else(|_| env!("CARGO_MANIFEST_DIR").to_string()))
}

/// The driver of that checkout.
pub fn driver() -> String {
    format!("{}/tools/rustle_pipeline.sh", root().display())
}
