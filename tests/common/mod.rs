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

/// This test process's scratch root, `CARGO_TARGET_TMPDIR/p<pid>` (resolved: the driver records `readlink -f` paths). Two runs
/// sharing a target folder do not delete each other's folders; the folders of processes that are gone are removed once per run.
pub fn scratch() -> PathBuf {
    let tmp = PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    let tmp = std::fs::canonicalize(&tmp).unwrap_or(tmp);
    static CLEAN: std::sync::Once = std::sync::Once::new();
    CLEAN.call_once(|| {
        for e in std::fs::read_dir(&tmp).into_iter().flatten().flatten() {
            let n = e.file_name().to_string_lossy().to_string();
            if let Some(pid) = n.strip_prefix('p').and_then(|x| x.parse::<u32>().ok()) {
                if pid != std::process::id() && !std::path::Path::new(&format!("/proc/{pid}")).exists() {
                    let _ = std::fs::remove_dir_all(e.path());
                }
            }
        }
    });
    tmp.join(format!("p{}", std::process::id()))
}

/// `rustle` for a folder of stubs: runs the stub named after the command (`copy-assign` -> DIR/copy_assign), else the folder's
/// `utilities` or `annot_utils` stub with the command as its first argument. A stub BAM has the contigs of the g.fa beside it.
pub fn stub_rustle(dir: &std::path::Path) {
    use std::os::unix::fs::PermissionsExt;
    let p = dir.join("rustle");
    std::fs::write(&p, "#!/bin/bash\nd=${0%/*}; n=${1//-/_}\n[ \"$1 $2\" != \"bam-contigs --help\" ] || exit 0\n[ \"$1\" != bam-contigs ] || exec cut -f1,2 \"${2%/*}/g.fa.fai\"\nif [ -x \"$d/$n\" ]; then shift; exec \"$d/$n\" \"$@\"; fi\nfor h in utilities annot_utils; do [ ! -x \"$d/$h\" ] || exec \"$d/$h\" \"$@\"; done\necho \"no command $1\" >&2; exit 2\n").unwrap();
    std::fs::set_permissions(&p, std::fs::Permissions::from_mode(0o755)).unwrap();
}
