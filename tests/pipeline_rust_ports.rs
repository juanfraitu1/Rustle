//! Register 2357: every Python step that has a Rust port in `utilities` runs both ways through the driver, on the bundled
//! example (`test_data/usage_example`): `map` + `all --to assemble`, once with the Rust commands and once with the switches
//! that give the scripts back. The products must be the same bytes, the Rust arm must call none of the ported scripts and the
//! script arm must call each of them (a `RUSTLE_PYTHON` wrapper lists what the driver asks Python to run).
//!
//! Needs minimap2, samtools and a python3 with pysam + numpy on PATH. Without them the test is SKIPPED with a line on
//! stderr; `REQUIRE_PORT_TEST=1` turns the skip into a failure (set it where the tools are known to be there).
use std::path::{Path, PathBuf};
use std::process::Command;

/// script name, then the mode the driver passes ("" = none): a line of the wrapper's list starts with it
const PORTED: [&str; 14] = [
    "orient_reads.py",
    "check_reads.py",
    "seedrule_bam.py",
    "gtf_ptc.py",
    "chainscore.py apply",
    "frac_rescue.py",
    "end_rescue.py",
    "one_read_loci.py clean",
    "one_read_loci.py x.gtf",
    "multicopy_rescue.py candidates",
    "oneread_tier.py apply",
    "oneread.py",
    "oneread_cut.py",
    "ranked_list.py",
];
const SWITCHES: [&str; 7] = ["RUSTLE_ORIENT_PYTHON", "RUSTLE_CHECK_READS_PYTHON", "RUSTLE_SEEDPOOL_PYTHON", "RUSTLE_PTC_PYTHON", "RUSTLE_CHAINSCORE_PYTHON", "RUSTLE_END_RESCUE_PYTHON", "RUSTLE_ONEREAD_PYTHON"];

fn root() -> PathBuf {
    PathBuf::from(std::env::var("CARGO_MANIFEST_DIR").unwrap_or_else(|_| env!("CARGO_MANIFEST_DIR").to_string()))
}
fn ok(cmd: &str) -> bool {
    Command::new("bash").args(["-c", cmd]).output().is_ok_and(|o| o.status.success())
}
fn sh(dir: &Path, cmd: &str, env: &[(&str, String)]) -> String {
    let o = Command::new("bash").args(["-c", cmd]).current_dir(dir).envs(env.iter().map(|(k, v)| (*k, v.as_str()))).env_remove("RUSTLE_ONEREAD").output().expect("run bash");
    assert!(o.status.success(), "{cmd}\n{}\n{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr));
    String::from_utf8_lossy(&o.stdout).into_owned()
}

/// One arm: its folder, the list of scripts Python was asked to run, and its pre-flight lines.
fn arm(name: &str, scripts: bool) -> (PathBuf, String, String) {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("pipeline_rust_ports").join(name);
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let (root, bin) = (root(), Path::new(env!("CARGO_BIN_EXE_utilities")).parent().unwrap().display().to_string());
    std::fs::write(dir.join("py.sh"), format!("#!/bin/bash\necho \"$(basename \"$1\") ${{2:-}}\" >> '{}'\nexec python3 \"$@\"\n", dir.join("python.list").display())).unwrap();
    let mut env = vec![("RUSTLE_PYTHON", format!("bash {}", dir.join("py.sh").display())), ("RUSTLE_BIN", bin.clone())];
    if scripts {
        env.extend(SWITCHES.iter().map(|s| (*s, "1".to_string())));
    }
    let (driver, x) = (root.join("tools/rustle_pipeline.sh"), root.join("test_data/usage_example"));
    sh(&dir, &format!("gunzip -c '{}/genome.fa.gz' > genome.fa && samtools faidx genome.fa", x.display()), &[]);
    sh(&dir, &format!("bash '{}' map --reads '{}/lung_d1.fq.gz' --reads-type ccs --fasta genome.fa --out s --threads 8 > map.log 2>&1", driver.display(), x.display()), &env);
    sh(&dir, &format!("bash '{}' all --to assemble --bam s.bam --fasta genome.fa --out x --bin '{bin}' --threads 8 > all.log 2>&1", driver.display()), &env);
    let list = std::fs::read_to_string(dir.join("python.list")).unwrap_or_default();
    let pre = sh(&dir, "grep -h '^\\[check_reads\\]' all.log || true", &[]);
    (dir, list, pre)
}

#[test]
fn every_ported_step_gives_the_same_bytes_as_its_script_through_the_driver() {
    if !(ok("minimap2 --version") && ok("samtools --version") && ok("python3 -c 'import pysam, numpy'")) {
        assert!(std::env::var("REQUIRE_PORT_TEST").is_err(), "REQUIRE_PORT_TEST is set but minimap2, samtools or python3 with pysam + numpy is missing");
        eprintln!("SKIPPED: pipeline_rust_ports needs minimap2, samtools and python3 with pysam + numpy on PATH");
        return;
    }
    let ((rs, rs_list, rs_pre), (py, py_list, py_pre)) = (arm("rust", false), arm("scripts", true));
    for p in PORTED {
        assert!(!rs_list.lines().any(|l| l.starts_with(p)), "the Rust arm ran the script `{p}`:\n{rs_list}");
        assert!(py_list.lines().any(|l| l.starts_with(p)), "the script arm did not run `{p}` (the example no longer reaches that step, or its switch is not wired):\n{py_list}");
    }
    assert!(!rs_pre.is_empty() && rs_pre == py_pre, "pre-flight lines differ:\n{rs_pre}\n{py_pre}");
    let view = |d: &Path| sh(d, "samtools view s.bam", &[]);
    assert!(view(&rs) == view(&py), "the mapped BAMs differ (orient-reads)");
    let mut gtfs: Vec<String> = std::fs::read_dir(&py).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).filter(|f| f.starts_with("x.") && f.ends_with(".gtf")).collect();
    gtfs.sort();
    for need in ["x.gtf", "x.final.gtf", "x.ranked.gtf", "x.oneread.gtf", "x.oneread.ranked.gtf", "x.oneloci.gtf", "x.chainscore.gtf"] {
        assert!(gtfs.iter().any(|g| g == need), "the script arm wrote no {need}: {gtfs:?}");
    }
    for g in &gtfs {
        assert!(std::fs::read(rs.join(g)).ok() == std::fs::read(py.join(g)).ok(), "{g} differs between the Rust arm and the script arm ({} v {})", rs.display(), py.display());
    }
    eprintln!("pipeline_rust_ports: {} GTFs byte-identical both ways, {} ported steps checked", gtfs.len(), PORTED.len());
}
