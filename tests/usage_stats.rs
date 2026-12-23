//! `usage_stats` (src/usage_stats.rs) against its script tools/usage_extra.py (RUSTLE_USAGE_STATS_PYTHON=1): every file
//! of glm (contrast with the empirical null, covariates, joint F-test), gene and leafcutter byte for byte, and the printed
//! lines. The table is made here (deterministic, 600 units in 6 libraries, three conditions); whole real tables were
//! compared when the port was made (workspace r_usage_stats/compare.sh, 16 of 16 files identical).
//!
//! Needs python3 with numpy + scipy on PATH; without them the test is SKIPPED with a line on stderr, and
//! `REQUIRE_PORT_TEST=1` turns the skip into a failure.
mod common;

use std::path::Path;
use std::process::Command;

fn sh(dir: &Path, cmd: &str, envs: &[(&str, &str)]) -> String {
    let o = Command::new("bash").args(["-c", cmd]).current_dir(dir).envs(envs.iter().copied()).env_remove("RUSTLE_USAGE_STATS_BIN").output().expect("bash");
    assert!(o.status.success(), "{cmd}\n{}\n{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr));
    String::from_utf8_lossy(&o.stdout).into_owned()
}

/// small linear congruential generator: the same table on every machine
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn write_inputs(dir: &Path) {
    let mut r = Lcg(2026_12_15);
    let libs = ["A1", "A2", "B1", "B2", "C1", "C2"];
    let mut t = format!("transcript_id\tgene_id\t{}\n", libs.join("\t"));
    for g in 0..300 {
        let share = 0.2 + 0.6 * r.next();
        let mut a = vec![];
        let mut b = vec![];
        for k in 0..6 {
            let depth = 40.0 + 400.0 * r.next();
            let s = (share + if g < 40 && k >= 4 { 0.25 } else { 0.0 } + 0.08 * (r.next() - 0.5)).clamp(0.02, 0.98);
            a.push((depth * s).round());
            b.push((depth * (1.0 - s)).round());
        }
        let f = |v: &Vec<f64>| v.iter().map(|x| format!("{x}")).collect::<Vec<_>>().join("\t");
        t.push_str(&format!("t{g}a\tg{g}\t{}\nt{g}b\tg{g}\t{}\n", f(&a), f(&b)));
    }
    std::fs::write(dir.join("table.tsv"), t).unwrap();
    std::fs::write(dir.join("design.tsv"), "sample condition batch depth\nA1 a x 1.0\nA2 a y 2.5\nB1 b x 0.7\nB2 b y 1.9\nC1 c x 1.1\nC2 c y 3.2\n").unwrap();
    for (s, shift) in [("A1", 0i64), ("A2", 3), ("B1", 7)] {
        let mut x = String::from("chrom\tstrand\tstart\tend\tplaced\tmax\tplaced_w\tmax_w\n");
        for i in 0..120i64 {
            let st = 1000 + (i / 3) * 500;
            let en = st + 200 + (i % 3) * 40;
            let v = ((i * 7 + shift) % 23) as f64 + 0.5 * ((i + shift) % 2) as f64;
            x.push_str(&format!("c1\t{}\t{st}\t{en}\t{v}\t{v}\t{v}\t{v}\n", if i % 5 == 0 { "-" } else { "+" }));
        }
        std::fs::write(dir.join(format!("{s}.introns.tsv")), x).unwrap();
    }
}

#[test]
fn rust_and_script_write_the_same_files() {
    let ok = Command::new("python3").args(["-c", "import numpy, scipy"]).output().is_ok_and(|o| o.status.success());
    if !ok {
        assert!(std::env::var("REQUIRE_PORT_TEST").is_err(), "REQUIRE_PORT_TEST is set but python3 with numpy + scipy is missing");
        eprintln!("SKIPPED: usage_stats needs python3 with numpy + scipy on PATH");
        return;
    }
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("usage_stats_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    write_inputs(&dir);
    let script = common::root().join("tools/usage_extra.py").display().to_string();
    let bin = concat!(env!("CARGO_BIN_EXE_rustle"), " usage-stats");
    let steps = [
        "glm table.tsv design.tsv OUT/c_a.tsv --contrast c:a --warn",
        "glm table.tsv design.tsv OUT/b_a.tsv --contrast b:a",
        "glm table.tsv design.tsv OUT/joint.tsv --joint",
        "gene OUT/c_a.tsv OUT/c_a.genes.tsv",
        "gene OUT/joint.tsv OUT/joint.genes.tsv --p-col pval",
        "leafcutter OUT/lc A1=A1.introns.tsv A2=A2.introns.tsv B1=B1.introns.tsv --design design.tsv --min-reads 20",
    ];
    let mut printed = vec![];
    for (arm, exe) in [("py", format!("python3 {script}")), ("rs", bin.to_string())] {
        std::fs::create_dir_all(dir.join(arm)).unwrap();
        let mut log = String::new();
        for s in steps {
            log += &sh(&dir, &format!("{exe} {}", s.replace("OUT", arm)), &[("RUSTLE_USAGE_STATS_PYTHON", "1")]).replace(&format!("{arm}/"), "OUT/");
        }
        sh(&dir, &format!("gunzip {arm}/lc_perind_numers.counts.gz"), &[]);
        printed.push(log);
    }
    assert_eq!(printed[0], printed[1], "printed lines differ");
    let mut n = 0;
    for e in std::fs::read_dir(dir.join("py")).unwrap() {
        let p = e.unwrap().path();
        let name = p.file_name().unwrap();
        assert_eq!(std::fs::read(&p).unwrap(), std::fs::read(dir.join("rs").join(name)).unwrap_or_default(), "{} differs", name.to_string_lossy());
        n += 1;
    }
    assert!(n >= 7, "only {n} files");
    // the contrast reached the empirical null (600 units) and the joint test found the planted switches
    assert!(printed[0].contains("empirical null"));
    let joint = std::fs::read_to_string(dir.join("rs/joint.tsv")).unwrap();
    let called = joint.lines().skip(1).filter(|l| l.starts_with('t') && l.split('\t').nth(7).unwrap().parse::<f64>().unwrap() <= 0.05).count();
    assert!(called > 0, "the joint test found nothing");
}

/// `rustle_pipeline.sh usage ...` hands its arguments to tools/diff_usage.py unchanged and points it at the driver's
/// binaries (`--bin DIR` -> RUSTLE_BIN), so the tests run in usage_stats. Python is a stub that records what it got.
#[test]
fn driver_usage_stage_calls_diff_usage_with_the_binaries() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("usage_stage_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("py.sh"), format!("#!/bin/bash\necho \"BIN=$RUSTLE_BIN\" > '{0}/got'\nprintf '%s\\n' \"$@\" >> '{0}/got'\n", dir.display())).unwrap();
    let py = format!("bash {}/py.sh", dir.display());
    sh(&dir, &format!("bash '{}' usage P d.tsv OUT --contrast 'b:a' --bin /x/bin --threads 3", common::driver()), &[("RUSTLE_PYTHON", py.as_str())]);
    let got = std::fs::read_to_string(dir.join("got")).unwrap();
    let want = format!("BIN=/x/bin\n{}/tools/diff_usage.py\nP\nd.tsv\nOUT\n--contrast\nb:a\n--threads\n3\n", common::root().display());
    assert_eq!(got, want);
}
