//! Multi-sample runs (docs/superpowers/specs/2026-11-02-multi-sample-design.md): `tools/rustle_pipeline.sh` hands a comma
//! `--bam` to `tools/rustle_samples.sh`. Tested here: the input checks, the pool and its reuse, and that one BAM never enters
//! the multi-sample path. Needs samtools on PATH (the pixi rustle env).
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use crate::common;
use common::driver;

fn scratch(name: &str) -> PathBuf {
    let d = common::scratch().join("pipeline_driver_samples").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// A sorted, indexed BAM at `path` with reads `names` on contig c1 (or `sq` as the @SQ line).
fn bam(path: &Path, names: &[&str], sq: &str) {
    std::fs::create_dir_all(path.parent().unwrap()).unwrap();
    let mut s = format!("@HD\tVN:1.6\tSO:coordinate\n{sq}\n");
    for (i, n) in names.iter().enumerate() {
        s.push_str(&format!("{n}\t0\tc1\t{}\t60\t50M\t*\t0\t0\t*\t*\n", 100 + i * 10));
    }
    let sam = path.with_extension("sam");
    std::fs::write(&sam, s).unwrap();
    assert!(Command::new("samtools").args(["view", "-b", "-o"]).arg(path).arg(&sam).status().unwrap().success());
    assert!(Command::new("samtools").arg("index").arg(path).status().unwrap().success());
}

const SQ: &str = "@SQ\tSN:c1\tLN:10000";

fn run(stage: &str, bams: &str, extra: &[&str], out: &Path) -> Output {
    Command::new("bash")
        .arg(driver())
        .arg(stage)
        .args(["--bam", bams, "--fasta", "g.fa", "--out"])
        .arg(out)
        .args(extra)
        .env("TMPDIR", out.parent().unwrap())
        .env("RUSTLE_BIN", Path::new(env!("CARGO_BIN_EXE_rustle")).parent().unwrap())
        .output()
        .unwrap()
}

fn err(o: &Output) -> String {
    String::from_utf8_lossy(&o.stderr).to_string()
}

fn two(d: &Path) -> String {
    bam(&d.join("a.bam"), &["r1", "r2"], SQ);
    bam(&d.join("b.bam"), &["s1"], SQ);
    format!("{},{}", d.join("a.bam").display(), d.join("b.bam").display())
}

#[test]
fn sample_names_must_match_the_bams_and_be_safe() {
    let d = scratch("names");
    let b = two(&d);
    let o = run("pool", &b, &["--samples", "A"], &d.join("run"));
    assert_eq!(o.status.code(), Some(2));
    assert!(err(&o).contains("--samples names 1 samples for 2 BAMs"), "{}", err(&o));
    let o = run("pool", &b, &["--samples", "A,b c"], &d.join("run"));
    assert_eq!(o.status.code(), Some(2));
    assert!(err(&o).contains("must match"), "{}", err(&o));
}

#[test]
fn same_basenames_ask_for_samples() {
    let d = scratch("basenames");
    bam(&d.join("x/s.bam"), &["r1"], SQ);
    bam(&d.join("y/s.bam"), &["s1"], SQ);
    let b = format!("{},{}", d.join("x/s.bam").display(), d.join("y/s.bam").display());
    let o = run("pool", &b, &[], &d.join("run"));
    assert_eq!(o.status.code(), Some(2));
    assert!(err(&o).contains("pass --samples"), "{}", err(&o));
}

#[test]
fn bams_must_share_the_genome() {
    let d = scratch("genome");
    bam(&d.join("a.bam"), &["r1"], SQ);
    bam(&d.join("b.bam"), &["s1"], "@SQ\tSN:c1\tLN:9999");
    let b = format!("{},{}", d.join("a.bam").display(), d.join("b.bam").display());
    let o = run("pool", &b, &[], &d.join("run"));
    assert_eq!(o.status.code(), Some(2));
    assert!(err(&o).contains("b.bam' (b) has other contigs"), "{}", err(&o));
}

#[test]
fn a_shared_read_name_names_both_samples() {
    let d = scratch("dup");
    bam(&d.join("a.bam"), &["r1", "r2"], SQ);
    bam(&d.join("b.bam"), &["r2"], SQ);
    let b = format!("{},{}", d.join("a.bam").display(), d.join("b.bam").display());
    let o = run("pool", &b, &[], &d.join("run"));
    assert_eq!(o.status.code(), Some(2));
    assert!(err(&o).contains("read name r2 in a and b"), "{}", err(&o));
}

#[test]
fn v1_refuses_candidates_and_as_table() {
    let d = scratch("v1");
    let b = two(&d);
    for f in [&["--candidates"][..], &["--as-table", "t.tsv"][..]] {
        let o = run("all", &b, f, &d.join("run"));
        assert_eq!(o.status.code(), Some(2));
        assert!(err(&o).contains("not supported in multi-sample runs"), "{}", err(&o));
    }
}

#[test]
fn pool_merges_once_and_is_reused() {
    let d = scratch("pool with space");
    let b = two(&d);
    let out = d.join("run");
    let o = run("pool", &b, &["--samples", "A,B"], &out);
    assert!(o.status.success(), "{}", err(&o));
    let pooled = d.join("run.pooled.bam");
    let n = Command::new("samtools").args(["view", "-c"]).arg(&pooled).output().unwrap();
    assert_eq!(String::from_utf8_lossy(&n.stdout).trim(), "3");
    let t0 = std::fs::metadata(&pooled).unwrap().modified().unwrap();
    std::thread::sleep(std::time::Duration::from_millis(1100));
    let o = run("pool", &b, &["--samples", "A,B"], &out);
    assert!(o.status.success() && err(&o).contains("reused"), "{}", err(&o));
    assert_eq!(std::fs::metadata(&pooled).unwrap().modified().unwrap(), t0);
}

#[test]
fn one_bam_never_enters_the_multi_sample_path() {
    let d = scratch("single");
    bam(&d.join("a.bam"), &["r1"], SQ);
    // `pool` is not a stage of the single-sample driver
    let o = run("pool", d.join("a.bam").to_str().unwrap(), &[], &d.join("run"));
    assert_eq!(o.status.code(), Some(2));
    assert!(err(&o).contains("unknown stage pool"), "{}", err(&o));
    assert!(!d.join("run.samples.log").exists());
}

#[test]
fn a_shared_read_name_in_big_bams_still_gets_the_message() {
    // > a pipe buffer of names: the first duplicate must not end the check by SIGPIPE (review finding 1)
    let d = scratch("dupbig");
    let a: Vec<String> = (0..20000).map(|i| format!("read_{i:06}_with_a_long_name_to_fill_the_pipe")).collect();
    let ar: Vec<&str> = a.iter().map(|s| s.as_str()).collect();
    bam(&d.join("a.bam"), &ar, SQ);
    bam(&d.join("b.bam"), &[ar[0]], SQ);
    let b = format!("{},{}", d.join("a.bam").display(), d.join("b.bam").display());
    let o = run("pool", &b, &[], &d.join("run"));
    assert_eq!(o.status.code(), Some(2), "{}", err(&o));
    assert!(err(&o).contains("in a and b"), "{}", err(&o));
}

#[test]
fn the_copy_table_keeps_columns_when_a_sample_has_no_quant() {
    // review finding 2: a missing quant file must give that sample zeros, not shift the next sample's numbers
    let d = scratch("copytable");
    std::fs::create_dir_all(d.join("run.samples")).unwrap();
    let h = "family_id\tcopy_index\tcopy_tid\tcopy_chrom\tabundance\tn_reads_hard\n";
    std::fs::write(d.join("run.samples/C.assign.quant.tsv"), format!("{h}F1\t0\tt0\tc1\t0.75\t9\n")).unwrap();
    let o = Command::new("bash")
        .arg(driver().replace("rustle_pipeline.sh", "rustle_samples.sh"))
        .args(["copy-table", "--samples", "A,B,C", "--out"])
        .arg(d.join("run"))
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", err(&o));
    let t = std::fs::read_to_string(d.join("run.copy_counts.tsv")).unwrap();
    assert_eq!(
        t,
        "family_id\tcopy_index\tcopy_tid\tA_reads\tA_abundance\tB_reads\tB_abundance\tC_reads\tC_abundance\n\
         F1\t0\tt0\t0\t0\t0\t0\t9\t0.75\n"
    );
}

#[test]
fn a_family_a_sample_skipped_is_na_not_zero_in_the_copy_table() {
    // round-12 audit: --max-window-records runs on each sample's own reads, so one sample can skip a family another
    // assigns; its missing rows are "not assigned", not 0 reads
    let d = scratch("copytable_skip");
    std::fs::create_dir_all(d.join("run.samples")).unwrap();
    let h = "family_id\tcopy_index\tcopy_tid\tcopy_chrom\tabundance\tn_reads_hard\n";
    std::fs::write(d.join("run.samples/B.assign.quant.tsv"), format!("{h}F1\t0\tt0\tc1\t0.75\t9\nF2\t0\tt1\tc1\t1\t4\n")).unwrap();
    std::fs::write(d.join("run.samples/A.assign.quant.tsv"), format!("{h}F2\t0\tt1\tc1\t1\t5\n")).unwrap();
    std::fs::write(d.join("run.samples/A.assign.skipped.txt"), "F1\n").unwrap();
    let o = Command::new("bash")
        .arg(driver().replace("rustle_pipeline.sh", "rustle_samples.sh"))
        .args(["copy-table", "--samples", "A,B", "--out"])
        .arg(d.join("run"))
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", err(&o));
    let t = std::fs::read_to_string(d.join("run.copy_counts.tsv")).unwrap();
    assert_eq!(
        t,
        "family_id\tcopy_index\tcopy_tid\tA_reads\tA_abundance\tB_reads\tB_abundance\n\
         F2\t0\tt1\t5\t1\t4\t1\n\
         F1\t0\tt0\tNA\tNA\t9\t0.75\n"
    );
}

/// `all` with a stub driver and a stub `utilities` beside a copy of the script: `all --to families` on the pool, then the count table,
/// then one assign per sample; a failed sample ends the run but the count table is already there (audit 2026-12-13).
#[test]
fn all_runs_the_stages_in_order_and_keeps_the_counts_when_a_sample_fails() {
    let d = scratch("all_stub");
    let b = two(&d);
    let tools = d.join("tools");
    std::fs::create_dir_all(d.join("bin")).unwrap();
    std::fs::create_dir_all(&tools).unwrap();
    std::fs::copy(driver().replace("rustle_pipeline.sh", "rustle_samples.sh"), tools.join("rustle_samples.sh")).unwrap();
    std::fs::write(
        tools.join("rustle_pipeline.sh"),
        "st=$1; shift; while [ $# -gt 0 ]; do [ \"$1\" = --out ] && o=$2; shift; done\n\
         echo \"$st $(basename \"$o\")\" >> \"$STUB_LOG\"; [ \"$st\" != all ] || echo x > \"$o.gtf\"\n\
         [ \"$st $(basename \"$o\")\" != \"${STUB_FAIL:-}\" ]\n",
    )
    .unwrap();
    let util = d.join("bin/rustle");
    std::fs::write(&util, format!("#!/bin/bash\ncase $1 in bam-*) exec '{}' \"$@\";; esac\ncase \"$*\" in *--share-ties*) echo \"$1 shared\";; *) echo \"$1\";; esac >> \"$STUB_LOG\"; while [ $# -gt 0 ]; do [ \"$1\" = --out ] && echo n > \"$2\"; shift; done\n", env!("CARGO_BIN_EXE_rustle"))).unwrap();
    assert!(Command::new("chmod").arg("+x").arg(&util).status().unwrap().success());
    let go = |fail: &str, ties: &str, out: &Path| {
        let log = d.join(format!("{}.log", out.file_name().unwrap().to_string_lossy()));
        let o = Command::new("bash")
            .arg(tools.join("rustle_samples.sh"))
            .args(["all", "--bam", &b, "--samples", "A,B", "--fasta", "g.fa", "--out"])
            .arg(out)
            .arg("--bin")
            .arg(d.join("bin"))
            .env("TMPDIR", &d)
            .env("STUB_LOG", &log)
            .env("STUB_FAIL", fail)
            .env("RUSTLE_OFF", ties)
            .output()
            .unwrap();
        (o, std::fs::read_to_string(&log).unwrap_or_default())
    };
    let (o, log) = go("", "", &d.join("ok"));
    assert!(o.status.success(), "{}", err(&o));
    assert_eq!(log.lines().collect::<Vec<_>>(), ["check-bam", "check-bam", "all ok", "sample-counts shared", "assign A", "assign B"]); // the long-read check runs once per sample BAM
    assert!(d.join("ok.copy_counts.tsv").exists());
    let (o, log) = go("assign A", "gtf-share-ties", &d.join("bad"));
    assert!(!o.status.success());
    assert_eq!(log.lines().last(), Some("assign A"), "{log}");
    assert!(log.lines().any(|l| l == "sample-counts"), "{log}"); // RUSTLE_OFF=gtf-share-ties
    assert!(d.join("bad.counts.tsv").exists() && !d.join("bad.copy_counts.tsv").exists());
}

/// A stage called by name does not write beside a running `all` of the same prefix; two such stages do not stop each other.
#[test]
fn a_named_stage_waits_for_no_one_but_refuses_beside_a_writer() {
    let d = scratch("lock");
    bam(&d.join("a.bam"), &["r1"], SQ);
    std::fs::write(d.join("g.fa"), ">c1\nACGT\n").unwrap();
    let go = |how: &str, stage: &str| {
        let o = Command::new("flock").args([how, "-n"]).arg(d.join("x.lock")).arg("bash").arg(driver()).args([stage, "--bam"]).arg(d.join("a.bam")).arg("--fasta").arg(d.join("g.fa")).arg("--out").arg(d.join("x"))
            .env("RUSTLE_BIN", Path::new(env!("CARGO_BIN_EXE_rustle")).parent().unwrap()).env("TMPDIR", &d).output().unwrap();
        (o.status.code(), err(&o))
    };
    // families writes alone, copies beside another stage called by name (the lock had moved into the realign question: never taken)
    for (how, stage, refused) in [("-x", "copies", true), ("-x", "families", true), ("-s", "families", true), ("-s", "copies", false)] {
        let (rc, e) = go(how, stage);
        assert_eq!(rc == Some(2) && e.contains("another run is writing"), refused, "{how} {stage}: {e}");
    }
}

/// Two runs on one prefix: the second stops before it writes the pooled BAM (the lock was taken only after the pool).
#[test]
fn a_second_multi_sample_run_stops_before_the_pool() {
    let d = scratch("pool_lock");
    let b = two(&d);
    let o = Command::new("flock").args(["-x", "-n"]).arg(d.join("x.lock")).arg("bash").arg(driver()).args(["pool", "--bam", &b, "--out"]).arg(d.join("x"))
        .env("RUSTLE_BIN", Path::new(env!("CARGO_BIN_EXE_rustle")).parent().unwrap()).env("TMPDIR", &d).output().unwrap();
    assert_eq!(o.status.code(), Some(2), "{}", err(&o));
    assert!(err(&o).contains("another run is writing") && !d.join("x.pooled.bam").exists(), "{}", err(&o));
}

/// Missing indexes are made; a genome the reads were not aligned to, a file that is no BAM and an option without its value are said at once.
#[test]
fn the_usual_mistakes_are_named_at_the_start() {
    let d = scratch("mistakes");
    bam(&d.join("a.bam"), &["r1"], SQ);
    std::fs::remove_file(d.join("a.bam.bai")).unwrap();
    std::fs::write(d.join("other.fa"), ">c1\nACGT\n").unwrap();
    std::fs::write(d.join("no.bam"), "@r\nACGT\n+\nIIII\n").unwrap();
    let go = |args: &[&str]| {
        let o = Command::new("bash").arg(driver()).arg("assemble").args(args).current_dir(&d).env("RUSTLE_BIN", Path::new(env!("CARGO_BIN_EXE_rustle")).parent().unwrap()).env("TMPDIR", &d).env("RP_NO_PREFLIGHT", "1").output().unwrap();
        assert_eq!(o.status.code(), Some(2), "{}", err(&o));
        err(&o)
    };
    let e = go(&["--bam", "a.bam", "--fasta", "other.fa", "--out", "x"]);
    assert!(e.contains("aligned to another genome"), "{e}"); // c1 has 10,000 bases in the BAM, 4 here
    assert!(d.join("a.bam.bai").exists() && d.join("other.fa.fai").exists());
    let e = go(&["--bam", "no.bam", "--fasta", "other.fa", "--out", "x"]);
    assert!(e.contains("is it a BAM"), "{e}");
    let e = go(&["--bam", "a.bam", "--fasta", "other.fa", "--out"]);
    assert!(e.contains("--out: unknown argument, or its value is missing"), "{e}");
}
