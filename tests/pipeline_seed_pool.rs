//! `tools/rustle_pipeline.sh`: which alignments seed the assembly (the seeding pool), and what the switch passes down.
//!
//! The whole driver runs its `assemble` stage against stub `copy_assign` / `as_table` binaries (`--bin`) that record the
//! three environment variables the Rust side reads (`RUSTLE_GTF_SECONDARY`, `RUSTLE_GTF_SECONDARY_AS_RATIO`,
//! `RUSTLE_GTF_SECONDARY_AS_TABLE`) and the argument list. What is checked is the decision the driver makes, so nothing here
//! needs a genome or a BAM.
//!
//! 2026-10-07: the pool became a switch, `--seed-pool primary|good|all` (+ `--seed-as-ratio R` for `good`), so the effect of
//! the choice can be shown on one command line. Before, `good` was the only non-primary pool the driver could ask for and
//! `all` needed a hand-written `RUSTLE_GTF_SECONDARY=1` call of `copy_assign`. The default (`good`, ratio 0.98, the AS
//! table) and both legacy flags must keep their exact meaning.

use std::path::{Path, PathBuf};
use std::process::Command;

use crate::common;
use common::driver;

const COPY_ASSIGN_STUB: &str = r#"#!/bin/bash
# the driver asks `--help` to see whether the binary has --polish-reasons: this stub has not, and the question is no run
[ "${1:-}" != --help ] || exit 0
out=""; args=("$@")
while [ $# -gt 0 ]; do case "$1" in --out) out=$2; shift 2;; *) shift;; esac; done
case "${STUB_WARN:-}" in
  "") ;;
  # the line the binary prints when a table is from another BAM (src/family.rs, stream-pass1), as it prints it
  other_bam) echo "[stream-pass1] chr1:0-248387328: 99581 secondary record(s) below 0.98 x genome-wide best AS dropped; 17 kept with NO table entry — WARNING: the table may come from a different BAM" >&2;;
  # a warning that has nothing to do with the table
  benign) echo "[as-table] WARNING: could not write the binary sidecar /x/run.molecules.tsv.asbin: Permission denied" >&2;;
  *) echo "[as-table] WARNING: the best-AS table is empty: table IGNORED (region-local AS-tie rule applies)" >&2;;
esac
# one write: two runs side by side (the floor-1 run beside the main one) must not interleave their three lines
printf 'copy_assign sec=%s ratio=%s table=%s\nargv %s\nargc %s\n' "${RUSTLE_GTF_SECONDARY-unset}" "${RUSTLE_GTF_SECONDARY_AS_RATIO-unset}" "${RUSTLE_GTF_SECONDARY_AS_TABLE-unset}" "${args[*]}" "${#args[@]}" >> "$STUB_LOG"
if [ -n "${STUB_FAIL_BASE:-}" ]; then case "$out" in *final_run) echo $$ > "$STUB_LOG.layered.pid"; sleep 30 ;; *) for _ in $(seq 200); do [ -s "$STUB_LOG.layered.pid" ] && break; sleep 0.05; done; exit 3 ;; esac; fi
printf 'chr1\tstub\ttranscript\t1\t100\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n' > "$out.gtf"
"#;

const AS_TABLE_STUB: &str = r#"#!/bin/bash
bam=""; out=""
while [ $# -gt 0 ]; do case "$1" in --bam) bam=$2; shift 2;; --out) out=$2; shift 2;; *) shift;; esac; done
echo as_table >> "$STUB_LOG"
printf 'bam=%s\tbam_bytes=%s\tstub\n' "$(readlink -f "$bam")" "$(stat -Lc %s "$bam")" > "$out"
"#;

struct Run {
    code: i32,
    stdout: String,
    stderr: String,
    /// the stub's records, one per line
    log: Vec<String>,
    /// the three seeding variables and nothing else, as the stub `copy_assign` saw them
    seen: String,
    argv: String,
    /// the number of words copy_assign got (a leaked IFS would split the option strings differently)
    argc: usize,
    /// whether `as_table` ran
    as_table_ran: bool,
}

fn write_exec(path: &Path, text: &str) {
    std::fs::write(path, text).expect("write stub");
    use std::os::unix::fs::PermissionsExt;
    std::fs::set_permissions(path, std::fs::Permissions::from_mode(0o755)).expect("chmod stub");
}

/// The FASTA index every case gets unless it asks for none: two contigs, the second with the length of CHM13 chr16.
const FAI: &str = "chr1\t248387328\t7\t80\t81\nchr16\t96330374\t252000000\t80\t81\n";

/// The scratch directory of a case (the helper empties it first).
fn case_dir(tag: &str) -> PathBuf {
    // the driver records resolved paths (readlink -f), so resolve a symlinked target directory here too
    common::scratch().join("pipeline_seed_pool").join(tag)   // resolved there
}

/// Run `assemble` with `flags`. `env` is added to an otherwise empty environment (PATH only), so an exported
/// `RUSTLE_*` of the machine cannot reach the driver unless the test puts it there.
fn assemble(tag: &str, flags: &[&str], env: &[(&str, &str)]) -> Run {
    assemble_with(tag, flags, env, Some(FAI), &|_| {})
}

/// `assemble` with the FASTA index (None: no index at all) and a hook that runs once the case directory exists.
fn assemble_with(tag: &str, flags: &[&str], env: &[(&str, &str)], fai: Option<&str>, setup: &dyn Fn(&Path)) -> Run {
    let dir = case_dir(tag);
    let _ = std::fs::remove_dir_all(&dir);
    let bin = dir.join("bin");
    std::fs::create_dir_all(&bin).expect("create scratch dir");
    write_exec(&bin.join("copy_assign"), COPY_ASSIGN_STUB);
    write_exec(&bin.join("as_table"), AS_TABLE_STUB);
    common::stub_rustle(&bin);
    let (bam, fasta, out) = (dir.join("reads.bam"), dir.join("g.fa"), dir.join("run"));
    std::fs::write(&bam, "").unwrap();
    std::fs::write(dir.join("reads.bam.bai"), "x").unwrap();
    std::fs::write(&fasta, "").unwrap();
    if let Some(fai) = fai {
        std::fs::write(dir.join("g.fa.fai"), fai).unwrap();
    }
    setup(&dir);
    let stub_log = dir.join("stub.log");
    let mut cmd = Command::new("bash");
    cmd.arg(driver())
        .arg("assemble")
        .args(["--bam", bam.to_str().unwrap(), "--fasta", fasta.to_str().unwrap(), "--out", out.to_str().unwrap()])
        .args(["--bin", bin.to_str().unwrap(), "--no-cache"])
        .args(flags)
        .env_clear()
        .env("PATH", std::env::var("PATH").unwrap_or_default())
        .env("TMPDIR", &dir)
        .env("STUB_LOG", &stub_log)
        // the layered PREFIX.final.gtf run is a second, parallel copy_assign that writes the same stub log: these tests
        // read the first run's record, so it is off unless a test asks for it (pipeline_driver_dispatch covers it)
        .env("RUSTLE_ASSEMBLY_LAYERS", "off")
        // the short-exon repair (row 1878, default of `assemble` named alone) needs `utilities` and a real BAM:
        // off here unless a test asks for it
        .env("RUSTLE_SHORTEXONS", "0");
    for (k, v) in env {
        cmd.env(k, v);
    }
    let o = cmd.output().expect("bash failed to spawn");
    let log: Vec<String> = std::fs::read_to_string(&stub_log).unwrap_or_default().lines().map(String::from).collect();
    let seen = log.iter().find(|l| l.starts_with("copy_assign ")).cloned().unwrap_or_default();
    let argv = log.iter().find(|l| l.starts_with("argv ")).cloned().unwrap_or_default();
    let argc = log.iter().find_map(|l| l.strip_prefix("argc ")).and_then(|n| n.parse().ok()).unwrap_or(0);
    Run {
        code: o.status.code().unwrap_or(-1),
        stdout: String::from_utf8_lossy(&o.stdout).into_owned(),
        stderr: String::from_utf8_lossy(&o.stderr).into_owned(),
        as_table_ran: log.iter().any(|l| l == "as_table"),
        log,
        seen: seen.replace(&dir.to_string_lossy().to_string(), "<dir>"),
        argv: argv.replace(&dir.to_string_lossy().to_string(), "<dir>"),
        argc,
    }
}

const GOOD: &str = "copy_assign sec=1 ratio=0.99 table=<dir>/reads.bam.as_table.tsv";
const PRIMARY: &str = "copy_assign sec=unset ratio=unset table=unset";
const ALL: &str = "copy_assign sec=1 ratio=unset table=unset";

// ---- the short-exon repair is part of `assemble` (row 1878, user 2026-11-22) ----

/// Stands in for `utilities`: `short-exons BAM FASTA OUT.bam PREFIX THREADS` writes the rewritten BAM; every other command fails.
const REPAIR_STUB: &str = r#"#!/bin/bash
[ "$1" = short-exons ] || exit 1
[ "${2:-}" != --help ] || exit 0
[ "${STUB_REPAIR_FAILS:-}" = 1 ] && exit 3; echo rewritten > "$4"; echo "3 short-exon units, 7 reads rewritten"
"#;

#[test]
fn assemble_repairs_short_exons_first_and_assembles_the_rewritten_reads_once() {
    let env = [("RUSTLE_SHORTEXONS", "1"), ("RUSTLE_PTC", "0")];
    let r = assemble_with("shortexons_on", &[], &env, Some(FAI), &|d| write_exec(&d.join("bin/utilities"), REPAIR_STUB));
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert!(r.argv.contains("--bam <dir>/run.shortexons.d/reads.bam"), "copy_assign reads the rewritten BAM: {}", r.argv);
    assert_eq!(r.log.iter().filter(|l| l.starts_with("argv ")).count(), 1, "one assembly, not two: {:?}", r.log);
    assert!(!case_dir("shortexons_on").join("run.shortexons.d").exists(), "the BAM copy is removed at the end");
    assert!(r.stderr.contains("3 short-exon units"), "{}", r.stderr);
    let env = [("RUSTLE_SHORTEXONS", "1"), ("RUSTLE_PTC", "0"), ("RUSTLE_SHORTEXONS_KEEP", "1")];
    let r = assemble_with("shortexons_on", &[], &env, Some(FAI), &|d| write_exec(&d.join("bin/utilities"), REPAIR_STUB));
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert!(case_dir("shortexons_on").join("run.shortexons.d/reads.bam").exists(), "RUSTLE_SHORTEXONS_KEEP=1 keeps the BAM copy for the floor-1 runs");
}

#[test]
fn a_failed_repair_stops_assemble_and_names_the_switch_and_a_bad_value_is_refused() {
    let env = [("RUSTLE_SHORTEXONS", "1"), ("RUSTLE_PTC", "0"), ("STUB_REPAIR_FAILS", "1")];
    let r = assemble_with("shortexons_fail", &[], &env, Some(FAI), &|d| write_exec(&d.join("bin/utilities"), REPAIR_STUB));
    assert_eq!(r.code, 1, "{}", r.stderr);
    assert!(r.stderr.contains("RUSTLE_SHORTEXONS=0 assembles without it"), "{}", r.stderr);
    assert!(r.argv.is_empty(), "nothing is assembled after a failed repair: {}", r.argv);
    let r = assemble("shortexons_bad", &[], &[("RUSTLE_SHORTEXONS", "2")]);
    assert_eq!(r.code, 2, "{}", r.stderr);
    assert!(r.stderr.contains("RUSTLE_SHORTEXONS must be 0 or 1"), "{}", r.stderr);
}

// ---- the default and the legacy flags keep their meaning (these passed before the switch existed) ----

#[test]
fn assemble_alone_seeds_with_primaries_and_the_good_pool_is_ratio_098_with_the_as_table() {
    // register 1812: `assemble` on its own seeds with primary alignments unless a pool is named
    let r = assemble("default", &[], &[]);
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert_eq!(r.seen, PRIMARY);
    assert!(!r.as_table_ran, "the primary pool needs no AS table");
    let r = assemble("default_good", &["--seed-pool", "good"], &[]);
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert_eq!(r.seen, GOOD);
    assert!(r.as_table_ran, "the good pool needs the genome-wide best-AS table");
}

#[test]
fn no_seed_secondaries_is_the_primary_pool() {
    let r = assemble("legacy_primary", &["--no-seed-secondaries"], &[]);
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert_eq!(r.seen, PRIMARY);
    assert!(!r.as_table_ran, "the primary pool needs no AS table");
}

#[test]
fn seed_secondaries_is_the_good_pool() {
    let r = assemble("legacy_good", &["--no-seed-secondaries", "--seed-secondaries"], &[]);
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert_eq!(r.seen, GOOD);
}

// ---- the switch ----

#[test]
fn seed_pool_primary_sets_nothing_and_skips_the_as_table() {
    let r = assemble("pool_primary", &["--seed-pool", "primary"], &[]);
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert_eq!(r.seen, PRIMARY);
    assert!(!r.as_table_ran);
}

#[test]
fn seed_pool_all_admits_every_secondary_with_no_ratio_and_no_table() {
    let r = assemble("pool_all", &["--seed-pool", "all"], &[]);
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert_eq!(r.seen, ALL);
    assert!(!r.as_table_ran, "the all pool filters nothing, so it needs no AS table");
}

#[test]
fn seed_pool_good_is_the_default_spelled_out() {
    let r = assemble("pool_good", &["--seed-pool", "good"], &[]);
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert_eq!(r.seen, GOOD);
    assert!(r.as_table_ran);
}

#[test]
fn seed_as_ratio_sets_the_width_of_the_good_pool() {
    let r = assemble("ratio", &["--seed-pool", "good", "--seed-as-ratio", "0.90"], &[]);
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert_eq!(r.seen, "copy_assign sec=1 ratio=0.90 table=<dir>/reads.bam.as_table.tsv");
    let r1 = assemble("ratio_one", &["--seed-as-ratio", "1"], &[]);
    assert_eq!(r1.code, 0, "{}", r1.stderr);
    assert_eq!(r1.seen, "copy_assign sec=1 ratio=1 table=<dir>/reads.bam.as_table.tsv", "the ratio alone keeps the default pool (good)");
}

#[test]
fn only_the_environment_the_pool_needs_differs_the_argument_list_is_the_same() {
    let base = assemble("argv_default", &[], &[]).argv;
    assert!(base.contains("--assemble-only") && base.contains("--bridge-regroup"), "{base}");
    for (tag, flags) in [
        ("argv_primary", vec!["--seed-pool", "primary"]),
        ("argv_all", vec!["--seed-pool", "all"]),
        ("argv_ratio", vec!["--seed-as-ratio", "0.9"]),
        ("argv_legacy", vec!["--no-seed-secondaries"]),
    ] {
        assert_eq!(assemble(tag, &flags, &[]).argv, base, "{flags:?}");
    }
}

#[test]
fn an_exported_secondary_variable_cannot_leak_into_the_primary_pool() {
    let polluted = [
        ("RUSTLE_GTF_SECONDARY", "1"),
        ("RUSTLE_GTF_SECONDARY_AS_RATIO", "0.5"),
        ("RUSTLE_GTF_SECONDARY_AS_TABLE", "/nonexistent.tsv"),
    ];
    let r = assemble("leak_primary", &["--seed-pool", "primary"], &polluted);
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert_eq!(r.seen, PRIMARY, "the pool the flag names is the pool the binary gets");
    let r = assemble("leak_all", &["--seed-pool", "all"], &polluted);
    assert_eq!(r.seen, ALL, "an exported ratio or table must not narrow the all pool");
}

#[test]
fn the_pool_can_come_from_the_environment_and_a_flag_wins() {
    let r = assemble("env_pool", &[], &[("RUSTLE_SEED_POOL", "all")]);
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert_eq!(r.seen, ALL);
    let r = assemble("flag_over_env", &["--seed-pool", "primary"], &[("RUSTLE_SEED_POOL", "all")]);
    assert_eq!(r.seen, PRIMARY);
    let r = assemble("env_ratio", &["--seed-pool", "good"], &[("RUSTLE_SEED_AS_RATIO", "0.95")]);
    assert_eq!(r.seen, "copy_assign sec=1 ratio=0.95 table=<dir>/reads.bam.as_table.tsv");
    // an exported ratio is a default for the good pool, not an error for the others
    let r = assemble("env_ratio_primary", &["--seed-pool", "primary"], &[("RUSTLE_SEED_AS_RATIO", "0.95")]);
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert_eq!(r.seen, PRIMARY);
}

/// Audit 2026-12-03: inside `all`, the floor-1 run of the assemble child's one-read step takes the family ratio (0.98), the one
/// `multicopy` and `oneread` ask for, so one floor-1 assembly serves all three (f1_settings holds the ratio). The main
/// assembly keeps the 0.99 of 2026-12-01.
#[test]
fn the_one_read_floor_run_of_all_takes_the_family_ratio() {
    let r = assemble("f1_family_ratio", &["--seed-pool", "good"], &[("RP_ALL", "1"), ("RP_ONELOCI", "1")]);
    assert_eq!(r.seen, GOOD, "{}", r.stderr);
    let runs: Vec<&String> = r.log.iter().filter(|l| l.starts_with("copy_assign ")).collect();
    assert!(runs.len() >= 2 && runs[1].contains("ratio=0.98"), "the floor-1 run: {runs:?}\n{}", r.stderr);
}

#[test]
fn the_pool_is_named_in_the_log() {
    for (tag, flags, want) in [
        ("log_default", vec![], "seeding pool: primary"),
        ("log_good", vec!["--seed-pool", "good"], "seeding pool: good (AS >= 0.99 x the molecule's genome-wide best)"),
        ("log_primary", vec!["--seed-pool", "primary"], "seeding pool: primary"),
        ("log_all", vec!["--seed-pool", "all"], "seeding pool: all"),
        ("log_ratio", vec!["--seed-as-ratio", "0.9"], "seeding pool: good (AS >= 0.9 x the molecule's genome-wide best)"),
    ] {
        let r = assemble(tag, &flags, &[]);
        assert_eq!(r.code, 0, "{tag}: {}", r.stderr);
        assert!(r.stderr.contains(want), "{tag}: wanted '{want}' in\n{}", r.stderr);
    }
}

// ---- refusals: a wrong spelling must not quietly run another pool ----

#[test]
fn a_bad_pool_or_ratio_is_refused_with_status_2_and_nothing_runs() {
    let cases: [(&str, Vec<&str>, Vec<(&str, &str)>, &str); 17] = [
        ("bad_pool", vec!["--seed-pool", "secondary"], vec![], "must be primary, good, own or all"),
        ("bad_env_pool", vec![], vec![("RUSTLE_SEED_POOL", "Good")], "must be primary, good, own or all"),
        ("ratio_zero", vec!["--seed-as-ratio", "0"], vec![], "number in (0, 1]"),
        ("ratio_big", vec!["--seed-as-ratio", "1.5"], vec![], "number in (0, 1]"),
        ("ratio_text", vec!["--seed-as-ratio", "abc"], vec![], "number in (0, 1]"),
        ("ratio_env_bad", vec![], vec![("RUSTLE_SEED_AS_RATIO", "2")], "number in (0, 1]"),
        ("ratio_with_primary", vec!["--seed-pool", "primary", "--seed-as-ratio", "0.9"], vec![], "only the good pool"),
        ("ratio_with_all", vec!["--seed-as-ratio", "0.9", "--seed-pool", "all"], vec![], "only the good pool"),
        ("ratio_with_own", vec!["--seed-pool", "own", "--seed-as-ratio", "0.9"], vec![], "only the good pool"),
        ("own_bad_mapq", vec!["--seed-pool", "own"], vec![("RUSTLE_SEED_OWN_MAPQ", "x")], "RUSTLE_SEED_OWN_MAPQ must be a whole number"),
        ("bad_metric", vec!["--seed-metric", "xs"], vec![], "must be as or ms"),
        ("bad_metric_env", vec![], vec![("RUSTLE_SEED_METRIC", "AS")], "must be as or ms"),
        ("bad_ties", vec!["--seed-ties", "every"], vec![], "must be strict, all or gated"),
        ("bad_min_mapq", vec![], vec![("RUSTLE_SEED_MIN_MAPQ", "x")], "RUSTLE_SEED_MIN_MAPQ must be a whole number"),
        ("bad_tie_gap", vec![], vec![("RUSTLE_SEED_TIE_GAP", "-1")], "RUSTLE_SEED_TIE_GAP must be a whole number"),
        ("bad_repick", vec![], vec![("RUSTLE_SEED_REPICK", "yes")], "RUSTLE_SEED_REPICK must be 0 or 1"),
        ("repick_without_strict", vec!["--seed-ties", "all"], vec![("RUSTLE_SEED_REPICK", "1")], "RUSTLE_SEED_REPICK=1 needs --seed-ties strict"),
    ];
    for (tag, flags, env, want) in cases {
        let r = assemble(tag, &flags, &env);
        assert_eq!(r.code, 2, "{tag}: {}", r.stderr);
        assert!(r.stderr.contains(want), "{tag}: wanted '{want}' in\n{}", r.stderr);
        assert!(r.log.is_empty(), "{tag}: ran {:?}", r.log);
        assert!(r.stdout.is_empty(), "{tag}: {}", r.stdout);
    }
}

// ---- the resume key of `merged` must tell the pools apart (and keep the default's key as it was) ----

/// The driver's own `merged_env` function: from the line that starts `merged_env()` to the first line that ends it.
fn merged_env_block() -> String {
    let text = std::fs::read_to_string(driver()).expect("read the driver");
    let lines: Vec<&str> = text.lines().collect();
    let start = lines.iter().position(|l| l.starts_with("merged_env()")).expect("the driver has no merged_env");
    // a one-line definition ends on its own line; a longer one at the first line that is a lone `}`
    let len = if lines[start].trim_end().ends_with('}') {
        0
    } else {
        lines[start..].iter().position(|l| *l == "}").expect("merged_env has no closing brace at column 0")
    };
    lines[start..=start + len].join("\n")
}

fn merged_env(pool: &str, ratio: &str) -> String {
    merged_env_for(pool, ratio, "")
}

fn merged_env_for(pool: &str, ratio: &str, contig: &str) -> String {
    let dir = case_dir("merged_env");
    std::fs::create_dir_all(&dir).unwrap();
    let (bam, fasta) = (dir.join("reads.bam"), dir.join("g.fa"));
    // written once: the key holds the inputs' time (audit 2026-12-07), and two keys of one test are compared
    for f in [&bam, &fasta] {
        if !f.exists() {
            std::fs::write(f, "").unwrap();
        }
    }
    let script = format!(
        "set -euo pipefail\nBAM=$1; FASTA=$2; THREADS=4; SEED_POOL=$3; SEED_RATIO=$4; CONTIG=$5; BRIDGE_MODE=f1v2\n{}\nmerged_env\n",
        merged_env_block()
    );
    let o = Command::new("bash")
        .arg("-c")
        .arg(script)
        .arg("merged_env")
        .arg(&bam)
        .arg(&fasta)
        .arg(pool)
        .arg(ratio)
        .arg(contig)
        .output()
        .expect("bash failed to spawn");
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    String::from_utf8_lossy(&o.stdout).replace(&dir.to_string_lossy().to_string(), "<dir>")
}

#[test]
fn the_merged_resume_key_of_the_default_and_of_primary_is_unchanged() {
    // the lines the driver wrote before the switch, then (audit 2026-12-07) the size and time of both inputs: a BAM or FASTA
    // replaced under the same path must not be taken for the one a finished run read; last (2026-12-28) the family step, written although
    // off is the default: a record without the line is from the time when it was on, and that run must be redone; and (2026-12-29) the
    // misalignment filter, for the same reason
    for (pool, sec) in [("good", 1), ("primary", 0)] {
        let k = merged_env(pool, "0.98");
        let head = format!("bam=<dir>/reads.bam\nfasta=<dir>/g.fa\nthreads=4\nseed_sec={sec}\nbridge=f1v2\n");
        let rest: Vec<&str> = k.strip_prefix(head.as_str()).unwrap_or_else(|| panic!("{k}")).lines().collect();
        assert!(rest.len() == 8 && rest[0].starts_with("bam_stat 0 ") && rest[1].starts_with("fasta_stat 0 ") && rest[2] == "family_members=0" && rest[3] == "misaligned=1" && rest[4] == "contained=1" && rest[5] == "separate_loci=1" && rest[6] == "primed_pieces=1" && rest[7] == "unspanned=1", "{k}");
    }
}

#[test]
fn the_merged_resume_key_tells_all_and_other_ratios_apart() {
    let default = merged_env("good", "0.98");
    let all = merged_env("all", "0.98");
    let wide = merged_env("good", "0.90");
    assert_ne!(all, default, "a finished good-pool run must not stand in for an all-pool run");
    assert!(all.contains("seed_pool=all"), "{all}");
    assert_ne!(wide, default, "a finished 0.98 run must not stand in for a 0.90 run");
    assert!(wide.contains("seed_ratio=0.90"), "{wide}");
    assert_ne!(all, wide);
}

// ---- the scope of the assemble stage and the table of the good pool (2026-10-07, for one-contig pool comparisons) ----

#[test]
fn without_a_contig_the_assembly_is_genome_wide() {
    let r = assemble("scope_default", &[], &[]);
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert!(r.argv.contains(" --genome-wide ") && !r.argv.contains("--region "), "{}", r.argv);
}

#[test]
fn contig_scopes_the_assembly_to_one_region_from_the_fasta_index() {
    let r = assemble("scope_contig", &["--contig", "chr16"], &[]);
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert!(r.argv.contains(" --region chr16:0-96330374 ") && !r.argv.contains("--genome-wide"), "{}", r.argv);
    assert_eq!(r.seen, PRIMARY, "the scope does not change the pool");
    assert!(r.stderr.contains("contig chr16 only"), "{}", r.stderr);
}

#[test]
fn an_unknown_contig_or_a_missing_fasta_index_is_refused_before_anything_runs() {
    let r = assemble("scope_unknown", &["--contig", "chrZ"], &[]);
    assert_eq!(r.code, 2, "{}", r.stderr);
    assert!(r.stderr.contains("chrZ") && r.stderr.contains("g.fa.fai"), "{}", r.stderr);
    assert!(r.log.is_empty(), "ran {:?}", r.log);
    let r = assemble_with("scope_no_fai", &["--contig", "chr16"], &[], None, &|_| {});
    assert_eq!(r.code, 2, "{}", r.stderr);
    assert!(r.stderr.contains("g.fa.fai"), "{}", r.stderr);
    assert!(r.log.is_empty(), "ran {:?}", r.log);
}

#[test]
fn as_table_names_the_table_the_good_pool_reads_and_builds_it_there_when_absent() {
    let table = case_dir("table_absent").join("shared").join("mol.tsv");
    let t = table.to_str().unwrap().to_string();
    let r = assemble_with("table_absent", &["--as-table", &t], &[], Some(FAI), &|d| std::fs::create_dir_all(d.join("shared")).unwrap());
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert!(r.as_table_ran, "absent table: build it");
    assert_eq!(r.seen, format!("copy_assign sec=1 ratio=0.99 table={}", t.replace(&case_dir("table_absent").to_string_lossy().to_string(), "<dir>")));
    assert!(table.exists(), "the table is written where --as-table says");
    // PREFIX.molecules.tsv stays the per-run name later tools read: a link to that table, not a second copy
    let link = case_dir("table_absent").join("run.molecules.tsv");
    assert!(link.symlink_metadata().unwrap().file_type().is_symlink(), "PREFIX.molecules.tsv is a link");
    assert_eq!(std::fs::canonicalize(&link).unwrap(), std::fs::canonicalize(&table).unwrap());
}

#[test]
fn an_as_table_built_for_this_bam_is_reused_and_one_for_another_bam_is_rebuilt() {
    let write = |name: &'static str, bam_of: fn(&Path) -> PathBuf| {
        move |d: &Path| {
            std::fs::create_dir_all(d.join("shared")).unwrap();
            std::fs::write(d.join("shared").join(name), format!("#as_table\tbam={}\tbam_bytes=0\trecords=1\tmolecules=1\n", bam_of(d).display())).unwrap();
        }
    };
    let same = |d: &Path| d.join("reads.bam");
    let other = |_: &Path| PathBuf::from("/some/other.bam");
    let t = case_dir("table_same").join("shared").join("mol.tsv");
    let r = assemble_with("table_same", &["--as-table", t.to_str().unwrap()], &[], Some(FAI), &write("mol.tsv", same));
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert!(!r.as_table_ran, "a table made from this BAM is reused");
    let t = case_dir("table_other").join("shared").join("mol.tsv");
    let r = assemble_with("table_other", &["--as-table", t.to_str().unwrap()], &[], Some(FAI), &write("mol.tsv", other));
    assert!(r.as_table_ran, "a table made from another BAM is rebuilt");
    // round-9 audit: the same path, but the BAM was replaced by a file of another size (its older mtime kept)
    let t = case_dir("table_resized").join("shared").join("mol.tsv");
    let setup = |d: &Path| {
        std::fs::create_dir_all(d.join("shared")).unwrap();
        let h = format!("#as_table\tbam={}\tbam_bytes=7\trecords=1\tmolecules=1\n", d.join("reads.bam").display());
        std::fs::write(d.join("shared").join("mol.tsv"), h).unwrap();
    };
    let r = assemble_with("table_resized", &["--as-table", t.to_str().unwrap()], &[], Some(FAI), &setup);
    assert!(r.as_table_ran, "a table made from a BAM of another size is rebuilt");
    // 2026-11-25: a NAMED table whose own BAM still exists is that BAM's live table: refused, and left as it was
    let t = case_dir("table_live").join("shared").join("mol.tsv");
    let live = |d: &Path| {
        std::fs::create_dir_all(d.join("shared")).unwrap();
        std::fs::write(d.join("shared/other.bam"), "x").unwrap();
        let h = format!("#as_table\tbam={}\tbam_bytes=1\trecords=1\tmolecules=1\n", d.join("shared/other.bam").display());
        std::fs::write(d.join("shared").join("mol.tsv"), h).unwrap();
    };
    let r = assemble_with("table_live", &["--as-table", t.to_str().unwrap()], &[], Some(FAI), &live);
    assert_eq!(r.code, 2, "{}", r.stderr);
    assert!(!r.as_table_ran && r.stderr.contains("not overwritten"), "{}", r.stderr);
    assert!(std::fs::read_to_string(&t).unwrap().contains("other.bam"), "the other BAM's table is untouched");
}

#[test]
fn the_other_pools_never_read_or_build_a_table_even_when_one_is_named() {
    for pool in ["primary", "all"] {
        let r = assemble(&format!("table_unused_{pool}"), &["--seed-pool", pool, "--as-table", "/nonexistent/mol.tsv"], &[]);
        assert_eq!(r.code, 0, "{pool}: {}", r.stderr);
        assert!(!r.as_table_ran, "{pool}");
    }
}

#[test]
fn the_merged_resume_key_records_the_contig() {
    let whole = merged_env_for("good", "0.98", "");
    assert_eq!(whole, merged_env("good", "0.98"));
    let one = merged_env_for("good", "0.98", "chr16");
    assert_ne!(one, whole, "a finished genome-wide run must not stand in for a one-contig run");
    assert!(one.contains("contig=chr16"), "{one}");
}

#[test]
fn several_contigs_become_a_regions_file_one_line_per_contig() {
    let r = assemble_with("scope_several", &["--contig", "chr1,chr16"], &[], Some(FAI), &|_| {});
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert!(r.argv.contains(" --regions <dir>/run.assemble_regions.txt ") && !r.argv.contains("--region ") && !r.argv.contains("--genome-wide"), "{}", r.argv);
    let text = std::fs::read_to_string(case_dir("scope_several").join("run.assemble_regions.txt")).expect("the regions file");
    assert_eq!(text, "chr1:0-248387328\nchr16:0-96330374\n");
    assert!(r.stderr.contains("contigs chr1,chr16 only"), "{}", r.stderr);
}

#[test]
fn one_unknown_contig_in_a_list_refuses_the_whole_call() {
    let r = assemble("scope_several_bad", &["--contig", "chr1,chrZ"], &[]);
    assert_eq!(r.code, 2, "{}", r.stderr);
    assert!(r.stderr.contains("chrZ"), "{}", r.stderr);
    assert!(r.log.is_empty(), "ran {:?}", r.log);
}

// ---- review findings of 2026-10-07 (independent verification wf_7800f946-0ac): edge cases the first tests missed ----

#[test]
fn a_ratio_that_would_admit_everything_is_refused_in_every_spelling() {
    for (i, bad) in ["0.0", ".0", "0.00", "00.5", "1.", "1e0", "-0.5", "0.98x", "", " 0.9"].iter().enumerate() {
        let r = assemble(&format!("ratio_bad_{i}"), &["--seed-as-ratio", bad], &[]);
        assert_eq!(r.code, 2, "'{bad}': {}", r.stderr);
        assert!(r.log.is_empty(), "'{bad}': ran {:?}", r.log);
    }
}

#[test]
fn an_as_table_made_for_a_bam_whose_name_extends_this_one_is_rebuilt() {
    let t = case_dir("table_prefix").join("shared").join("mol.tsv");
    let setup = |d: &Path| {
        std::fs::create_dir_all(d.join("shared")).unwrap();
        std::fs::write(d.join("shared").join("mol.tsv"), format!("#as_table\tbam={}2\tbam_bytes=0\trecords=1\tmolecules=1\n", d.join("reads.bam").display())).unwrap();
    };
    let r = assemble_with("table_prefix", &["--as-table", t.to_str().unwrap()], &[], Some(FAI), &setup);
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert!(r.as_table_ran, "reads.bam2 is another BAM than reads.bam: rebuild");
}

#[test]
fn the_contig_is_found_by_its_exact_name_whatever_the_order_of_the_index() {
    let fai = "chr10\t133797422\t7\t80\t81\nchr1\t248387328\t252000000\t80\t81\n";
    let r = assemble_with("scope_exact", &["--contig", "chr1"], &[], Some(fai), &|_| {});
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert!(r.argv.contains(" --region chr1:0-248387328 "), "{}", r.argv);
}

#[test]
fn an_empty_duplicated_or_odd_contig_list_is_refused_before_anything_runs() {
    for (i, bad) in ["", ",", "chr1,,chr16", "chr1,chr1", "chr1, chr16", "chr1,", ",chr16", "chr1:5-9"].iter().enumerate() {
        let r = assemble(&format!("contig_bad_{i}"), &["--contig", bad], &[]);
        assert_eq!(r.code, 2, "'{bad}': {}", r.stderr);
        assert!(r.log.is_empty(), "'{bad}': ran {:?}", r.log);
    }
}

#[test]
fn a_table_the_binary_ignores_fails_the_good_pool_instead_of_running_a_wider_one() {
    let r = assemble("table_ignored", &["--seed-pool", "good"], &[("STUB_WARN", "1")]);
    assert_eq!(r.code, 3, "{}", r.stderr);
    assert!(r.stderr.contains("table") && r.stderr.contains("IGNORED"), "{}", r.stderr);
    // the other pools use no table, so the line cannot matter to them
    for pool in ["primary", "all"] {
        let r = assemble(&format!("table_ignored_{pool}"), &["--seed-pool", pool], &[("STUB_WARN", "1")]);
        assert_eq!(r.code, 0, "{pool}: {}", r.stderr);
    }
}

// ---- second independent verification of 2026-10-07 (wf_f88e1d5c-a0d): what the first corrections left ----

#[test]
fn a_contig_name_that_looks_like_a_number_is_matched_as_a_string() {
    // awk compares two numeric-looking strings as numbers: '01', '1.0' and '1e0' all equal '1', and '010' equals '10'
    let fai = "01\t11\t7\t80\t81\n1\t248956422\t252000000\t80\t81\n2\t242193529\t500000000\t80\t81\n";
    let r = assemble_with("scope_numeric", &["--contig", "1"], &[], Some(fai), &|_| {});
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert!(r.argv.contains(" --region 1:0-248956422 "), "the length of '1', not of '01': {}", r.argv);
    let fai = "1\t248956422\t7\t80\t81\n10\t133797422\t252000000\t80\t81\n";
    for (i, other) in ["01", "1.0", "1e0", "+1", "001", "010"].iter().enumerate() {
        let r = assemble_with(&format!("scope_numeric_bad_{i}"), &["--contig", other], &[], Some(fai), &|_| {});
        assert_eq!(r.code, 2, "'{other}' is no contig of this index: {}", r.stderr);
        assert!(r.log.is_empty(), "'{other}': ran {:?}", r.log);
    }
}

#[test]
fn a_newline_or_a_return_in_the_contig_value_is_refused_not_cut_at_the_first_line() {
    for (i, bad) in ["chr1\nchr16", "\n", "chr1\n", "chr1,chr16\nxyz", "chr1\rchr16"].iter().enumerate() {
        let r = assemble(&format!("contig_nl_{i}"), &["--contig", bad], &[]);
        assert_eq!(r.code, 2, "{bad:?}: {}", r.stderr);
        assert!(r.log.is_empty(), "{bad:?}: ran {:?}", r.log);
    }
}

#[test]
fn a_colon_or_a_space_in_a_name_the_index_does_contain_is_still_refused() {
    // copy_assign splits a region at the first ':'; this is the case where the name check, not the lookup, has to refuse
    let fai = "HLA:1\t1000\t7\t80\t81\nchr 2\t2000\t2000\t80\t81\n";
    for (i, name) in ["HLA:1", "chr 2"].iter().enumerate() {
        let r = assemble_with(&format!("contig_odd_{i}"), &["--contig", name], &[], Some(fai), &|_| {});
        assert_eq!(r.code, 2, "'{name}': {}", r.stderr);
        assert!(r.stderr.contains("cannot be a region"), "'{name}': {}", r.stderr);
        assert!(r.log.is_empty(), "'{name}': ran {:?}", r.log);
    }
}

#[test]
fn the_contig_split_does_not_change_how_the_option_strings_reach_the_binary() {
    // --genome-wide is one word, --region NAME:0-LEN and --regions FILE are two; a field separator left set by the split of the
    // contig list would cut the unquoted polish options into different words
    let whole = assemble("argc_whole", &[], &[]);
    let one = assemble("argc_one", &["--contig", "chr16"], &[]);
    let two = assemble("argc_two", &["--contig", "chr1,chr16"], &[]);
    assert!(whole.argc > 10, "the stub saw {} words: {}", whole.argc, whole.argv);
    assert_eq!(one.argc, whole.argc + 1, "{} against {}", whole.argv, one.argv);
    assert_eq!(two.argc, one.argc, "{} against {}", one.argv, two.argv);
}

#[test]
fn a_table_from_another_bam_fails_the_good_pool_and_the_message_names_the_whole_cause() {
    // the line the binary really prints is 180 characters long; the message used to cut it inside the sentence that names the cause
    let r = assemble("table_other_bam", &["--seed-pool", "good"], &[("STUB_WARN", "other_bam")]);
    assert_eq!(r.code, 3, "{}", r.stderr);
    assert!(r.stderr.contains("the table may come from a different BAM"), "{}", r.stderr);
    assert!(r.stderr.contains("delete"), "the remedy must be one that works for a damaged table: {}", r.stderr);
}

#[test]
fn a_warning_that_has_nothing_to_do_with_the_table_does_not_fail_the_good_pool() {
    let r = assemble("table_benign", &["--seed-pool", "good"], &[("STUB_WARN", "benign")]);
    assert_eq!(r.code, 0, "{}", r.stderr);
}

/// Row 2603: the driver exports the single-exon defaults, so `merged_env` (every RUSTLE_ variable) records them and a run made
/// under the earlier default is redone; a value the user set, also an empty one, is kept.
#[test]
fn the_single_exon_defaults_are_exported_into_the_resume_record() {
    let src = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tools/rustle_pipeline.sh")).unwrap();
    let line = src.lines().find(|l| l.starts_with("export RUSTLE_FINAL_END_LAYERS=")).expect("exported at top level");
    let vars = |set: &str| -> String {
        let cmd = format!("unset RUSTLE_FINAL_END_LAYERS RUSTLE_MONO_RULE; {set}\n{line}\nenv | grep -E '^RUSTLE_(FINAL_END|MONO)' | sort");
        String::from_utf8(std::process::Command::new("bash").args(["-c", &cmd]).output().unwrap().stdout).unwrap()
    };
    assert_eq!(vars(""), "RUSTLE_FINAL_END_LAYERS=monomodel\nRUSTLE_MONO_RULE=fallback,either,nested,min200\n");
    assert_eq!(vars("RUSTLE_FINAL_END_LAYERS=none RUSTLE_MONO_RULE="), "RUSTLE_FINAL_END_LAYERS=none\nRUSTLE_MONO_RULE=\n");
    assert!(merged_env_block().contains("env | grep -E '^(RUSTLE|PSV)_'"));
}

/// The layered PREFIX.final.gtf run (2026-11-02): its argv adds the end layers to the first run's; a layer the environment
/// already set is not passed twice (clap rejects a repeated flag), and RUSTLE_POLISH_TSS=off keeps only the sub-chain layer.
#[test]
fn the_layered_run_adds_each_end_layer_once_and_needs_polish_tss() {
    let final_argv = |r: &Run| -> Vec<String> {
        r.log.iter().filter(|l| l.starts_with("argv ") && l.contains("final_run")).cloned().collect()
    };
    // row 2603 (2026-12-22): the default layered run has the sub-chain layer and the single-exon end clusters; the other two are opt-in
    let r = assemble("layers_default", &[], &[("RUSTLE_ASSEMBLY_LAYERS", "on")]);
    assert_eq!(r.code, 0, "{}", r.stderr);
    let f = final_argv(&r);
    assert_eq!(f.len(), 1, "{:?}", r.log);
    assert!(f[0].contains("--polish-subchain drop"), "{}", f[0]);
    assert!(f[0].contains("--mono-model cluster"), "{}", f[0]);
    for flag in ["--polish-tss-end", "--polish-tes-extend"] {
        assert!(!f[0].contains(flag), "{flag} is opt-in: {}", f[0]);
    }
    let r = assemble("layers_off", &[], &[("RUSTLE_ASSEMBLY_LAYERS", "on"), ("RUSTLE_FINAL_END_LAYERS", "none")]);
    assert_eq!(r.code, 0, "{}", r.stderr);
    let f = final_argv(&r);
    assert!(f[0].contains("--polish-subchain drop") && !f[0].contains("--mono-model"), "{}", f[0]);
    let r = assemble("layers_one", &[], &[("RUSTLE_ASSEMBLY_LAYERS", "on"), ("RUSTLE_FINAL_END_LAYERS", "tesext")]);
    assert_eq!(r.code, 0, "{}", r.stderr);
    let f = final_argv(&r);
    assert!(f[0].contains("--polish-tes-extend on") && !f[0].contains("--mono-model") && !f[0].contains("--polish-tss-end"), "{}", f[0]);
    let r = assemble("layers_bad", &[], &[("RUSTLE_ASSEMBLY_LAYERS", "on"), ("RUSTLE_FINAL_END_LAYERS", "tss")]);
    assert_eq!(r.code, 2, "{}", r.stderr);
    let r = assemble("layers_on", &[], &[("RUSTLE_ASSEMBLY_LAYERS", "on"), ("RUSTLE_FINAL_END_LAYERS", "all")]);
    assert_eq!(r.code, 0, "{}", r.stderr);
    let f = final_argv(&r);
    assert_eq!(f.len(), 1, "{:?}", r.log);
    for flag in ["--polish-tss-end median", "--polish-tes-extend on", "--mono-model cluster", "--polish-subchain drop"] {
        assert!(f[0].contains(flag), "{flag} in {}", f[0]);
    }
    let r = assemble(
        "layers_env",
        &[],
        &[("RUSTLE_ASSEMBLY_LAYERS", "on"), ("RUSTLE_FINAL_END_LAYERS", "all"), ("RUSTLE_POLISH_TSS_END", "off")],
    );
    assert_eq!(r.code, 0, "{}", r.stderr);
    let f = final_argv(&r);
    assert_eq!(f.len(), 1, "{:?}", r.log);
    assert_eq!(f[0].matches("--polish-tss-end").count(), 1, "{}", f[0]);
    assert!(f[0].contains("--polish-tss-end off"), "the user's value wins: {}", f[0]);
    // RUSTLE_POLISH_TSS=off: the end layers need its evidence pass, the sub-chain layer does not (round-23 audit)
    let r = assemble(
        "layers_no_tss",
        &[],
        &[("RUSTLE_ASSEMBLY_LAYERS", "on"), ("RUSTLE_FINAL_END_LAYERS", "all"), ("RUSTLE_POLISH_TSS", "off")],
    );
    assert_eq!(r.code, 0, "{}", r.stderr);
    let f = final_argv(&r);
    assert_eq!(f.len(), 1, "{:?}", r.log);
    assert!(f[0].contains("--polish-subchain drop"), "{}", f[0]);
    for flag in ["--polish-tss-end", "--polish-tes-extend", "--mono-model"] {
        assert!(!f[0].contains(flag), "{flag} needs --polish-tss: {}", f[0]);
    }
    let r = assemble(
        "layers_none",
        &[],
        &[
            ("RUSTLE_ASSEMBLY_LAYERS", "on"),
            ("RUSTLE_FINAL_END_LAYERS", "all"),
            ("RUSTLE_POLISH_TSS", "off"),
            ("RUSTLE_FINAL_SUBCHAIN", "off"),
        ],
    );
    assert_eq!(r.code, 0, "{}", r.stderr);
    assert!(final_argv(&r).is_empty(), "{:?}", r.log);
    assert!(r.stderr.contains("no layered"), "{}", r.stderr);
}

/// A failed base run ends the stage with its exit code at once: the layered run beside it is stopped, not left running.
#[test]
fn a_failed_base_assembly_stops_the_layered_run() {
    let t0 = std::time::Instant::now();
    let r = assemble("layers_base_fails", &[], &[("RUSTLE_ASSEMBLY_LAYERS", "on"), ("STUB_FAIL_BASE", "1")]);
    assert_eq!(r.code, 3, "{}", r.stderr);
    assert!(t0.elapsed().as_secs() < 20, "the driver waited for the layered run: {:?}", t0.elapsed());
    assert!(!case_dir("layers_base_fails").join("run.final.gtf").exists());
    let pid = std::fs::read_to_string(case_dir("layers_base_fails").join("stub.log.layered.pid")).expect("layered run started");
    let alive = Command::new("kill").args(["-0", pid.trim()]).status().unwrap().success();
    assert!(!alive, "the layered run {pid} outlived the failed stage");
}

// ---- audit 2026-11-19 ----

/// `all` runs `assemble` as a child process; the child must get the parent's pool. Before the fix it took the assemble-alone
/// default (primary, register 1812) while PREFIX.assemble.env recorded seed_sec=1 (good).
#[test]
fn all_passes_its_pool_to_the_child_assemble() {
    let dir = case_dir("all_child_pool");
    let _ = std::fs::remove_dir_all(&dir);
    let bin = dir.join("bin");
    std::fs::create_dir_all(&bin).unwrap();
    write_exec(&bin.join("copy_assign"), COPY_ASSIGN_STUB);
    write_exec(&bin.join("as_table"), AS_TABLE_STUB);
    common::stub_rustle(&bin);
    let (bam, fasta, out) = (dir.join("reads.bam"), dir.join("g.fa"), dir.join("run"));
    std::fs::write(&bam, "").unwrap();
    std::fs::write(dir.join("reads.bam.bai"), "x").unwrap();
    std::fs::write(&fasta, "").unwrap();
    std::fs::write(dir.join("g.fa.fai"), FAI).unwrap();
    let stub_log = dir.join("stub.log");
    let o = Command::new("bash")
        .arg(driver())
        .arg("all")
        .args(["--to", "assemble", "--bam", bam.to_str().unwrap(), "--fasta", fasta.to_str().unwrap(), "--out", out.to_str().unwrap()])
        .args(["--bin", bin.to_str().unwrap(), "--no-cache", "--index", fasta.to_str().unwrap()])
        .env_clear()
        .env("PATH", std::env::var("PATH").unwrap_or_default())
        .env("TMPDIR", &dir)
        .env("STUB_LOG", &stub_log)
        .env("RUSTLE_ASSEMBLY_LAYERS", "off")
        .output()
        .expect("bash failed to spawn");
    let log = std::fs::read_to_string(&stub_log).unwrap_or_default();
    // the main run's call: the floor-1 run of the one-read steps starts before it since the speed audit of 2026-12-07 (its
    // argv line has --min-chain-reads 1)
    let lines: Vec<&str> = log.lines().collect();
    let seen = lines
        .iter()
        .enumerate()
        .find(|(i, l)| l.starts_with("copy_assign ") && !lines.get(i + 1).is_some_and(|a| a.contains("--min-chain-reads 1")))
        .map_or("", |(_, l)| *l)
        .replace(&dir.to_string_lossy().to_string(), "<dir>");
    assert_eq!(seen, GOOD, "all must seed with the good pool\nstdout {}\nstderr {}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr));
}

/// The resume record leaves out the speed knobs the driver derives from the allocation (a resume in a differently sized job
/// redid every stage), and keeps every other RUSTLE_* setting.
#[test]
fn the_resume_record_ignores_the_derived_speed_knobs() {
    let dir = case_dir("merged_env_speed");
    std::fs::create_dir_all(&dir).unwrap();
    let (bam, fasta) = (dir.join("reads.bam"), dir.join("g.fa"));
    std::fs::write(&bam, "").unwrap();
    std::fs::write(&fasta, "").unwrap();
    let script = format!("BAM=$1; FASTA=$2; THREADS=4; SEED_POOL=good; SEED_RATIO=0.98; CONTIG=; BRIDGE_MODE=f1v2\n{}\nmerged_env\n", merged_env_block());
    let run = |threads: &str| {
        let o = Command::new("bash")
            .arg("-c").arg(&script).arg("merged_env").arg(&bam).arg(&fasta)
            .env("RUSTLE_BAM_THREADS", threads).env("RUSTLE_REGION_READ_BUDGET", threads).env("RUSTLE_STAR_THREADS", threads)
            .env("RUSTLE_SOME_SETTING", "7")
            .output().expect("bash failed to spawn");
        String::from_utf8_lossy(&o.stdout).into_owned()
    };
    let (a, b) = (run("4"), run("16"));
    assert_eq!(a, b, "a differently sized allocation must give the same record");
    assert!(a.contains("RUSTLE_SOME_SETTING=7") && !a.contains("RUSTLE_BAM_THREADS"), "{a}");
}
