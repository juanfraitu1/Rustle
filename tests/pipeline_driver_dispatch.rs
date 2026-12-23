//! `tools/rustle_pipeline.sh`: which stages a call runs, and in which order.
//!
//! The test runs the driver's own final stage dispatch (the last `case "$STAGE" in` .. `esac` at column 0, the block
//! figures/samples.py's driver_stage_code also treats as the dispatch) with every `stage_*` function replaced by a stub
//! that appends its name to a log. What is checked is the decision the dispatch makes, not what a stage does, so nothing
//! here needs a genome, a BAM or a heavy tool.
//!
//! 2026-10-06: the merge f8ae8a63 left two sets of `assemble) .. flag)` and `all)` arms in the one `case`. Bash takes the
//! first arm that matches, so `all` always ran the legacy catalog stage and never the candidates stage, whatever
//! `--candidates` and `--legacy-catalog` said.

use std::path::PathBuf;
use std::process::Command;

mod common;
use common::driver;
const STAGES: [&str; 9] = ["assemble", "families", "candidates", "catalog", "assign", "copies", "flag", "merged", "sdcontext"];

/// The driver's final dispatch: from the last line that starts `case "$STAGE" in` to the next line that is `esac`.
fn dispatch_block() -> String {
    let text = std::fs::read_to_string(driver()).expect("read the driver");
    let lines: Vec<&str> = text.lines().collect();
    let start = lines
        .iter()
        .rposition(|l| l.starts_with("case \"$STAGE\" in"))
        .expect("the driver has no stage dispatch");
    let len = lines[start..]
        .iter()
        .position(|l| *l == "esac")
        .expect("the stage dispatch has no esac at column 0");
    lines[start..=start + len].join("\n")
}

/// A top-level function of the driver: from the line `NAME() {` to the next line that is `}`.
fn function_block(name: &str) -> String {
    let text = std::fs::read_to_string(driver()).expect("read the driver");
    let lines: Vec<&str> = text.lines().collect();
    let head = format!("{name}() {{");
    let start = lines.iter().position(|l| *l == head).unwrap_or_else(|| panic!("the driver has no {name}()"));
    let len = lines[start..].iter().position(|l| *l == "}").expect("function has no closing brace at column 0");
    lines[start..=start + len].join("\n")
}

/// `stage_all` with the file-scope `kill_tree` it stops its background jobs with.
fn stage_all_block() -> String {
    let text = std::fs::read_to_string(driver()).expect("read the driver");
    let kill_tree = text.lines().find(|l| l.starts_with("kill_tree() {")).expect("the driver has no kill_tree()");
    format!("{kill_tree}\n{}", function_block("stage_all"))
}

/// `rs_run` of the driver: a stage function cut out with `function_block` calls it (and reads `$BIN`).
fn rs_helpers() -> String {
    function_block("rs_run")
}

/// The stages the dispatch ran for `stage` (in order) and its exit status. `tag` names the log, so tests do not share one.
/// `all` runs the driver's real `stage_all`, which re-invokes the driver once per stage (`bash "$0" STAGE ..`): `$0` is a stub
/// that logs the stage, so the plan and its order are what is checked. An `--index` is given, so no index stage is planned.
fn dispatch(tag: &str, stage: &str, legacy_catalog: bool, candidates: bool) -> (Vec<String>, i32) {
    let (ran, code, _) = dispatch_env(tag, stage, legacy_catalog, candidates, &[]);
    (ran, code)
}

/// `dispatch` with extra environment variables; also returns the driver's stderr.
fn dispatch_env(tag: &str, stage: &str, legacy_catalog: bool, candidates: bool, env: &[(&str, &str)]) -> (Vec<String>, i32, String) {
    let dir = common::scratch().join("pipeline_driver_dispatch");
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let log = dir.join(format!("{tag}.log"));
    let _ = std::fs::remove_file(&log);
    let stub_driver = dir.join(format!("{tag}.driver.sh"));
    std::fs::write(&stub_driver, "echo \"$1\" >> \"$LOG\"\n").expect("write the stub driver");
    let stubs: Vec<String> = STAGES
        .iter()
        .map(|s| format!("stage_{s}() {{ echo {s} >> \"$LOG\"; }}"))
        .collect();
    let script = format!(
        "set -euo pipefail\n\
         export LOG=$1; STAGE=$2; LEGACY_CATALOG=$3; CANDIDATES=$4\n\
         export RUSTLE_MINIMAP2=true RUSTLE_PYTHON=${{RUSTLE_PYTHON:-true}}  # stage_all checks for minimap2 and for pysam up front
         OUT={out}; RESUME=0; NO_FLAG=0; INDEX=given.mmi; LOW_MEM=0; FASTA=genome.fa; ORIG_ARGS=(); FROM_STAGE=; TO_STAGE=\n\
         say() {{ :; }}\n\
         stage_all_env() {{ echo env; }}\n\
         {}\n\
         {}\n\
         {}\n",
        stubs.join("\n"),
        stage_all_block(),
        dispatch_block(),
        out = dir.join(tag).display()
    );
    let out = Command::new("bash")
        .arg("-c")
        .arg(&script)
        .arg(&stub_driver)
        .arg(&log)
        .arg(stage)
        .arg(if legacy_catalog { "1" } else { "0" })
        .arg(if candidates { "1" } else { "0" })
        .env_remove("RUSTLE_SEDEF_BED") // the caller's shell must not switch the SD context stage on
        .env_remove("RUSTLE_SD_CONTEXT")
        .env("RUSTLE_GRAPH", "0") // nor the graph stage, which runs when seqwish + vg happen to be on the test machine's PATH
        .envs(env.iter().copied())
        .output()
        .expect("bash failed to spawn");
    // `flag_scan` runs in the background from the end of assemble (round-39 audit), so its line may land anywhere after
    // assemble's: the plan's order is checked without it, and its single run by `all_runs_..._flag_scan_once`. So do
    // `multicopy_bg` (beside families) and `sdcontext_bg` (beside copies), speed 2026-12-18: their runs by `all_starts_...`
    let ran = std::fs::read_to_string(&log)
        .unwrap_or_default()
        .lines()
        .filter(|l| *l != "flag_scan" && *l != "flag_bg" && *l != "multicopy_bg" && *l != "sdcontext_bg")
        .map(String::from)
        .collect();
    (ran, out.status.code().unwrap_or(-1), String::from_utf8_lossy(&out.stderr).into_owned())
}

/// Audit round 52 (2026-11-11): assign's skip lists (RUSTLE_EXCLUDE_BED, RUSTLE_ANNOTATED_ONLY) are built by a Python
/// helper. Without python3 `all` used to run assemble and families (13 min on A119b) and then stop in assign with a bare
/// exit 2. It now refuses at the start and names what is missing; without a skip list python3 is not needed at all.
// 2026-12-06: earlyends, capstarts and oneread start in the background once assemble is done (beside families and copies), so
// their place among the later stages is not fixed: each runs once, in that order, after assemble; the other stages keep theirs.
// The main stages are returned with "oneread" put back at the end, where the assertions written before the change expect it.
fn split_side(ran: &[String]) -> (Vec<String>, bool) {
    let side = ["earlyends", "capstarts", "oneread"];
    let pos = |n: &str| ran.iter().position(|l| l == n);
    let once = |n: &str| ran.iter().filter(|l| *l == n).count() == 1;
    // since 2026-12-07 `all` calls capstarts first when both are due (the real stage then writes the early ends in the same
    // pass over the BAM); the stub writes its own file only, so earlyends still runs, after it. Either order, each once.
    let ok = side.iter().all(|n| once(n)) && pos("earlyends") < pos("oneread") && pos("capstarts") < pos("oneread")
        && pos("assemble").is_none_or(|a| Some(a) < pos("earlyends") && Some(a) < pos("capstarts"));
    let mut main: Vec<String> = ran.iter().filter(|l| !side.contains(&l.as_str())).cloned().collect();
    if pos("oneread").is_some() { main.push("oneread".into()); }
    (main, ok)
}
#[test]
fn all_needs_no_python_for_the_skip_lists() {
    let none = [("RUSTLE_PYTHON", "no-such-python-xyz")];
    let (ran, code, _) = dispatch_env("py_unneeded", "all", false, false, &[none[0], ("RUSTLE_FAMREPS", "0")]);
    assert_eq!((code, ran.first().map(String::as_str)), (0, Some("assemble")), "no skip list, no famreps: python is not needed");
    // audit 2026-12-17: famreps and the BED / annotated-only skip lists are annot_utils now: no python needed for them
    let (ran, code, _) = dispatch_env("py_famreps", "all", false, false, &none);
    assert_eq!((code, ran.first().map(String::as_str)), (0, Some("assemble")), "famreps runs without python");
    // register 2570: the soft-mask and sequence lists are annot_utils too (softmask-families, sequence-families); round 52's check is gone
    for var in ["RUSTLE_EXCLUDE_BED", "RUSTLE_ANNOTATED_ONLY", "RUSTLE_EXCLUDE_SOFTMASK", "RUSTLE_EXCLUDE_FASTA"] {
        let (ran, code, _) = dispatch_env(&format!("py_{var}"), "all", false, false, &[none[0], ("RUSTLE_FAMREPS", "0"), (var, "x.bed")]);
        assert_eq!((code, ran.first().map(String::as_str)), (0, Some("assemble")), "{var} needs no python");
    }
}

#[test]
fn all_runs_assemble_families_copies_flag_and_neither_catalog_nor_candidates() {
    let (ran, code) = dispatch("all_default", "all", false, false);
    assert_eq!(code, 0);
    // round 55: flag (scan, align, verdict) runs in the background from the end of assemble, as `flag_bg`
    // register 1903 (2026-11-22): the copies stage of `all` is the family report `copies`; `assign` is the legacy copies
    assert_eq!(ran, ["assemble", "families", "copies"]);
}

/// Row 2480: the SD context label is default when a SEDEF BED is given (empty RUSTLE_SEDEF_BED = none), 1 forces it,
/// 0 turns it off, a bad value is refused.
#[test]
fn all_runs_sdcontext_after_copies_only_when_switched_on() {
    let bed = common::scratch().join("pipeline_driver_dispatch").join("sd.bed");
    std::fs::create_dir_all(bed.parent().unwrap()).unwrap();
    std::fs::write(&bed, "x\n").unwrap();
    let bed = bed.display().to_string();
    let (ran, code, _) = dispatch_env("all_sdcontext_auto", "all", false, false, &[("RUSTLE_SEDEF_BED", &bed)]);
    assert_eq!(code, 0);
    assert_eq!(ran, ["assemble", "families", "copies", "sdcontext"]);
    let (ran, code, _) = dispatch_env("all_sdcontext_nobed", "all", false, false, &[("RUSTLE_SEDEF_BED", "")]);
    assert_eq!(code, 0);
    assert_eq!(ran, ["assemble", "families", "copies"]);
    let (ran, code, _) = dispatch_env("all_sdcontext_off", "all", false, false, &[("RUSTLE_SEDEF_BED", &bed), ("RUSTLE_SD_CONTEXT", "0")]);
    assert_eq!(code, 0);
    assert_eq!(ran, ["assemble", "families", "copies"]);
    let (ran, code, _) = dispatch_env("all_sdcontext", "all", false, false, &[("RUSTLE_SD_CONTEXT", "1")]);
    assert_eq!(code, 0);
    assert_eq!(ran, ["assemble", "families", "copies", "sdcontext"]);
    let (ran, code, _) = dispatch_env("all_sdcontext0", "all", false, false, &[("RUSTLE_SD_CONTEXT", "0")]);
    assert_eq!(code, 0);
    assert_eq!(ran, ["assemble", "families", "copies"]);
    let (ran, code, err) = dispatch_env("all_sdcontext_bad", "all", false, false, &[("RUSTLE_SD_CONTEXT", "yes")]);
    assert_eq!((ran.len(), code), (0, 2));
    assert!(err.contains("RUSTLE_SD_CONTEXT must be 0 or 1"), "{err}");
}

/// Row 2480: `sdcontext` refuses without the families output or a SEDEF BED, then passes the report to sd_context.py.
#[test]
fn sdcontext_needs_the_families_output_and_a_sedef_bed() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("sdcontext");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, py, fa) = (dir.join("run"), dir.join("py.sh"), dir.join("g.fa"));
    // stand-in for `annot_utils sd-context` (rs_run; the Rust port of sd_context.py since 2026-12-18): sd-context PREFIX FASTA BED
    // [--report R] --threads N -> PREFIX.fam.sd_context.tsv; echoes its arguments
    std::fs::write(&py, "#!/bin/bash\necho \"$@\" > \"$2.fam.sd_context.tsv\"; echo done\n").unwrap();
    let script = format!(
        "set -euo pipefail\nrs_run() {{ bash {py} \"$@\"; }}\nOUT={out}; FASTA={fa}; RP_DRIVER_DIR=tools; JOB_THREADS=3\nsay() {{ :; }}\n{}\n{}\nstage_sdcontext\n",
        function_block("sdscan_bed"),
        function_block("stage_sdcontext"),
        py = py.display(),
        out = out.display(),
        fa = fa.display()
    );
    let run = || std::process::Command::new("bash").arg("-c").arg(&script).env_remove("RUSTLE_SEDEF_BED").output().expect("run bash");
    let o = run();
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("sdcontext needs"));
    for f in ["loci.gff3", "clusters.tsv"] {
        std::fs::write(format!("{}.fam.{f}", out.display()), "x\n").unwrap();
    }
    let o = run();
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("SEDEF BED"));
    std::fs::write(format!("{}.sedef.bed", fa.display()), "x\n").unwrap();
    std::fs::write(format!("{}.copies.families.tsv", out.display()), "family_id\n").unwrap();
    let o = run();
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    let args = std::fs::read_to_string(format!("{}.fam.sd_context.tsv", out.display())).unwrap();
    assert!(args.contains(&format!("--report {}.copies.families.tsv", out.display())) && args.ends_with("--threads 3\n"), "{args}");
}

/// Register 1903: the legacy `assign` is in no plan of `all`; no environment switch brings it back.
#[test]
fn all_never_runs_the_legacy_assign_stage() {
    let (ran, code, _) = dispatch_env("all_copies_legacy", "all", false, false, &[("RUSTLE_COPIES_LEGACY", "1")]);
    assert_eq!((ran, code), (vec!["assemble".to_string(), "families".into(), "copies".into()], 0));
}

/// Speed 2026-12-18: the multi-copy extension starts beside families (multicopy_bg, after assemble, before copies) and the
/// SD context labels beside copies (sdcontext_bg, before the sdcontext stage, which then only adds the column); each once.
#[test]
fn all_starts_multicopy_beside_families_and_sdcontext_beside_copies() {
    let bed = common::scratch().join("pipeline_driver_dispatch").join("sd_bg.bed");
    std::fs::create_dir_all(bed.parent().unwrap()).unwrap();
    std::fs::write(&bed, "x\n").unwrap();
    let bed = bed.display().to_string();
    let (_, code, _) = dispatch_env("all_bg", "all", false, false, &[("RUSTLE_SEDEF_BED", &bed)]);
    assert_eq!(code, 0);
    let log = common::scratch().join("pipeline_driver_dispatch").join("all_bg.log");
    let ran: Vec<String> = std::fs::read_to_string(log).unwrap().lines().map(String::from).collect();
    let n = |s: &str| ran.iter().filter(|l| *l == s).count();
    assert_eq!((n("multicopy_bg"), n("sdcontext_bg"), n("sdcontext")), (1, 1, 1), "{ran:?}");
    let pos = |s: &str| ran.iter().position(|l| l == s).unwrap();
    assert!(pos("assemble") < pos("multicopy_bg") && pos("multicopy_bg") < pos("copies"), "{ran:?}");
    assert!(pos("families") < pos("sdcontext_bg") && pos("sdcontext_bg") < pos("sdcontext"), "{ran:?}");
}

#[test]
fn all_runs_the_flag_scan_once_in_the_background_after_assemble() {
    let (_, code) = dispatch("all_scan", "all", false, false);
    assert_eq!(code, 0);
    let log = common::scratch().join("pipeline_driver_dispatch").join("all_scan.log");
    let ran: Vec<String> = std::fs::read_to_string(log).unwrap().lines().map(String::from).collect();
    // round 55: the whole flag stage is that background job (`flag_bg` = scan, then align + verdict); no second scan or flag
    assert_eq!(ran.iter().filter(|l| *l == "flag_bg").count(), 1, "{ran:?}");
    assert!(!ran.iter().any(|l| l == "flag" || l == "flag_scan"), "{ran:?}");
    let pos = |s: &str| ran.iter().position(|l| l == s).unwrap();
    assert!(pos("assemble") < pos("flag_bg"), "{ran:?}");
    // with --candidates the verdict reads the candidates table: only the scan runs early, flag stays last
    let (ran, code) = dispatch("all_scan_cand", "all", false, true);
    assert_eq!((code, ran.last().map(String::as_str)), (0, Some("flag")), "{ran:?}");
    let log = common::scratch().join("pipeline_driver_dispatch").join("all_scan_cand.log");
    let all = std::fs::read_to_string(log).unwrap();
    assert!(all.lines().any(|l| l == "flag_scan") && !all.lines().any(|l| l == "flag_bg"), "{all}");
}

#[test]
fn all_with_candidates_runs_the_candidates_stage_between_families_and_copies() {
    let (ran, code) = dispatch("all_candidates", "all", false, true);
    assert_eq!(code, 0);
    assert_eq!(ran, ["assemble", "families", "candidates", "copies", "flag"]);
}

#[test]
fn all_with_legacy_catalog_runs_the_catalog_stage_between_families_and_copies() {
    let (ran, code) = dispatch("all_legacy", "all", true, false);
    assert_eq!(code, 0);
    assert_eq!(ran, ["assemble", "families", "catalog", "copies"]);
}

#[test]
fn a_named_stage_runs_only_itself() {
    for s in STAGES {
        let (ran, code) = dispatch(&format!("only_{s}"), s, false, false);
        assert_eq!(code, 0, "stage {s}");
        assert_eq!(ran, [s], "stage {s}");
    }
}

#[test]
fn an_unknown_stage_is_refused_with_status_2_and_runs_nothing() {
    let (ran, code) = dispatch("unknown", "no-such-stage", false, false);
    assert_eq!(code, 2);
    assert!(ran.is_empty(), "ran {ran:?}");
}

/// Round-10 audit (2026-11-07): `all`'s resume. Each stage keeps its own settings record (PREFIX.<stage>.env), written only
/// when it succeeds. A failed stage is redone without redoing the ones before it (one shared record, removed before every
/// stage, used to send the next resume back to assemble). A product newer than its stage's time record (a direct stage call
/// rewrote it) is redone. A settings change redoes everything.
#[test]
fn all_resumes_at_the_failed_stage_and_redoes_a_product_rewritten_outside_it() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("resume");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let out = dir.join("run");
    let log = dir.join("stages.log");
    let stub_driver = dir.join("driver.sh");
    std::fs::write(
        &stub_driver,
        "echo \"$1\" >> \"$LOG\"\n\
         [ \"${FAIL_STAGE:-}\" = \"$1\" ] && exit 3\n\
         case \"$1\" in assemble) p=gtf;; earlyends) p=earlyends.gtf;; capstarts) p=capstarts.gtf;; oneread) p=oneread.ranked.gtf;; families) p=fam.copies.tsv;; assign) p=assign.assignments.tsv;; copies) p=copies.families.tsv;; flag|flag_bg) p=flag.missing_copy.tsv;; esac\n\
         echo x > \"$OUT.$p\"\n\
         if [ \"$1\" = copies ]; then if [ \"${FAIL_STAGE:-}\" = copies:degraded ]; then rm -f \"$OUT.copies.gtf\"; else echo x > \"$OUT.copies.gtf\"; fi; fi\n",
    )
    .unwrap();
    let script = format!(
        "set -euo pipefail\n\
         export LOG=$1 OUT={out} RUSTLE_MINIMAP2=true RUSTLE_PYTHON=true; STAGE=all; LEGACY_CATALOG=0; CANDIDATES=0\n\
         RESUME=1; NO_FLAG=0; INDEX=given.mmi; LOW_MEM=0; FASTA=genome.fa; ORIG_ARGS=(); FROM_STAGE=; TO_STAGE=\n\
         say() {{ :; }}\n\
         stage_all_env() {{ echo \"env $SETTING\"; }}\n\
         {}\n\
         {}\n",
        stage_all_block(),
        dispatch_block(),
        out = out.display()
    );
    let run = |setting: &str, fail: &str| -> (Vec<String>, i32) {
        let _ = std::fs::remove_file(&log);
        let o = Command::new("bash")
            .arg("-c")
            .arg(&script)
            .arg(&stub_driver)
            .arg(&log)
            .env("SETTING", setting)
            .env("FAIL_STAGE", fail)
            .env("RUSTLE_GRAPH", "0")
            .output()
            .expect("bash failed to spawn");
        let ran = std::fs::read_to_string(&log).unwrap_or_default().lines().filter(|l| *l != "flag_scan" && *l != "flag_bg" && *l != "multicopy_bg" && *l != "sdcontext_bg").map(String::from).collect();
        (ran, o.status.code().unwrap_or(-1))
    };
    let (ran, code) = run("a", ""); let (main, side_ok) = split_side(&ran);
    assert_eq!((main, code), (vec!["assemble".to_string(), "families".into(), "copies".into(), "oneread".into()], 0), "flag ran in the background; the one-read tiers (default side product, rows 1766 / 1806) are written last");
    assert!(side_ok, "the early-end and cap-start assemblies (rows 1717-1722) run once, after assemble and before oneread: {ran:?}");
    assert_eq!(run("a", ""), (vec![], 0), "nothing changed: every stage is skipped");
    // a direct `families` call rewrote its product after the recorded run: its time record is older than the product
    let earlier = std::time::SystemTime::now() - std::time::Duration::from_secs(60);
    std::fs::File::options().write(true).open(format!("{}.families.time", out.display())).unwrap().set_modified(earlier).unwrap();
    assert_eq!(run("a", ""), (vec!["families".into(), "copies".into(), "flag".into()], 0));
    // new settings, copies fails: then the same settings again resume AT copies
    let (ran, code) = run("b", "copies");   // the background side products may have started before copies failed
    let main: Vec<String> = ran.into_iter().filter(|l| !["earlyends", "capstarts", "oneread"].contains(&l.as_str())).collect();
    assert_eq!((main, code), (vec!["assemble".to_string(), "families".into(), "copies".into()], 3));
    // the early-end assembly of the first run is older than the assembly just rewritten (set by hand: the runs here share a second)
    for side in ["earlyends", "capstarts", "oneread.ranked"] {
        std::fs::File::options().write(true).open(format!("{}.{side}.gtf", out.display())).unwrap().set_modified(earlier).unwrap();
    }
    let (ran, code) = run("b", ""); let (main, side_ok) = split_side(&ran);
    assert_eq!((main, code), (vec!["copies".to_string(), "flag".into(), "oneread".into()], 0), "assemble and families are not redone; the side assemblies follow the new assembly");
    assert!(side_ok, "{ran:?}");
    // audit 2026-12-03: copies ended on its fallback (exit 0, the report written, no PREFIX.copies.gtf): it is not recorded as done
    let (_, code) = run("c", "copies:degraded");
    assert_eq!(code, 0);
    let (ran, code) = run("c", "");
    assert_eq!((ran.first().map(String::as_str), code), (Some("copies"), 0), "copies runs again: {ran:?}");
    assert_eq!(run("c", "").0, Vec::<String>::new(), "and is skipped once it has its product");
}

/// Round-41 audit: when a stage fails, `all` stops its background flag scan (the scan writes PREFIX.flag_scan.* in place, and a
/// rerun's own scan would race it). The stub scan sleeps, then logs `scan_end`: after the failed run it must never get there.
#[test]
fn a_failed_stage_stops_the_background_flag_scan() {
    let dir = common::scratch().join("pipeline_driver_dispatch_bg_kill");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let log = dir.join("stages.log");
    let stub_driver = dir.join("driver.sh");
    std::fs::write(
        &stub_driver,
        "echo \"$1\" >> \"$LOG\"\n\
         [ \"$1\" = flag_bg ] && { ( ( sleep 3; echo grand_end >> \"$LOG\" ) & wait ); sleep 3; echo scan_end >> \"$LOG\"; }\n\
         [ \"$1\" = copies ] && exit 3\n\
         exit 0\n",
    )
    .unwrap();
    let script = format!(
        "set -euo pipefail\n\
         export LOG=$1 OUT={out} RUSTLE_MINIMAP2=true RUSTLE_PYTHON=true; STAGE=all; LEGACY_CATALOG=0; CANDIDATES=0\n\
         RESUME=0; NO_FLAG=0; INDEX=given.mmi; LOW_MEM=0; FASTA=genome.fa; ORIG_ARGS=(); FROM_STAGE=; TO_STAGE=\n\
         say() {{ :; }}\n\
         stage_all_env() {{ echo env; }}\n\
         {}\n\
         {}\n",
        stage_all_block(),
        dispatch_block(),
        out = dir.join("run").display()
    );
    let o = Command::new("bash").arg("-c").arg(&script).arg(&stub_driver).arg(&log).output().expect("bash failed to spawn");
    assert_eq!(o.status.code(), Some(3), "copies's exit status");
    std::thread::sleep(std::time::Duration::from_secs(5));
    let ran = std::fs::read_to_string(&log).unwrap();
    assert!(ran.lines().any(|l| l == "flag_bg"), "the scan started: {ran}");
    assert!(!ran.lines().any(|l| l == "scan_end"), "the scan outlived the failed run: {ran}");
    // round 60: flag's align step has a minimap2 child of its own; the whole tree is stopped, not only the first level
    assert!(!ran.lines().any(|l| l == "grand_end"), "a grandchild of the background job outlived the failed run: {ran}");
}

/// Audit round 46: `all --guide` writes PREFIX.guided.gtf as a side product of assemble. A resumed run that skips assemble
/// must still write a missing one, and writing it must not make the later stages rerun.
#[test]
fn all_with_a_guide_writes_the_guided_assembly_even_when_assemble_is_skipped() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("guided");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, log, stub_driver, guide) = (dir.join("run"), dir.join("stages.log"), dir.join("driver.sh"), dir.join("guide.gtf"));
    std::fs::write(&guide, "x\n").unwrap();
    std::fs::write(
        &stub_driver,
        "echo \"$1\" >> \"$LOG\"\n\
         case \"$1\" in assemble) p=gtf;; earlyends) p=earlyends.gtf;; capstarts) p=capstarts.gtf;; oneread) p=oneread.ranked.gtf;; guided) p=guided.gtf;; families) p=fam.copies.tsv;; assign) p=assign.assignments.tsv;; copies) p=copies.families.tsv;; flag|flag_bg) p=flag.missing_copy.tsv;; esac\n\
         echo x > \"$OUT.$p\"\n\
         if [ \"$1\" = copies ]; then if [ \"${FAIL_STAGE:-}\" = copies:degraded ]; then rm -f \"$OUT.copies.gtf\"; else echo x > \"$OUT.copies.gtf\"; fi; fi\n",
    )
    .unwrap();
    let script = format!(
        "set -euo pipefail\n\
         export LOG=$1 OUT={out} RUSTLE_MINIMAP2=true RUSTLE_PYTHON=true; STAGE=all; LEGACY_CATALOG=0; CANDIDATES=0; GUIDE={guide}\n\
         RESUME=1; NO_FLAG=0; INDEX=given.mmi; LOW_MEM=0; FASTA=genome.fa; ORIG_ARGS=(); FROM_STAGE=; TO_STAGE=\n\
         say() {{ :; }}\n\
         stage_all_env() {{ echo env; }}\n\
         {}\n\
         {}\n",
        stage_all_block(),
        dispatch_block(),
        out = out.display(),
        guide = guide.display()
    );
    let run = || -> (Vec<String>, i32) {
        let _ = std::fs::remove_file(&log);
        let o = Command::new("bash").arg("-c").arg(&script).arg(&stub_driver).arg(&log).env("RUSTLE_GRAPH", "0").output().expect("bash failed to spawn");
        let ran = std::fs::read_to_string(&log).unwrap_or_default().lines().filter(|l| *l != "flag_scan" && *l != "flag_bg" && *l != "multicopy_bg" && *l != "sdcontext_bg").map(String::from).collect();
        (ran, o.status.code().unwrap_or(-1))
    };
    // guided runs in the side job (after assemble, beside families): its place among the later stages is not fixed
    let all: Vec<String> = ["assemble", "families", "copies", "oneread"].iter().map(|s| s.to_string()).collect();
    let (ran, code) = run(); let (main, side_ok) = split_side(&ran);
    let gi = ran.iter().position(|l| l == "guided");
    assert!(ran.iter().filter(|l| *l == "guided").count() == 1 && gi > ran.iter().position(|l| l == "assemble"), "guided once, after assemble: {ran:?}");
    let main: Vec<String> = main.into_iter().filter(|l| l != "guided").collect();
    assert_eq!((main, code), (all, 0)); assert!(side_ok, "{ran:?}");
    assert_eq!(run(), (vec![], 0), "nothing changed: the guided assembly is not rewritten");
    std::fs::remove_file(format!("{}.guided.gtf", out.display())).unwrap();
    assert_eq!(run(), (vec!["guided".into()], 0), "only the missing guided assembly is written");
}

/// Audit round 54 (2026-11-11): assign reads 24 regions at once under a 16M-record budget when the node is large (>= 48
/// cores, >= 128 GB) AND the satellite exclusion is set, the configuration measured on A119b (286 s against 484 s at 8 / 4M,
/// tables identical, peak RSS 40 GB against 34 GB). Anywhere else the r1543 defaults stay: without the exclusion they
/// peaked at 199 GB on the satellite families.
#[test]
fn assign_reads_more_regions_at_once_only_on_the_measured_configuration() {
    let run = |args: &str| {
        let script = format!("set -euo pipefail\n{}\nassign_parallel_defaults {args}\n", function_block("assign_parallel_defaults"));
        let out = Command::new("bash").arg("-c").arg(&script).output().expect("bash failed to spawn");
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        String::from_utf8_lossy(&out.stdout).trim().to_string()
    };
    // cores, memory in kB, exclusion BED, low-mem
    assert_eq!(run("72 527502548 censat.bed 0"), "24 16000000");
    assert_eq!(run("48 134217728 censat.bed 0"), "24 16000000");
    assert_eq!(run("72 527502548 '' 0"), "8 4000000", "no exclusion: the satellite families set the memory");
    assert_eq!(run("32 527502548 censat.bed 0"), "8 4000000", "few cores");
    assert_eq!(run("72 65000000 censat.bed 0"), "8 4000000", "little memory");
    assert_eq!(run("72 527502548 censat.bed 1"), "8 4000000", "--low-mem sets its own");
}

/// Audit round 58: assemble sweeps 24 contigs at once under an 80M-record budget on a large node (A119b: 291 s at 8 / 20M,
/// 237 s at 16 / 40M, 212 s at 25 / 80M, the three GTFs identical, 9 / 11 / 13 GB per process); elsewhere 8 / 20M as before.
#[test]
fn assemble_sweeps_more_contigs_at_once_only_on_a_large_node() {
    let run = |args: &str| {
        let script = format!("set -euo pipefail\n{}\nassemble_parallel_defaults {args}\n", function_block("assemble_parallel_defaults"));
        let out = Command::new("bash").arg("-c").arg(&script).output().expect("bash failed to spawn");
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        String::from_utf8_lossy(&out.stdout).trim().to_string()
    };
    // cores, memory in kB, low-mem
    assert_eq!(run("72 527502548 0"), "24 80000000");
    assert_eq!(run("48 134217728 0"), "24 80000000");
    assert_eq!(run("32 527502548 0"), "8 20000000");
    assert_eq!(run("72 65000000 0"), "8 20000000");
    assert_eq!(run("72 527502548 1"), "8 20000000");
    // audit 2026-12-13: never more region threads than cores
    assert_eq!((run("2 8000000 0"), run("8 8000000 0")), ("2 20000000".to_string(), "8 20000000".to_string()));
}

/// Audit round 66: families needs PREFIX.families.gtf, not the layered PREFIX.final.gtf, whose run ends about 25 s after the
/// base run on A119b. Under `all` (not `--low-mem`) assemble leaves the layered run to finish in the background
/// (`RP_LAYERS_BG=1`, pid in PREFIX.final.pid); `all` waits for it before it ends and stops it when a stage fails.
#[test]
fn all_lets_the_layered_assembly_finish_under_families() {
    let run = |tag: &str, low_mem: u8, fail: &str| -> (String, i32, PathBuf) {
        let dir = common::scratch().join("pipeline_driver_dispatch_layers").join(tag);
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("create scratch dir");
        let (log, stub_driver, out) = (dir.join("stages.log"), dir.join("driver.sh"), dir.join("run"));
        std::fs::write(
            &stub_driver,
            "echo \"$1\" >> \"$LOG\"\n\
             if [ \"$1\" = assemble ]; then\n\
               if [ \"${RP_LAYERS_BG:-0}\" = 1 ]; then ( sleep 2; if [ \"$FAIL\" = layered ]; then echo 137 > \"$OUT.final.rc\"; else echo x > \"$OUT.final.gtf\"; echo 0 > \"$OUT.final.rc\"; fi ) > /dev/null 2>&1 & p=$!; echo \"$p $(hostname) $(ps -o lstart= -p $p | tr -s ' ' '_')\" > \"$OUT.final.pid\"\n\
               else echo layers_in_stage >> \"$LOG\"; fi\n\
             fi\n\
             if [ \"$1\" = families ] && [ -e \"$OUT.final.gtf\" ]; then echo families_saw_final >> \"$LOG\"; fi\n\
             [ \"$1\" = \"$FAIL\" ] && exit 3\n\
             exit 0\n",
        )
        .unwrap();
        let script = format!(
            "set -euo pipefail\n\
             export LOG=$1 OUT={out} RUSTLE_MINIMAP2=true RUSTLE_PYTHON=true FAIL={fail}; STAGE=all; LEGACY_CATALOG=0; CANDIDATES=0\n\
             RESUME=0; NO_FLAG=0; INDEX=given.mmi; LOW_MEM={low_mem}; FASTA=genome.fa; ORIG_ARGS=(); FROM_STAGE=; TO_STAGE=\n\
             say() {{ :; }}\n\
             layered_report() {{ :; }}\n\
             stage_all_env() {{ echo env; }}\n\
             {}\n\
             {}\n",
            stage_all_block(),
            dispatch_block(),
            out = out.display()
        );
        let o = Command::new("bash").arg("-c").arg(&script).arg(&stub_driver).arg(&log).output().expect("bash failed to spawn");
        let ran = std::fs::read_to_string(&log).unwrap_or_default();
        (format!("{ran}{}", String::from_utf8_lossy(&o.stderr)), o.status.code().unwrap_or(-1), out)
    };
    let fin = |out: &PathBuf| PathBuf::from(format!("{}.final.gtf", out.display())).exists();
    let (ran, code, out) = run("bg", 0, "none");
    assert_eq!(code, 0, "{ran}");
    assert!(!ran.contains("layers_in_stage") && !ran.contains("families_saw_final"), "families did not wait: {ran}");
    assert!(fin(&out), "`all` ended before the layered assembly was written");
    assert!(!PathBuf::from(format!("{}.final.pid", out.display())).exists());
    let recorded = |out: &PathBuf| PathBuf::from(format!("{}.assemble.env", out.display())).exists();
    assert!(recorded(&out));
    // audit 2026-12-24: the layered run killed for memory: the run ends, but assemble is not recorded, so the next `all` redoes it
    let (ran, code, out) = run("layered_oom", 0, "layered");
    assert!(code == 0 && !fin(&out) && !recorded(&out), "{ran}");
    let (ran, code, _) = run("lowmem", 1, "none");
    assert!(code == 0 && ran.contains("layers_in_stage"), "--low-mem keeps the layered run inside assemble: {ran}");
    let (ran, code, out) = run("fail", 0, "families");
    assert_eq!(code, 3, "{ran}");
    std::thread::sleep(std::time::Duration::from_secs(3));
    assert!(!fin(&out), "the layered run outlived the failed run");
}

/// Register 1628 (opt-in, user decision 2026-11-11): `siblings` writes PREFIX.sibling.gtf from the assembly, the family copy
/// table and the best-AS table; it refuses before running anything when one of them is missing.
#[test]
fn siblings_needs_the_assembly_and_the_families_and_then_writes_the_sibling_gtf() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("siblings");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, log, py) = (dir.join("run"), dir.join("py.log"), dir.join("py.sh"));
    // both steps are binaries since register 2570 (rs_run is a stub that logs the binary and its command); the `emit` call
    // writes its last argument. The stub interpreter must not be called.
    std::fs::write(&py, "#!/bin/bash\nbasename \"$1\" >> \"$LOG\"\n").unwrap();
    let script = format!(
        "set -euo pipefail\nexport LOG={log} RUSTLE_PYTHON='bash {py}'\nOUT={out}; BAM=r.bam; FASTA=g.fa; THREADS=2; RP_DRIVER_DIR=tools\nsay() {{ :; }}\nrs_run() {{ echo \"$1\" >> \"$LOG\"; [ \"$2\" != emit ] || echo x > \"${{@: -1}}\"; }}\n{}\nstage_siblings\n",
        function_block("stage_siblings"),
        log = log.display(),
        py = py.display(),
        out = out.display()
    );
    let run = || std::process::Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
    let o = run();
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("siblings needs") && !log.exists());
    for p in ["gtf", "fam.copies.tsv", "molecules.tsv"] {
        std::fs::write(format!("{}.{p}", out.display()), "x\n").unwrap();
    }
    let o = run();
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(std::fs::read_to_string(&log).unwrap(), "project-models\nsibling-chains\n");
    assert!(std::path::Path::new(&format!("{}.sibling.gtf", out.display())).exists());
}

/// Register 1640 E5 (opt-in, user decision 2026-11-12): `flairlike` refuses without a BAM and genome, then runs the first pass
/// and the realignment and writes PREFIX.flairlike.gtf.
#[test]
fn flairlike_needs_the_bam_and_genome_and_then_writes_the_flairlike_gtf() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("flairlike");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, log, py) = (dir.join("run"), dir.join("py.log"), dir.join("py.sh"));
    std::fs::write(&py, "#!/bin/bash\necho \"$2\" >> \"$LOG\"\nif [ \"$2\" = gtf ]; then cat > /dev/null; echo x > \"${@: -1}\"; fi\n").unwrap();
    let script = format!(
        "set -euo pipefail\nexport LOG={log} RUSTLE_PYTHON='bash {py}'\nOUT={out}; BAM={bam}; FASTA={bam}; THREADS=2; RP_DRIVER_DIR=tools\nsay() {{ :; }}\nsamtools() {{ :; }}\nminimap2() {{ cat; }}\nrs_run() {{ echo \"$1 $2\" >> \"$LOG\"; if [ \"$2\" = gtf ]; then cat > /dev/null; echo x > \"${{@: -1}}\"; fi; }}\n{}\nstage_flairlike\n",
        function_block("stage_flairlike"),
        log = log.display(),
        py = py.display(),
        out = out.display(),
        bam = dir.join("in").display()
    );
    let run = || std::process::Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
    let o = run();
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("flairlike needs") && !log.exists());
    std::fs::write(dir.join("in"), "x\n").unwrap();
    let o = run();
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(std::fs::read_to_string(&log).unwrap(), "flair-like firstpass\nflair-like gtf\n");
    assert!(std::path::Path::new(&format!("{}.flairlike.gtf", out.display())).exists());
}

/// Opt-in `altends` (2026-11-12): refuses without the assembly, then writes PREFIX.altends.gtf and leaves PREFIX.gtf alone.
#[test]
fn altends_needs_the_assembly_and_then_writes_the_altends_gtf() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("altends");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, py, inp) = (dir.join("run"), dir.join("py.sh"), dir.join("in"));
    std::fs::write(&py, "#!/bin/bash\necho annotated > \"$5\"\necho done\n").unwrap();
    std::fs::write(&inp, "x\n").unwrap();
    let script = format!(
        "set -euo pipefail\nrs_run() {{ bash {py} \"$@\"; }}\nOUT={out}; BAM={inp}; FASTA={inp}; THREADS=2; RP_DRIVER_DIR=tools\nsay() {{ :; }}\n{}\nstage_altends\n",
        function_block("stage_altends"),
        py = py.display(),
        out = out.display(),
        inp = inp.display()
    );
    let run = || std::process::Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
    let o = run();
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("altends needs"));
    let gtf = format!("{}.gtf", out.display());
    std::fs::write(&gtf, "model\n").unwrap();
    let o = run();
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(std::fs::read_to_string(format!("{}.altends.gtf", out.display())).unwrap(), "annotated\n");
    assert_eq!(std::fs::read_to_string(&gtf).unwrap(), "model\n");
}

/// Opt-in `relatives` (register 1676 / 1737): refuses without the families output or without a SEDEF BED, then writes the table.
#[test]
fn relatives_needs_the_families_output_and_a_sedef_bed() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("relatives");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, py, fa) = (dir.join("run"), dir.join("py.sh"), dir.join("g.fa"));
    // stand-in for `annot_utils relative-link-rule --sedef BED PREFIX OUT` (rs_run; the Rust port of relative_link_rule.py, register 2570)
    std::fs::write(&py, "#!/bin/bash\n[ \"$1 $2\" = 'relative-link-rule --sedef' ] || exit 9\necho links > \"${@: -1}\"; echo done\n").unwrap();
    let script = format!(
        "set -euo pipefail\nrs_run() {{ bash {py} \"$@\"; }}\nOUT={out}; FASTA={fa}; RP_DRIVER_DIR=tools\nsay() {{ :; }}\n{}\n{}\nstage_relatives\n",
        function_block("sdscan_bed"),
        function_block("stage_relatives"),
        py = py.display(),
        out = out.display(),
        fa = fa.display()
    );
    let run = || std::process::Command::new("bash").arg("-c").arg(&script).env_remove("RUSTLE_SEDEF_BED").output().expect("run bash");
    let o = run();
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("relatives needs"));
    for f in ["copies.tsv", "loci.gff3", "loci.gated.paf"] {
        std::fs::write(format!("{}.fam.{f}", out.display()), "x\n").unwrap();
    }
    let o = run();
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("SEDEF BED"));
    std::fs::write(format!("{}.sedef.bed", fa.display()), "x\n").unwrap();
    let o = run();
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(std::fs::read_to_string(format!("{}.fam.relatives.tsv", out.display())).unwrap(), "links\n");
}

/// Opt-in `sdcore` (register 1756): refuses without the copies table or without a SEDEF BED, then writes the label table.
#[test]
fn sdcore_needs_the_copies_table_and_a_sedef_bed() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("sdcore");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, bin, fa) = (dir.join("run"), dir.join("rustle"), dir.join("g.fa"));
    // stand-in for `annot_utils sd-core COPIES SEDEF OUT`
    std::fs::write(&bin, "#!/bin/bash\n[ \"$2\" = --help ] && exit 0\necho labels > \"$4\"; echo done\n").unwrap();
    let script = format!(
        "set -euo pipefail\nchmod +x {bin}\nOUT={out}; FASTA={fa}; RP_DRIVER_DIR=tools; BIN={dir}\nsay() {{ :; }}\n{}\n{}\n{}\nstage_sdcore\n",
        rs_helpers(),
        function_block("sdscan_bed"),
        function_block("stage_sdcore"),
        bin = bin.display(),
        dir = dir.display(),
        out = out.display(),
        fa = fa.display()
    );
    let run = || std::process::Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
    let o = run();
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("sdcore needs"));
    std::fs::write(format!("{}.fam.copies.tsv", out.display()), "x\n").unwrap();
    let o = run();
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("SEDEF BED"));
    std::fs::write(format!("{}.sedef.bed", fa.display()), "x\n").unwrap();
    let o = run();
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(std::fs::read_to_string(format!("{}.fam.sdcore.tsv", out.display())).unwrap(), "labels\n");
}

/// Opt-in `exonmap` (register 1595): refuses without the families output, then runs the table and the graph view.
#[test]
fn exonmap_needs_the_families_output_and_then_writes_table_and_graphs() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("exonmap");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, bin) = (dir.join("run"), dir.join("rustle"));
    // stand-in for annot_utils: `exon-map-gfa PREFIX COLUMNS DIR` makes DIR, `exon-map --threads N PREFIX OUT_PREFIX` writes OUT_PREFIX.columns.tsv
    std::fs::write(&bin, "#!/bin/bash\n[ \"$2\" != --help ] || exit 0\nif [ \"$1\" = exon-map-gfa ]; then mkdir \"$4\"; echo graphs; else echo table > \"$5.columns.tsv\"; fi\n").unwrap();
    let script = format!(
        "set -euo pipefail\nchmod +x {bin}\nOUT={out}; THREADS=2; BIN={dir}\nsay() {{ :; }}\n{}\n{}\nstage_exonmap\n",
        rs_helpers(),
        function_block("stage_exonmap"),
        bin = bin.display(),
        dir = dir.display(),
        out = out.display()
    );
    let run = || std::process::Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
    let o = run();
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("exonmap needs"));
    for f in ["clusters.tsv", "loci.gff3", "loci.gated.paf"] {
        std::fs::write(format!("{}.fam.{f}", out.display()), "x\n").unwrap();
    }
    let o = run();
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(std::fs::read_to_string(format!("{}.fam.exonmap.columns.tsv", out.display())).unwrap(), "table\n");
    assert!(std::path::Path::new(&format!("{}.fam.exonmap.gfa", out.display())).is_dir());
}

/// Opt-in `repeatloci` (registers 1698 / 1702): refuses without the assembly, then writes PREFIX.repeat_loci.tsv only.
#[test]
fn repeatloci_needs_the_assembly_and_then_writes_the_table() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("repeatloci");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, py, inp) = (dir.join("run"), dir.join("py.sh"), dir.join("in"));
    // stand-in for `annot_utils repeat-loci GTF FASTA - REF OUT --threads N` (rs_run; the Rust port of repeat_loci.py, register 2570)
    std::fs::write(&py, "#!/bin/bash\n[ \"$1 $4 $7 $8\" = 'repeat-loci - --threads 2' ] || exit 9\necho table > \"$6.tsv\"\necho seq > \"$6.fa\"\necho done\n").unwrap();
    std::fs::write(&inp, "x\n").unwrap();
    let script = format!(
        "set -euo pipefail\nexport RUSTLE_REPEAT_FASTA={inp}\nrs_run() {{ bash {py} \"$@\"; }}\nOUT={out}; BAM={inp}; FASTA={inp}; THREADS=2; RP_DRIVER_DIR=tools\nsay() {{ :; }}\n{}\nstage_repeatloci\n",
        function_block("stage_repeatloci"),
        py = py.display(),
        out = out.display(),
        inp = inp.display()
    );
    let run = || std::process::Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
    let o = run();
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("repeatloci needs"));
    std::fs::write(format!("{}.gtf", out.display()), "model\n").unwrap();
    let o = run();
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(std::fs::read_to_string(format!("{}.repeat_loci.tsv", out.display())).unwrap(), "table\n");
    assert!(!std::path::Path::new(&format!("{}.repeat_loci.tmp.fa", out.display())).exists());
    assert_eq!(std::fs::read_to_string(format!("{}.gtf", out.display())).unwrap(), "model\n");
}

/// Opt-in `trunc5` (register 1677): refuses without the assembly, then writes PREFIX.trunc5.gtf and leaves PREFIX.gtf alone.
#[test]
fn trunc5_needs_the_assembly_and_then_writes_the_trunc5_gtf() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("trunc5");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, py, inp) = (dir.join("run"), dir.join("py.sh"), dir.join("in"));
    std::fs::write(&py, "#!/bin/bash\necho annotated > \"$4\"\necho done\n").unwrap();
    std::fs::write(&inp, "x\n").unwrap();
    let script = format!(
        "set -euo pipefail\nrs_run() {{ bash {py} \"$@\"; }}\nOUT={out}; BAM={inp}; FASTA={inp}; THREADS=2; RP_DRIVER_DIR=tools\nsay() {{ :; }}\n{}\nstage_trunc5\n",
        function_block("stage_trunc5"),
        py = py.display(),
        out = out.display(),
        inp = inp.display()
    );
    let run = || std::process::Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
    let o = run();
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("trunc5 needs"));
    let gtf = format!("{}.gtf", out.display());
    std::fs::write(&gtf, "model\n").unwrap();
    let o = run();
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(std::fs::read_to_string(format!("{}.trunc5.gtf", out.display())).unwrap(), "annotated\n");
    assert_eq!(std::fs::read_to_string(&gtf).unwrap(), "model\n");
}

/// Opt-in `chainscore` (register 1761): refuses without the assembly, then writes PREFIX.chainscore.gtf and leaves PREFIX.gtf alone.
#[test]
fn chainscore_needs_the_assembly_and_then_writes_the_chainscore_gtf() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("chainscore");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, bin, inp) = (dir.join("run"), dir.join("rustle"), dir.join("in"));
    // stand-in for `utilities chain-score MODEL GTF BAM FASTA OUT THREADS` (the default model is `frozen9`: the Rust command)
    std::fs::write(&bin, "#!/bin/bash\n[ \"$2\" = --help ] && exit 0\necho annotated > \"$6\"\necho done\n").unwrap();
    std::fs::write(&inp, "x\n").unwrap();
    let script = format!(
        "set -euo pipefail\nchmod +x {bin}\nOUT={out}; BAM={inp}; FASTA={inp}; THREADS=2; RP_DRIVER_DIR=tools; BIN={dir}\nsay() {{ :; }}\n{}\n{}\n{}\n{}\nstage_chainscore\n",
        rs_helpers(),
        function_block("chainscore_model"),
        function_block("chainscore_cmd"),
        function_block("stage_chainscore"),
        bin = bin.display(),
        dir = dir.display(),
        out = out.display(),
        inp = inp.display()
    );
    let run = || std::process::Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
    let o = run();
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("chainscore needs"));
    let gtf = format!("{}.gtf", out.display());
    std::fs::write(&gtf, "model\n").unwrap();
    let o = run();
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(std::fs::read_to_string(format!("{}.chainscore.gtf", out.display())).unwrap(), "annotated\n");
    assert_eq!(std::fs::read_to_string(&gtf).unwrap(), "model\n");
}

/// Opt-in `shortexons` (register 1753 / 1754 / 1757): refuses without the reads, then rewrites them, assembles the rewritten BAM through the
/// driver itself and leaves PREFIX.gtf alone; the rewritten BAM is removed.
#[test]
fn shortexons_needs_the_reads_and_then_writes_the_shortexons_gtf() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("shortexons");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, me, inp) = (dir.join("run"), dir.join("driver.sh"), dir.join("in"));
    // the stub driver: `assemble --bam B --fasta G --out P ..` writes P.gtf from the BAM it was given
    std::fs::write(&me, "#!/bin/bash\n[ \"$1\" = assemble ] && cat \"$3\" > \"$7.gtf\"\n").unwrap();
    let gtf = format!("{}.gtf", out.display());
    std::fs::write(&gtf, "model\n").unwrap();
    let script = |bam: &str| {
        format!(
            // rs_run stands in for `utilities short-exons BAM FASTA OUT.bam PREFIX THREADS`
            "set -euo pipefail\nOUT={out}; BAM={bam}; FASTA={inp}; THREADS=2; BIN=bin; RP_DRIVER_DIR=tools\nsay() {{ :; }}\nrs_run() {{ [ \"$1\" = short-exons ] && echo reads > \"$4\" && echo 3 units; }}\n{}\nstage_shortexons\n",
            function_block("stage_shortexons"),
            out = out.display(),
            inp = inp.display()
        )
    };
    let run = |bam: &str| std::process::Command::new("bash").arg("-c").arg(script(bam)).arg(&me).output().expect("run bash");
    std::fs::write(&inp, "x\n").unwrap();
    let o = run(&dir.join("missing").display().to_string());
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("shortexons needs"));
    let o = run(&inp.display().to_string());
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(std::fs::read_to_string(format!("{}.shortexons.gtf", out.display())).unwrap(), "reads\n");
    assert_eq!(std::fs::read_to_string(&gtf).unwrap(), "model\n");
    assert!(!PathBuf::from(format!("{}.shortexons.d", out.display())).exists());
}

/// Opt-in `shiftdrop` (register 1727 / 1730 / 1732): refuses without the assembly, then writes PREFIX.shiftdrop.gtf and leaves PREFIX.gtf alone.
#[test]
fn shiftdrop_needs_the_assembly_and_then_writes_the_shiftdrop_gtf() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("shiftdrop");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, py, inp) = (dir.join("run"), dir.join("py.sh"), dir.join("in"));
    std::fs::write(&py, "#!/bin/bash\necho annotated > \"$4\"\necho done\n").unwrap();
    std::fs::write(&inp, "x\n").unwrap();
    let script = format!(
        "set -euo pipefail\nrs_run() {{ bash {py} \"$@\"; }}\nOUT={out}; BAM={inp}; FASTA={inp}; THREADS=2; RP_DRIVER_DIR=tools\nsay() {{ :; }}\n{}\nstage_shiftdrop\n",
        function_block("stage_shiftdrop"),
        py = py.display(),
        out = out.display(),
        inp = inp.display()
    );
    let run = || std::process::Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
    let o = run();
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("shiftdrop needs"));
    let gtf = format!("{}.gtf", out.display());
    std::fs::write(&gtf, "model\n").unwrap();
    let o = run();
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(std::fs::read_to_string(format!("{}.shiftdrop.gtf", out.display())).unwrap(), "annotated\n");
    assert_eq!(std::fs::read_to_string(&gtf).unwrap(), "model\n");
}

/// Register 1761, default since 2026-11-16: the layered assembly is filtered by the chain score; RUSTLE_CHAINSCORE=0 turns it
/// off, and a failing filter leaves PREFIX.final.gtf as the layered run wrote it.
#[test]
fn the_final_gtf_is_filtered_by_the_chain_score_unless_switched_off_or_failing() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("final_chainscore");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, py, bin) = (dir.join("run"), dir.join("py.sh"), dir.join("rustle"));
    // stand-in for chainscore.py apply MODEL GTF BAM FASTA OUT THREADS GTF2 OUT2 (a model that is not `frozen9`)
    std::fs::write(&py, "#!/bin/bash\n[ -z \"${FAIL:-}\" ] || exit 1\necho \"$3\" > \"$7.model\"; echo scored > \"$7\"; echo filtered > \"${10}\"; echo 'x: dropped 1'\n").unwrap();
    // and for `utilities chain-score` with the same arguments (the default model, `frozen9`)
    std::fs::write(&bin, "#!/bin/bash\n[ \"$2\" = --help ] && exit 0\n[ -z \"${FAIL:-}\" ] || exit 1\necho \"$2\" > \"$6.model\"; echo scored > \"$6\"; echo filtered > \"$9\"; echo 'x: dropped 1'\n").unwrap();
    let fin = format!("{}.final.gtf", out.display());
    let run = |env: &str| {
        std::fs::write(&fin, "layered\n").unwrap();
        let script = format!(
            "set -euo pipefail\nchmod +x {bin}\nexport RUSTLE_PYTHON='bash {py}' {env}\nOUT={out}; BAM=b; FASTA=f; THREADS=2; RP_DRIVER_DIR=tools; BIN={dir}\nsay() {{ echo \"$*\"; }}\n{}\n{}\n{}\n{}\nfinal_chainscore\n",
            rs_helpers(),
            function_block("chainscore_model"),
            function_block("chainscore_cmd"),
            function_block("final_chainscore"),
            bin = bin.display(),
            dir = dir.display(),
            py = py.display(),
            out = out.display()
        );
        let o = std::process::Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
        assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
        (std::fs::read_to_string(&fin).unwrap(), String::from_utf8_lossy(&o.stdout).into_owned())
    };
    assert_eq!(run("").0, "filtered\n");
    assert_eq!(std::fs::read_to_string(format!("{}.chainscore.gtf", out.display())).unwrap(), "scored\n");
    // the weight file: r1813 (default since 2026-11-19, register 1816) unless RUSTLE_CHAINSCORE_MODEL names another one (r1677, the earlier default) or gives a path
    let model = || std::fs::read_to_string(format!("{}.chainscore.gtf.tmp.model", out.display())).unwrap();
    assert_eq!(model(), "tools/data/chainscore_r1813.json\n");
    run("RUSTLE_CHAINSCORE_MODEL=r1677");
    assert_eq!(model(), "tools/data/chainscore_r1677.json\n");
    run("RUSTLE_CHAINSCORE_MODEL=/some/where/m.json");
    assert_eq!(model(), "/some/where/m.json\n");
    assert_eq!(run("RUSTLE_CHAINSCORE=0").0, "layered\n");
    let (kept, said) = run("FAIL=1");
    assert_eq!(kept, "layered\n");
    assert!(said.contains("WARNING the chain score filter failed"), "{said}");
}

/// Opt-in `famwise` (2026-11-18): `bam_tables eq-classes` with its `--famwise` switch, then `bam_tables famwise` on the tables it wrote; refuses
/// the ratio band; plain `eqclasses` is called exactly as before.
#[test]
fn famwise_runs_eqclasses_with_the_switch_then_the_layer() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("famwise");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, py, inp) = (dir.join("run"), dir.join("rustle"), dir.join("in"));
    // stand-in for the binary: logs its arguments and writes the files each command would write
    std::fs::write(
        &py,
        "#!/bin/bash\n[ \"$2\" != --help ] || exit 0\necho \"$*\" >> \"$(dirname \"$0\")/calls.txt\"\ncase \"$1\" in\n  eq-classes) echo exact; echo wide; : > \"$5.loci.tsv\"; : > \"$5.classes.tsv\"\n    while [ $# -gt 1 ]; do if [ \"$1\" = --famwise ]; then : > \"$2.reads.tsv\"; : > \"$2.placed.tsv\"; fi; shift; done;;\n  famwise) [ -z \"${FAIL_LAYER:-}\" ] || exit 3; for x in tx.tsv classes.tsv families.tsv gtf; do : > \"$3.$x\"; done; echo layer;;\nesac\n",
    )
    .unwrap();
    std::fs::write(&inp, "x\n").unwrap();
    std::fs::write(format!("{}.families.gtf", out.display()), "loci\n").unwrap();
    std::fs::write(format!("{}.molecules.tsv", out.display()), "scores\n").unwrap();
    let script = |call: &str| {
        format!(
            "set -euo pipefail\nchmod +x {py}\nOUT={out}; BAM={inp}; FASTA={inp}; FAM_GTF=$OUT.families.gtf; BRIDGE_MODE=f1v2; JOB_THREADS=2; NAMES=; RP_DRIVER_DIR=tools; RUSTLE_EXCLUDE_BED=; BIN={dir}\nsay() {{ :; }}\n{}\n{}\n{}\n{}\n{call}\n",
            rs_helpers(),
            function_block("fam_gtf_guard"),
            function_block("stage_eqclasses"),
            function_block("stage_famwise"),
            py = py.display(),
            dir = dir.display(),
            out = out.display(),
            inp = inp.display()
        )
    };
    let run_env = |call: &str, var: Option<(&str, &str)>| {
        let mut c = std::process::Command::new("bash");
        c.arg("-c").arg(script(call)).env_remove("RUSTLE_EQ_RATIO").env_remove("RP_FAMWISE").env_remove("FAIL_LAYER");
        if let Some((k, v)) = var {
            c.env(k, v);
        }
        c.output().expect("run bash")
    };
    let run = |call: &str, ratio: Option<&str>| run_env(call, ratio.map(|r| ("RUSTLE_EQ_RATIO", r)));
    let calls = || std::fs::read_to_string(dir.join("calls.txt")).unwrap_or_default();
    let o = run("stage_famwise", Some("0.98"));
    assert_eq!(o.status.code(), Some(2), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("famwise needs the window band"));
    assert_eq!(calls(), "", "nothing may run before the refusal");
    let o = run("stage_famwise", None);
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    let c = calls();
    let lines: Vec<&str> = c.lines().collect();
    assert_eq!(lines.len(), 2, "{c}");
    assert!(lines[0].starts_with("eq-classes ") && lines[0].contains("--famwise"), "{c}");
    assert!(lines[1].starts_with("famwise ") && lines[1].contains("--eq-loci") && lines[1].contains("--min-link 1"), "{c}");
    for f in ["famwise.reads.tsv", "famwise.placed.tsv", "famwise.tx.tsv", "famwise.classes.tsv", "famwise.families.tsv", "famwise.gtf", "eq.loci.tsv", "eq.classes.tsv"] {
        assert!(std::path::Path::new(&format!("{}.{f}", out.display())).exists(), "{f} missing");
    }
    let left: Vec<_> = std::fs::read_dir(&dir).unwrap().filter_map(|e| e.ok()).map(|e| e.file_name().to_string_lossy().into_owned()).filter(|n| n.contains(".eq.tmp")).collect();
    assert!(left.is_empty(), "temporary files left: {left:?}");
    std::fs::remove_file(dir.join("calls.txt")).unwrap();
    let o = run("stage_eqclasses", None);
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(!calls().contains("--famwise"), "plain eqclasses must not pass the switch: {}", calls());
    // the layer fails: the tables of the BAM pass stay for inspection, no derived product (stale or partial) is left
    let o = run_env("stage_famwise", Some(("FAIL_LAYER", "1")));
    assert_eq!(o.status.code(), Some(1), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("famwise failed"));
    let has = |f: &str| std::path::Path::new(&format!("{}.{f}", out.display())).exists();
    assert!(has("famwise.reads.tsv") && has("famwise.placed.tsv"), "the BAM-pass tables must be kept");
    for f in ["famwise.tx.tsv", "famwise.classes.tsv", "famwise.families.tsv", "famwise.gtf"] {
        assert!(!has(f), "{f} of the earlier run left beside a failed one");
    }
}

/// User 2026-12-07 (registers 2195 / 2199): `proteins` without `--gff` is the isoform-only layer. Every transcript gets its
/// open frame (`--open-all`) and the proteins are aligned exactly (PF_ALIGN=sw) when the pipeline's Python has parasail,
/// else by blastp. RUSTLE_PROTEINS_OPEN_ALL=0 and `--gff` keep the earlier forms.
#[test]
fn proteins_without_an_annotation_takes_every_open_frame_and_the_exact_alignment() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("proteins");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("bin")).expect("create scratch dir");
    let (out, log, py) = (dir.join("run"), dir.join("py.log"), dir.join("py.sh"));
    // the stub interpreter answers `-c 'import parasail'` with $PARASAIL and logs every script with the alignment it sees
    std::fs::write(&py, "#!/bin/bash\nif [ \"$1\" = -c ]; then exit \"$PARASAIL\"; fi\necho \"$(basename \"$1\") PF_ALIGN=${PF_ALIGN:-unset} PF_MASK_BED=${PF_MASK_BED:-unset} PF_CLUSTER=${PF_CLUSTER:-unset} PF_MEASURE=${PF_MEASURE:-unset} $*\" >> \"$LOG\"\n").unwrap();
    for p in ["gtf", "fam.clusters.tsv", "fam.copies.tsv", "fam.loci.gated.paf", "fa", "gff"] {
        std::fs::write(format!("{}.{p}", out.display()), "x\n").unwrap();
    }
    let text = std::fs::read_to_string(driver()).expect("read the driver");
    let pf_align = text.lines().find(|l| l.starts_with("pf_align() {")).expect("the driver has no pf_align()");
    let run = |env: &str| {
        let _ = std::fs::remove_file(&log);
        let script = format!(
            "set -euo pipefail\nfor t in gffread orfanage miniprot blastp; do printf '#!/bin/sh\\n' > {bin}/$t; chmod +x {bin}/$t; done\nchmod +x {py}\nexport PATH={bin}:$PATH LOG={log} RUSTLE_PYTHON={py} PARASAIL=0 {env}\nOUT={out}; FASTA={out}.fa; THREADS=2; RP_DRIVER_DIR=tools; BIN={bin}\nprintf '#!/bin/sh\\n[ \"$2\" = --help ] && exit 0\\necho \"annot_utils $*\" >> \"$LOG\"\\n' > {bin}/annot_utils; chmod +x {bin}/annot_utils\nsay() {{ :; }}\n{pf_align}\n{}\n{}\nstage_proteins\n",
            rs_helpers(),
            function_block("stage_proteins"),
            bin = dir.join("bin").display(),
            log = log.display(),
            py = py.display(),
            out = out.display()
        );
        let o = Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
        assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
        let l: Vec<String> = std::fs::read_to_string(&log).unwrap().lines().map(String::from).collect();
        assert!(l[0].starts_with("transcript_proteins.py") && l[1].starts_with("protein_families.py"), "{l:?}");
        // the strict family table: the three Rust commands, in order, and no script (audit 2026-12-13: this step was dead in the test)
        let cmds: Vec<&str> = l[2..].iter().map(|x| x.split(' ').take(2).last().unwrap_or("")).collect();
        assert_eq!(cmds, ["family-tiers", "protein-tier", "veto-two-lines"], "{l:?}");
        (l[0].contains("--open-all"), l[1].contains("PF_ALIGN=sw"), l[1].contains("PF_ALIGN=blastp"))
    };
    assert_eq!(run(""), (true, true, false), "no annotation, parasail there");
    assert_eq!(run("PARASAIL=1"), (true, false, true), "no annotation, no parasail: blastp");
    assert_eq!(run("RUSTLE_PROTEINS_OPEN_ALL=0"), (false, true, false), "switched off: family transcripts only");
    assert_eq!(run(&format!("GFF={}.gff", out.display())), (false, false, true), "with an annotation nothing changes");
    assert_eq!(run("PF_ALIGN=blastp"), (true, false, true), "PF_ALIGN forces the alignment");
    // user 2026-12-08 (register 2231): the repeat filter is on when the sidecar BED sits beside the genome
    let mask = || std::fs::read_to_string(&log).unwrap().lines().nth(1).unwrap().split(' ').find(|w| w.starts_with("PF_MASK_BED=")).unwrap().to_string();
    assert_eq!(mask(), "PF_MASK_BED=unset", "no sidecar: no filter");
    let bed = format!("{}.fa.protein_repeats.bed", out.display());
    std::fs::write(&bed, "c\t0\t9\n").unwrap();
    run("");
    assert_eq!(mask(), format!("PF_MASK_BED={bed}"), "sidecar beside the genome: filter on");
    run("RUSTLE_PROTEINS_REPEATS=");
    assert_eq!(mask(), "PF_MASK_BED=unset", "set empty: off");
    // user 2026-12-09 (registers 2234-2237, 2240): similar positions grouped by MCL are the default; 0 = identity and components
    let line = || std::fs::read_to_string(&log).unwrap().lines().nth(1).unwrap().to_string();
    assert!(line().contains("PF_CLUSTER=mcl PF_MEASURE=similar"), "default: {}", line());
    run("RUSTLE_PROTEINS_SIMILAR=0");
    assert!(line().contains("PF_CLUSTER=unset PF_MEASURE=unset"), "switched off: {}", line());
    run("PARASAIL=1");
    assert!(line().contains("PF_CLUSTER=unset PF_MEASURE=unset"), "no exact alignment: the rule before, {}", line());
}

/// User 2026-12-08 (register 2213): stage `haplotypes`, a default side product of `all`. It reads the layered assembly when
/// there is one, passes the family loci when the families ran, and refuses without the BAM. Since 2026-12-19 the report is
/// `bam_tables hap-report` called directly; hap_phase.py runs only for its own switches or when the binary fails.
#[test]
fn haplotypes_reads_the_final_assembly_and_the_family_loci() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("haplotypes");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, log, py) = (dir.join("run"), dir.join("py.log"), dir.join("py.sh"));
    std::fs::write(&py, "#!/bin/bash\nif [ \"$1\" = -c ]; then exit 0; fi\necho \"$(basename \"$1\") $*\" >> \"$LOG\"\necho \"hap_fasta=${HAP_FASTA:-}\" >> \"$LOG\"\necho summary\n").unwrap();
    let run = |env: &str, files: &[&str]| {
        let _ = std::fs::remove_file(&log);
        for p in ["gtf", "final.gtf", "fam.loci.tsv", "bam", "fa"] {
            let f = format!("{}.{p}", out.display());
            if files.contains(&p) { std::fs::write(&f, "x\n").unwrap() } else { let _ = std::fs::remove_file(&f); }
        }
        let script = format!(
            "set -euo pipefail\nchmod +x {py}\nexport LOG={log} RUSTLE_PYTHON={py} {env}\nOUT={out}; BAM={out}.bam; FASTA={out}.fa; THREADS=2; RP_DRIVER_DIR=tools\nsay() {{ :; }}\nrs_run() {{ echo \"rs_run $*\" >> \"$LOG\"; [ -z \"${{RS_FAIL:-}}\" ]; }}\n{}\nstage_haplotypes\n",
            function_block("stage_haplotypes"),
            log = log.display(),
            py = py.display(),
            out = out.display()
        );
        let o = Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
        (o.status.code(), std::fs::read_to_string(&log).unwrap_or_default())
    };
    let o = out.display();
    let (rc, l) = run("X=1", &["gtf", "final.gtf", "fam.loci.tsv", "bam"]);
    assert!(rc == Some(0) && l == format!("rs_run hap-report {o}.final.gtf {o}.bam {o} 2 --fam {o}.fam.loci.tsv --fasta  --link 3 --link-share 0.8 --max-subs 0 --one-copy  --extra\n"), "{rc:?} {l}");
    let (rc, l) = run("X=1", &["gtf", "bam"]);
    assert!(rc == Some(0) && l.contains(&format!("hap-report {o}.gtf ")) && l.contains("--fam  --fasta "), "no layered assembly, no families: {rc:?} {l}");
    assert_eq!(run("X=1", &["gtf"]).0, Some(2), "no BAM");
    // user 2026-12-10 (registers 2330-2332): with --fasta the phased products are a default
    let (rc, l) = run("HAP_LINK=5 HAP_LINK_SHARE=0.5 HAP_MAX_SUBS=0.01", &["gtf", "bam", "fa"]);
    assert!(rc == Some(0) && l.contains(&format!("--fasta {o}.fa --link 5 --link-share 0.5 --max-subs 0.01 ")), "genome and HAP_ settings given: {rc:?} {l}");
    // the script: for its own switches (the binary is not asked), and when the binary fails
    for env in ["HAP_DUMP=1", "RUSTLE_HAP_COLLECT_PYTHON=1", "HAP_INDELS=1"] {
        let (rc, l) = run(env, &["gtf", "final.gtf", "fam.loci.tsv", "bam", "fa"]);
        assert!(rc == Some(0) && l.starts_with("hap_phase.py") && l.contains(" report ") && l.contains("run.fam.loci.tsv --extra\nhap_fasta=") && l.trim_end().ends_with("run.fa"), "{env}: {rc:?} {l}");
    }
    // register 2574: the one-copy BED goes to the binary; the script has no such rule and is refused with it
    let (rc, l) = run("RUSTLE_HAP_ONECOPY=/x/one.bed", &["gtf", "bam", "fa"]);
    assert!(rc == Some(0) && l.contains(" --one-copy /x/one.bed --extra"), "{rc:?} {l}");
    assert_eq!(run("RUSTLE_HAP_ONECOPY=/x/one.bed HAP_DUMP=1", &["gtf", "bam", "fa"]).0, Some(2), "one-copy regions with the script");
    // register 2577: the sensitive settings are one switch, the binary's alone
    let (rc, l) = run("RUSTLE_HAP_SENSITIVE=1", &["gtf", "bam", "fa"]);
    assert!(rc == Some(0) && l.contains(" --one-copy  --min-alt 4 --share-lo 0.15 --keep-clean-third --extra"), "{rc:?} {l}");
    assert_eq!(run("RUSTLE_HAP_SENSITIVE=1 HAP_DUMP=1", &["gtf", "bam", "fa"]).0, Some(2), "sensitive settings with the script");
    let (rc, l) = run("RUSTLE_HAP_CAP=20000", &["gtf", "bam", "fa"]);
    assert!(rc == Some(0) && l.contains(" --one-copy  --cap 20000 --extra"), "{rc:?} {l}");
    let (rc, l) = run("HAP_INDELS=1", &["gtf", "bam"]);
    assert!(rc == Some(0) && l.starts_with("rs_run hap-report"), "HAP_INDELS=1 without a genome stays in Rust: {rc:?} {l}");
    let (rc, l) = run("RS_FAIL=1", &["gtf", "bam"]);
    assert!(rc == Some(0) && l.starts_with("rs_run hap-report") && l.contains("\nhap_phase.py ") && l.ends_with("hap_fasta=\n"), "binary failed: {rc:?} {l}");
}

/// Register 2424 (user 2026-12-14): `RUSTLE_HAP_HOM=1` adds `utilities hom-rows` after the report, on the family loci and
/// the genome; off by default, refused with any other value or without the genome or the family loci.
#[test]
fn haplotypes_writes_homozygous_rows_only_when_asked() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("haplotypes_hom");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, log, py) = (dir.join("run"), dir.join("py.log"), dir.join("py.sh"));
    std::fs::write(&py, "#!/bin/bash\nif [ \"$1\" = -c ]; then exit 0; fi\necho \"$(basename \"$1\") $*\" >> \"$LOG\"\necho summary\n").unwrap();
    let run = |env: &str, files: &[&str]| {
        let _ = std::fs::remove_file(&log);
        for p in ["final.gtf", "fam.loci.tsv", "bam", "fa"] {
            let f = format!("{}.{p}", out.display());
            if files.contains(&p) { std::fs::write(&f, "x\n").unwrap() } else { let _ = std::fs::remove_file(&f); }
        }
        let script = format!(
            "set -euo pipefail\nchmod +x {py}\nexport LOG={log} RUSTLE_PYTHON={py} {env}\nOUT={out}; BAM={out}.bam; FASTA={out}.fa; THREADS=2; RP_DRIVER_DIR=tools\nsay() {{ :; }}\nrs_run() {{ echo \"rs_run $*\" >> \"$LOG\"; echo rows; }}\n{}\nstage_haplotypes\n",
            function_block("stage_haplotypes"),
            log = log.display(),
            py = py.display(),
            out = out.display()
        );
        let o = Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
        (o.status.code(), std::fs::read_to_string(&log).unwrap_or_default())
    };
    let all = ["final.gtf", "fam.loci.tsv", "bam", "fa"];
    let (rc, l) = run("X=1", &all);
    assert!(rc == Some(0) && l.contains("hap-report") && !l.contains("hom-rows"), "off by default: {rc:?} {l}");
    assert!(!run("RUSTLE_HAP_HOM=0", &all).1.contains("hom-rows"));
    let (rc, l) = run("RUSTLE_HAP_HOM=1", &all);
    let o = out.display();
    assert!(rc == Some(0) && l.lines().last() == Some(format!("rs_run hom-rows {o}.final.gtf {o}.fam.loci.tsv {o}.bam {o}.fa {o} 2").as_str()), "{rc:?} {l}");
    assert_eq!(run("RUSTLE_HAP_HOM=yes", &all).0, Some(2), "a bad value");
    assert_eq!(run("RUSTLE_HAP_HOM=1", &["final.gtf", "fam.loci.tsv", "bam"]).0, Some(2), "no genome");
    assert_eq!(run("RUSTLE_HAP_HOM=1", &["final.gtf", "bam", "fa"]).0, Some(2), "no family loci");
}

/// User 2026-12-08 (registers 2214, 2215): stage `hapcompare`, by name only. Both samples are read on merged gene models with
/// the family loci of either left out; it refuses without the second sample or with an unknown mode.
#[test]
fn hapcompare_reads_both_samples_on_merged_models() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("hapcompare");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, log, py) = (dir.join("run"), dir.join("py.log"), dir.join("py.sh"));
    std::fs::write(&py, "#!/bin/bash\nif [ \"$1\" = -c ]; then exit 0; fi\necho \"$(basename \"$1\") $*\" >> \"$LOG\"\necho summary\n").unwrap();
    for p in ["run.gtf", "run.bam", "run.fam.loci.tsv", "b.final.gtf", "b.bam"] { std::fs::write(dir.join(p), "x\n").unwrap(); }
    let run = |env: &str| {
        let _ = std::fs::remove_file(&log);
        let script = format!(
            "set -euo pipefail\nchmod +x {py}\nexport LOG={log} RUSTLE_PYTHON={py} {env}\nOUT={out}; BAM={out}.bam; THREADS=4; RP_DRIVER_DIR=tools\nsay() {{ :; }}\n{}\nstage_hapcompare\n",
            function_block("stage_hapcompare"),
            log = log.display(),
            py = py.display(),
            out = out.display()
        );
        let o = Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
        (o.status.code(), std::fs::read_to_string(&log).unwrap_or_default())
    };
    let with = format!("RUSTLE_HAPCOMPARE_WITH={d}/b,{d}/b.bam", d = dir.display());
    let (rc, l) = run(&with);
    let reports: Vec<&str> = l.lines().filter(|x| x.starts_with("hap_phase.py") && x.contains(" report ")).collect();
    assert!(rc == Some(0) && reports.len() == 2 && reports.iter().all(|x| x.contains("run.hapcompare.models.gtf") && x.trim_end().ends_with("run.fam.loci.tsv --extra")), "{rc:?} {l}");
    assert!(reports.iter().any(|x| x.contains("run.bam")) && reports.iter().any(|x| x.contains("/b.bam")), "{l}");
    assert!(l.contains(" models ") && l.contains("run.gtf") && l.contains("b.final.gtf") && l.lines().last().unwrap().contains(" across "), "{l}");
    let (rc, l) = run(&format!("{with} RUSTLE_HAPCOMPARE_MODE=same"));
    assert!(rc == Some(0) && l.lines().last().unwrap().contains(" same "), "{rc:?} {l}");
    assert_eq!(run(&format!("{with} RUSTLE_HAPCOMPARE_MODE=other")).0, Some(2), "unknown mode");
    assert_eq!(run("X=1").0, Some(2), "no second sample");
}

/// Opt-in `graphcmp` (register 2249): refuses without the families output or an assembly, then runs the tool on the final assembly.
#[test]
fn graphcmp_needs_the_copies_table_and_an_assembly() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("graphcmp");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, py) = (dir.join("run"), dir.join("py.sh"));
    // stand-in for graph_compare.py stage PREFIX.fam GENOME GTF OUT_DIR: records the assembly it was given
    std::fs::write(&py, "#!/bin/bash\nmkdir \"$6\"; echo \"$2 $5\" > \"$6/summary.tsv\"; echo done\n").unwrap();
    let script = format!(
        "set -euo pipefail\nexport RUSTLE_PYTHON='bash {py}'\nOUT={out}; FASTA=g.fa; RP_DRIVER_DIR=tools\nsay() {{ :; }}\n{}\nstage_graphcmp\n",
        function_block("stage_graphcmp"),
        py = py.display(),
        out = out.display()
    );
    let run = || std::process::Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
    let o = run();
    assert!(o.status.code() == Some(2) && String::from_utf8_lossy(&o.stderr).contains("graphcmp needs"), "{:?}", o);
    std::fs::write(format!("{}.fam.copies.tsv", out.display()), "x\n").unwrap();
    let o = run();
    assert!(o.status.code() == Some(2) && String::from_utf8_lossy(&o.stderr).contains("the assembly"), "{:?}", o);
    std::fs::write(format!("{}.gtf", out.display()), "x\n").unwrap();
    // families after the assembly, as in a run (on filesystems with sub-second times the copies table was older and refused)
    std::fs::write(format!("{}.fam.copies.tsv", out.display()), "x\n").unwrap();
    assert_eq!(run().status.code(), Some(0));
    let got = std::fs::read_to_string(format!("{}.fam.graphcmp/summary.tsv", out.display())).unwrap();
    assert_eq!(got, format!("stage {}.gtf\n", out.display()));
    std::fs::write(format!("{}.final.gtf", out.display()), "x\n").unwrap();
    assert_eq!(run().status.code(), Some(0));
    let got = std::fs::read_to_string(format!("{}.fam.graphcmp/summary.tsv", out.display())).unwrap();
    assert_eq!(got, format!("stage {}.final.gtf\n", out.display()));
}

/// Opt-in `graph` (register 2569): refuses without the families output; runs graphcmp then the aggregator, with the
/// haplotypes stage's VCF only when it exists.
#[test]
fn graph_runs_graphcmp_then_the_aggregator() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("graph");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, py) = (dir.join("run"), dir.join("py.sh"));
    // stand-in for both tools: records each call with the VCF and timeout it saw
    std::fs::write(&py, "#!/bin/bash\necho \"$(basename $1) $2 vcf=$RUSTLE_GRAPHCMP_VCF pl=$RUSTLE_GRAPHCMP_PLACED t=$RUSTLE_GRAPH_TIMEOUT\" >> \"$OUT_LOG\"; echo $RUSTLE_GRAPH_JOBS > \"$OUT_LOG.jobs\"; echo done\n").unwrap();
    let script = format!(
        "set -euo pipefail\nexport RUSTLE_PYTHON='bash {py}' OUT_LOG={out}.calls\nOUT={out}; FASTA=g.fa; RP_DRIVER_DIR=tools; JOB_THREADS=${{T:-8}}\nsay() {{ :; }}\nrs_run() {{ bash {py} \"$@\"; }}\n{}\nstage_graph\n",
        function_block("stage_graph"),
        py = py.display(),
        out = out.display()
    );
    let run = || std::process::Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
    let o = run();
    assert!(o.status.code() == Some(2) && String::from_utf8_lossy(&o.stderr).contains("graph needs"), "{:?}", o);
    std::fs::write(format!("{}.gtf", out.display()), "x\n").unwrap();
    std::fs::write(format!("{}.fam.copies.tsv", out.display()), "x\n").unwrap();
    assert_eq!(run().status.code(), Some(0));
    let calls = format!("{}.calls", out.display());
    assert_eq!(std::fs::read_to_string(&calls).unwrap(), "graph_compare.py stage vcf= pl= t=600\ngraph-aggregate aggregate vcf= pl= t=\n");
    // family workers: every thread up to 8, a quarter of the threads above 32, RUSTLE_GRAPH_JOBS over both
    for (threads, set, jobs) in [("1", "", "1"), ("4", "", "4"), ("8", "", "8"), ("16", "", "8"), ("72", "", "18"), ("72", "3", "3")] {
        let o = std::process::Command::new("bash").arg("-c").arg(&script).env("T", threads).env("RUSTLE_GRAPH_JOBS", set).output().expect("run bash");
        assert_eq!(o.status.code(), Some(0));
        assert_eq!(std::fs::read_to_string(format!("{calls}.jobs")).unwrap().trim(), jobs, "{threads} threads");
    }
    std::fs::remove_file(&calls).unwrap();
    std::fs::write(format!("{}.hap.vcf", out.display()), "x\n").unwrap();
    assert_eq!(run().status.code(), Some(0));
    assert!(std::fs::read_to_string(&calls).unwrap().starts_with(&format!("graph_compare.py stage vcf={}.hap.vcf pl= t=600\n", out.display())));
    // stage `placed` ran after families: its sequences go on the graph
    std::fs::remove_file(&calls).unwrap();
    std::fs::create_dir_all(format!("{}.placed.d", out.display())).unwrap();
    std::fs::write(format!("{}.placed.d/contigs.tsv", out.display()), "x\n").unwrap();
    std::fs::write(format!("{}.placed.fa", out.display()), "x\n").unwrap();
    assert_eq!(run().status.code(), Some(0));
    assert!(std::fs::read_to_string(&calls).unwrap().starts_with(&format!("graph_compare.py stage vcf={o}.hap.vcf pl={o}.placed t=600\n", o = out.display())));
}

/// 2026-12-22: `all` warns, and still runs flag, when the memory is below what flag peaked at on small samples.
#[test]
fn all_warns_when_memory_is_short_for_flag() {
    for (gb, warns) in [(16u64, true), (31, true), (64, false), (0, false)] {
        let kb = (gb * 1048576).to_string();
        let (_, code, err) = dispatch_env(&format!("all_mem{gb}"), "all", false, false, &[("JOB_MEM_KB", &kb)]);
        assert_eq!(code, 0, "{err}");
        let log = std::fs::read_to_string(common::scratch().join(format!("pipeline_driver_dispatch/all_mem{gb}.log"))).unwrap();
        assert!(log.lines().any(|l| l == "flag_bg"), "flag still runs: {log}");
        assert_eq!(err.contains("--low-mem --no-flag"), warns, "{gb} GB: {err}");
    }
}

/// Row 2569 (user 2026-12-21): `all` ends with stage `graph` when the families table exists and seqwish + vg are on PATH;
/// RUSTLE_GRAPH=0 turns it off, =1 makes missing tools an error; an up-to-date PREFIX.graph is not built again.
#[test]
fn all_ends_with_the_graph_stage_when_its_tools_are_there() {
    let dir = common::scratch().join("pipeline_driver_dispatch");
    let bin = dir.join("graph_tools");
    std::fs::create_dir_all(&bin).unwrap();
    for t in ["seqwish", "vg"] {
        let p = bin.join(t);
        std::fs::write(&p, "#!/bin/sh\n").unwrap();
        std::fs::set_permissions(&p, std::os::unix::fs::PermissionsExt::from_mode(0o755)).unwrap();
    }
    let path = format!("{}:{}", bin.display(), std::env::var("PATH").unwrap_or_default());
    // the families table a minute old: file times of the scratch file system may be whole seconds (same second = not up to date)
    let fam = |tag: &str| {
        let _ = std::fs::remove_dir_all(dir.join(format!("{tag}.graph")));
        let p = dir.join(format!("{tag}.fam.copies.tsv"));
        std::fs::write(&p, "x\n").unwrap();
        let old = std::time::SystemTime::now() - std::time::Duration::from_secs(60);
        std::fs::File::options().write(true).open(&p).unwrap().set_modified(old).unwrap();
    };
    fam("all_graph");
    let (ran, code, _) = dispatch_env("all_graph", "all", false, false, &[("PATH", &path), ("RUSTLE_GRAPH", "")]);
    assert_eq!((ran.last().map(String::as_str), code), (Some("graph"), 0), "{ran:?}");
    // up to date: not built again
    std::fs::create_dir_all(dir.join("all_graph.graph")).unwrap();
    std::fs::write(dir.join("all_graph.graph/aggregate.tsv"), "x\n").unwrap();
    let (ran, code, _) = dispatch_env("all_graph", "all", false, false, &[("PATH", &path), ("RUSTLE_GRAPH", "")]);
    assert_eq!(code, 0);
    assert!(!ran.contains(&"graph".to_string()), "{ran:?}");
    fam("all_graph0");
    let (ran, code, _) = dispatch_env("all_graph0", "all", false, false, &[("PATH", &path), ("RUSTLE_GRAPH", "0")]);
    assert_eq!(code, 0);
    assert!(!ran.contains(&"graph".to_string()), "{ran:?}");
    // no tools (when the test machine itself has none on PATH): a note, or a stop under RUSTLE_GRAPH=1
    let have = std::process::Command::new("bash").arg("-c").arg("command -v seqwish || command -v vg").output().unwrap().status.success();
    if !have {
        fam("all_graph_none");
        let (ran, code, _) = dispatch_env("all_graph_none", "all", false, false, &[("RUSTLE_GRAPH", "")]);
        assert_eq!(code, 0);
        assert!(!ran.contains(&"graph".to_string()), "{ran:?}");
        let (_, code, _) = dispatch_env("all_graph_none", "all", false, false, &[("RUSTLE_GRAPH", "1")]);
        assert_eq!(code, 2);
    }
}

/// Opt-in `xlift` (register 2526): refuses without an assembly or a target genome; compares only when --target-gtf is given.
#[test]
fn xlift_needs_an_assembly_and_a_target_genome() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("xlift");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, py, tg) = (dir.join("run"), dir.join("py.sh"), dir.join("t.fa"));
    // stand-in for `annot_utils xlift` (rs_run; row 2570): appends the subcommand and its first file argument to a record
    std::fs::write(&py, format!("#!/bin/bash\necho \"$2 $3\" >> {0}/calls\necho \"$*\" >> {0}/args\necho done\n", dir.display())).unwrap();
    let script = |extra: &str| {
        format!(
            "set -euo pipefail\nrs_run() {{ bash {py} \"$@\"; }}\nOUT={out}; FASTA=g.fa; RP_DRIVER_DIR=tools; THREADS=1; BIN=bin; {extra}\nsay() {{ :; }}\n{}\nstage_xlift\n",
            function_block("stage_xlift"),
            py = py.display(),
            out = out.display()
        )
    };
    let run = |extra: &str| std::process::Command::new("bash").arg("-c").arg(script(extra)).output().expect("run bash");
    let target = format!("TARGET={}", tg.display());
    let o = run(&target);
    assert!(o.status.code() == Some(2) && String::from_utf8_lossy(&o.stderr).contains("the assembly"), "{:?}", o);
    std::fs::write(format!("{}.gtf", out.display()), "x\n").unwrap();
    let o = run("");
    assert!(o.status.code() == Some(2) && String::from_utf8_lossy(&o.stderr).contains("--target GENOME.fa"), "{:?}", o);
    std::fs::write(&tg, ">t\nA\n").unwrap();
    let o = run(&format!("{target}; TARGET_GTF=nope"));
    assert!(o.status.code() == Some(2) && String::from_utf8_lossy(&o.stderr).contains("no such --target-gtf"), "{:?}", o);
    assert_eq!(run(&target).status.code(), Some(0));
    assert_eq!(run(&format!("{target}; TARGET_GTF={}", tg.display())).status.code(), Some(0));
    let calls = std::fs::read_to_string(dir.join("calls")).unwrap();
    let (g, x) = (format!("{}.gtf", out.display()), format!("{}.xlift", out.display()));
    assert_eq!(calls, format!("lift {g}\nlift {g}\ncompare {x}\n"));
    // the read check and the boundary check (registers 2530 / 2536b) are opt-in and belong to the comparison
    let before = std::fs::read_to_string(dir.join("args")).unwrap();
    assert!(!before.contains("--bam") && !before.contains("--boundary"), "{before}");
    let o = run(&format!("{target}; XLIFT_BOUNDARY=1"));
    assert!(o.status.code() == Some(2) && String::from_utf8_lossy(&o.stderr).contains("needs --target-gtf"), "{:?}", o);
    let o = run(&format!("{target}; TARGET_GTF={0}; TARGET_BAM=nope", tg.display()));
    assert!(o.status.code() == Some(2) && String::from_utf8_lossy(&o.stderr).contains("no such --target-bam"), "{:?}", o);
    assert_eq!(run(&format!("{target}; TARGET_GTF={0}; TARGET_BAM={0}; XLIFT_BOUNDARY=1", tg.display())).status.code(), Some(0));
    let args = std::fs::read_to_string(dir.join("args")).unwrap();
    assert!(args.lines().last().unwrap().contains(&format!("--bam {0} --boundary {g},g.fa,{0} --threads 1", tg.display())), "{args}");
}

/// Opt-in `partialcopies` (register 2617): refuses without the gene names or the genome's .fai; takes --index, else a genome index newer than the FASTA.
#[test]
fn partialcopies_needs_gene_names_and_picks_the_index() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("partialcopies");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (d, py) = (dir.display(), dir.join("py.sh"));
    std::fs::write(&py, format!("#!/bin/bash\necho \"$*\" >> {d}/args\n")).unwrap();
    let run = |extra: &str| {
        let s = format!(
            "set -uo pipefail\nBAM=b.bam; FASTA={d}/g.fa; GFF={d}/a.gff; OUT={d}/run; INDEX=; RP_DRIVER_DIR=tools; JOB_THREADS=2; {extra}\n{}\nstage_partialcopies\n",
            function_block("stage_partialcopies")
        );
        std::process::Command::new("bash").arg("-c").arg(s).env("RUSTLE_PYTHON", format!("bash {}", py.display())).env_remove("RUSTLE_PARTIALCOPIES_GENES").output().expect("run bash")
    };
    let genes = "RUSTLE_PARTIALCOPIES_GENES=A,B";
    let refused = |extra: &str, why: &str| {
        let o = run(extra);
        assert!(o.status.code() == Some(2) && String::from_utf8_lossy(&o.stderr).contains(why), "{o:?}");
    };
    refused("", "RUSTLE_PARTIALCOPIES_GENES");
    refused(genes, "has no .fai");
    for f in ["g.fa", "g.fa.fai", "a.gff"] {
        std::fs::write(dir.join(f), "x\n").unwrap();
    }
    assert_eq!(run(genes).status.code(), Some(0));
    assert_eq!(run(&format!("{genes}; touch -d '1 hour ago' {d}/g.fa; touch {d}/g.fa.splice.I8G.mmi")).status.code(), Some(0));
    assert_eq!(run(&format!("{genes}; INDEX=own.mmi")).status.code(), Some(0));
    assert_eq!(run(&format!("{genes}; RUSTLE_PYTHON=false")).status.code(), Some(1));
    let args = std::fs::read_to_string(dir.join("args")).unwrap();
    let l: Vec<&str> = args.lines().collect();
    assert_eq!(l.len(), 3, "{args}");
    assert!(l[0].contains("--genes A,B") && !l[0].contains("--index"), "{args}");
    assert!(l[1].ends_with(&format!("--index {d}/g.fa.splice.I8G.mmi")) && l[2].ends_with("--index own.mmi"), "{args}");
}

/// Opt-in `bridge` (register 2297): refuses without the gene-family tables of `proteins`.
#[test]
fn bridge_needs_the_gene_family_tables() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("bridge");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let script = format!(
        "set -euo pipefail\nOUT={}; FASTA=g.fa; RP_DRIVER_DIR=tools\nsay() {{ :; }}\n{}\nstage_bridge\n",
        dir.join("run").display(),
        function_block("stage_bridge")
    );
    let o = std::process::Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
    assert!(o.status.code() == Some(2) && String::from_utf8_lossy(&o.stderr).contains("bridge needs the gene-family tables"), "{:?}", o);
}

/// Opt-in `famgtf` (workspace r_annotfam_2026-12-16): refuses without the families tables, refuses a bad switch, and with
/// them writes the relation GTF (family loci only under RUSTLE_FAMGTF_MEMBERS_ONLY=1) without touching the assembly.
#[test]
fn famgtf_needs_the_family_tables_and_writes_only_the_relation_gtf() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("famgtf");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let out = dir.join("run");
    let run = |env: &str| {
        let script = format!(
            "set -euo pipefail\nOUT={}; FASTA=g.fa; THREADS=1; RP_DRIVER_DIR={}/tools; BIN={}; {env}\nsay() {{ echo \"$*\"; }}\n{}\n{}\nstage_famgtf\n",
            out.display(),
            env!("CARGO_MANIFEST_DIR"),
            std::path::Path::new(env!("CARGO_BIN_EXE_rustle")).parent().unwrap().display(),
            rs_helpers(),
            function_block("stage_famgtf")
        );
        std::process::Command::new("bash").arg("-c").arg(&script).output().expect("run bash")
    };
    let o = run("");
    assert!(o.status.code() == Some(2) && String::from_utf8_lossy(&o.stderr).contains("famgtf needs"), "{:?}", o);
    let gtf = "c\tx\ttranscript\t1\t9\t.\t+\t.\tgene_id \"A\"; transcript_id \"A.1\";\nc\tx\ttranscript\t20\t30\t.\t+\t.\tgene_id \"P\"; transcript_id \"P.1\";\nc\tx\ttranscript\t40\t50\t.\t+\t.\tgene_id \"S\"; transcript_id \"S.1\";\n";
    std::fs::write(format!("{}.gtf", out.display()), gtf).unwrap();
    std::fs::write(format!("{}.fam.mingled.tsv", out.display()), "family\tmember\tkind\tfamilies_stage_id\nF1\tA\tspliced_locus\t.\nF1\tP\tunspliced_member\t.\n").unwrap();
    std::fs::write(format!("{}.fam.unspliced.tsv", out.display()), "unspliced_locus\tchrom\tstart\tend\tspliced_locus\tjunctions\tidentity\tfamily\tstatus\tfrom_family\nP\tc\t20\t30\tA\t3\t0.950\tF1\tjoined\t.\n").unwrap();
    let o = run("RUSTLE_FAMGTF_MEMBERS_ONLY=2");
    assert!(o.status.code() == Some(2) && String::from_utf8_lossy(&o.stderr).contains("must be 0 or 1"), "{:?}", o);
    let o = run("RUSTLE_FAMGTF_MEMBERS_ONLY=1");
    assert!(o.status.success(), "{:?}", o);
    let rel = std::fs::read_to_string(format!("{}.relations.gtf", out.display())).unwrap();
    assert!(rel.contains("gene_id \"P\"; transcript_id \"P.1\"; family_id \"F1\"; family_size \"2\"; member_kind \"unspliced_member\"; parent_locus \"A\"") && rel.contains("retrocopies \"P\"") && !rel.contains("S.1"), "{rel}");
    assert_eq!(std::fs::read_to_string(format!("{}.gtf", out.display())).unwrap(), gtf);
}

/// Opt-in `pseudogenes` (register 2419): refuses without the assembly.
#[test]
fn pseudogenes_needs_the_assembly() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("pseudogenes");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let script = format!(
        "set -euo pipefail\nOUT={}; FASTA=g.fa; RP_DRIVER_DIR=tools\nsay() {{ :; }}\n{}\nstage_pseudogenes\n",
        dir.join("run").display(),
        function_block("stage_pseudogenes")
    );
    let o = std::process::Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
    assert!(o.status.code() == Some(2) && String::from_utf8_lossy(&o.stderr).contains("pseudogenes needs"), "{:?}", o);
}

/// Opt-in read places of `pseudogenes` (register 2430): the switch needs --bam and takes only 0 or 1.
#[test]
fn pseudogenes_reads_needs_a_bam_and_a_valid_switch() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("pseudogenes_reads");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let out = dir.join("run");
    std::fs::write(format!("{}.gtf", out.display()), "x\n").unwrap();
    std::fs::write(dir.join("g.fa"), ">c\nA\n").unwrap();
    for (val, want) in [("1", "needs --bam"), ("2", "must be 0 or 1")] {
        let script = format!(
            "set -euo pipefail\nOUT={}; FASTA={}; BAM=; RP_DRIVER_DIR=tools; RUSTLE_PSEUDOGENES_READS={val}\nsay() {{ :; }}\nminimap2() {{ :; }}\n{}\nstage_pseudogenes\n",
            out.display(),
            dir.join("g.fa").display(),
            function_block("stage_pseudogenes")
        );
        let o = std::process::Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
        assert!(o.status.code() == Some(2) && String::from_utf8_lossy(&o.stderr).contains(want), "{val}: {:?}", o);
    }
}

/// Audit 2026-12-12 (register 2381): settings without a `RUSTLE_` name. `PSV_` settings are in the stage record; the two side
/// products of `all` keep their own record: `HAP_` settings rerun the haplotype report alone, `PF_` settings and a changed
/// protein-repeat file beside the FASTA rerun the strict family table alone.
#[test]
fn settings_without_a_rustle_name_rerun_what_they_change() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("side_env");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("bin")).expect("create scratch dir");
    let (out, log, stub) = (dir.join("run"), dir.join("stages.log"), dir.join("driver.sh"));
    for f in ["run.gtf", "run.fam.clusters.tsv", "run.fam.copies.tsv", "reads.bam", "g.fa", "g.fa.protein_repeats.bed"] {
        std::fs::write(dir.join(f), "x\n").unwrap();
    }
    std::fs::write(dir.join("bin/gffread"), "#!/bin/sh\n").unwrap();
    Command::new("chmod").arg("+x").arg(dir.join("bin/gffread")).status().unwrap();
    std::fs::write(&stub, "echo \"$1\" >> \"$LOG\"\ncase \"$1\" in proteins) echo x > \"$OUT.fam.strict.copies.tsv\";; haplotypes) echo x > \"$OUT.hap.genes.tsv\"; echo x > \"$OUT.hap.vcf\";; esac\n").unwrap();
    let text = std::fs::read_to_string(driver()).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    let a = lines.iter().position(|l| *l == "  all_proteins() {").expect("the driver has no all_proteins()");
    let h = lines.iter().position(|l| *l == "  all_haplotypes() {").expect("the driver has no all_haplotypes()");
    let end = h + lines[h..].iter().position(|l| *l == "  }").unwrap();
    let script = format!(
        "set -euo pipefail\nexport LOG={log} OUT={out} PATH={bin}:$PATH RUSTLE_PYTHON=true RUSTLE_STRICT_FAMILIES=1\n\
         FASTA={d}/g.fa; BAM={d}/reads.bam; GFF=; args=(); say() {{ :; }}; pf_align() {{ echo sw; }}\n{}\nall_proteins; all_haplotypes\n",
        lines[a..=end].join("\n"),
        log = log.display(), out = out.display(), bin = dir.join("bin").display(), d = dir.display()
    );
    let run = |env: &[(&str, &str)]| -> Vec<String> {
        let _ = std::fs::remove_file(&log);
        let o = Command::new("bash").arg("-c").arg(&script).arg(&stub).envs(env.iter().copied()).output().expect("bash failed to spawn");
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        std::fs::read_to_string(&log).unwrap_or_default().lines().map(String::from).collect()
    };
    assert_eq!(run(&[]), ["proteins", "haplotypes"]);
    assert_eq!(run(&[]), Vec::<String>::new(), "nothing changed");
    assert_eq!(run(&[("HAP_MIN_READS", "9")]), ["haplotypes"], "a HAP_ setting");
    assert_eq!(run(&[("HAP_MIN_READS", "9")]), Vec::<String>::new());
    let earlier = std::time::SystemTime::now() - std::time::Duration::from_secs(60);
    std::fs::File::options().write(true).open(dir.join("g.fa.protein_repeats.bed")).unwrap().set_modified(earlier).unwrap();
    assert_eq!(run(&[("HAP_MIN_READS", "9")]), ["proteins"], "the repeat file changed");
    assert_eq!(run(&[("HAP_MIN_READS", "9"), ("PF_MAX", "5")]), ["proteins"], "a PF_ setting");
    // the stage record of `all` holds the PSV_ settings (they were outside it: a new PSV_MINLACK replayed the old copies products)
    let rec = text.lines().find(|l| l.trim_start().starts_with("env | grep -E")).expect("the stage record lists the environment").to_string();
    let o = Command::new("bash").arg("-c").arg(&rec).env("PSV_MINLACK", "30").output().unwrap();
    assert!(String::from_utf8_lossy(&o.stdout).lines().any(|l| l == "PSV_MINLACK=30"), "{}\n{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr));
}

/// 2026-12-14 (user): `rs_run` is the only route of the ported steps. It runs the binary's command on the arguments given and
/// passes its status on; a binary that is missing (or has no such command) is an error that names it, and no script runs.
#[test]
fn rs_run_runs_the_rust_command_and_a_missing_one_is_an_error() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("rs_run");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("bin")).expect("create scratch dir");
    let (log, py) = (dir.join("log"), dir.join("py.sh"));
    std::fs::write(&py, "#!/bin/bash\necho \"script $*\" >> \"$LOG\"\n").unwrap();
    let run = |stub: &str, call: &str| {
        let _ = std::fs::remove_file(&log);
        let script = format!(
            "set -uo pipefail\nprintf '#!/bin/sh\\n{stub}\\n' > {bin}/rustle; chmod +x {bin}/rustle {py}\nexport LOG={log} RUSTLE_PYTHON={py}\nBIN={bin}\n{}\n{call}\n",
            rs_helpers(),
            bin = dir.join("bin").display(),
            py = py.display(),
            log = log.display()
        );
        let o = Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
        (o.status.code(), std::fs::read_to_string(&log).unwrap_or_default().lines().map(String::from).collect::<Vec<_>>(), String::from_utf8_lossy(&o.stderr).into_owned())
    };
    let stub = |rc: i32| format!("[ \"$2\" = --help ] && exit 0; echo \"binary $*\" >> \"$LOG\"; exit {rc}");
    let (code, ran, _) = run(&stub(0), "rs_run some-command a 'b c'");
    assert_eq!((code, ran), (Some(0), vec!["binary some-command a b c".to_string()]), "the command, on the same arguments");
    let (code, ran, _) = run(&stub(3), "rs_run some-command a");
    assert_eq!((code, ran), (Some(3), vec!["binary some-command a".to_string()]), "a failing command: its status, and no script");
    let (code, ran, err) = run("exit 2", "rs_run some-command a");
    assert_eq!((code, ran.len()), (Some(2), 0), "a binary without the command: nothing runs");
    assert!(err.contains("has no command `some-command`") && err.contains("cargo build --release"), "{err}");
    let (code, ran, err) = run(&stub(0), "BIN=/nowhere rs_run some-command a");
    assert_eq!((code, ran.len()), (Some(2), 0), "no program");
    assert!(err.contains("no program /nowhere/rustle"), "{err}");
}

/// `RUSTLE_SEDEF_BED=sdscan` in the famreps side run (audit 2026-12-17): resolved once under the real prefix, so the side
/// run (OUT=PREFIX.famreps) gets the BED path and never looks up a cold sd cache of its own.
#[test]
fn famreps_resolves_sdscan_under_the_real_prefix() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("famreps_sdscan");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let out = dir.join("run");
    let log = dir.join("calls.log");
    let script = format!(
        "set -euo pipefail\nOUT={out}; FAM_GTF={out}.gtf\nsay() {{ :; }}\nrs_run() {{ :; }}\n\
         stage_sd() {{ echo \"sd $OUT\" >> {log}; printf '%s\\n' \"$OUT.cache/sd/x/genome\" > \"$OUT.sd.prefix\"; }}\n\
         stage_families() {{ sdscan_bed; echo \"families $OUT $RUSTLE_SEDEF_BED\" >> {log}; }}\n{}\n{}\n{}\nfamreps_run {out}.famreps 4\n",
        function_block("sdscan_bed"),
        function_block("famreps_run"),
        function_block("families_side"),
        out = out.display(),
        log = log.display()
    );
    // the stub BED must exist where sdscan_bed looks: $(cat PREFIX.sd.prefix).sd.bed
    std::fs::create_dir_all(dir.join("run.cache/sd/x")).unwrap();
    std::fs::write(dir.join("run.cache/sd/x/genome.sd.bed"), "x\n").unwrap();
    let o = Command::new("bash").arg("-c").arg(&script).env("RUSTLE_SEDEF_BED", "sdscan").output().expect("run bash");
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    let calls = std::fs::read_to_string(&log).unwrap();
    let o = out.display();
    assert_eq!(calls, format!("sd {o}\nfamilies {o}.famreps {o}.cache/sd/x/genome.sd.bed\n"));
}

/// Opt-in RUSTLE_SEDEF_BED=sdscan-sedef (row 2542c): the cached sd-scan BED goes to SEDEF's runner as SEDEF_SEEDS; its table is
/// kept beside the scan, reused while newer than the scan, rerun after a new scan; a failed run leaves nothing and stops.
#[test]
fn sdscan_sedef_runs_sedef_on_the_scan_once_and_reuses_it() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("sdscan_sedef");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, fa, runner, log) = (dir.join("run"), dir.join("g.fa"), dir.join("runner.sh"), dir.join("calls"));
    let scan = dir.join("entry").join("genome");
    std::fs::create_dir_all(scan.parent().unwrap()).unwrap();
    std::fs::write(&fa, ">c\nACGT\n").unwrap();
    // stand-in for run_sedef.sh FASTA OUTDIR JOBS: records its seeds, writes a table, or fails when FAIL exists
    std::fs::write(
        &runner,
        format!("#!/bin/bash\necho \"$SEDEF_SEEDS $1 $3\" >> {log}\n[ -e {dir}/FAIL ] && exit 1\nmkdir -p \"$2\"; echo row > \"$2/genome.sedef.bed\"\n",
            log = log.display(), dir = dir.display()),
    )
    .unwrap();
    let script = format!(
        "set -euo pipefail\nOUT={out}; FASTA={fa}; RP_DRIVER_DIR=tools; JOB_THREADS=5\nstage_sd() {{ echo {scan} > {out}.sd.prefix; [ -s {scan}.sd.bed ] || echo r > {scan}.sd.bed; }}\n{}\nsdscan_bed\necho \"BED=$RUSTLE_SEDEF_BED\"\n",
        function_block("sdscan_bed"),
        out = out.display(),
        fa = fa.display(),
        scan = scan.display()
    );
    let run = |mode: &str| {
        Command::new("bash").arg("-c").arg(&script).env("RUSTLE_SEDEF_BED", mode).env("RUSTLE_SEDEF_RUNNER", format!("bash {}", runner.display()))
            .output().expect("run bash")
    };
    let calls = || std::fs::read_to_string(&log).unwrap_or_default().lines().count();
    let table = format!("{}.sedef_seeded/genome.sedef.bed", scan.display());
    let o = run("sdscan-sedef");
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stdout).contains(&format!("BED={table}")));
    assert_eq!(std::fs::read_to_string(&log).unwrap(), format!("{}.sd.bed {} 5\n", scan.display(), fa.display()));
    run("sdscan-sedef");
    assert_eq!(calls(), 1, "a table newer than the scan is reused");
    std::thread::sleep(std::time::Duration::from_millis(1100));
    std::fs::write(format!("{}.sd.bed", scan.display()), "r2\n").unwrap();
    run("sdscan-sedef");
    assert_eq!(calls(), 2, "a new scan is run through SEDEF again");
    std::fs::write(format!("{}.sd.bed", scan.display()), "r3\n").unwrap();
    std::thread::sleep(std::time::Duration::from_millis(1100));
    std::fs::write(format!("{}.sd.bed", scan.display()), "r4\n").unwrap();
    std::fs::write(dir.join("FAIL"), "").unwrap();
    let o = run("sdscan-sedef");
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("SEDEF failed"));
    assert!(!std::path::Path::new(&table).exists(), "a failed run leaves no table");
    let o = run("sdscan");
    assert!(String::from_utf8_lossy(&o.stdout).contains(&format!("BED={}.sd.bed", scan.display())), "plain sdscan unchanged");
}

/// Row 2552: with no RUSTLE_SEDEF_RUNNER, sdscan-sedef runs `utilities sd-sedef` on the scan (the Rust port of SEDEF's steps).
#[test]
fn sdscan_sedef_runs_the_rust_port_by_default() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("sdscan_sedef_port");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create scratch dir");
    let (out, fa, bin) = (dir.join("run"), dir.join("g.fa"), dir.join("rustle"));
    let scan = dir.join("entry").join("genome");
    std::fs::create_dir_all(scan.parent().unwrap()).unwrap();
    std::fs::write(&fa, ">c\nACGT\n").unwrap();
    // stand-in for `utilities sd-sedef --genome G --seeds S --out O --threads N`
    std::fs::write(&bin, format!("#!/bin/bash\n[ \"$2\" = --help ] && exit 0\necho \"$@\" > {dir}/args\necho row > \"$7\"\n", dir = dir.display())).unwrap();
    let script = format!(
        "set -euo pipefail\nchmod +x {bin}\nOUT={out}; FASTA={fa}; RP_DRIVER_DIR=tools; JOB_THREADS=5; BIN={dir}\nstage_sd() {{ echo {scan} > {out}.sd.prefix; echo r > {scan}.sd.bed; }}\n{}\n{}\nsdscan_bed\necho \"BED=$RUSTLE_SEDEF_BED\"\n",
        rs_helpers(),
        function_block("sdscan_bed"),
        bin = bin.display(),
        dir = dir.display(),
        out = out.display(),
        fa = fa.display(),
        scan = scan.display()
    );
    let o = Command::new("bash").arg("-c").arg(&script).env("RUSTLE_SEDEF_BED", "sdscan-sedef").env_remove("RUSTLE_SEDEF_RUNNER").output().expect("run bash");
    assert_eq!(o.status.code(), Some(0), "{}", String::from_utf8_lossy(&o.stderr));
    let table = format!("{}.sedef_seeded/genome.sedef.bed", scan.display());
    assert!(String::from_utf8_lossy(&o.stdout).contains(&format!("BED={table}")));
    let args = std::fs::read_to_string(dir.join("args")).unwrap();
    assert_eq!(args, format!("sd-sedef --genome {} --seeds {}.sd.bed --out {table} --threads 5\n", fa.display(), scan.display()));
}

// audit 2026-12-21: the own-pool floor-1 child takes the parent's pool only when the parent ran the same command and finished it
#[test]
fn floor1_child_reuses_the_parents_pool_only_for_the_same_command() {
    let dir = common::scratch().join("pipeline_driver_dispatch").join("pool_share");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let pool_mark = std::fs::read_to_string(driver()).unwrap().lines().find(|l| l.starts_with("pool_mark() {")).expect("no pool_mark()").to_string();
    let script = format!(
        "set -u\n{pool_mark}\n{}\ncd '{}'; mkdir -p P.seedpool.d C.seedpool.d; OUT=C; pool_mark '' P.seedpool.d\n\
         ( sleep 1; echo bam > P.seedpool.d/pool.bam; echo i > P.seedpool.d/pool.bam.bai; echo 'seeds 5' > P.seedpool.log; pool_mark \"$(printf 'POOL/pool.bam\\nx')\" P.seedpool.d ) &\n\
         sig=$(printf 'POOL/pool.bam\\nx')\n\
         share() {{ export RP_POOL_FROM=$PWD/P.seedpool.d RP_POOL_PARENT=$$; pool_from_parent \"$1\" C.seedpool.d && echo yes || echo no; }}\n\
         share \"$sig\"; share other; pool_mark failed P.seedpool.d; share \"$sig\"; pool_from_parent \"$sig\" C.seedpool.d && echo yes || echo no\n\
         cat C.seedpool.log; stat -c %h C.seedpool.d/pool.bam\n",
        function_block("pool_from_parent"),
        dir.display()
    );
    let o = Command::new("bash").arg("-c").arg(&script).output().expect("run bash");
    // waits for the parent and links its pool; another command, a failed pool and no parent each mean the child's own pass
    assert_eq!(String::from_utf8_lossy(&o.stdout), "yes\nno\nno\nno\nseeds 5\n2\n", "{}", String::from_utf8_lossy(&o.stderr));
}

/// Debug mode (user 2026-12-21): caches are off unless --debug / --cache, RUSTLE_DEBUG=1 or the file .rustle_debug beside
/// tools/ asks for them; --no-cache and RUSTLE_DEBUG=0 win; RUSTLE_DEBUG leaves the environment (no cache key, no resume record).
#[test]
fn caches_are_written_in_debug_mode_only() {
    let text = std::fs::read_to_string(driver()).expect("read the driver");
    let lines: Vec<&str> = text.lines().collect();
    let at = lines.iter().position(|l| l.starts_with("  *) SD_REUSE=1")).expect("the debug-mode block");
    let len = lines[at..].iter().position(|l| *l == "esac").unwrap();
    let block = lines[at - 1..=at + len].join("\n");
    let dir = common::scratch().join("pipeline_driver_dispatch").join("debug_mode");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("tools")).unwrap();
    let run = |args: &str, env: Option<&str>| {
        let script = format!(
            "set -euo pipefail\nSTAGE=all; RP_DRIVER_DIR={}/tools; ORIG_ARGS=({args})\n{block}\necho \"$CACHE $SD_REUSE ${{RUSTLE_DEBUG:-unset}} $SD_ROOT\"\n",
            dir.display()
        );
        let mut c = Command::new("bash");
        c.arg("-c").arg(&script).env_remove("RUSTLE_DEBUG").env_remove("RP_DEBUG");
        if let Some(v) = env {
            c.env("RUSTLE_DEBUG", v);
        }
        let o = c.output().expect("run bash");
        (o.status.code(), String::from_utf8_lossy(&o.stdout).trim().to_string())
    };
    assert_eq!(run("--out x", None), (Some(0), "0 1 unset sd.d".into()), "a clone: no cache");
    assert_eq!(run("--debug", None), (Some(0), "1 1 unset cache".into()));
    assert_eq!(run("--inspect", None), (Some(0), "1 1 unset cache".into()), "--inspect is a debug dump");
    assert_eq!(run("--inspect --no-cache", None).0, Some(2));
    assert_eq!(run("--cache", None), (Some(0), "1 1 unset cache".into()));
    assert_eq!(run("", Some("1")), (Some(0), "1 1 unset cache".into()), "the variable, taken out of the environment");
    assert_eq!(run("--no-cache", Some("1")), (Some(0), "0 0 unset cache".into()), "--no-cache wins and rescans in stage sd, into the same place");
    assert_eq!(run("", Some("2")).0, Some(2), "a malformed value stops the run");
    std::fs::write(dir.join(".rustle_debug"), "").unwrap();
    assert_eq!(run("", None), (Some(0), "1 1 unset cache".into()), "a development checkout");
    assert_eq!(run("", Some("0")), (Some(0), "0 1 unset sd.d".into()), "RUSTLE_DEBUG=0 beats the file");
}
