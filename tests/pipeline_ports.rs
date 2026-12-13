//! The driver run both ways on the bundled example: Rust commands against the scripts they replace (one file since the
//! audit of 2026-12-13; before it `pipeline_rust_ports.rs` and `pipeline_script_handover.rs`).
mod common;

// Register 2357: every Python step that has a Rust port in `utilities` runs both ways through the driver, on the bundled
// example (`test_data/usage_example`): `map` + `all --to assemble`, once with the Rust commands and once with the switches
// that give the scripts back. The products must be the same bytes, the Rust arm must call none of the ported scripts and the
// script arm must call each of them (a `RUSTLE_PYTHON` wrapper lists what the driver asks Python to run).
//
// Needs minimap2, samtools and a python3 with pysam + numpy on PATH. Without them the test is SKIPPED with a line on
// stderr; `REQUIRE_PORT_TEST=1` turns the skip into a failure (set it where the tools are known to be there).
mod rust_ports {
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

    use super::common::root;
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
}

// Registers 2361-2369: the scripts that hand their work to `bam_tables` / `annot_utils` give the same products either
// way. The driver runs `all` on the bundled example (`test_data/usage_example`) twice: once with the binaries (behind
// wrappers that list each subcommand asked for) and once with the switches that keep every script in Python. The products
// must be the same, the first arm must have called each handed-over command, the second none.
// Register 2374: the driver asks the binaries itself, so the first arm must also have run none of those scripts and the
// second each of them (a `RUSTLE_PYTHON` wrapper lists what the driver asks Python to run).
//
// Needs minimap2, samtools and a python3 with pysam + numpy on PATH. Without them the test is SKIPPED with a line on
// stderr; `REQUIRE_PORT_TEST=1` turns the skip into a failure.
mod script_handover {
    use std::path::{Path, PathBuf};
    use super::common;
    use std::process::Command;

    /// the commands `all` reaches on the example, as the wrappers list them (the tie table is made inside em-label)
    const HANDED: [&str; 10] = ["annot_utils locus-reps", "annot_utils merged-table", "annot_utils support-tier", "annot_utils unspliced-members", "bam_tables cap-stage", "bam_tables em-label", "bam_tables end-choice", "bam_tables provenance", "bam_tables psv-column", "bam_tables read-class"];
    /// the scripts of those commands: Python is asked for them in the script arm only
    const SCRIPTS: [&str; 10] = ["unspliced_members.py", "capg.py", "support_tier.py", "em_filter.py", "end_choice.py", "locus_reps.py", "merged_counts.py", "psv_labels.py", "read_class.py", "read_provenance.py"];
    const SWITCHES: [&str; 9] = ["RUSTLE_HAP_COLLECT_PYTHON", "RUSTLE_TIE_TABLE_PYTHON", "RUSTLE_END_CHOICE_PYTHON", "RUSTLE_ANNOT_UTILS_PYTHON", "RUSTLE_CAPSTAGE_PYTHON", "RUSTLE_PSV_COLUMN_PYTHON", "RUSTLE_PROVENANCE_PYTHON", "RUSTLE_READ_CLASS_PYTHON", "RUSTLE_EM_LABEL_PYTHON"];

    fn sh(dir: &Path, cmd: &str, env: &[(&str, String)]) -> String {
        let o = Command::new("bash").args(["-c", cmd]).current_dir(dir).envs(env.iter().map(|(k, v)| (*k, v.as_str()))).output().expect("run bash");
        assert!(o.status.success(), "{cmd}\n{}\n{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr));
        String::from_utf8_lossy(&o.stdout).into_owned()
    }

    #[test]
    fn scripts_and_their_rust_commands_give_the_same_products() {
        let have = |c: &str| Command::new("bash").args(["-c", c]).output().is_ok_and(|o| o.status.success());
        if !(have("command -v minimap2 samtools") && have("python3 -c 'import pysam, numpy'")) {
            assert!(std::env::var("REQUIRE_PORT_TEST").is_err(), "REQUIRE_PORT_TEST is set and minimap2 / samtools / python3 with pysam + numpy are not on PATH");
            eprintln!("SKIPPED pipeline_script_handover: needs minimap2, samtools and python3 with pysam + numpy");
            return;
        }
        let root = common::root();
        let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("pipeline_script_handover");
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let (driver, x) = (root.join("tools/rustle_pipeline.sh").display().to_string(), root.join("test_data/usage_example").display().to_string());
        let bin = Path::new(env!("CARGO_BIN_EXE_bam_tables")).parent().unwrap().display().to_string();
        sh(&dir, &format!("gunzip -c '{x}/genome.fa.gz' > genome.fa && samtools faidx genome.fa && bash '{driver}' map --reads '{x}/lung_d1.fq.gz' --reads-type ccs --fasta genome.fa --out s --threads 8 > map.log 2>&1"), &[]);
        for arm in ["rust", "scripts"] {
            let d = dir.join(arm);
            std::fs::create_dir_all(&d).unwrap();
            let mut env = Vec::new();
            for (name, exe, var) in [("bam_tables", env!("CARGO_BIN_EXE_bam_tables"), "RUSTLE_BAM_TABLES_BIN"), ("annot_utils", env!("CARGO_BIN_EXE_annot_utils"), "RUSTLE_ANNOT_UTILS_BIN")] {
                let w = d.join(format!("{name}.sh"));
                std::fs::write(&w, format!("#!/bin/bash\necho \"{name} $1\" >> '{}'\nexec '{exe}' \"$@\"\n", d.join("rust.list").display())).unwrap();
                sh(&d, &format!("chmod +x '{}'", w.display()), &[]);
                env.push((var, w.display().to_string()));
            }
            let py = d.join("py.sh");
            std::fs::write(&py, format!("#!/bin/bash\necho \"${{1##*/}}\" >> '{}'\nexec python3 \"$@\"\n", d.join("python.list").display())).unwrap();
            sh(&d, &format!("chmod +x '{}'", py.display()), &[]);
            env.push(("RUSTLE_PYTHON", py.display().to_string())); // one word: the driver also calls it quoted
            if arm == "scripts" {
                env.extend(SWITCHES.iter().map(|s| (*s, "1".to_string())));
            }
            sh(&dir, &format!("bash '{driver}' all --no-flag --bam s.bam --fasta genome.fa --out {arm}/x --bin '{bin}' --threads 8 > {arm}/all.log 2>&1"), &env);
        }
        let list = |arm: &str| std::fs::read_to_string(dir.join(arm).join("rust.list")).unwrap_or_default();
        let mut called: Vec<&str> = Vec::new();
        let rust = list("rust");
        rust.lines().for_each(|l| if !called.contains(&l) { called.push(l) });
        called.sort_unstable();
        // the haplotype report runs only where python3 has scipy: there its read pass is handed over too (register 2380)
        let hap = called.iter().position(|c| *c == "bam_tables hap-collect").map(|i| called.remove(i)).is_some();
        assert_eq!(hap, have("python3 -c 'import scipy'"), "bam_tables hap-collect is called exactly when the haplotype report runs");
        assert_eq!(called, HANDED, "the Rust arm did not call exactly the handed-over commands");
        assert_eq!(list("scripts"), "", "the script arm called a Rust command");
        let asked = |arm: &str| std::fs::read_to_string(dir.join(arm).join("python.list")).unwrap_or_default();
        for s in SCRIPTS {
            assert!(!asked("rust").lines().any(|l| l == s), "the Rust arm ran the script {s}");
            assert!(asked("scripts").lines().any(|l| l == s), "the script arm did not run {s}");
        }
        // every product, .gz as text; logs, run records and the tie table's stamp line (it names the paths) left out
        let diff = sh(
            &dir,
            "n=0; for f in scripts/x*; do b=$(basename $f); [ -f $f ] || continue; case $b in *.log|*.time|*.env|*.lock|*.seed_env|*.scope|*.asbin|*.ownpool|*.polish|*.params.tsv) continue;; esac; n=$((n+1)); \
             cmp -s <(zcat -f $f | grep -av '^#tie_table' | sed 's#scripts/#V/#g') <(zcat -f rust/$b | grep -av '^#tie_table' | sed 's#rust/#V/#g') || echo \"DIFFERS $b\"; done; echo \"compared $n\"",
            &[],
        );
        assert!(!diff.contains("DIFFERS"), "{diff}");
        let n: usize = diff.trim().rsplit(' ').next().unwrap().parse().unwrap();
        assert!(n >= 60, "only {n} products compared");
    }

    /// Audit 2026-12-13: the README's install check (`test_data/synthetic_family`, a two-copy family) had no test. `all` must end
    /// with exit 0 and the three transcripts the README promises.
    #[test]
    fn the_readme_install_check_gives_three_transcripts() {
        let have = |c: &str| Command::new("bash").args(["-c", c]).output().is_ok_and(|o| o.status.success());
        if !(have("command -v minimap2 samtools") && have("python3 -c 'import pysam, numpy'")) {
            assert!(std::env::var("REQUIRE_PORT_TEST").is_err(), "REQUIRE_PORT_TEST is set and minimap2 / samtools / python3 with pysam + numpy are not on PATH");
            eprintln!("SKIPPED the_readme_install_check: needs minimap2, samtools and python3 with pysam + numpy");
            return;
        }
        let root = common::root();
        let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("readme_install_check");
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let (driver, x) = (root.join("tools/rustle_pipeline.sh").display().to_string(), root.join("test_data/synthetic_family").display().to_string());
        let bin = Path::new(env!("CARGO_BIN_EXE_bam_tables")).parent().unwrap().display().to_string();
        // the inputs are copied: a run writes sidecars beside its BAM and genome
        sh(&dir, &format!("cp '{x}'/reads_sorted.bam* '{x}'/ref.fa* . && bash '{driver}' all --bam reads_sorted.bam --fasta ref.fa --out s --bin '{bin}' --threads 4 > all.log 2>&1 || {{ tail -30 all.log; exit 1; }}"), &[]);
        let gtf = std::fs::read_to_string(dir.join("s.final.gtf")).unwrap();
        assert_eq!(gtf.lines().filter(|l| l.split('\t').nth(2) == Some("transcript")).count(), 3, "{gtf}");
    }

    /// 2026-12-13 (user): every script the drivers run lives in `tools/`. A driver line that reaches into `bench/` again,
    /// or names a script that is not in the checkout, fails here and not in the middle of a run.
    #[test]
    fn the_drivers_run_only_scripts_of_the_tools_folder() {
        let root = common::root();
        let reach = sh(&root, r"grep -nE '/\.\./bench|bench/[A-Za-z0-9_/.-]+\.(py|sh)' tools/*.sh | grep -vE '^[^:]+:[0-9]+:[[:space:]]*#' | grep -v 'bambu_run.R\|bench/copies_families/\(tied_share\|score\|units\|units_score\)\.py' || true", &[]);
        assert!(reach.trim().is_empty(), "a driver reaches into bench/:\n{reach}");
        let named = sh(&root, r#"grep -ohE '\$(RP_DRIVER_DIR|HERE|RS_DIR)/[A-Za-z0-9_]+\.(py|sh)' tools/*.sh | sed 's|.*/||' | sort -u"#, &[]);
        assert!(named.lines().count() >= 40, "the search no longer finds the scripts:\n{named}");
        let missing: Vec<&str> = named.lines().filter(|f| !root.join("tools").join(f).is_file()).collect();
        assert!(missing.is_empty(), "named by a driver but not in tools/: {missing:?}");
    }
}
