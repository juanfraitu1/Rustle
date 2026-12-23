//! The driver on the bundled example: the steps that were scripts run as Rust commands and ask Python for nothing (one file
//! since the audit of 2026-12-13; before it `pipeline_rust_ports.rs` and `pipeline_script_handover.rs`). Until 2026-12-14 each
//! test ran a second arm with the RUSTLE_*_PYTHON switches and compared the bytes; the switches and most scripts are gone.
mod common;

// Register 2357: the steps of `map` + `all --to assemble` that `utilities` took over, through the driver on the bundled
// example (`test_data/usage_example`). The run must write its products and must not ask Python for any script of a ported
// step that still exists as a file (a `RUSTLE_PYTHON` wrapper lists what the driver asks Python to run).
//
// Needs minimap2, samtools and a python3 with pysam + numpy on PATH. Without them the test is SKIPPED with a line on
// stderr; `REQUIRE_PORT_TEST=1` turns the skip into a failure (set it where the tools are known to be there).
mod rust_ports {
    use std::path::{Path, PathBuf};
    use std::process::Command;

    /// the scripts of ported steps that are still files (libraries, or modes without a port), with the mode the driver
    /// used to pass ("" = none): a line of the wrapper's list starts with it
    const PORTED: [&str; 5] = ["gtf_ptc.py", "one_read_loci.py", "multicopy_rescue.py candidates", "oneread.py", "ranked_list.py"];

    use super::common::root;
    fn ok(cmd: &str) -> bool {
        Command::new("bash").args(["-c", cmd]).output().is_ok_and(|o| o.status.success())
    }
    fn sh(dir: &Path, cmd: &str, env: &[(&str, String)]) -> String {
        let o = Command::new("bash").args(["-c", cmd]).current_dir(dir).envs(env.iter().map(|(k, v)| (*k, v.as_str()))).env_remove("RUSTLE_ONEREAD").output().expect("run bash");
        assert!(o.status.success(), "{cmd}\n{}\n{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr));
        String::from_utf8_lossy(&o.stdout).into_owned()
    }

    /// The run: its folder, the list of scripts Python was asked to run, and its pre-flight lines.
    fn arm(name: &str) -> (PathBuf, String, String) {
        let dir = super::common::scratch().join("pipeline_rust_ports").join(name);
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let (root, bin) = (root(), Path::new(env!("CARGO_BIN_EXE_rustle")).parent().unwrap().display().to_string());
        std::fs::write(dir.join("py.sh"), format!("#!/bin/bash\necho \"$(basename \"$1\") ${{2:-}}\" >> '{}'\nexec python3 \"$@\"\n", dir.join("python.list").display())).unwrap();
        let env = vec![("RUSTLE_PYTHON", format!("bash {}", dir.join("py.sh").display())), ("RUSTLE_BIN", bin.clone())];
        let (driver, x) = (root.join("tools/rustle_pipeline.sh"), root.join("test_data/usage_example"));
        sh(&dir, &format!("gunzip -c '{}/genome.fa.gz' > genome.fa && samtools faidx genome.fa", x.display()), &[]);
        sh(&dir, &format!("bash '{}' map --reads '{}/lung_d1.fq.gz' --reads-type ccs --fasta genome.fa --out s --threads 8 > map.log 2>&1", driver.display(), x.display()), &env);
        sh(&dir, &format!("bash '{}' all --to assemble --bam s.bam --fasta genome.fa --out x --bin '{bin}' --threads 8 > all.log 2>&1", driver.display()), &env);
        let list = std::fs::read_to_string(dir.join("python.list")).unwrap_or_default();
        let pre = sh(&dir, "grep -h '^\\[check_reads\\]' all.log || true", &[]);
        (dir, list, pre)
    }

    #[test]
    fn every_ported_step_runs_in_rust_through_the_driver() {
        if !(ok("minimap2 --version") && ok("samtools --version") && ok("python3 -c 'import pysam, numpy'")) {
            assert!(std::env::var("REQUIRE_PORT_TEST").is_err(), "REQUIRE_PORT_TEST is set but minimap2, samtools or python3 with pysam + numpy is missing");
            eprintln!("SKIPPED: pipeline_rust_ports needs minimap2, samtools and python3 with pysam + numpy on PATH");
            return;
        }
        let (rs, rs_list, rs_pre) = arm("rust");
        for p in PORTED {
            assert!(!rs_list.lines().any(|l| l.starts_with(p)), "the driver ran the script `{p}`:\n{rs_list}");
        }
        assert!(!rs_pre.is_empty(), "no pre-flight lines (check-reads)");
        assert!(sh(&rs, "cat s.map.orient.log", &[]).contains("[orient_reads]"), "orient-reads did not run in `map`");
        assert!(sh(&rs, "samtools view -c s.bam", &[]).trim() != "0", "the mapped BAM is empty");
        for need in ["x.gtf", "x.final.gtf", "x.ranked.gtf", "x.oneread.gtf", "x.oneread.ranked.gtf", "x.oneloci.gtf", "x.chainscore.gtf"] {
            assert!(rs.join(need).is_file(), "the run wrote no {need}");
        }
        assert!(std::fs::read_to_string(rs.join("x.final.gtf")).unwrap().contains("orf_len \""), "gtf-ptc did not tag x.final.gtf");
    }
}

// Registers 2361-2374: the steps `bam_tables` / `annot_utils` took over. The driver runs `all` on the bundled example
// (`test_data/usage_example`) with the binaries behind wrappers that list each subcommand asked for: each command the example
// reaches must have been called, and Python must not have been asked for the script of any of them that is still a file.
//
// Needs minimap2, samtools and a python3 with pysam + numpy on PATH. Without them the test is SKIPPED with a line on
// stderr; `REQUIRE_PORT_TEST=1` turns the skip into a failure.
mod script_handover {
    use std::path::Path;
    use super::common;
    use std::process::Command;

    /// the commands `all` reaches on the example, as the wrappers list them (the tie table is made inside em-label)
    // speed 2026-12-18: `tie-table` itself is called too, by the multicopy run beside families (copies then reads its table)
    const HANDED: [&str; 12] = ["family-report", "locus-reps", "merged-table", "support-tier", "unspliced-members", "cap-stage", "em-label", "end-choice", "provenance", "read-class", "tie-table", "hap-report"];
    /// the scripts of those commands that are still files: Python must not be asked for them
    const SCRIPTS: [&str; 5] = ["em_filter.py", "end_choice.py", "multicopy_rescue.py", "psv_labels.py", "read_class.py"];

    fn sh(dir: &Path, cmd: &str, env: &[(&str, String)]) -> String {
        let o = Command::new("bash").args(["-c", cmd]).current_dir(dir).envs(env.iter().map(|(k, v)| (*k, v.as_str()))).output().expect("run bash");
        assert!(o.status.success(), "{cmd}\n{}\n{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr));
        String::from_utf8_lossy(&o.stdout).into_owned()
    }

    #[test]
    fn the_handed_over_steps_run_in_rust_through_the_driver() {
        let have = |c: &str| Command::new("bash").args(["-c", c]).output().is_ok_and(|o| o.status.success());
        if !(have("command -v minimap2 samtools") && have("python3 -c 'import pysam, numpy'")) {
            assert!(std::env::var("REQUIRE_PORT_TEST").is_err(), "REQUIRE_PORT_TEST is set and minimap2 / samtools / python3 with pysam + numpy are not on PATH");
            eprintln!("SKIPPED pipeline_script_handover: needs minimap2, samtools and python3 with pysam + numpy");
            return;
        }
        let root = common::root();
        let dir = common::scratch().join("pipeline_script_handover");
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let (driver, x) = (root.join("tools/rustle_pipeline.sh").display().to_string(), root.join("test_data/usage_example").display().to_string());
        let bin = Path::new(env!("CARGO_BIN_EXE_rustle")).parent().unwrap().display().to_string();
        sh(&dir, &format!("gunzip -c '{x}/genome.fa.gz' > genome.fa && samtools faidx genome.fa && bash '{driver}' map --reads '{x}/lung_d1.fq.gz' --reads-type ccs --fasta genome.fa --out s --threads 8 --bin '{bin}' > map.log 2>&1"), &[]);
        for arm in ["rust"] {
            let d = dir.join(arm);
            std::fs::create_dir_all(&d).unwrap();
            let mut env = Vec::new();
            let w = d.join("rustle");
            std::fs::write(&w, format!("#!/bin/bash\n[ \"${{2:-}}\" = --help ] || echo \"$1\" >> '{}'\nexec '{bin}/rustle' \"$@\"\n", d.join("rust.list").display())).unwrap();
            sh(&d, &format!("chmod +x '{}'", w.display()), &[]);
            let py = d.join("py.sh");
            std::fs::write(&py, format!("#!/bin/bash\necho \"${{1##*/}}\" >> '{}'\nexec python3 \"$@\"\n", d.join("python.list").display())).unwrap();
            sh(&d, &format!("chmod +x '{}'", py.display()), &[]);
            env.push(("RUSTLE_PYTHON", py.display().to_string())); // one word: the driver also calls it quoted
            sh(&dir, &format!("bash '{driver}' all --no-flag --bam s.bam --fasta genome.fa --out {arm}/x --bin '{}' --threads 8 > {arm}/all.log 2>&1", d.display()), &env);
        }
        let rust = std::fs::read_to_string(dir.join("rust/rust.list")).unwrap_or_default();
        for c in HANDED {
            assert!(rust.lines().any(|l| l == c), "the run did not call `{c}`:\n{rust}");
        }
        let asked = |arm: &str| std::fs::read_to_string(dir.join(arm).join("python.list")).unwrap_or_default();
        for s in SCRIPTS {
            assert!(!asked("rust").lines().any(|l| l == s), "the driver ran the script {s}");
        }
        // the products are there (their bytes are checked on real data against the run before the scripts went, and by the unit tests of the commands)
        let n = sh(&dir, "ls rust/x* | grep -vcE '\\.(log|time|env|lock)$'", &[]).trim().parse::<usize>().unwrap();
        assert!(n >= 60, "only {n} products");
        for need in ["x.final.gtf", "x.copies.gtf", "x.copies.merged_counts.tsv", "x.copies.read_class.tsv.gz", "x.provenance.transcripts.tsv", "x.fam.copies.tsv"] {
            assert!(std::fs::metadata(dir.join("rust").join(need)).is_ok_and(|m| m.len() > 0), "no {need}");
        }
    }

    /// Rows 2613 / 2615: `bam_tables group-counts` on a BAM. A and B differ at 1 of 600 bases (one group), C is their family's third,
    /// distant copy (its own group); a secondary, a read of the other strand and a read half outside a copy are not counted.
    #[test]
    fn group_counts_count_each_primary_once() {
        let have = |c: &str| Command::new("bash").args(["-c", c]).output().is_ok_and(|o| o.status.success());
        if !have("command -v minimap2 samtools") {
            assert!(std::env::var("REQUIRE_PORT_TEST").is_err(), "REQUIRE_PORT_TEST is set and minimap2 / samtools are not on PATH");
            eprintln!("SKIPPED group_counts: needs minimap2 and samtools");
            return;
        }
        let dir = common::scratch().join("group_counts");
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mut x = 7u64;
        let mut seq = || -> String { (0..600).map(|_| { x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); b"ACGT"[(x >> 33) as usize & 3] as char }).collect() };
        let (a, c) = (seq(), seq());
        let mut b = a.clone();
        b.replace_range(300..301, if &a[300..301] == "A" { "C" } else { "A" });
        std::fs::write(dir.join("c.fa"), format!(">F|0|x\n{a}\n>F|1|x\n{b}\n>F|2|x\n{c}\n")).unwrap();
        std::fs::write(dir.join("c.tsv"), "family_id\tcopy_idx\tchrom\tstrand\texons\tgene_id\nF\t0\tc1\t+\t1000-1600\tA\nF\t1\tc1\t+\t5000-5600\tB\nF\t2\tc1\t+\t9000-9600\tC\n").unwrap();
        let mut sam = String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:20000\n");
        for (q, flag, pos) in [("r1", 0, 1001), ("r2", 0, 1001), ("r2", 256, 5001), ("r3", 0, 5001), ("r4", 0, 9001), ("r5", 16, 1001), ("r6", 0, 1400), ("r7", 0, 4950)] {
            sam += &format!("{q}\t{flag}\tc1\t{pos}\t60\t600=\t*\t0\t0\t*\t*\tms:i:600\n");
        }
        std::fs::write(dir.join("r.sam"), sam).unwrap();
        std::fs::write(dir.join("t.tsv"), "#tie_table\nread\tlocus\tgap\tbest_ms\tprimary\nr2\tA\t0\t600\t1\nr2\tB\t5\t600\t0\n").unwrap();
        let exe = env!("CARGO_BIN_EXE_rustle");
        sh(&dir, &format!("samtools sort -o r.bam r.sam && samtools index r.bam && '{exe}' group-counts c.tsv c.fa r.bam o.tsv --threads 2 && '{exe}' group-counts c.tsv c.fa r.bam e.tsv --expressed t.tsv --min-clear 2 --threads 2"), &[]);
        let read = |f: &str| std::fs::read_to_string(dir.join(f)).unwrap();
        // r1, r2 on A; r3, r7 (550 of its 600 bases) on B; r4 on C; r5 other strand, r6 a third of its bases on A
        assert_eq!(read("o.tsv"), "family_id\tgroup\tcopies\treads\tfamily_reads\tshare\tloci\nF\tF.G1\t2\t4\t5\t0.8000\tA,B\nF\tF.G2\t1\t1\t5\t0.2000\tC\n");
        assert_eq!(read("e.tsv"), "family_id\tgroup\tcopies\treads\tfamily_reads\tshare\tloci\tclear_reads\texpressed\nF\tF.G1\t2\t4\t5\t0.8000\tA,B\t1,2\tB\nF\tF.G2\t1\t1\t5\t0.2000\tC\t1\t.\n");
    }

    /// Row 2604: `rustle panel-psv label` on a two-gene BAM. A lacks the base at 10 that the panel's A allele has (= B's reference base):
    /// the panel's read p moves to A, the reference's read r (aligned from FASTA, no qualities) stays.
    #[test]
    fn panel_psv_moves_the_read_of_a_known_allele() {
        let have = |c: &str| Command::new("bash").args(["-c", c]).output().is_ok_and(|o| o.status.success());
        if !have("command -v samtools") {
            assert!(std::env::var("REQUIRE_PORT_TEST").is_err(), "REQUIRE_PORT_TEST is set and samtools is not on PATH");
            eprintln!("SKIPPED panel_psv: needs samtools");
            return;
        }
        let dir = common::scratch().join("panel_psv");
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let a = "ACGGTCATTGCAGTACCTGAGGATCTTACGCATCGGTTAACCGTAGCTAAGTCCATGCAG"; // position 10: C, in B and in the panel's A: G
        let (read, q) = (format!("{}G{}", &a[..10], &a[11..]), format!("{}{}", "I".repeat(59), "5"));
        assert_eq!(&a[10..11], "C");
        let head = "gene\tname\tchrom\tstrand\texons\tn\tsubstitutions\tmissing\nA\tA\tc\t+\t0-20,100-140\t1\t\t\nB\tB\tc\t+\t1000-1060\t9\t\t\n";
        std::fs::write(dir.join("t"), format!("{head}A\tA\tc\t+\t0-20,100-140\t9\t10G\t\n")).unwrap();
        std::fs::write(
            dir.join("i.sam"),
            format!(
                "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:5000\n@CO\tkept\n\
                 p\t256\tc\t1\t0\t10=1X9=80N40=\t*\t0\t0\t*\t*\tms:i:50\tcm:i:3\n\
                 r\t0\tc\t1\t7\t20=80N40=\t*\t0\t0\t{a}\t*\tms:i:60\n\
                 p\t0\tc\t1001\t7\t30=1X29=\t*\t0\t0\t{read}\t{q}\tms:i:55\n\
                 r\t256\tc\t1001\t0\t10=1X19=1X29=\t*\t0\t0\t*\t*\tms:i:50\n\
                 u\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n"
            ),
        )
        .unwrap();
        let exe = env!("CARGO_BIN_EXE_rustle");
        sh(&dir, &format!("samtools view -b --no-PG -o i.bam i.sam && samtools index i.bam && '{exe}' panel-psv label t i.bam o.tsv --bam o.bam --threads 2"), &[]);
        let v: Vec<String> = std::fs::read_to_string(dir.join("o.tsv")).unwrap().lines().skip(1).map(|l| l.split('\t').take(2).collect::<Vec<_>>().join(" ")).collect();
        assert_eq!(v, ["p moved", "r supported"]);
        let o = sh(&dir, "samtools view -h --no-PG o.bam", &[]);
        let l: Vec<&str> = o.lines().collect();
        assert_eq!(l[2], "@CO\tkept");
        assert_eq!(l[3], format!("p\t0\tc\t1\t1\t10=1X9=80N40=\t*\t0\t0\t{read}\t{q}\tcm:i:3\tom:i:50\tms:i:56"));
        assert_eq!(l[5], format!("p\t256\tc\t1001\t0\t30=1X29=\t*\t0\t0\t{read}\t{q}\tms:i:55")); // the old primary keeps its bases, as a secondary
        assert_eq!((l.len(), l[7]), (8, "u\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*")); // reads without a place stay in the file
        assert!(l[4].starts_with("r\t0\t") && l[6].starts_with("r\t256\t"));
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
        let dir = common::scratch().join("readme_install_check");
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let (driver, x) = (root.join("tools/rustle_pipeline.sh").display().to_string(), root.join("test_data/synthetic_family").display().to_string());
        let bin = Path::new(env!("CARGO_BIN_EXE_rustle")).parent().unwrap().display().to_string();
        // the inputs are copied: a run writes sidecars beside its BAM and genome
        sh(&dir, &format!("cp '{x}'/reads_sorted.bam* '{x}'/ref.fa* . && bash '{driver}' all --bam reads_sorted.bam --fasta ref.fa --out s --bin '{bin}' --threads 4 > all.log 2>&1 || {{ tail -30 all.log; exit 1; }}"), &[]);
        let gtf = std::fs::read_to_string(dir.join("s.final.gtf")).unwrap();
        assert_eq!(gtf.lines().filter(|l| l.split('\t').nth(2) == Some("transcript")).count(), 3, "{gtf}");
    }

    /// The cases of tools/test_annotated_families.py (removed with the script, 2026-12-14): copies.tsv is 0-based half-open,
    /// a BED element 0-based, a GFF3 gene 1-based closed.
    #[test]
    fn annotated_families_reads_the_three_coordinate_systems() {
        let dir = common::scratch().join("annotated_families");
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let run = |copies: &str, elements: &str, flags: &[&str]| {
            std::fs::write(dir.join("c.tsv"), format!("family_id\tcopy_idx\ttid\tchrom\tstart\tend\n{copies}")).unwrap();
            std::fs::write(dir.join("e"), elements).unwrap();
            let o = Command::new(env!("CARGO_BIN_EXE_rustle")).arg("annotated-families").arg(dir.join("c.tsv")).arg(dir.join("e")).args(flags).output().expect("run annot_utils");
            assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
            String::from_utf8_lossy(&o.stdout).split_whitespace().map(String::from).collect::<Vec<_>>()
        };
        // copy bases 1001-2000; BED element bases 901-1000: adjacent, no shared base
        assert!(run("F\t0\tt\tc1\t1000\t2000\n", "c1\t900\t1000\n", &["--majority-in"]).is_empty());
        assert_eq!(run("F\t0\tt\tc1\t1000\t2000\n", "c1\t900\t1001\n", &["--majority-in"]), ["F"]);
        // a copy right after a gene is unannotated
        let gff = "c1\tx\tgene\t901\t1000\t.\t+\t.\tID=g\n";
        assert_eq!(run("F\t0\tt\tc1\t1000\t2000\n", gff, &[]), ["F"]);
        assert!(run("F\t0\tt\tc1\t999\t2000\n", gff, &[]).is_empty());
    }

    /// 2026-12-13 (user): every script the drivers run lives in `tools/`. A driver line that reaches into `bench/` again,
    /// or names a script that is not in the checkout, fails here and not in the middle of a run.
    #[test]
    fn the_drivers_run_only_scripts_of_the_tools_folder() {
        let root = common::root();
        let reach = sh(&root, r"grep -nE '/\.\./bench|bench/[A-Za-z0-9_/.-]+\.(py|sh)' tools/*.sh | grep -vE '^[^:]+:[0-9]+:[[:space:]]*#' | grep -v 'bambu_run.R\|bench/copies_families/\(tied_share\|score\|units\|units_score\)\.py' || true", &[]);
        assert!(reach.trim().is_empty(), "a driver reaches into bench/:\n{reach}");
        let named = sh(&root, r#"grep -ohE '\$(RP_DRIVER_DIR|HERE|RS_DIR)/[A-Za-z0-9_]+\.(py|sh)' tools/*.sh | sed 's|.*/||' | sort -u"#, &[]);
        assert!(named.lines().count() >= 15, "the search no longer finds the scripts:\n{named}");
        let missing: Vec<&str> = named.lines().filter(|f| !root.join("tools").join(f).is_file()).collect();
        assert!(missing.is_empty(), "named by a driver but not in tools/: {missing:?}");
    }
}
