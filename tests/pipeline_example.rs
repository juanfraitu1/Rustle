//! The driver on the bundled data (`test_data/`): every step a run reaches is a command of `rustle`, no step starts Python or samtools, and the
//! products are there. (Their bytes are checked on real data against the run before a change, and by the commands' unit tests.)
//! Needs minimap2 on PATH. Without it the tests are SKIPPED with a line on stderr; `REQUIRE_PORT_TEST=1` turns the
//! skip into a failure (set it where the tools are known to be there).
use crate::common;
use std::path::Path;
use std::process::Command;

fn sh(dir: &Path, cmd: &str, env: &[(&str, String)]) -> String {
    let o = Command::new("bash").args(["-c", cmd]).current_dir(dir).envs(env.iter().map(|(k, v)| (*k, v.as_str()))).env_remove("RUSTLE_OFF").output().expect("run bash");
    assert!(o.status.success(), "{cmd}\n{}\n{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr));
    String::from_utf8_lossy(&o.stdout).into_owned()
}

fn tools() -> bool {
    let there = Command::new("bash").args(["-c", "command -v minimap2"]).output().is_ok_and(|o| o.status.success());
    assert!(there || std::env::var("REQUIRE_PORT_TEST").is_err(), "REQUIRE_PORT_TEST is set and minimap2 is not on PATH");
    if !there {
        eprintln!("SKIPPED: needs minimap2 on PATH");
    }
    there
}

/// The commands `map` and `all` reach on the example, with the fitted scores switched on (opt-in since register 2707).
const REACHED: [&str; 26] = [
    "bam-sort", "fasta-index",
    "orient-reads", "check-reads", "seed-rule", "copy-assign", "chain-score", "one-read-admit", "one-read-rank", "ranked-list", "gtf-ptc", "gtf-tpm", "mcl-families", "locus-reps",
    "unspliced-members", "tie-table", "em-label", "provenance", "support-tier", "read-class", "merged-table", "family-report", "end-choice", "cap-stage", "hap-phase", "one-read-loci",
];

#[test]
fn map_and_all_run_on_the_program_alone() {
    if !tools() {
        return;
    }
    let dir = common::scratch().join("pipeline_example");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("bin")).unwrap();
    let (driver, x) = (common::driver(), common::root().join("test_data/usage_example").display().to_string());
    // `rustle` lists the commands asked for; a `python3` and a `samtools` in front of the real ones list their calls and fail
    let list = |f: &str| std::fs::read_to_string(dir.join(f)).unwrap_or_default();
    std::fs::write(dir.join("bin/rustle"), format!("#!/bin/bash\n[ \"${{2:-}}\" = --help ] || {{ echo \"$1\" >> '{0}'; echo \"$*\" >> '{0}.args'; }}\nexec '{1}' \"$@\"\n", dir.join("rustle.list").display(), env!("CARGO_BIN_EXE_rustle"))).unwrap();
    std::fs::write(dir.join("bin/python3"), format!("#!/bin/bash\necho \"$*\" >> '{}'\nexit 1\n", dir.join("python.list").display())).unwrap();
    std::fs::copy(dir.join("bin/python3"), dir.join("bin/samtools")).unwrap();
    let env = [("PATH", format!("{}:{}", dir.join("bin").display(), std::env::var("PATH").unwrap_or_default())), ("RUSTLE_BIN", dir.join("bin").display().to_string())];
    sh(&dir, &format!("chmod +x bin/* && gunzip -c '{x}/genome.fa.gz' > genome.fa"), &[]);
    sh(&dir, &format!("bash '{driver}' map --reads '{x}/lung_d1.fq.gz' --reads-type ccs --fasta genome.fa --out s --threads 8 > map.log 2>&1"), &env);
    sh(&dir, &format!("bash '{driver}' all --no-flag --bam s.bam --fasta genome.fa --out x --threads 8 > all.log 2>&1").replace("bash ", "RUSTLE_ON=chainscore,oneread,oneread-tier bash "), &env);
    // `assemble` by name also repairs short exons, which moves the start of reads: its BAM and index are of the program's own making
    sh(&dir, &format!("bash '{driver}' assemble --bam s.bam --fasta genome.fa --out y --threads 8 > assemble.log 2>&1 && test -s y.final.gtf"), &env);
    // the last filters of a default `all` read the seeding pool, not the whole BAM, which gave other transcripts (register 2707)
    std::fs::remove_file(dir.join("rustle.list.args")).unwrap();
    sh(&dir, &format!("bash '{driver}' all --no-flag --to families --bam s.bam --fasta genome.fa --out z --threads 8 > z.log 2>&1 && test -s z.final.gtf"), &env);
    let args = list("rustle.list.args");
    for c in ["chain-score ", "gtf-filters ", "gtf-tpm "] {
        let l: Vec<&str> = args.lines().filter(|l| l.starts_with(c)).collect();
        assert!(!l.is_empty() && l.iter().all(|l| l.contains("pool.bam")), "{c}: {l:?}");
    }
    // by default no score fitted on annotated chains acts: nothing ranked, scored or kept by one (register 2707)
    let made = std::fs::read_dir(&dir).unwrap().map(|e| e.unwrap().file_name().into_string().unwrap()).filter(|f| f.starts_with("y.oneread") || f.starts_with("y.ranked") || f == "y.chainscore.gtf").collect::<Vec<_>>();
    assert!(made.is_empty() && !list("y.final.gtf").contains("chain_score") && !list("y.final.gtf").contains("oneread"), "{made:?}");
    assert!(list("y.chainscore.log").contains("by the 5' truncation rule"), "the 5' truncation rule did not run");
    assert_eq!(list("python.list"), "", "a step started Python or samtools");
    let ran = list("rustle.list");
    for c in REACHED {
        assert!(ran.lines().any(|l| l == c), "the run did not call `{c}`:\n{ran}");
    }
    assert!(list("s.map.orient.log").contains("[orient_reads]") && list("all.log").contains("[check_reads]"));
    for need in ["x.gtf", "x.final.gtf", "x.ranked.gtf", "x.oneread.gtf", "x.oneread.ranked.gtf", "x.chainscore.gtf", "x.copies.gtf", "x.copies.merged_counts.tsv", "x.copies.read_class.tsv.gz",
                 "x.provenance.transcripts.tsv", "x.fam.copies.tsv", "x.hap.genes.tsv"] {
        assert!(std::fs::metadata(dir.join(need)).is_ok_and(|m| m.len() > 0), "no {need}");
    }
    assert!(list("x.final.gtf").contains("orf_len \""), "gtf-ptc did not tag x.final.gtf");
    let said: Vec<String> = list("all.log").lines().filter(|l| !l.contains("[check_reads]") && (l.contains("WARNING") || l.contains("FAILED"))).map(String::from).collect();
    assert!(said.is_empty(), "{said:#?}");
}

/// `test_data/usage_example/run.sh` gives the files whose checksums the container check expects, and the guides name its transcript count.
/// After a change of a default: `sha256sum` the same files of a new run into the list, and renew the example's numbers in both guides.
#[test]
fn the_usage_example_gives_the_documented_products() {
    if !tools() {
        return;
    }
    let dir = common::scratch().join("usage_example");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let root = common::root();
    let bin = Path::new(env!("CARGO_BIN_EXE_rustle")).parent().unwrap().display().to_string();
    sh(&dir, &format!("bash '{}' out 8 > run.log 2>&1 || {{ tail -30 run.log; exit 1; }}", root.join("test_data/usage_example/run.sh").display()), &[("RUSTLE_BIN", bin)]);
    sh(&dir.join("out"), &format!("sha256sum --quiet -c '{}'", root.join("tools/container/expected_usage_example.sha256").display()), &[]);
    let n = std::fs::read_to_string(dir.join("out/x.final.gtf")).unwrap().lines().filter(|l| l.split('\t').nth(2) == Some("transcript")).count();
    for guide in ["README.md", "docs/WALKTHROUGH.md"] {
        assert!(std::fs::read_to_string(root.join(guide)).unwrap().contains(&format!("{n} transcripts")), "{guide} does not name the example's {n} transcripts");
    }
    assert!(std::fs::read_to_string(root.join("docs/WALKTHROUGH.md")).unwrap().contains(&format!("`transcripts: {n} in ")), "the container check names another number");
}

/// A step that fails leaves the run going; `all` names it again as its last words, where it is seen, and a clean run says nothing.
#[test]
fn all_repeats_the_failed_steps_at_its_end() {
    if !tools() {
        return;
    }
    let dir = common::scratch().join("warnings");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("bin")).unwrap();
    let (driver, x) = (common::driver(), common::root().join("test_data/synthetic_family").display().to_string());
    sh(&dir, &format!("cp '{x}'/ref.fa* '{x}'/reads_sorted.bam* .; printf '#!/bin/bash\\n[ \"$1\" != \"$BROKEN\" ] || exit 1\\nexec {} \"$@\"\\n' > bin/rustle; chmod +x bin/rustle", env!("CARGO_BIN_EXE_rustle")), &[]);
    let run = |broken: &str, more: &str| sh(&dir, &format!("rm -f x.*; bash '{driver}' all --no-flag --bam reads_sorted.bam --fasta ref.fa --out x --bin bin --threads 4 {more} 2>&1 | sed -nE '/all: (done|stopped)/,$p'; ls x.final.gtf; ls x.warnings.tmp 2>/dev/null || true"), &[("BROKEN", broken.to_string())]);
    let good = run("", "");
    for more in ["", "--to families"] {
        let bad = run("gtf-ptc", more);
        assert!(bad.contains("1 WARNING(s) in this run") && bad.contains("the ptc tag failed") && bad.contains("x.final.gtf") && !bad.contains("x.warnings.tmp"), "{bad}");
    }
    assert!(!good.contains("WARNING") && good.contains("x.final.gtf") && !good.contains("x.warnings.tmp"), "{good}");
}

/// `--avoid BED`: no stage sees the reads of the BED's regions, with one BAM and with several; without it nothing changes. The
/// reads of the other places and the unmapped ones stay.
#[test]
fn avoid_leaves_the_reads_of_a_bed_out_of_every_stage() {
    if !tools() {
        return;
    }
    let dir = common::scratch().join("avoid");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let (driver, x) = (common::driver(), common::root().join("test_data/synthetic_family").display().to_string());
    let bin = Path::new(env!("CARGO_BIN_EXE_rustle")).parent().unwrap().display().to_string();
    // three transcripts at two places: the first place is the region; one unmapped read on top
    sh(&dir, &format!("cp '{x}'/ref.fa* . && {{ samtools view -h '{x}/reads_sorted.bam'; printf 'lost\\t4\\t*\\t0\\t0\\t*\\t*\\t0\\t0\\tACGT\\tIIII\\n'; }} | samtools view -b -o a.bam - && samtools index a.bam"), &[]);
    sh(&dir, "samtools view -h a.bam | awk 'BEGIN { FS = OFS = \"\\t\" } !/^@/ { $1 = \"b_\" $1 } 1' | samtools view -b -o b.bam - && samtools index b.bam", &[]);
    let run = |bams: &str, out: &str, more: &str| sh(&dir, &format!("bash '{driver}' all --no-flag --bam {bams} --fasta ref.fa --out {out} --bin '{bin}' --threads 4 {more} > {out}.log 2>&1 || {{ tail -30 {out}.log; exit 1; }}"), &[]);
    let places = |out: &str| sh(&dir, &format!("awk -F'\\t' '$3 == \"transcript\" {{ print $1, $4, $5 }}' {out}.final.gtf | sort"), &[]);
    run("a.bam", "all", "");
    let all = places("all");
    assert_eq!(all.lines().count(), 3, "{all}");
    let first: Vec<&str> = all.lines().next().unwrap().split(' ').collect();
    std::fs::write(dir.join("r.bed"), format!("{}\t{}\t{}\tarray\n", first[0], first[1].parse::<i64>().unwrap() - 1, first[2])).unwrap();
    let rest: String = all.lines().filter(|l| *l != all.lines().next().unwrap()).map(|l| format!("{l}\n")).collect();
    assert!(!rest.is_empty(), "{all}");
    run("a.bam", "one", "--avoid r.bed");
    assert_eq!(places("one"), rest);
    let count = |what: &str| sh(&dir, &format!("samtools view -c {what}"), &[]).trim().parse::<i64>().unwrap();
    assert_eq!(count("one.avoid.bam -L r.bed"), 0);
    assert_eq!(count("-f 4 one.avoid.bam"), 1);
    assert!(count("one.avoid.bam") < count("a.bam"));
    let made = std::fs::metadata(dir.join("one.avoid.bam")).unwrap().modified().unwrap();
    run("a.bam", "one", "--avoid r.bed");
    assert_eq!(std::fs::metadata(dir.join("one.avoid.bam")).unwrap().modified().unwrap(), made, "made again from the same files");
    run("a.bam,b.bam", "two", "--avoid r.bed");
    assert_eq!(places("two"), rest);
    // the same place as an element of a repeat class: its transcript is spliced and stays, an unspliced read in it goes
    std::fs::write(dir.join("rep.bed"), format!("{}\t{}\t{}\tSINE/Alu\n", first[0], first[1].parse::<i64>().unwrap() - 1, first[2])).unwrap();
    sh(&dir, &format!("{{ samtools view -h a.bam; printf 'alu\\t0\\t{}\\t{}\\t60\\t20=\\t*\\t0\\t0\\t*\\t*\\n'; }} | samtools sort -o c.bam - && samtools index c.bam", first[0], first[1]), &[]);
    run("c.bam", "rep", "--avoid-repeats rep.bed --avoid-classes Alu");
    assert_eq!(places("rep"), all);
    assert_eq!(count("rep.avoid.bam"), count("a.bam"));
    run("c.bam,b.bam", "rep2", "--avoid-repeats rep.bed --avoid-classes SINE");
    assert_eq!(places("rep2"), all);
    let o = Command::new("bash").args([driver.as_str(), "assemble", "--bam", "a.bam", "--fasta", "ref.fa", "--out", "bad", "--bin", bin.as_str(), "--avoid", "none.bed"]).current_dir(&dir).output().unwrap();
    assert!(!o.status.success() && String::from_utf8_lossy(&o.stderr).contains("--avoid: no such BED"));
}

/// `--label-repeats FILE`: the transcripts of PREFIX.final.gtf in the elements carry the class, with one BAM and with several;
/// nothing else of the file changes.
#[test]
fn label_repeats_marks_transcripts_and_keeps_them() {
    if !tools() {
        return;
    }
    let dir = common::scratch().join("label_repeats");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let (driver, x) = (common::driver(), common::root().join("test_data/synthetic_family").display().to_string());
    let bin = Path::new(env!("CARGO_BIN_EXE_rustle")).parent().unwrap().display().to_string();
    sh(&dir, &format!("cp '{x}'/ref.fa* . && cp '{x}/reads_sorted.bam' a.bam && samtools index a.bam"), &[]);
    sh(&dir, "samtools view -h a.bam | awk 'BEGIN { FS = OFS = \"\\t\" } !/^@/ { $1 = \"b_\" $1 } 1' | samtools view -b -o b.bam - && samtools index b.bam", &[]);
    let run = |bams: &str, out: &str, more: &str| {
        sh(&dir, &format!("bash '{driver}' all --no-flag --bam {bams} --fasta ref.fa --out {out} --bin '{bin}' --threads 4 {more} > {out}.log 2>&1 || {{ tail -30 {out}.log; exit 1; }}"), &[]);
        std::fs::read_to_string(dir.join(format!("{out}.final.gtf"))).unwrap()
    };
    let plain = run("a.bam", "plain", "");
    let first: Vec<&str> = plain.lines().find(|l| l.split('\t').nth(2) == Some("transcript")).unwrap().split('\t').collect();
    std::fs::write(dir.join("r.bed"), format!("{}\t{}\t{}\tLINE/L1\n", first[0], first[3].parse::<i64>().unwrap() - 1, first[4])).unwrap();
    let label = " repeat_class \"LINE/L1\"; repeat_share \"1.00\";";
    let one = run("a.bam", "one", "--label-repeats r.bed");
    let marked = one.lines().filter(|l| l.contains(label)).count();
    assert!(marked > 0 && marked < one.lines().filter(|l| l.split('\t').nth(2) == Some("transcript")).count(), "{one}");
    assert_eq!(one.replace(label, ""), plain);
    assert_eq!(run("a.bam,b.bam", "two", "--label-repeats r.bed").lines().filter(|l| l.contains(label)).count(), marked);
    let o = Command::new("bash").args([driver.as_str(), "assemble", "--bam", "a.bam", "--fasta", "ref.fa", "--out", "bad", "--bin", bin.as_str(), "--label-repeats", "none.bed"]).current_dir(&dir).output().unwrap();
    assert!(!o.status.success() && String::from_utf8_lossy(&o.stderr).contains("--label-repeats: no such file"));
}

/// Rows 2613 / 2615: `bam_tables group-counts` on a BAM. A and B differ at 1 of 600 bases (one group), C is their family's third,
/// distant copy (its own group); a secondary, a read of the other strand and a read half outside a copy are not counted.
#[test]
fn group_counts_count_each_primary_once() {
    if !tools() {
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

/// A script named by a driver that is not in the checkout fails here and not in the middle of a run.
#[test]
fn the_scripts_a_driver_names_are_there() {
    let root = common::root();
    let named = sh(&root, r#"grep -ohE '\$(RP_DRIVER_DIR|HERE|RS_DIR|H)/[A-Za-z0-9_]+\.(py|sh)' tools/*.sh | sed 's|.*/||' | sort -u"#, &[]);
    assert!(named.contains("rustle_pipeline.sh"), "the search no longer finds the scripts:\n{named}");
    let missing: Vec<&str> = named.lines().filter(|f| !root.join("tools").join(f).is_file()).collect();
    assert!(missing.is_empty(), "named by a driver but not in tools/: {missing:?}");
}
