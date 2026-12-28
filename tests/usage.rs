//! `rustle usage` (src/usage.rs) from the command line: every table and printed line of a run with covariates, three conditions,
//! junctions, haplotypes and leafcutter input against tests/fixtures/usage/expected.txt.gz, written on 2026-12-24 by the scripts it
//! was ported from (tools/diff_usage.py of a90ad4c5 with numpy 2.5.4, scipy 1.18.1) on the inputs `write_inputs` makes here.
use crate::common;

use std::collections::BTreeMap;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

/// small linear congruential generator: the same table on every machine
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

const LIBS: [&str; 6] = ["a1", "a2", "b1", "b2", "c1", "c2"];

fn dir(name: &str) -> PathBuf {
    let d = common::scratch().join("usage").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// PREFIX = x: counts (260 genes of two transcripts, 40 switch in condition c), a GTF, intron tables and haplotype tables where a
/// run would have left them (they are reused by name, so no BAM is read), and the design with a donor.
fn write_inputs(d: &Path) {
    let mut r = Lcg(2026_12_24);
    let put = |f: &str, t: String| {
        let p = d.join(f);
        std::fs::create_dir_all(p.parent().unwrap()).unwrap();
        std::fs::write(p, t).unwrap();
    };
    let mut t = format!("transcript_id\tgene_id\t{}\n", LIBS.join("\t"));
    for g in 0..264 {
        let share = 0.2 + 0.6 * r.next();
        let (mut a, mut b) = (vec![], vec![]);
        for k in 0..6 {
            let depth = if g >= 260 { 6.0 } else { 40.0 + 400.0 * r.next() }; // the last four genes are too shallow to test
            let s = (share + if g < 40 && k >= 4 { 0.25 } else { 0.0 } + 0.08 * (r.next() - 0.5)).clamp(0.02, 0.98);
            a.push(format!("{:.2}", depth * s));
            b.push(format!("{:.2}", depth * (1.0 - s)));
        }
        t += &format!("t{g}a\tg{g}\t{}\nt{g}b\tg{g}\t{}\n", a.join("\t"), b.join("\t"));
    }
    put("x.counts.tsv", t);
    let mut gtf = String::new();
    for i in (0..60i64).filter(|i| i % 7 != 0) {
        let (s, e) = intron(i);
        for (a, b) in [(s - 100, s - 1), (e + 1, e + 90)] {
            gtf += &format!("c1\tx\texon\t{a}\t{b}\t.\t{}\t.\tgene_id \"G{}\"; transcript_id \"T{i}\";\n", if i % 5 == 0 { "-" } else { "+" }, i / 3);
        }
    }
    put("x.final.gtf", gtf);
    for (k, l) in LIBS.iter().enumerate() {
        put(&format!("{l}.bam.bai"), String::new());
        let mut x = String::from("chrom\tstrand\tstart\tend\tplaced\tmax\tplaced_w\tmax_w\n");
        let (mut us, mut si, mut ge) = (
            String::from("gene\tchrom\tintron_start\tintron_end\tused\tspanning\tused0\tspanning0\tused1\tspanning1\n"),
            String::from("gene\tchrom\tposition\tchanged_base\thaplotype_of_changed_base\n"),
            String::from("gene\tchrom\treads\thaplotype0_reads\thaplotype1_reads\n"),
        );
        for i in 0..60i64 {
            let (s, e) = intron(i);
            let v = (r.next() * if i % 11 == 0 { 9.0 } else { 60.0 } + if k >= 4 && i % 3 == 0 { 30.0 } else { 0.0 }) as i64;
            x += &format!("c1\t{}\t{s}\t{e}\t{v}\t{}\t{v}\t{}\n", if i % 5 == 0 { "-" } else { "+" }, v + 1, v + 2);
            let g = i / 3;
            let flip = (g + k as i64) % 2; // the haplotypes' numbers differ between libraries
            if i % 3 == 0 {
                // gene 19 shares no site with the first library
                let at = if g == 19 { s + k as i64 } else { s };
                si += &format!("H{g}\tc1\t{at}\tA\t{flip}\nH{g}\tc1\t{}\tC\t{}\n", at + 7, 1 - flip);
                ge += &format!("H{g}\tc1\t99\t{}\t40\n", if g == 5 && k == 2 { 4 } else { 40 });
            }
            let n = [20 + (r.next() * 30.0) as i64, 20 + (r.next() * 30.0) as i64];
            let u = [0, 1].map(|h| (n[h] as f64 * (0.3 + 0.4 * r.next())) as i64);
            us += &format!("H{g}\tc1\t{s}\t{e}\t{}\t{}\t{}\t{}\t{}\t{}\n", u[0] + u[1], n[0] + n[1], u[0], n[0], u[1], n[1]);
        }
        for run in ["paired", "plain"] {
            put(&format!("{run}/junctions/{l}.introns.tsv"), x.clone());
            for (n, t) in [("usage", &us), ("sites", &si), ("genes", &ge), ("junctions", &"gene\n".to_string())] {
                put(&format!("{run}/haplotypes/{l}.hap.{n}.tsv"), t.clone());
            }
        }
    }
    put("paired.tsv", LIBS.iter().fold("sample condition bam donor\n".into(), |t, l| t + &format!("{l} {} {l}.bam d{}\n", &l[..1], &l[1..])));
    put("plain.tsv", LIBS.iter().fold("# made by the test\nsample condition bam\n".into(), |t, l| t + &format!("{l} {} {l}.bam\n", &l[..1])));
}

fn intron(i: i64) -> (i64, i64) {
    let s = 1000 + (i / 3) * 1000;
    (s, s + 200 + (i % 3) * 40)
}

fn usage(d: &Path, args: &str) -> Output {
    Command::new(env!("CARGO_BIN_EXE_rustle")).arg("usage").args(args.split_whitespace()).current_dir(d).env_remove("RUSTLE_DRIVER").output().unwrap()
}

fn text(p: &Path) -> String {
    let b = std::fs::read(p).unwrap();
    if p.extension().is_some_and(|e| e == "gz") {
        let mut s = String::new();
        flate2::read::MultiGzDecoder::new(&b[..]).read_to_string(&mut s).unwrap();
        return s;
    }
    String::from_utf8(b).unwrap()
}

/// `=== NAME` sections
fn sections(s: &str) -> BTreeMap<String, String> {
    s.split("=== ").skip(1).map(|x| x.split_once('\n').unwrap()).map(|(a, b)| (a.to_string(), b.to_string())).collect()
}

#[test]
fn a_run_writes_what_the_scripts_wrote() {
    let d = dir("whole");
    write_inputs(&d);
    let mut got = String::new();
    for (run, args) in [("paired", "x paired.tsv paired --contrast c:a"), ("plain", "x plain.tsv plain --contrast c:a --haplotypes --col max_w --no-warn")] {
        let o = usage(&d, args);
        let log = String::from_utf8(o.stdout).unwrap();
        assert!(o.status.success(), "{log}\n{}", String::from_utf8_lossy(&o.stderr));
        assert!(text(&d.join(run).join("transcripts.c_vs_a.volcano.svg")).contains("usage difference"), "{log}");
        // the lines that name programs differ from the scripts'
        let own = ["standard packages", "design with covariates"];
        got += &format!("=== {run}.log\n{}", log.lines().filter(|l| !own.iter().any(|p| l.starts_with(p))).map(|l| l.to_string() + "\n").collect::<String>());
        let mut files: Vec<PathBuf> = std::fs::read_dir(d.join(run)).unwrap().map(|e| e.unwrap().path()).filter(|p| p.is_file() && p.extension().is_none_or(|e| e != "svg")).collect();
        files.sort();
        for f in files {
            got += &format!("=== {run}/{}\n{}", f.file_name().unwrap().to_string_lossy(), text(&f));
        }
    }
    let want = text(&common::root().join("tests/fixtures/usage/expected.txt.gz"));
    let (got, want) = (sections(&got), sections(&want));
    assert_eq!(got.keys().collect::<Vec<_>>(), want.keys().collect::<Vec<_>>());
    for (name, w) in &want {
        if let Some((a, b)) = got[name].lines().zip(w.lines()).find(|(a, b)| a != b) {
            panic!("{name}\n got {a}\nwant {b}");
        }
        assert_eq!(got[name].len(), w.len(), "{name}");
    }
    assert!(want["paired.log"].contains("empirical null") && want.len() >= 25, "the fixture holds the whole run");
}

/// Three libraries a side, 600 genes of three transcripts, the first 60 with the usage of two transcripts swapped in condition b:
/// not a result about real data; the chain runs, finds planted switches and stays quiet elsewhere.
#[test]
fn planted_switches_are_found() {
    let d = dir("planted");
    let mut r = Lcg(7);
    let (mut t, mut truth) = (String::from("transcript_id\tgene_id\ta1\ta2\ta3\tb1\tb2\tb3\n"), BTreeMap::new());
    for g in 0..600 {
        let w = [1.0 + 3.0 * r.next(), 0.5 + 1.5 * r.next(), 0.2 + r.next()];
        let base = w.map(|x| x / w.iter().sum::<f64>());
        let mut rows = [vec![], vec![], vec![]];
        for lib in 0..6 {
            let p = if g < 60 && lib >= 3 { [base[1], base[0], base[2]] } else { base };
            let depth = 200.0 + 800.0 * r.next();
            let q = p.map(|x| x * (0.8 + 0.4 * r.next())); // library-to-library spread
            (0..3).for_each(|i| rows[i].push(format!("{:.2}", depth * q[i] / q.iter().sum::<f64>())));
        }
        rows.iter().enumerate().for_each(|(i, v)| t += &format!("g{g}.t{i}\tg{g}\t{}\n", v.join("\t")));
        if g < 60 && (base[0] - base[1]).abs() >= 0.2 {
            truth.insert(format!("g{g}.t0"), base[1] > base[0]);
            truth.insert(format!("g{g}.t1"), base[0] > base[1]);
        }
    }
    std::fs::write(d.join("x.counts.tsv"), t).unwrap();
    std::fs::write(d.join("design.tsv"), "sample condition\na1 ctrl\na2 ctrl\na3 ctrl\nb1 treated\nb2 treated\nb3 treated\n").unwrap();
    let o = usage(&d, "x design.tsv out --no-plots");
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(usage(&d, "x design.tsv quiet --no-plots --no-warn").status.success());
    let res = "transcripts.treated_vs_ctrl.tsv"; // the warning (default) changes no table and is silent when calls exist
    let t = text(&d.join("out").join(res));
    assert_eq!(t, text(&d.join("quiet").join(res)));
    assert!(!d.join("out").join(format!("{res}.warning")).exists());
    let called: Vec<Vec<&str>> = t.lines().skip(1).map(|l| l.split('\t').collect()).filter(|f: &Vec<&str>| f[9].parse::<f64>().unwrap() <= 0.05 && f[10].parse::<f64>().unwrap().abs() >= 0.1).collect();
    let hit = called.iter().filter(|f| truth.contains_key(f[0])).count();
    assert!(truth.len() >= 40 && hit as f64 >= 0.8 * truth.len() as f64, "{hit} of {}", truth.len());
    let wrong = called.iter().filter(|f| f[1][1..].parse::<u32>().unwrap() >= 60).count();
    assert!(wrong as f64 <= 0.05 * called.len() as f64, "{wrong} of {}", called.len());
    assert!(called.iter().filter_map(|f| truth.get(f[0]).map(|up| (f[10].parse::<f64>().unwrap() > 0.0) == *up)).all(|x| x));
    // the last line of `usage calls` counts the same calls
    let o = usage(&d, &format!("calls out/{res}"));
    assert!(String::from_utf8_lossy(&o.stdout).contains(&format!("calls (and |usage difference| >= 0.1): {} =", called.len())));
}

#[test]
fn what_cannot_be_tested_is_refused() {
    let d = dir("refused");
    std::fs::write(d.join("x.counts.tsv"), "transcript_id\tgene_id\ta\tb\tc\nt1\tg\t5\t5\t5\nt2\tg\t4\t4\t4\n").unwrap();
    std::fs::write(d.join("c.bam.bai"), "").unwrap();
    let run = |design: &str, args: &str| {
        std::fs::write(d.join("d.tsv"), design).unwrap();
        let o = usage(&d, &format!("x d.tsv out {args}"));
        assert_eq!(o.status.code(), Some(1), "{design}");
        String::from_utf8(o.stderr).unwrap()
    };
    for (design, args, message) in [
        ("sample condition\na x\nb y\n", "", "no replicate variance"),
        ("sample condition donor bam\na x 1 a.bam\n", "", "the first line must be"),
        ("sample condition donor donor\na x 1 1\n", "", "names once"),
        ("", "", "the first line must be"),
        ("sample condition\na x 3\n", "", "has 3 fields, the header 2"),
        ("sample condition\nq x\n", "", "sample q is not a column of the count table (a, b, c)"),
        ("sample condition\na x\na y\n", "", "sample a is listed twice"),
        ("sample condition bam\na x a.bam\n", "", "no a.bam.bai"),
        ("sample condition bam\nc x c.bam\n", "", "no x.final.gtf or x.gtf"),
        ("sample condition\na x\nb y\nc y\n", "--contrast y:z", "write B:A with two of the design's conditions (x, y)"),
        ("sample condition\na x\nb y\nc y\n", "--haplotypes", "needs the bam column"),
        ("sample condition\na x\nb y\nc y\n", "", "no unit passes the filter"), // t2 has 4 reads: the gene keeps one transcript
    ] {
        let e = run(design, args);
        assert!(e.contains(message), "{design}: {e}");
    }
    let o = usage(&d, "nothing d.tsv out");
    assert!(!o.status.success() && String::from_utf8_lossy(&o.stderr).contains("no nothing.counts.tsv"));
}

/// `rustle_pipeline.sh usage ...` hands its arguments on unchanged, to the program of `--bin`, and says where the driver is.
#[test]
fn driver_stage_calls_the_program() {
    use std::os::unix::fs::PermissionsExt;
    let d = dir("driver");
    std::fs::write(d.join("rustle"), format!("#!/bin/bash\n[ \"$2\" != --help ] || exit 0\necho \"$RUSTLE_DRIVER\" > '{0}/got'\nprintf '%s\\n' \"$@\" >> '{0}/got'\n", d.display())).unwrap();
    std::fs::set_permissions(d.join("rustle"), std::fs::Permissions::from_mode(0o755)).unwrap();
    let o = Command::new("bash").args([common::driver().as_str(), "usage", "P", "d.tsv", "OUT DIR", "--contrast", "b:a", "--bin", d.to_str().unwrap(), "--threads", "3"]).output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(std::fs::read_to_string(d.join("got")).unwrap(), format!("{}\nusage\nP\nd.tsv\nOUT DIR\n--contrast\nb:a\n--threads\n3\n", common::driver()));
}

/// Row 2672: `g0` and `g1` share reads and both have a call, `g2` shares with a gene without one; without the file there is no column.
#[test]
fn a_call_in_a_gene_that_shares_reads_with_a_called_gene_is_labelled() {
    let d = dir("shared");
    let mut c = String::from("transcript_id\tgene_id\ta1\ta2\ta3\tb1\tb2\tb3\n");
    for g in 0..6 {
        let (x, y) = if g < 3 { (["80", "82", "79"], ["20", "18", "21"]) } else { (["50", "52", "49"], ["50", "48", "51"]) };
        c += &format!("t{g}a\tg{g}\t{}\t{}\nt{g}b\tg{g}\t{}\t{}\n", x.join("\t"), y.join("\t"), y.join("\t"), x.join("\t"));
    }
    std::fs::write(d.join("s.counts.tsv"), c).unwrap();
    std::fs::write(d.join("s.txt"), "sample condition\na1 a\na2 a\na3 a\nb1 b\nb2 b\nb3 b\n").unwrap();
    let go = |out: &str| {
        let o = usage(&d, &format!("s s.txt {out} --no-plots"));
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        text(&d.join(out).join("transcripts.b_vs_a.tsv"))
    };
    let without = go("without");
    std::fs::write(d.join("s.counts.shared.tsv"), "gene_id\tother_gene\tshared_reads\tgene_reads\ng0\t*\t300.00\t600.00\ng0\tg1\t120.00\t600.00\ng0\tg2\t119.00\t600.00\ng1\t*\t300.00\t600.00\ng1\tg0\t300.00\t600.00\ng2\tg4\t600.00\t600.00\ng4\tg0\t600.00\t600.00\n").unwrap();
    let with = go("with");
    let last: Vec<(&str, &str)> = with.lines().map(|l| (l.split('\t').nth(1).unwrap(), l.rsplit('\t').next().unwrap())).collect();
    assert_eq!(last[0], ("gene_id", "shares_reads_with"));
    for (g, w) in &last[1..] {
        assert_eq!(*w, match *g { "g0" => "g1", "g1" => "g0", _ => "." }, "{g}\n{with}");
    }
    assert_eq!(without, with.lines().map(|l| l.rsplit_once('\t').unwrap().0.to_string() + "\n").collect::<String>());
}
