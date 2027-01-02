//! `utilities sample-counts` on a small BAM built with samtools: only primary mapped reads count, strand is not a filter, and
//! each sample's column sums to its compatible reads.
use std::path::PathBuf;
use std::process::Command;

fn bin() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_rustle"))
}

fn bam(dir: &PathBuf, name: &str, recs: &[&str]) -> PathBuf {
    let sam = dir.join(format!("{name}.sam"));
    let mut s = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:10000\n");
    for r in recs {
        s.push_str(r);
        s.push('\n');
    }
    std::fs::write(&sam, s).unwrap();
    let b = dir.join(format!("{name}.bam"));
    assert!(Command::new("samtools").args(["view", "-b", "-o"]).arg(&b).arg(&sam).status().unwrap().success());
    b
}

#[test]
fn only_primary_reads_count_and_columns_sum_to_compatible() {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("sample_counts_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    // t1: exons 101-200, 301-500 (1-based); t2 single exon 1001-1500
    std::fs::write(
        dir.join("f.gtf"),
        "c1\tr\ttranscript\t101\t500\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\n\
         c1\tr\texon\t101\t200\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\n\
         c1\tr\texon\t301\t500\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\n\
         c1\tr\ttranscript\t1001\t1500\t.\t-\t.\tgene_id \"g2\"; transcript_id \"t2\";\n\
         c1\tr\texon\t1001\t1500\t.\t-\t.\tgene_id \"g2\"; transcript_id \"t2\";\n",
    )
    .unwrap();
    let q = "*\t0\t0\t*\t*";
    let a = bam(&dir, "a", &[
        &format!("r1\t0\tc1\t121\t60\t80M100N100M\t{q}"),        // t1, primary
        &format!("r2\t16\tc1\t121\t60\t80M100N100M\t{q}"),       // t1, reverse strand: still counts
        &format!("r3\t256\tc1\t121\t60\t80M100N100M\t{q}"),      // secondary: never
        &format!("r4\t2048\tc1\t121\t60\t80M100N100M\t{q}"),     // supplementary: never
        &format!("r6\t0\tc1\t1101\t60\t200M\t{q}"),              // t2
        &format!("r5\t4\t*\t0\t0\t*\t{q}"),                      // unmapped: never
    ]);
    let b = bam(&dir, "b", &[&format!("s1\t0\tc1\t5001\t60\t50M\t{q}")]); // no transcript
    let out = dir.join("counts.tsv");
    let o = Command::new(bin())
        .args(["sample-counts", "--gtf"]).arg(dir.join("f.gtf"))
        .arg("--bam").arg(format!("{},{}", a.display(), b.display()))
        .args(["--samples", "A,B", "--out"]).arg(&out)
        .output().unwrap();
    let log = String::from_utf8_lossy(&o.stderr);
    assert!(o.status.success(), "{log}");
    assert!(log.contains("A: seen 3, compatible 3, unassigned 0"), "{log}");
    assert!(log.contains("B: seen 1, compatible 0, unassigned 1"), "{log}");
    let t = std::fs::read_to_string(&out).unwrap();
    assert_eq!(t, "transcript_id\tgene_id\tA\tB\nt1\tg1\t2.00\t0.00\nt2\tg2\t1.00\t0.00\n");
}

#[test]
fn gtf_tpm_genes_takes_reads_past_the_end_and_reads_that_share_introns() {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("gtf_tpm_genes_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let line = |k: &str, a: i32, b: i32| format!("c1\tr\t{k}\t{a}\t{b}\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; reads \"1\";\n");
    std::fs::write(dir.join("f.gtf"), line("transcript", 101, 500) + &line("exon", 101, 200) + &line("exon", 301, 500)).unwrap();
    let q = "*\t0\t0\t*\t*";
    let b = bam(&dir, "a", &[
        &format!("past\t0\tc1\t51\t60\t150M100N100M\t{q}"),          // starts 50 bases before t1
        &format!("fits\t0\tc1\t121\t60\t80M100N100M\t{q}"),
        &format!("shares\t0\tc1\t121\t60\t80M100N50M200N100M\t{q}"), // one of its two introns is t1's
    ]);
    let run = |genes: bool| {
        let mut c = Command::new(bin());
        c.arg("gtf-tpm").arg(dir.join("f.gtf")).arg(dir.join("o.gtf")).arg("--bam").arg(&b);
        if genes {
            c.arg("--genes").arg(dir.join("g.tsv"));
        }
        assert!(c.status().unwrap().success());
        std::fs::read_to_string(dir.join("o.gtf")).unwrap()
    };
    assert!(run(false).contains("count \"1.00\""));
    assert!(run(true).contains("count \"2.00\""));
    assert_eq!(std::fs::read_to_string(dir.join("g.tsv")).unwrap(), "gene_id\tcount\tTPM\ng1\t3.00\t1000000.000000\n");
}

#[test]
fn two_copies_reported_by_the_same_two_reads_are_marked() {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("unresolved_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let t = |n: i32, a: i32, reads: i32| {
        let line = |k: &str, a: i32, b: i32| format!("c1\tr\t{k}\t{a}\t{b}\t.\t+\t.\tgene_id \"g{n}\"; transcript_id \"t{n}\"; reads \"{reads}\";\n");
        line("transcript", a, a + 299) + &line("exon", a, a + 99) + &line("exon", a + 200, a + 299)
    };
    std::fs::write(dir.join("f.gtf"), t(1, 1001, 2) + &t(2, 3001, 2) + &t(3, 5001, 2)).unwrap();
    let rec = |n: &str, flag: i32, at: i32| format!("{n}\t{flag}\tc1\t{at}\t0\t100M100N100M\t*\t0\t0\t*\t*\tms:i:200");
    let recs = [rec("x", 0, 1001), rec("x", 256, 3001), rec("y", 256, 1001), rec("y", 0, 3001), rec("z", 0, 5001), rec("w", 0, 5001)];
    let b = bam(&dir, "a", &recs.iter().map(String::as_str).collect::<Vec<_>>());
    let run = |from: &str, to: &str, mark: bool| {
        let mut c = Command::new(bin());
        c.arg("gtf-tpm").arg(dir.join(from)).arg(dir.join(to)).arg("--bam").arg(&b).arg("--share-ties");
        if mark {
            c.arg("--mark-unresolved");
        }
        assert!(c.status().unwrap().success());
        std::fs::read_to_string(dir.join(to)).unwrap()
    };
    // reads that run past the end of both copies and fit a longer transcript at the second place: still the same two reads
    let longer = t(4, 3001, 0).replace("\t3001\t3300\t", "\t2801\t3300\t").replace("\t3001\t3100\t", "\t2801\t2900\t.\t+\t.\tgene_id \"g4\"; transcript_id \"t4\";\nc1\tr\texon\t2971\t3100\t");
    std::fs::write(dir.join("l.gtf"), t(1, 1001, 2) + &t(2, 3001, 2) + &longer).unwrap();
    let past = |n: &str, flag: i32, at: i32| format!("{n}\t{flag}\tc1\t{at}\t0\t130M100N100M\t*\t0\t0\t*\t*\tms:i:200");
    let recs = [past("x", 0, 971), past("x", 256, 2971), past("y", 256, 971), past("y", 0, 2971)];
    let b2 = bam(&dir, "past", &recs.iter().map(String::as_str).collect::<Vec<_>>());
    assert!(Command::new(bin()).arg("gtf-tpm").arg(dir.join("l.gtf")).arg(dir.join("l2.gtf")).arg("--bam").arg(&b2).args(["--share-ties", "--mark-unresolved", "--genes"]).arg(dir.join("l.genes")).status().unwrap().success());
    let l2 = std::fs::read_to_string(dir.join("l2.gtf")).unwrap();
    assert_eq!(l2.lines().filter(|l| l.contains("unresolved_copies \"2\"; unresolved_reads \"2\"")).count(), 2, "{l2}");
    // a third read ties at both copies but has its primary, with a lower score, at a third place: one more read, not one per copy
    std::fs::write(dir.join("h.gtf"), t(1, 1001, 3) + &t(2, 3001, 3)).unwrap();
    let low = rec("z", 0, 5001).replace("ms:i:200", "ms:i:199");
    let recs = [rec("x", 0, 1001), rec("x", 256, 3001), rec("y", 256, 1001), rec("y", 0, 3001), low, rec("z", 256, 1001), rec("z", 256, 3001)];
    let b3 = bam(&dir, "low", &recs.iter().map(String::as_str).collect::<Vec<_>>());
    assert!(Command::new(bin()).arg("gtf-tpm").arg(dir.join("h.gtf")).arg(dir.join("h2.gtf")).arg("--bam").arg(&b3).args(["--share-ties", "--mark-unresolved"]).status().unwrap().success());
    let h2 = std::fs::read_to_string(dir.join("h2.gtf")).unwrap();
    assert_eq!(h2.lines().filter(|l| l.contains("unresolved_copies \"2\"; unresolved_reads \"3\"")).count(), 2, "{h2}");
    let (plain, marked) = (run("f.gtf", "p.gtf", false), run("f.gtf", "m.gtf", true));
    let label = " unresolved_copies \"2\"; unresolved_reads \"2\";";
    let with: Vec<bool> = marked.lines().filter(|l| l.contains("\ttranscript\t")).map(|l| l.ends_with(label)).collect();
    assert_eq!(with, [true, true, false]);
    assert_eq!(marked.replace(label, ""), plain);
    assert_eq!(run("m.gtf", "m2.gtf", true), marked); // a second pass does not repeat the label
    assert_eq!(run("m.gtf", "p2.gtf", false), plain);
}

#[test]
fn a_read_that_fits_two_places_equally_well_is_shared() {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("share_ties_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let t = |n: i32, a: i32| format!("c1\tr\texon\t{a}\t{}\t.\t+\t.\tgene_id \"g{n}\"; transcript_id \"t{n}\";\n", a + 499);
    std::fs::write(dir.join("f.gtf"), t(1, 1001) + &t(2, 3001) + &t(3, 5001)).unwrap();
    let rec = |n: &str, flag: i32, at: i32, tag: &str| format!("{n}\t{flag}\tc1\t{at}\t0\t200M\t*\t0\t0\t*\t*{tag}");
    let (hi, lo) = ("\tms:i:200", "\tms:i:199");
    let recs = [
        rec("tied", 0, 1101, hi), rec("tied", 256, 3101, hi), rec("tied", 256, 5101, lo), rec("tied", 256, 7101, hi), // the fourth place has no transcript
        rec("clear", 0, 1101, hi), rec("clear", 256, 3101, lo),
        rec("worse", 0, 1101, lo), rec("worse", 256, 3101, hi), // the primary is not among the best: counts there, as without the option
        rec("untagged", 0, 1101, ""), rec("untagged", 256, 3101, ""),
    ];
    let b = bam(&dir, "a", &recs.iter().map(String::as_str).collect::<Vec<_>>());
    let run = |share: bool| {
        let o = Command::new(bin()).args(["sample-counts", "--samples", "A", "--gtf"]).arg(dir.join("f.gtf")).arg("--bam").arg(&b).arg("--out").arg(dir.join("o.tsv"))
            .args(if share { vec!["--share-ties".into(), "--shared".into(), dir.join("s.tsv")] } else { vec![] }).output().unwrap();
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        std::fs::read_to_string(dir.join("o.tsv")).unwrap()
    };
    assert_eq!(run(false), "transcript_id\tgene_id\tA\nt1\tg1\t4.00\nt2\tg2\t0.00\nt3\tg3\t0.00\n");
    assert_eq!(run(true), "transcript_id\tgene_id\tA\nt1\tg1\t3.50\nt2\tg2\t0.50\nt3\tg3\t0.00\n");
    assert_eq!(std::fs::read_to_string(dir.join("s.tsv")).unwrap(), "gene_id\tother_gene\tshared_reads\tgene_reads\ng1\t*\t0.50\t3.50\ng1\tg2\t0.50\t3.50\ng2\t*\t0.50\t0.50\ng2\tg1\t0.50\t0.50\n");
}

#[test]
fn partner_drop_takes_only_what_the_partner_should_have_shown() {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("partner_drop_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let ex = |t: &str, e: &[(i32, i32)]| e.iter().map(|(a, b)| format!("c1\tr\texon\t{a}\t{b}\t.\t+\t.\tgene_id \"g\"; transcript_id \"{t}\";\n")).collect::<String>();
    // both share the intron 201-300 the partner has three times; `quiet` lies where the partner has nothing, `mono` has no intron
    let (known, weak) = (ex("known", &[(101, 200), (301, 400)]), ex("weak", &[(101, 200), (301, 400), (501, 600)]));
    let (quiet, mono) = (ex("quiet", &[(5001, 5100), (5201, 5300)]), ex("mono", &[(101, 400)]));
    std::fs::write(dir.join("f.gtf"), [known.as_str(), &weak, &quiet, &mono].concat()).unwrap();
    let q = "*\t0\t0\t*\t*";
    let own = bam(&dir, "own", &[
        &format!("a\t0\tc1\t101\t60\t100M100N100M100N100M\t{q}"),
        &format!("b\t0\tc1\t101\t60\t100M100N100M\t{q}"),
        &format!("c\t0\tc1\t5001\t60\t100M100N100M\t{q}"),
    ]);
    let p: Vec<String> = (0..3).map(|i| format!("p{i}\t0\tc1\t101\t60\t100M100N100M\t{q}")).collect();
    let partner = bam(&dir, "partner", &p.iter().map(String::as_str).collect::<Vec<_>>());
    for b in [&own, &partner] {
        assert!(Command::new("samtools").arg("index").arg(b).status().unwrap().success());
    }
    let run = |more: &[&str]| {
        let o = Command::new(bin()).arg("partner-drop").args([dir.join("f.gtf"), own.clone(), dir.join("o.gtf"), partner.clone()]).args(more).output().unwrap();
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        std::fs::read_to_string(dir.join("o.gtf")).unwrap()
    };
    let all = [known.as_str(), &weak, &quiet, &mono].concat();
    assert_eq!(run(&["--near", "3"]), [known.as_str(), &quiet, &mono].concat());
    assert_eq!(run(&["--near", "4"]), all); // the partner has too few reads to judge
    assert_eq!(run(&["--near", "3", "--reads", "0"]), all); // one read here is more than none
}
