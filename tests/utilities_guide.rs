//! `utilities guide` on a two-contig BAM built with samtools: a guide chain with a full-chain primary alignment and no
//! de novo model is rescued, an assembled one is not duplicated, secondary alignments do not count, and the output does
//! not depend on `--threads`. The junction gate (default; `RUSTLE_GUIDE_JUNCTIONS=0` = off) adds a guide chain no read carries
//! whole when every intron of it is in a read and a read fits it.
use std::path::PathBuf;
use std::process::Command;

#[test]
fn rescues_guide_chains_with_a_full_chain_primary_alignment_at_any_thread_count() {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("guide_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let ex = |c: &str, t: &str, a: u32, b: u32| format!("{c}\tr\texon\t{a}\t{b}\t.\t+\t.\tgene_id \"{t}\"; transcript_id \"{t}\";\n");
    // tG1 assembled (d1), tG2 only in reads, tG3 no read, tG4 only a secondary alignment,
    // tG5 two introns each in a partial read (junction gate), tG6 one of its two introns in no read
    let guide = [ex("c1", "tG1", 101, 200), ex("c1", "tG1", 301, 500), ex("c2", "tG2", 101, 200), ex("c2", "tG2", 401, 600),
        ex("c1", "tG3", 1001, 1100), ex("c1", "tG3", 1301, 1500), ex("c2", "tG4", 2001, 2100), ex("c2", "tG4", 2301, 2400),
        ex("c1", "tG5", 3001, 3100), ex("c1", "tG5", 3201, 3300), ex("c1", "tG5", 3401, 3500),
        ex("c1", "tG6", 5001, 5100), ex("c1", "tG6", 5201, 5300), ex("c1", "tG6", 5401, 5500)].concat();
    std::fs::write(dir.join("guide.gtf"), guide).unwrap();
    let d1 = "c1\trustle\ttranscript\t101\t500\t.\t+\t.\tgene_id \"d\"; transcript_id \"d1\"; reads \"5\";\n".to_string()
        + &ex("c1", "d1", 101, 200) + &ex("c1", "d1", 301, 500);
    std::fs::write(dir.join("denovo.gtf"), &d1).unwrap();
    let q = "*\t0\t0\t*\t*";
    let sam = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:10000\n@SQ\tSN:c2\tLN:10000\n\
         r1\t0\tc1\t121\t60\t80M100N100M\t{q}\nr5\t0\tc1\t3051\t60\t50M100N50M\t{q}\nr6\t0\tc1\t3251\t60\t50M100N50M\t{q}\n\
         r7\t0\tc1\t5051\t60\t50M100N50M\t{q}\nr2\t0\tc2\t151\t60\t50M200N50M\t{q}\nr3\t16\tc2\t151\t60\t50M200N50M\t{q}\n\
         r4\t256\tc2\t2051\t0\t50M200N50M\t{q}\n"
    );
    std::fs::write(dir.join("a.sam"), sam).unwrap();
    let bam = dir.join("a.bam");
    assert!(Command::new("samtools").args(["view", "-b", "-o"]).arg(&bam).arg(dir.join("a.sam")).status().unwrap().success());
    assert!(Command::new("samtools").arg("index").arg(&bam).status().unwrap().success());
    let run_env = |threads: &str, gate: Option<&str>| {
        let out = dir.join(format!("g{threads}.gtf"));
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_rustle"));
        cmd.env_remove("RUSTLE_GUIDE_JUNCTIONS").env_remove("RUSTLE_GUIDE_PARTIAL");
        if let Some(v) = gate {
            cmd.env("RUSTLE_GUIDE_JUNCTIONS", v);
        }
        let st = cmd
            .args(["guide", "--threads", threads, "--gtf"]).arg(dir.join("denovo.gtf")).arg("--guide").arg(dir.join("guide.gtf"))
            .arg("--bam").arg(&bam).arg("--out").arg(&out).status().unwrap();
        assert!(st.success());
        std::fs::read_to_string(out).unwrap()
    };
    let run = |threads: &str| run_env(threads, None);
    let g1 = run("1");
    assert_eq!(g1, run("4"));
    assert!(g1.starts_with(&d1), "the de novo model is kept verbatim");
    assert!(g1.contains("c2\tguide\ttranscript\t101\t600\t.\t+\t.\tgene_id \"tG2\"; transcript_id \"tG2\"; reads \"2\"; guide \"rescued\";"));
    for absent in ["\"tG1\"", "\"tG3\"", "\"tG4\"", "\"tG6\""] {
        assert!(!g1.contains(absent), "{absent} must not be written");
    }
    let gated = "c1\tguide\ttranscript\t3001\t3500\t.\t+\t.\tgene_id \"tG5\"; transcript_id \"tG5\"; reads \"2\"; guide \"junctions\";";
    assert!(g1.contains(gated), "every intron in a read and two reads fit it");
    assert_eq!(run_env("1", Some("1")), g1, "=1 is the default");
    let off = run_env("1", Some("0"));
    assert!(!off.contains("\"tG5\"") && off.contains("\"tG2\""), "=0: full-chain reads only");
    let _ = std::fs::remove_dir_all(&dir);
}

/// `RUSTLE_GUIDE_FRAGMENTS=N` (register 2676): a fragment with N reads stays when no guide chain that contains it is written.
#[test]
fn a_fragment_stays_only_when_its_guide_transcript_is_not_written() {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("guide_fragments_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let tx = |t: &str, reads: u32, ex: &[(u32, u32)]| {
        let a = format!("gene_id \"{t}\"; transcript_id \"{t}\";");
        let (s, e) = (ex[0].0, ex[ex.len() - 1].1);
        let mut o = format!("c1\tr\ttranscript\t{s}\t{e}\t.\t+\t.\t{a} reads \"{reads}\";\n");
        ex.iter().for_each(|(s, e)| o += &format!("c1\tr\texon\t{s}\t{e}\t.\t+\t.\t{a}\n"));
        o
    };
    let g = |o: u32| [(o + 1, o + 100), (o + 201, o + 300), (o + 401, o + 500), (o + 601, o + 700)];
    // gA: first intron in no read -> not written; gB: added by its full-chain read; gC: assembled
    let guide = [tx("gA", 0, &g(1000)), tx("gB", 0, &g(3000)), tx("gC", 0, &g(5000))].concat();
    std::fs::write(dir.join("guide.gtf"), guide).unwrap();
    // fA9 / fA2 fragments of gA with 9 / 2 reads, rA leaves out its middle intron, fB and fC fragments of written transcripts
    let denovo = [tx("fA9", 9, &g(1000)[1..]), tx("fA2", 2, &g(1000)[2..]), tx("rA", 9, &[(1001, 1100), (1201, 1500), (1601, 1700)]),
        tx("fB", 9, &g(3000)[1..]), tx("gCd", 5, &g(5000)), tx("fC", 9, &g(5000)[1..])].concat();
    std::fs::write(dir.join("denovo.gtf"), denovo).unwrap();
    let q = "*\t0\t0\t*\t*";
    let sam = format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:10000\n\
        r1\t0\tc1\t1201\t60\t100M100N100M100N100M\t{q}\nr2\t0\tc1\t3001\t60\t100M100N100M100N100M100N100M\t{q}\n");
    std::fs::write(dir.join("a.sam"), sam).unwrap();
    let bam = dir.join("a.bam");
    assert!(Command::new("samtools").args(["view", "-b", "-o"]).arg(&bam).arg(dir.join("a.sam")).status().unwrap().success());
    assert!(Command::new("samtools").arg("index").arg(&bam).status().unwrap().success());
    let run = |v: Option<&str>| {
        let out = dir.join("o.gtf");
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_rustle"));
        cmd.env_remove("RUSTLE_GUIDE_JUNCTIONS").env_remove("RUSTLE_GUIDE_PARTIAL").env_remove("RUSTLE_GUIDE_FRAGMENTS");
        if let Some(v) = v {
            cmd.env("RUSTLE_GUIDE_FRAGMENTS", v);
        }
        let ok = cmd.args(["guide", "--threads", "2", "--gtf"]).arg(dir.join("denovo.gtf")).arg("--guide").arg(dir.join("guide.gtf"))
            .arg("--bam").arg(&bam).arg("--out").arg(&out).status().unwrap().success();
        ok.then(|| std::fs::read_to_string(out).unwrap())
    };
    let written = |v: Option<&str>| {
        let o = run(v).unwrap();
        let mut t: Vec<String> = o.lines().filter(|l| l.contains("\ttranscript\t")).map(|l| l.split('"').nth(3).unwrap().to_string()).collect();
        t.sort();
        t
    };
    assert_eq!(written(None), ["gB", "gCd"]);
    assert_eq!(run(Some("0")), run(None), "0 = off");
    assert_eq!(written(Some("1")), ["fA2", "fA9", "gB", "gCd"], "fragments of written transcripts and intron-retaining versions stay out");
    assert_eq!(written(Some("3")), ["fA9", "gB", "gCd"], "the read minimum");
    assert!(run(Some("x")).is_none(), "a malformed value stops the run");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Default (register 2680; `RUSTLE_GUIDE_CLOSE_GAPS=0` = off): a guide transcript split by a gap of 1 base is one exon there, so the assembled
/// transcript is the guide's (not a fragment of it) and an added guide transcript is written without the gap.
#[test]
fn a_gap_too_short_for_an_intron_is_closed_in_the_guide() {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("guide_gaps_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let ex = |t: &str, a: u32, b: u32| format!("c1\tr\texon\t{a}\t{b}\t.\t+\t.\tgene_id \"{t}\"; transcript_id \"{t}\";\n");
    // gA assembled, gB only in a read; both split at a 1-base gap. gC: a gap of 20 bases stays an intron
    let guide = [ex("gA", 101, 150), ex("gA", 152, 200), ex("gA", 301, 400), ex("gB", 1101, 1200), ex("gB", 1301, 1350), ex("gB", 1352, 1400),
        ex("gC", 2101, 2200), ex("gC", 2221, 2300), ex("gC", 2401, 2500)].concat();
    std::fs::write(dir.join("guide.gtf"), guide).unwrap();
    let tx = |t: &str, a: u32, b: u32| format!("c1\tr\ttranscript\t{a}\t{b}\t.\t+\t.\tgene_id \"{t}\"; transcript_id \"{t}\"; reads \"9\";\n");
    let denovo = [tx("dA", 101, 400), ex("dA", 101, 200), ex("dA", 301, 400), tx("dC", 2221, 2500), ex("dC", 2221, 2300), ex("dC", 2401, 2500)].concat();
    std::fs::write(dir.join("denovo.gtf"), denovo).unwrap();
    std::fs::write(dir.join("a.sam"), "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:10000\nr1\t0\tc1\t1101\t60\t100M100N100M\t*\t0\t0\t*\t*\n").unwrap();
    let bam = dir.join("a.bam");
    assert!(Command::new("samtools").args(["view", "-b", "-o"]).arg(&bam).arg(dir.join("a.sam")).status().unwrap().success());
    assert!(Command::new("samtools").arg("index").arg(&bam).status().unwrap().success());
    let run = |v: Option<&str>| {
        let out = dir.join("o.gtf");
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_rustle"));
        for k in ["JUNCTIONS", "PARTIAL", "FRAGMENTS", "CLOSE_GAPS"] {
            cmd.env_remove(format!("RUSTLE_GUIDE_{k}"));
        }
        if let Some(v) = v {
            cmd.env("RUSTLE_GUIDE_CLOSE_GAPS", v);
        }
        assert!(cmd.args(["guide", "--threads", "1", "--gtf"]).arg(dir.join("denovo.gtf")).arg("--guide").arg(dir.join("guide.gtf"))
            .arg("--bam").arg(&bam).arg("--out").arg(&out).status().unwrap().success());
        std::fs::read_to_string(out).unwrap()
    };
    assert_eq!(run(Some("0")), "", "off: dA and dC are fragments, gB has no full-chain read");
    let on = run(None);
    assert_eq!(run(Some("1")), on, "=1 is the default");
    assert!(on.contains("\"dA\"") && !on.contains("\"gA\"") && !on.contains("\"dC\""), "{on}");
    assert!(on.contains("c1\tguide\texon\t1101\t1200\t") && on.contains("c1\tguide\texon\t1301\t1400\t") && !on.contains("\t1352\t"), "{on}");
    let _ = std::fs::remove_dir_all(&dir);
}
