use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const FX: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/candidate_copies"
);

/// The stage on the fixture's genome, copies and splice index (built in `dir`), with `bam` as the reads; the products' prefix is `dir/t.cand`.
fn run_stage(dir: &Path, bam: &str) -> (Output, String) {
    run_stage_with(dir, bam, &[])
}

/// `run_stage` with `extra` arguments appended.
fn run_stage_with(dir: &Path, bam: &str, extra: &[&str]) -> (Output, String) {
    let mmi = dir.join("genome.splice.mmi");
    assert!(
        Command::new(std::env::var("RUSTLE_MINIMAP2").unwrap_or("minimap2".into()))
            .args(["-x", "splice", "-d"])
            .arg(&mmi)
            .arg(format!("{FX}/genome.fa"))
            .status()
            .unwrap()
            .success()
    );
    let out = dir.join("t.cand");
    let o = Command::new(env!("CARGO_BIN_EXE_rustle")).arg("candidate-copies")
        .args([
            "--bam",
            bam,
            "--fasta",
            &format!("{FX}/genome.fa"),
            "--copies",
            &format!("{FX}/copies.tsv"),
            "--copies-fa",
            &format!("{FX}/copies.fa"),
            "--index",
            mmi.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
            "--threads",
            "2",
        ])
        .args(extra)
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    (o, out.display().to_string())
}

/// The one flagged candidate's union: exactly one flagged row in candidates.tsv, and contigs.fa holds `cand_MCL0_0` alone.
fn flagged_union_len(out: &str) -> usize {
    let cands = std::fs::read_to_string(format!("{out}.candidates.tsv")).unwrap();
    let flagged: Vec<&str> = cands
        .lines()
        .skip(1)
        .filter(|l| l.split('\t').nth(4) == Some("1"))
        .collect();
    assert_eq!(flagged.len(), 1, "{cands}");
    let fa = std::fs::read_to_string(format!("{out}.contigs.fa")).unwrap();
    assert!(fa.starts_with(">cand_MCL0_0\n"), "{fa}");
    assert_eq!(fa.lines().count(), 2, "{fa}");
    fa.lines().nth(1).unwrap().len()
}

#[test]
fn flags_the_deleted_copy_and_assign_places_its_reads() {
    let dir = tempfile::tempdir().unwrap();
    let (_, out) = run_stage(dir.path(), &format!("{FX}/reads.bam"));
    let union_len = flagged_union_len(&out);
    assert!(
        (850..=950).contains(&union_len),
        "union {union_len} bp, expected the 900-bp spliced copy"
    );
}

fn samtools(args: &[&str]) -> Output {
    let o = Command::new("samtools").args(args).output().unwrap();
    assert!(
        o.status.success(),
        "samtools {args:?}: {}",
        String::from_utf8_lossy(&o.stderr)
    );
    o
}

/// The fixture BAM with pass B's attribution set in it (built here, the SAM text rewritten in Rust; only samtools is needed): the 60 copy-B
/// reads (`B_*`, make_fixture.py's names) as UNMAPPED records (flag 4; RNAME, POS, MAPQ, CIGAR and the tags dropped; SEQ/QUAL as stored,
/// which is as sequenced: every fixture record is a forward primary, asserted), plus four reads under the 300-bp floor (Amendment 13c): `U_00`,
/// the first 200 bases of B_05, unmapped; `P_00`..`P_02`, the first 250 bases of B_00..B_02, mapped far from the copy (chrT:40001, MAPQ 0,
/// de 0.05), so in no net and poorly placed. Sorted and indexed in `dir`.
fn bam_with_unmapped_copy_b(dir: &Path) -> String {
    let sam =
        String::from_utf8(samtools(&["view", "-h", &format!("{FX}/reads.bam")]).stdout).unwrap();
    let (mut text, mut b_seq) = (String::new(), BTreeMap::new());
    for line in sam.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if line.starts_with('@') || !f[0].starts_with("B_") {
            text += line;
            text += "\n";
            continue;
        }
        assert_eq!(
            f[1], "0",
            "{}: SEQ is kept as stored, so every copy-B record must be a forward primary",
            f[0]
        );
        text += &format!("{}\t4\t*\t0\t0\t*\t*\t0\t0\t{}\t{}\n", f[0], f[9], f[10]);
        b_seq.insert(f[0].to_string(), f[9].to_string());
    }
    assert_eq!(b_seq.len(), 60, "the fixture holds 60 copy-B reads");
    assert!(
        b_seq.values().all(|s| s.len() >= 300),
        "every copy-B read is above the floor"
    );
    text += &format!(
        "U_00\t4\t*\t0\t0\t*\t*\t0\t0\t{}\t*\n",
        &b_seq["B_05"][..200]
    );
    for k in 0..3 {
        text += &format!(
            "P_{k:02}\t0\tchrT\t40001\t0\t250M\t*\t0\t0\t{}\t*\tde:f:0.0500\n",
            &b_seq[&format!("B_{k:02}")][..250]
        );
    }
    let (sam_path, bam) = (dir.join("variant.sam"), dir.join("variant.bam"));
    std::fs::write(&sam_path, text).unwrap();
    samtools(&[
        "sort",
        "-o",
        bam.to_str().unwrap(),
        sam_path.to_str().unwrap(),
    ]);
    samtools(&["index", bam.to_str().unwrap()]);
    bam.display().to_string()
}

#[test]
fn pass_b_attributes_the_unmapped_copy_b_reads_and_keeps_reads_under_the_floor_out() {
    // prereg Amendments 13 / 13b / 13c at the BAM level: the deleted copy's 60 reads are unmapped, so only pass B's attribution (map-ont
    // against the net reads and the copy) can bring them into MCL0's net; the four reads under 300 bp (one unmapped, three poorly placed)
    // are never written to the attribution set, the poorly placed ones counted as below the floor
    let dir = tempfile::tempdir().unwrap();
    let bam = bam_with_unmapped_copy_b(dir.path());
    let (o, out) = run_stage(dir.path(), &bam);
    let log = String::from_utf8_lossy(&o.stderr);
    let pass_b = log
        .lines()
        .find(|l| l.starts_with("[candidate_copies] pass B: unmapped"))
        .unwrap_or_else(|| panic!("no pass B line: {log}"));
    for want in [
        "unmapped >= 300 bp 60;",
        "poorly placed >= 300 bp 0 (",
        "3 below the floor",
        "aligned 60: unmapped 60, poorly placed 0;",
        "attributed 60 (read coverage >= 0.5, de <= 0.20): unmapped 60, poorly placed 0;",
        "joined this run's families 60",
    ] {
        assert!(pass_b.contains(want), "`{want}` not in: {pass_b}");
    }
    // the net is the 60 copy-A reads of pass A and the 60 attributed copy-B reads, nothing under the floor
    let families = std::fs::read_to_string(format!("{out}.families.tsv")).unwrap();
    assert_eq!(
        families
            .lines()
            .nth(1)
            .unwrap()
            .split('\t')
            .take(3)
            .collect::<Vec<_>>(),
        ["MCL0", "120", "120"],
        "{families}"
    );
    let union_len = flagged_union_len(&out);
    assert!(
        (850..=950).contains(&union_len),
        "union {union_len} bp, expected the 900-bp spliced copy"
    );
}

/// Every column but `role` (the 4th: truth labels stay in the Python harness), line by line.
fn without_role(text: &str) -> Vec<String> {
    text.lines()
        .map(|l| {
            let mut f: Vec<&str> = l.split('\t').collect();
            f.remove(3);
            f.join("\t")
        })
        .collect()
}

#[test]
fn net_reads_matches_nets_step() {
    // `net_reads_variant.tsv` is what `accept_missing_candidates.py nets` wrote for this stage run on `bam_with_unmapped_copy_b` (60 pass-A
    // reads, 60 unmapped copy-B reads attributed in pass B; all 120 under the cap, the 60 B reads in reads.tsv)
    let dir = tempfile::tempdir().unwrap();
    let bam = bam_with_unmapped_copy_b(dir.path());
    let nr = dir.path().join("t.net_reads.tsv");
    run_stage_with(dir.path(), &bam, &["--net-reads", nr.to_str().unwrap()]);
    let got = std::fs::read_to_string(&nr).unwrap();
    assert!(got.lines().skip(1).all(|l| l.split('\t').nth(3) == Some("NA")), "{got}");
    let want = std::fs::read_to_string(format!("{FX}/net_reads_variant.tsv")).unwrap();
    assert_eq!(without_role(&got), without_role(&want));
}

#[test]
fn all_clusters_writes_every_consensus_before_the_fates() {
    // register 1515: the in-reference consensus of copy A never reaches clusters.fa (dropped as InReference); --all-clusters keeps it
    let dir = tempfile::tempdir().unwrap();
    let bam = bam_with_unmapped_copy_b(dir.path());
    let all = dir.path().join("t.all.fa");
    let (o, out) = run_stage_with(dir.path(), &bam, &["--all-clusters", all.to_str().unwrap()]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let got = std::fs::read_to_string(&all).unwrap();
    let heads: Vec<&str> = got.lines().filter(|l| l.starts_with('>')).collect();
    let listed = std::fs::read_to_string(format!("{out}.clusters.fa")).unwrap().matches('>').count();
    assert!(heads.len() > listed, "all {} vs listed {}:\n{got}", heads.len(), listed);
    assert!(heads.iter().all(|h| h.contains(":c") && h.contains(" n_reads=")), "{heads:?}");
}

/// The fixture BAM plus one read `S_00` (A_30's sequence) whose PRIMARY lies far from the copy (chrT:40001, MAPQ 0) and whose SECONDARY
/// record lies on the copy with `ms:i:500`. Sorted and indexed in `dir`. Returns the BAM path and a molecules table (as_table's
/// schema: name, best_as, second_as, n, primary_chrom, primary_as, best_ms, second_ms, primary_ms, ...) giving S_00 a primary ms of 1000.
fn bam_with_secondary_on_copy(dir: &Path) -> (String, String) {
    let sam = String::from_utf8(samtools(&["view", "-h", &format!("{FX}/reads.bam")]).stdout).unwrap();
    let a30 = sam.lines().find(|l| l.starts_with("A_30\t")).unwrap();
    let f: Vec<&str> = a30.split('\t').collect();
    let tags = f[11..].join("\t");
    let primary = format!("S_00\t0\tchrT\t40001\t0\t{}M\t*\t0\t0\t{}\t{}\t{tags}", f[9].len(), f[9], f[10]);
    let secondary = format!("S_00\t256\tchrT\t10002\t0\t{}\t*\t0\t0\t{}\t{}\tms:i:500", f[5], f[9], f[10]);
    let text = format!("{sam}{primary}\n{secondary}\n");
    let sam_p = dir.join("s.sam");
    std::fs::write(&sam_p, text).unwrap();
    let bam = dir.join("s.bam");
    samtools(&["sort", "-o", bam.to_str().unwrap(), sam_p.to_str().unwrap()]);
    samtools(&["index", bam.to_str().unwrap()]);
    let mol = dir.join("s.molecules.tsv");
    std::fs::write(&mol, "#as_table\tbam=s.bam\nS_00\t1000\t500\t2\tchrT\t1000\t1000\t500\t1000\n").unwrap();
    (bam.display().to_string(), mol.display().to_string())
}

/// `--min-ms-ratio R` with `--molecules` (r1513): a secondary record names its read for a family's net only when its ms is at least R times
/// the read's primary ms. Without the flags S_00's secondary joins the net (1 secondary record, its sequence found in pass B); at R = 0.9
/// the 500 / 1000 record is dropped and S_00 is in no net.
#[test]
fn min_ms_ratio_drops_weak_secondaries_from_the_nets() {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("cand_msratio_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (bam, mol) = bam_with_secondary_on_copy(&dir);
    let (o, _) = run_stage(&dir, &bam);
    let err = String::from_utf8_lossy(&o.stderr).to_string();
    assert!(err.contains("and 1 secondary records on the copies; pass B 1 of 1"), "{err}");
    let (o, _) = run_stage_with(&dir, &bam, &["--molecules", &mol, "--min-ms-ratio", "0.9"]);
    let err = String::from_utf8_lossy(&o.stderr).to_string();
    assert!(err.contains("and 0 secondary records on the copies; pass B 0 of 0"), "{err}");
    assert!(err.contains("1 secondary records below --min-ms-ratio 0.9"), "{err}");
}
