use std::process::Command;

/// Byte-for-byte golden test: the default `--cross-chrom` catalog must reproduce the committed baseline in
/// `tests/fixtures/same_chrom_supplement/out_default.*`.
///
/// The run writes into a scratch dir under `target/` (`CARGO_TARGET_TMPDIR`, gitignored). It must NEVER
/// write to the golden path. The previous version of this test did exactly that -- it pointed `--out` at the
/// tracked golden files, so every run OVERWROTE the baseline it was meant to compare against and then
/// asserted only `lines().count() > 1` on what it had just written. It could not fail by construction, and
/// it silently masked a real regression: the same-chrom family `GWFAM1` (c1:250-460 + c1:380-550) stopped
/// being emitted once `--refine` became the default in 121b7ea, because `distinct_locus_reps` collapsed the
/// two overlapping copies -- `distinguishing_uniq` was never populated on the `--cross-chrom` path, so the
/// chi(H) read-evidence guard was inert. The committed golden still contained GWFAM1 and would have caught
/// it on the first real comparison.
/// ⚠ GOLDEN REGENERATED 2026-08-14, deliberately and once, for the λ certificate columns
/// (`n_edges`/`density`/`lambda`/`cut_certified`). What was verified before blessing the new baseline:
/// `copies.tsv` and `copies.fa` stayed BYTE-IDENTICAL; `families.tsv` differed ONLY by the four appended
/// fields; both families (GWFAM0 cross-chrom, GWFAM1 same-chrom) survived; and every new field is `NA`,
/// which is correct on this path — `--cross-chrom` is the CONFLICT catalog, it builds no `E_r` graph, so
/// it has no λ to certify. `NA` and not `0`: a missing certificate must not read as a disconnected family.
/// ⚠ FIXTURE REBUILT 2026-12-19 (poasta removed): the old genome was one 40-bp block repeated, so every
/// "copy" was the same sequence; poasta under-aligned c1:250-460 v c1:380-550 (core 0.05), the exact DP
/// scored 1.0 and rightly merged them. The genome is now seeded random with c1:C a ~92 % copy of c1:B
/// (seed 20261219). families.tsv is byte-identical to the old golden; copies.tsv / copies.fa change only in
/// sequence and identity; poasta and the exact DP give identical products on it.
///
/// THE FIXTURE (genome.fa, reads.sam = reads.bam; its generator is in the history before 2026-12-24): c1 (600 bp) and c2
/// (320 bp), GT / AG at every intron, c2:0-260 = c1:0-260. Loci, 0-based, all `+`: c1:A 0-59,211-260; c2:X the same on c2;
/// c1:B 250-299,371-460; c1:C 380-419,451-550. Per locus three primary reads; three reads with their primary on c1:A and a
/// secondary on c2:X (the cross-chromosome family), three with their primary on c1:B and a secondary on c1:C.
#[test]
fn default_cross_chrom_output_is_unchanged() {
    let bin = env!("CARGO_BIN_EXE_rustle");
    let golden = "tests/fixtures/same_chrom_supplement/out_default";
    let scratch = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("gwcat_default_{}", std::process::id())); // per process: two test runs sharing one build folder deleted each other's files (audit 2026-12-05)
    let out = scratch
        .to_str()
        .expect("scratch path is valid UTF-8")
        .to_string();

    let status = Command::new(bin).arg("gw-family-catalog")
        .arg("--bam")
        .arg("tests/fixtures/same_chrom_supplement/reads.bam")
        .arg("--fasta")
        .arg("tests/fixtures/same_chrom_supplement/genome.fa")
        .arg("--out")
        .arg(&out)
        .arg("--cross-chrom")
        .status()
        .expect("gw_family_catalog failed to run");
    assert!(status.success());

    // No sidecar without the (removed) supplement flag.
    assert!(
        std::fs::metadata(format!("{}.same_chrom_supplement.tsv", out)).is_err(),
        "sidecar must not be created when flag is absent"
    );

    for ext in ["families.tsv", "copies.tsv", "copies.fa"] {
        let want = std::fs::read_to_string(format!("{}.{}", golden, ext))
            .unwrap_or_else(|e| panic!("read committed golden {golden}.{ext}: {e}"));
        let got = std::fs::read_to_string(format!("{}.{}", out, ext))
            .unwrap_or_else(|e| panic!("read produced {out}.{ext}: {e}"));
        assert_eq!(
            got, want,
            "{ext} differs from the committed golden.\n--- committed ---\n{want}\n--- produced ---\n{got}"
        );
    }

    // The golden must contain BOTH families -- the cross-chrom one and the same-chrom one. Asserted
    // explicitly so that a future regeneration of the baseline cannot quietly bless a catalog that lost
    // the same-chrom family (which is precisely how the regression above went unnoticed).
    let families = std::fs::read_to_string(format!("{}.families.tsv", golden)).unwrap();
    let same_chrom = families
        .lines()
        .skip(1)
        .filter(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            f.len() >= 3 && f[2] == "1" && f[1].parse::<usize>().map(|n| n >= 2).unwrap_or(false)
        })
        .count();
    assert_eq!(
        same_chrom, 1,
        "golden must retain the same-chrom family\n{families}"
    );
}

/// ⭐ 2026-08-20: THE families CATALOG HAS EXACTLY ONE PATH.
///
/// `--refine` used to be an opt-in on the homology catalog so the pre-2026-08-09 object stayed
/// reproducible. That option is what allowed the shipped 494-family catalog to be built as
/// `refine(γ-QC(E_r))` while the default emitted `γ-QC(E_r)`, and for nobody to notice for six weeks —
/// see `docs/families_catalog_provenance.md`. A flag that changes what the catalog *is* is a provenance
/// hazard, so it is now REJECTED rather than honoured or (worse) silently ignored.
///
/// The unit test on `refine_enabled` cannot reach this: the rejection lives in `main`.
#[test]
fn refine_is_rejected_on_the_families_catalog() {
    let bin = env!("CARGO_BIN_EXE_rustle");
    let scratch = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("gwcat_one_path_{}", std::process::id())); // per process: two test runs sharing one build folder deleted each other's files (audit 2026-12-05)
    let out = scratch
        .to_str()
        .expect("scratch path is valid UTF-8")
        .to_string();

    for flag in ["--refine", "--refine-introns"] {
        let res = Command::new(bin).arg("gw-family-catalog")
            .arg("--bam")
            .arg("tests/fixtures/same_chrom_supplement/reads.bam")
            .arg("--fasta")
            .arg("tests/fixtures/same_chrom_supplement/genome.fa")
            .arg("--out")
            .arg(&out)
            .arg(flag)
            .output()
            .expect("gw_family_catalog failed to run");
        assert!(
            !res.status.success(),
            "{flag} must be REJECTED on the families homology catalog, not accepted"
        );
        let err = String::from_utf8_lossy(&res.stderr);
        assert!(
            err.contains("ONE path"),
            "the error must say WHY there is one path, so the reader is not left guessing; got: {err}"
        );
    }

    // …and it remains usable on the legacy conflict catalog it was written for.
    let ok = Command::new(bin).arg("gw-family-catalog")
        .arg("--bam")
        .arg("tests/fixtures/same_chrom_supplement/reads.bam")
        .arg("--fasta")
        .arg("tests/fixtures/same_chrom_supplement/genome.fa")
        .arg("--out")
        .arg(&out)
        .arg("--cross-chrom")
        .arg("--refine")
        .status()
        .expect("gw_family_catalog failed to run");
    assert!(
        ok.success(),
        "refine must still work on --cross-chrom, its documented home"
    );
}
