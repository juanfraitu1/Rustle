//! `as_table` — the genome-wide best-alignment-score pre-pass behind seeding loci with GOOD secondaries.
//!
//! One streaming scan of a whole BAM (every mapped, non-supplementary record, primary and secondary
//! alike) → one row per molecule:
//!
//! ```text
//! name<TAB>best_as<TAB>second_as<TAB>n_records<TAB>primary_chrom<TAB>primary_as<TAB>\
//!   best_ms<TAB>second_ms<TAB>primary_ms<TAB>primary_mapq<TAB>primary_spliced<TAB>\
//!   rival_as<TAB>rival_ms<TAB>rival_spliced<TAB>rival_chrom<TAB>primary_pos<TAB>rival_pos
//! ```
//!
//! Columns 7-15 (2026-11-03) size the copies contested populations: `ms:i` is minimap2's max-scoring-segment score,
//! the one it ranks primaries and secondaries on, so a near tie must be read on AS AND on ms; `*_spliced` is 1
//! when the CIGAR has an N (intron) op; the rival is the best-AS non-primary record (`NA` columns when the
//! molecule has a single placement); `primary_pos` / `rival_pos` are the records' 1-based leftmost positions (`NA` when
//! absent), so a read can be joined to the family whose copy window holds it. Consumers of the first six columns are
//! unchanged.
//!
//! which is exactly what `RUSTLE_GTF_SECONDARY_AS_TABLE` consumes (`global_best_as` in
//! `denovo_assemble.rs` reads the first two columns). A secondary record is then admitted into the
//! locus-seeding read pool when `AS >= ratio × best_as` with the ratio measured GENOME-WIDE, not
//! within the region — the distinction that made the per-region ratio inert (register row 850) and
//! made the genome-wide one better on the held-out substrate (row 1060: gorilla F 0.030 → 0.089 at
//! precision 1.000; row 1100: ratio 0.98 is the narrowest pool that gives the whole gain).
//!
//! Replaces the `samtools view | awk | sort | awk` pipeline (`as_scan.sh`, 113 min on a 96 GB human
//! BAM) with one pass; rows are written in name order so two tables diff cleanly. Missing `AS` counts
//! as 0, as the shell pipeline did. Memory is one entry per molecule (~206 B each, measured 2026-11-07: a 21 M-molecule human BAM ≈ 4-5.5 GB peak).
//!
//! It also writes `<out>.asbin`, the binary sidecar `copy_assign` loads instead of the text when it still
//! describes the TSV (size, mtime, inode, header, sampled content; `load_as_table`): a human table loads in
//! about 0.3 s instead of 6-10 s. The TSV stays the source of truth. `RUSTLE_AS_TABLE_SIDECAR=0` skips it.
//!
//! `--ties PATH` (opt-in) writes the near-tie report of each molecule with a second placement or not:
//! `name n_records d_as d_ms primary_idy rival_idy d_idy idy_src class`. `d_as`/`d_ms` = best - second (NA for a single
//! placement); identity = matches / (= X I D columns, introns and clips left out) from `=`/`X` (minimap2 `--eqx`, src `eqx`),
//! else from `NM:i` (src `nm`), else NA; class `exact` (d_as = d_ms = 0), `near` (d_as or d_ms <= 10, the copies tie band
//! of AGENTS.md section 6), `clear`, `single`; `d_as` / `d_ms` / class NA when a record of the molecule lacks `AS:i` or `ms:i`. With a capped `-N`, `n_records` - 1 = the cap means the rival set was cut.
use noodles_sam::alignment::Record as _;
use anyhow::Result;
use clap::Parser;
use std::io::Write;

#[derive(Parser, Debug)]
#[command(
    about = "Genome-wide best AS per molecule (one BAM scan) for RUSTLE_GTF_SECONDARY_AS_TABLE."
)]
struct Args {
    /// Input BAM (any order; the whole file is read once).
    #[arg(long)]
    bam: String,
    /// Output TSV (name, best_as, second_as, n_records, primary_chrom, primary_as, best_ms, second_ms, primary_ms,
    /// primary_mapq, primary_spliced, rival_as, rival_ms, rival_spliced, rival_chrom, primary_pos, rival_pos), sorted by name.
    #[arg(long)]
    out: String,
    /// BGZF decompression threads.
    #[arg(long, default_value_t = 4)]
    threads: usize,
    /// Also write every primary and secondary record (file order) as `name secondary chrom pos end as ms spliced`
    /// (register 1511: the secondary-usefulness census and the multimapper family graph read this).
    #[arg(long)]
    records: Option<String>,
    /// Opt-in near-tie report per molecule (columns in the module doc).
    #[arg(long)]
    ties: Option<String>,
}

/// The tie band of `--ties`: the copies rule (rival within 10 AS) and the ms window of `eq-classes`.
const TIE_BAND: i32 = 10;

#[derive(Clone, Copy)]
struct Mol {
    best: i32,
    second: i32,
    n: u32,
    /// Reference-sequence index of the PRIMARY record (`u32::MAX` until one is seen).
    primary_ref: u32,
    primary_as: i32,
    best_ms: i32,
    second_ms: i32,
    primary_ms: i32,
    primary_mapq: u8,
    primary_spliced: bool,
    /// Best-AS non-primary record (`rival_ref == u32::MAX` until one is seen).
    rival_ref: u32,
    rival_as: i32,
    rival_ms: i32,
    rival_spliced: bool,
    primary_pos: u64,
    rival_pos: u64,
    /// identity of the primary and of the rival (-1 = unknown); `eqx` true when every source was `=`/`X`
    primary_idy: f32,
    rival_idy: f32,
    eqx: bool,
    /// every record carried both `AS:i` and `ms:i` (else the `--ties` distances would compare defaults of 0)
    tags: bool,
}

/// Alignment identity: matches / (= X I D) columns, from `=`/`X` ops or else `NM:i`; `(None, _)` when neither applies.
fn identity(record: &noodles_bam::Record) -> (Option<f32>, bool) {
    use noodles_sam::alignment::record::cigar::op::Kind;
    let (mut m, mut eq, mut x, mut indel) = (0u64, 0u64, 0u64, 0u64);
    for op in record.cigar().iter().flatten() {
        let n = op.len() as u64;
        match op.kind() {
            Kind::Match => m += n,
            Kind::SequenceMatch => eq += n,
            Kind::SequenceMismatch => x += n,
            Kind::Insertion | Kind::Deletion => indel += n,
            _ => {}
        }
    }
    if m == 0 && eq + x > 0 {
        return (Some(eq as f32 / (eq + x + indel) as f32), true);
    }
    // NM = mismatches + inserted + deleted bases, so matches = M + I + D - NM over M + I + D columns
    match rustle::bam::record_nm(record) {
        Some(nm) if m + eq + x + indel > 0 => {
            let cols = (m + eq + x + indel) as f32;
            (Some(((cols - nm as f32) / cols).max(0.0)), false)
        }
        _ => (None, false),
    }
}

fn spliced(record: &noodles_bam::Record) -> bool {
    use noodles_sam::alignment::record::cigar::op::Kind;
    record
        .cigar()
        .iter()
        .any(|op| matches!(op, Ok(op) if op.kind() == Kind::Skip))
}

pub fn main(argv: Vec<String>) -> Result<()> {
    let args = Args::parse_from(argv);
    let t0 = std::time::Instant::now();
    let mut reader = rustle::bam::open_bam(&args.bam, args.threads.max(1))?;
    let header = reader.read_header()?;
    let contigs: Vec<String> = header
        .reference_sequences()
        .keys()
        .map(|k| k.to_string())
        .collect();
    let mut mols: std::collections::HashMap<String, Mol> = std::collections::HashMap::new();
    let mut n_records = 0u64;
    let mut rec_out = match &args.records {
        Some(p) => {
            let mut w = std::io::BufWriter::with_capacity(1 << 20, std::fs::File::create(p)?);
            writeln!(w, "name\tsecondary\tchrom\tpos\tend\tas\tms\tspliced")?;
            Some(w)
        }
        None => None,
    };
    for result in reader.records() {
        let record = result?;
        let flags = record.flags();
        // `samtools view -F 2052`: drop unmapped and supplementary, keep primary + secondary
        if flags.is_unmapped() || flags.is_supplementary() {
            continue;
        }
        n_records += 1;
        let (as_o, ms_o) = (rustle::bam::record_as(&record), rustle::bam::record_ms(&record));
        let (as_, ms) = (as_o.unwrap_or(0), ms_o.unwrap_or(0));
        let is_spliced = spliced(&record);
        let pos = record.alignment_start().and_then(|p| p.ok()).map_or(0, |p| p.get() as u64);
        let ref_id = record
            .reference_sequence_id()
            .and_then(|r| r.ok())
            .map(|id| id as u32)
            .unwrap_or(u32::MAX);
        let name = match record.name() {
            Some(n) => n.to_string(),
            None => continue,
        };
        if let Some(w) = rec_out.as_mut() {
            let end = record
                .alignment_end()
                .and_then(|p| p.ok())
                .map_or(0, |p| p.get() as u64);
            writeln!(
                w,
                "{name}\t{}\t{}\t{pos}\t{end}\t{as_}\t{ms}\t{}",
                u8::from(flags.is_secondary()),
                contigs.get(ref_id as usize).map_or("NA", String::as_str),
                u8::from(is_spliced)
            )?;
        }
        let m = mols.entry(name).or_insert(Mol {
            best: -1,
            second: -1,
            n: 0,
            primary_ref: u32::MAX,
            primary_as: 0,
            best_ms: -1,
            second_ms: -1,
            primary_ms: 0,
            primary_mapq: 0,
            primary_spliced: false,
            rival_ref: u32::MAX,
            rival_as: -1,
            rival_ms: -1,
            rival_spliced: false,
            primary_pos: 0,
            rival_pos: 0,
            primary_idy: -1.0,
            rival_idy: -1.0,
            eqx: true,
            tags: true,
        });
        m.tags &= as_o.is_some() && ms_o.is_some();
        let idy = if args.ties.is_some() { identity(&record) } else { (None, false) };
        m.n += 1;
        if as_ > m.best {
            m.second = m.best;
            m.best = as_;
        } else if as_ > m.second {
            m.second = as_;
        }
        if ms > m.best_ms {
            m.second_ms = m.best_ms;
            m.best_ms = ms;
        } else if ms > m.second_ms {
            m.second_ms = ms;
        }
        if !flags.is_secondary() {
            m.primary_ref = ref_id;
            m.primary_as = as_;
            m.primary_ms = ms;
            m.primary_mapq = record.mapping_quality().map_or(255, |q| q.get());
            m.primary_spliced = is_spliced;
            m.primary_pos = pos;
            m.primary_idy = idy.0.unwrap_or(-1.0);
            m.eqx &= idy.1;
        } else if as_ > m.rival_as {
            m.rival_idy = idy.0.unwrap_or(-1.0);
            m.rival_ref = ref_id;
            m.rival_as = as_;
            m.rival_ms = ms;
            m.rival_spliced = is_spliced;
            m.rival_pos = pos;
            if idy.0.is_some() {
                m.eqx &= idy.1;
            }
        }
        if n_records % 5_000_000 == 0 {
            eprintln!(
                "[as-table] {n_records} records, {} molecules, {:.0} s",
                mols.len(),
                t0.elapsed().as_secs_f64()
            );
        }
    }
    if let Some(mut w) = rec_out.take() {
        w.flush()?;
    }
    let mut names: Vec<&String> = mols.keys().collect();
    names.sort_unstable();
    // tmp + rename: a killed run must not leave a table with a valid provenance line and half the molecules
    let tmp = format!("{}.tmp", args.out);
    let mut out = std::io::BufWriter::with_capacity(1 << 20, std::fs::File::create(&tmp)?);
    // provenance header (skipped by `global_best_as`): the driver reuses a table only when `bam=` is its BAM and
    // `bam_bytes=` its size (a BAM replaced at the same path by an older file kept its mtime: `cp -p`, `rsync -a`)
    let bam_abs = std::fs::canonicalize(&args.bam)
        .map(|p| p.display().to_string())
        .unwrap_or_else(|_| args.bam.clone());
    let bam_bytes = std::fs::metadata(&args.bam)?.len();
    writeln!(
        out,
        "#as_table\tbam={bam_abs}\tbam_bytes={bam_bytes}\trecords={n_records}\tmolecules={}",
        mols.len()
    )?;
    for &name in &names {
        let m = &mols[name];
        let (pchrom, pas) = if m.primary_ref == u32::MAX {
            ("NA".to_string(), "NA".to_string())
        } else {
            (
                contigs
                    .get(m.primary_ref as usize)
                    .cloned()
                    .unwrap_or_else(|| "NA".to_string()),
                m.primary_as.to_string(),
            )
        };
        let (rival, rpos) = if m.rival_ref == u32::MAX {
            ("NA\tNA\tNA\tNA".to_string(), "NA".to_string())
        } else {
            (
                format!(
                    "{}\t{}\t{}\t{}",
                    m.rival_as,
                    m.rival_ms,
                    u8::from(m.rival_spliced),
                    contigs.get(m.rival_ref as usize).map_or("NA", String::as_str)
                ),
                m.rival_pos.to_string(),
            )
        };
        let ppos = if m.primary_ref == u32::MAX { "NA".to_string() } else { m.primary_pos.to_string() };
        writeln!(
            out,
            "{name}\t{}\t{}\t{}\t{pchrom}\t{pas}\t{}\t{}\t{}\t{}\t{}\t{rival}\t{ppos}\t{rpos}",
            m.best,
            m.second,
            m.n,
            m.best_ms,
            m.second_ms,
            m.primary_ms,
            m.primary_mapq,
            u8::from(m.primary_spliced)
        )?;
    }
    out.flush()?;
    drop(out);
    std::fs::rename(&tmp, &args.out)?;
    if let Some(p) = &args.ties {
        write_ties(p, &names, &mols)?;
    }
    eprintln!(
        "[as-table] {n_records} records -> {} molecules -> {} in {:.0} s",
        mols.len(),
        args.out,
        t0.elapsed().as_secs_f64()
    );
    // the binary sidecar `copy_assign` reads instead of the text (`denovo_assemble::load_as_table`), built from the
    // file just written by the loader's own parse, so it holds exactly what the TSV path would load
    if std::env::var("RUSTLE_AS_TABLE_SIDECAR").map_or(true, |v| v != "0") {
        let t1 = std::time::Instant::now();
        // from the rows in memory, in file order (speed audit 2026-12-07); the text is read back only if that did not write
        let direct = rustle::denovo_assemble::write_as_sidecar_from_rows(&args.out, names.iter().map(|n| (n.as_str(), mols[*n].best)));
        drop(names);
        drop(mols);
        if let Some(n) = direct {
            eprintln!(
                "[as-table] sidecar {}: {n} molecules (from memory) in {:.1} s",
                rustle::denovo_assemble::as_sidecar_path(&args.out),
                t1.elapsed().as_secs_f64()
            );
        } else {
            match rustle::denovo_assemble::load_as_table(&args.out, true) {
            Some((t, src)) => eprintln!(
                "[as-table] sidecar {}: {} molecules ({src}) in {:.1} s",
                rustle::denovo_assemble::as_sidecar_path(&args.out),
                t.len(),
                t1.elapsed().as_secs_f64()
            ),
            None => eprintln!(
                "[as-table] WARNING: could not re-read {} to build its sidecar",
                args.out
            ),
        }
        }
    }
    Ok(())
}

fn write_ties(path: &str, names: &[&String], mols: &std::collections::HashMap<String, Mol>) -> Result<()> {
    let f = |v: f32| if v < 0.0 { "NA".to_string() } else { format!("{v:.4}") };
    let tmp = format!("{path}.tmp");
    let mut w = std::io::BufWriter::with_capacity(1 << 20, std::fs::File::create(&tmp)?);
    writeln!(w, "name\tn_records\td_as\td_ms\tprimary_idy\trival_idy\td_idy\tidy_src\tclass")?;
    for &name in names {
        let m = &mols[name];
        let (d_as, d_ms, class) = if m.n < 2 {
            ("NA".to_string(), "NA".to_string(), "single")
        } else if !m.tags {
            ("NA".to_string(), "NA".to_string(), "NA")
        } else {
            let (a, s) = (m.best - m.second, m.best_ms - m.second_ms);
            let c = if a == 0 && s == 0 { "exact" } else if a <= TIE_BAND || s <= TIE_BAND { "near" } else { "clear" };
            (a.to_string(), s.to_string(), c)
        };
        let d_idy = if m.primary_idy < 0.0 || m.rival_idy < 0.0 { "NA".to_string() } else { format!("{:.4}", m.primary_idy - m.rival_idy) };
        let src = if m.primary_idy < 0.0 { "NA" } else if m.eqx { "eqx" } else { "nm" };
        writeln!(w, "{name}\t{}\t{d_as}\t{d_ms}\t{}\t{}\t{d_idy}\t{src}\t{class}", m.n, f(m.primary_idy), f(m.rival_idy))?;
    }
    w.flush()?;
    drop(w);
    std::fs::rename(&tmp, path)?;
    Ok(())
}
