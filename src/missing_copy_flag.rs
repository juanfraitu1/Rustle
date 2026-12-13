//! `missing_copy_flag` — flag expressed copies the reference does not contain, from RNA alone
//! (objective missing; §6ze, `docs/archive/2026-09/PREREG_missing_rna_only_2026-09-23.md`).
//!
//! For every locus: the per-read `de` divergence mixture (S2 statistic), PSV consistency of the divergent
//! sub-pile, a spliced patched consensus, a whole-genome home search, the hypermutation / contamination /
//! editing screens, the pre-registered verdict, what DNA would have to show, and — when `--confirm` genomes
//! are given — whether the consensus has a near-perfect home there (the DNA confirmation, here the parental
//! haplotypes of the assembly's own animal).
//!
//! usage: missing_copy_flag --bam B --fasta PRIMARY.fa --loci LOCI.{gtf,gff,bed} --index PRIMARY.mmi --out PREFIX
//!        [--gff ANNOTATION.gff] [--confirm NAME=GENOME.mmi ...] [--m-min 0.10] [--delta-min 0.01]
//!        [--min-reads 10] [--min-sub 3] [--max-reads 2000] [--pi 0.002] [--threads 2] [--contigs c1,c2]
//!        [--foreign NAME=GENOME.mmi ...] [--scan-only] [--from-scan PREFIX1,PREFIX2,...]
//!        [--candidates P.cand.candidates.tsv] [--assignments P.assignments.tsv] [--index-gb N]
//!
//! Outputs `<PREFIX>.missing_copy.tsv` (one row per locus with >= --min-reads reads) and `<PREFIX>.consensus.fa`.
//! With `--candidates` (the `candidate_copies` stage's table, spec 2026-10-02 §7) the table gains a last column
//! `missing_candidate`: the flagged candidate copies whose nearest reference locus (`nearest_locus`, the consensus's best
//! genome hit) lies on the row's chromosome and overlaps its span, comma-separated, else `-` — the two missing sources
//! corroborating each other. Without it the table is unchanged.
//! With `--assignments` (a `copy_assign` `<prefix>.assignments.tsv`) AS-tied multimappers are not trusted to
//! their primary overlap. Instead, reads with status `assigned` or `tied` and `in_copy == 1` are attributed only
//! to a locus whose label encodes the same `(family_id, copy_index)`. Loci that do not encode a clean copy key
//! fall back to primary-overlap attribution, so without `--assignments` output is byte-identical.
//!
//! Heavy work (one minimap2 run per genome index) happens once at the end, never per locus. A genome-wide run
//! on a 5-core laptop is split: `--scan-only` (BAM scan + mixture + consistency + consensus for a contig batch,
//! writes `<PREFIX>.scan.tsv` + `<PREFIX>.consensus.fa`), then one `--from-scan A,B,C` call that aligns every
//! batch's consensus sequences once per genome and writes the final table.

use anyhow::{Context, Result};
use noodles_sam::alignment::record_buf::RecordBuf;
use rustle::denovo_assemble::aligned_read_from_record;
use rustle::missing_copy::*;
use std::collections::HashMap;
use std::io::Write;

struct Args {
    bam: String,
    fasta: String,
    loci: String,
    index: String,
    out: String,
    gff: Option<String>,
    confirm: Vec<(String, String)>,
    foreign: Vec<(String, String)>,
    m_min: f64,
    delta_min: f64,
    min_reads: usize,
    min_sub: usize,
    max_reads: usize,
    pi: f64,
    threads: usize,
    contigs: Option<Vec<String>>,
    scan_only: bool,
    from_scan: Option<Vec<String>>,
    candidates: Option<String>,
    assignments: Option<String>,
    index_gb: Option<u32>,
}

const VALUE_FLAGS: [&str; 18] = [
    "--bam", "--fasta", "--loci", "--index", "--out", "--gff", "--m-min", "--delta-min", "--min-reads", "--min-sub",
    "--max-reads", "--pi", "--threads", "--contigs", "--from-scan", "--candidates", "--assignments", "--index-gb",
];

fn parse_args() -> Result<Args> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let get = |k: &str| -> Option<String> {
        a.iter()
            .position(|x| x == k)
            .and_then(|i| a.get(i + 1).cloned())
    };
    let need = |k: &str| -> Result<String> { get(k).with_context(|| format!("missing {k}")) };
    let mut confirm = Vec::new();
    let mut foreign = Vec::new();
    let mut i = 0;
    while i < a.len() {
        if a[i] == "--confirm" || a[i] == "--foreign" {
            let v = a.get(i + 1).context("--confirm/--foreign NAME=INDEX")?;
            let (n, p) = v
                .split_once('=')
                .context("--confirm/--foreign NAME=INDEX")?;
            if a[i] == "--confirm" {
                confirm.push((n.to_string(), p.to_string()))
            } else {
                foreign.push((n.to_string(), p.to_string()))
            }
            i += 1;
        } else if VALUE_FLAGS.contains(&a[i].as_str()) {
            i += 1;
        } else if a[i] != "--scan-only" {
            anyhow::bail!("unknown argument {}", a[i]); // a misspelled flag used to run with the default
        }
        i += 1;
    }
    Ok(Args {
        bam: need("--bam")?,
        fasta: need("--fasta")?,
        loci: need("--loci")?,
        index: need("--index")?,
        out: need("--out")?,
        gff: get("--gff"),
        confirm,
        foreign,
        m_min: get("--m-min")
            .map(|v| v.parse())
            .transpose()?
            .unwrap_or(0.10),
        delta_min: get("--delta-min")
            .map(|v| v.parse())
            .transpose()?
            .unwrap_or(0.01),
        min_reads: get("--min-reads")
            .map(|v| v.parse())
            .transpose()?
            .unwrap_or(10),
        min_sub: get("--min-sub")
            .map(|v| v.parse())
            .transpose()?
            .unwrap_or(3),
        max_reads: get("--max-reads")
            .map(|v| v.parse())
            .transpose()?
            .unwrap_or(2000),
        pi: get("--pi").map(|v| v.parse()).transpose()?.unwrap_or(0.002),
        threads: get("--threads")
            .map(|v| v.parse())
            .transpose()?
            .unwrap_or(2),
        contigs: get("--contigs").map(|v| v.split(',').map(|s| s.to_string()).collect()),
        scan_only: a.iter().any(|x| x == "--scan-only"),
        from_scan: get("--from-scan").map(|v| v.split(',').map(|s| s.to_string()).collect()),
        candidates: get("--candidates"),
        assignments: get("--assignments"),
        index_gb: get("--index-gb").map(|v| v.parse()).transpose()?,
    })
}

/// A flagged `candidate_copies` candidate copy and its nearest reference locus (0-based half-open, as `nearest_locus`).
#[derive(Clone, Debug, PartialEq)]
struct FlaggedCandidate {
    id: String,
    chrom: String,
    start: u64,
    end: u64,
}

/// The flagged rows of a `candidate_copies` `<prefix>.candidates.tsv` (columns by name) that carry a nearest locus
/// (`chrom:start-end`; `none` = no genome hit, nothing to corroborate), in table order.
fn parse_flagged_candidates(text: &str) -> Result<Vec<FlaggedCandidate>> {
    let mut lines = text.lines();
    let header = lines
        .next()
        .context("--candidates: empty file (expected a candidate_copies candidates.tsv)")?;
    let cols: Vec<&str> = header.split('\t').collect();
    let idx = |name: &str| {
        cols.iter()
            .position(|c| *c == name)
            .with_context(|| format!("--candidates: no `{name}` column (header {header:?})"))
    };
    let (i_id, i_flag, i_near) = (idx("candidate")?, idx("flagged")?, idx("nearest_locus")?);
    let mut out = Vec::new();
    for (ln, line) in lines.enumerate().filter(|(_, l)| !l.trim().is_empty()) {
        let f: Vec<&str> = line.split('\t').collect();
        let at = |i: usize| {
            f.get(i)
                .copied()
                .with_context(|| format!("--candidates line {}: too few fields", ln + 2))
        };
        if at(i_flag)? != "1" || at(i_near)? == "none" {
            continue;
        }
        let near = at(i_near)?;
        let parsed = near.rsplit_once(':').and_then(|(c, span)| {
            let (a, b) = span.split_once('-')?;
            Some((
                c.to_string(),
                a.parse::<u64>().ok()?,
                b.parse::<u64>().ok()?,
            ))
        });
        let Some((chrom, start, end)) = parsed else {
            anyhow::bail!(
                "--candidates line {}: nearest_locus {near:?} is not chrom:start-end",
                ln + 2
            );
        };
        out.push(FlaggedCandidate {
            id: at(i_id)?.to_string(),
            chrom,
            start,
            end,
        });
    }
    Ok(out)
}

/// The `missing_candidate` cell of a verdict row: the flagged candidates whose nearest locus lies on the row's chromosome and
/// overlaps its (0-based half-open) span, comma-separated in table order, else `-`.
fn missing_candidate_column(cands: &[FlaggedCandidate], r: &Row) -> String {
    let on: Vec<&str> = cands
        .iter()
        .filter(|c| c.chrom == r.chrom && c.start < r.end && r.start < c.end)
        .map(|c| c.id.as_str())
        .collect();
    if on.is_empty() {
        "-".to_string()
    } else {
        on.join(",")
    }
}

/// A PSV-resolved copy assignment for one molecule, as read from a `copy_assign` `<out>.assignments.tsv`.
#[derive(Clone, Debug, PartialEq)]
struct Assignment {
    family_id: String,
    assigned_copy: usize,
    status: String,
    in_copy: bool,
}

/// Parse `<path>.assignments.tsv` into `read_name -> Assignment`. Only rows whose `status` is `assigned`
/// or `tied` and whose `in_copy` flag is `1` are kept as usable assignments; `abstained`/`ambiguous`
/// rows are skipped entirely. The header line is required and used for column positions.
fn load_assignments(path: &str) -> Result<HashMap<String, Assignment>> {
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading --assignments {path}"))?;
    parse_assignments(&text)
}

fn parse_assignments(text: &str) -> Result<HashMap<String, Assignment>> {
    let mut lines = text.lines();
    let header = lines
        .next()
        .context("--assignments: empty file (expected a header line)")?;
    let cols: Vec<&str> = header.split('\t').collect();
    let idx = |name: &str| {
        cols.iter()
            .position(|c| *c == name)
            .with_context(|| format!("--assignments: no `{name}` column (header {header:?})"))
    };
    let (i_read, i_fam, i_copy, i_status, i_incopy) = (
        idx("read_name")?,
        idx("family_id")?,
        idx("assigned_copy")?,
        idx("status")?,
        idx("in_copy")?,
    );
    let mut out = HashMap::new();
    for (ln, line) in lines.enumerate().filter(|(_, l)| !l.trim().is_empty()) {
        let f: Vec<&str> = line.split('\t').collect();
        let at = |i: usize| {
            f.get(i)
                .copied()
                .with_context(|| format!("--assignments line {}: too few fields", ln + 2))
        };
        let status = at(i_status)?;
        if status != "assigned" && status != "tied" {
            continue;
        }
        let in_copy_val = at(i_incopy)?;
        let in_copy = in_copy_val == "1" || in_copy_val == "true";
        let read_name = at(i_read)?.to_string();
        let family_id = at(i_fam)?.to_string();
        let assigned_copy = at(i_copy)?.parse::<usize>().with_context(|| {
            format!(
                "--assignments line {}: assigned_copy is not an integer",
                ln + 2
            )
        })?;
        out.insert(
            read_name,
            Assignment {
                family_id,
                assigned_copy,
                status: status.to_string(),
                in_copy,
            },
        );
    }
    Ok(out)
}

/// Try to extract `(family_id, copy_index)` from a locus label using an explicit `COPY` marker.
///
/// Supported conventions are case-insensitive: `FAMILY_COPY_1`, `FAMILY_0_COPY_1`,
/// `FAMILY-COPY-1`, etc. The digits immediately following the marker are taken as the copy index.
///
/// Returns `None` for labels that do not contain a clean copy marker (e.g. a plain family name).
/// Callers must fall back to primary-overlap attribution in that case.
fn locus_family_copy(label: &str) -> Option<(String, usize)> {
    let lower = label.to_lowercase();
    for sep in ["_copy_", "-copy-"] {
        if let Some(pos) = lower.find(sep) {
            let family = label[..pos].to_string();
            let rest = &label[pos + sep.len()..];
            let digits: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
            if let Ok(n) = digits.parse::<usize>() {
                return Some((family, n));
            }
        }
    }
    None
}

fn locus_key_for_locus(id: &str, name: &str) -> Option<(String, usize)> {
    locus_family_copy(id).or_else(|| locus_family_copy(name))
}

/// Decide whether an overlapping primary read should be attributed to a locus when `--assignments` is in use.
///
/// - If the locus label does not encode `family_id/copy_index`, or no assignment file was supplied,
///   the read is attributed by primary overlap (returns `true`).
/// - If the read has no usable assignment, or its assignment is not confidently `assigned`/`tied`,
///   or its `in_copy` flag is `0`, primary overlap is also used.
/// - Otherwise the read is attributed only when the locus's `(family_id, copy_index)` exactly matches
///   the assignment.
fn read_may_attribute_to_locus(
    name: &str,
    locus_key: Option<&(String, usize)>,
    assignments: Option<&HashMap<String, Assignment>>,
) -> bool {
    let Some(lk) = locus_key else { return true };
    let Some(am) = assignments else { return true };
    let Some(a) = am.get(name) else { return true };
    if (a.status != "assigned" && a.status != "tied") || !a.in_copy {
        return true;
    }
    a.family_id == lk.0 && a.assigned_copy == lk.1
}

/// Decide whether ANY alignment record (primary, secondary, or supplementary)
/// should be attributed to a locus under `--assignments`.
///
/// For primary records this is exactly [`read_may_attribute_to_locus`].
/// Non-primary records are normally ignored by the pile-up, but when copies has
/// resolved their molecule to a specific copy we trust that resolution over
/// the aligner's primary flag: a secondary/supplementary record is included
/// only if the read has a usable assignment and the locus label encodes the
/// same `(family_id, copy_index)`.
fn record_may_attribute_to_locus(
    name: &str,
    flags: &noodles_sam::alignment::record::Flags,
    locus_key: Option<&(String, usize)>,
    assignments: Option<&HashMap<String, Assignment>>,
) -> bool {
    if flags.is_secondary() || flags.is_supplementary() {
        let Some(lk) = locus_key else { return false };
        let Some(am) = assignments else { return false };
        let Some(a) = am.get(name) else { return false };
        if (a.status != "assigned" && a.status != "tied") || !a.in_copy {
            return false;
        }
        a.family_id == lk.0 && a.assigned_copy == lk.1
    } else {
        read_may_attribute_to_locus(name, locus_key, assignments)
    }
}

/// Primary reads (`-F 2308`; under `--assignments` also non-primary records) overlapping a region, capped by name hash order. With `only`, records whose name is not
/// in the set are skipped BEFORE the RecordBuf decode (the decode is the cost: a structural-only locus needs its
/// few insertion-carrying reads, not the whole pile).
// Test-only since audit round 17 (pass 2 was this per-locus query). Kept because its test pins what rounds 18-20 rely on:
// a BAI region query returns the records that start before the range but reach into it (a spliced read), so the
// sweeps can query [first locus, last locus] instead of the whole contig.
#[cfg(test)]
fn pile(
    reader: &mut noodles_bam::io::Reader<
        noodles_bgzf::MultithreadedReader<std::io::BufReader<std::fs::File>>,
    >,
    header: &noodles_sam::Header,
    index: &noodles_bam::bai::Index,
    chrom: &str,
    lo: u64,
    hi: u64,
    cap: usize,
    only: Option<&std::collections::HashSet<&str>>,
    locus_key: Option<&(String, usize)>,
    assignments: Option<&HashMap<String, Assignment>>,
) -> Result<Vec<PileRead>> {
    let region: noodles_core::Region = format!("{chrom}:{}-{}", lo + 1, hi.max(lo + 1)).parse()?;
    let mut out = Vec::new();
    for result in reader.query(header, index, &region)? {
        let record = result?;
        let flags = record.flags();
        if flags.is_unmapped() {
            continue;
        }
        let rb = RecordBuf::try_from_alignment_record(header, &record)?;
        let Some((read, _mapq, name, _as, de, _sup, _sec)) = aligned_read_from_record(&rb) else {
            continue;
        };
        if let Some(set) = only {
            let keep = set.contains(&name.as_str());
            if !keep {
                continue;
            }
        }
        if !record_may_attribute_to_locus(&name, &flags, locus_key, assignments) {
            continue;
        }
        out.push(PileRead {
            name,
            de: de as f64,
            ref_start: read.ref_start,
            ops: read.cigar,
            seq: read.seq,
        });
    }
    out.sort_by_cached_key(|r| (cap_key(&r.name), r.name.clone()));
    // one entry per molecule: under --assignments a read's primary and supplementary can both attribute here
    out.dedup_by(|a, b| a.name == b.name);
    out.truncate(cap);
    Ok(out)
}

/// The pass-1 mixture trigger on a locus's capped de values (two_means split: low-mean group in [m_min, 0.5], gap delta_min,
/// >= min_sub reads above the split).
fn mixture_fires(de: &[f64], args: &Args) -> bool {
    match two_means(de) {
        Some((m, _, delta, mid)) => {
            m >= args.m_min && m <= 0.5 && delta >= args.delta_min && de.iter().filter(|&&d| d > mid).count() >= args.min_sub
        }
        None => false,
    }
}

/// Order for the read caps: a stable hash of the name, so a capped pile is a pseudo-random subset instead of the reads of
/// whichever SMRT cell / run prefix sorts first (audit 2026-11-07, second pass).
fn cap_key(name: &str) -> u64 {
    rustle::arms::run_cache::fnv1a64(name.as_bytes())
}

/// minimap2's arguments for one home-search batch. `--split-prefix` is always passed: on a one-part index the output is
/// unchanged, and it lets a MULTI-PART index (`minimap2 -I`, the low-memory profile of `docs/archive/2026-11/LEDGER_FAMILIES.md:3502 (GENOMEWIDE_FAST_2026-10-12.md)`)
/// be used, one part in memory at a time, with the parts' hits merged (approximately equal to one part, not byte-identical).
/// `index_gb` (`--index-gb N`): pass `-I NG`, so a FASTA target is indexed on the fly in N-Gbp parts (no index file on disk, one
/// part in memory at a time; ignored by minimap2 for a prebuilt `.mmi`).
fn minimap2_args(index: &str, fasta: &std::path::Path, threads: usize, index_gb: Option<u32>) -> Vec<String> {
    let split = format!("{}.mm2split", fasta.display());
    let mut a: Vec<String> = ["-x", "splice:hq", "-c", "--eqx", "-N", "20", "-t", &threads.to_string(), "--split-prefix", &split]
        .iter()
        .map(|x| x.to_string())
        .collect();
    if let Some(g) = index_gb {
        a.push("-I".to_string());
        a.push(format!("{g}G"));
    }
    a.push(index.to_string());
    a.push(fasta.display().to_string());
    a
}

fn minimap2_batch(index: &str, fasta: &std::path::Path, threads: usize, index_gb: Option<u32>) -> Result<String> {
    let mm2 = std::env::var("RUSTLE_MINIMAP2").unwrap_or_else(|_| "minimap2".to_string());
    let out = std::process::Command::new(&mm2)
        .args(minimap2_args(index, fasta, threads, index_gb))
        .output()
        .with_context(|| format!("running {mm2}"))?;
    anyhow::ensure!(
        out.status.success(),
        "minimap2 failed on {index}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    Ok(String::from_utf8_lossy(&out.stdout).into_owned())
}

/// Everything the scan phase knows about a locus; the align phase adds home/verdict/confirmation.
#[derive(Clone, Debug)]
struct Row {
    id: String,
    name: String,
    chrom: String,
    start: u64,
    end: u64,
    n_reads: usize,
    fired: bool,
    m: f64,
    d_high: f64,
    delta: f64,
    n_sub: usize,
    n_host: usize,
    n_psv: usize,
    shared_frac: f64,
    editing_frac: f64,
    run_p: f64,
    run_top: String,
    run_top_frac: f64,
    n_runs: usize,
    is_ig_tr: bool,
    cons_len: usize,
    cons_blocks: usize,
    /// hash of the sorted sub-pile read names: overlapping loci flagged by the SAME reads share it
    sub_hash: String,
    /// fraction of the consensus blocks (the template's exons) that carry >= 1 PSV site — a real copy's
    /// PSVs spread over the transcript, an alignment artefact's cluster in one block (informational)
    psv_blocks_frac: f64,
    /// addendum 2: reads with an insertion >= 50 bp; reads whose insertion is a skipped exon (rearranged);
    /// reads whose insertion is an exon they also align (duplicated); the largest rearrangement cluster
    n_bigins: usize,
    n_rearr: usize,
    n_dup: usize,
    struct_cluster: usize,
    rearr_exon: String,
    rearr_site: u64,
    /// "fired" (mixture) / "fired_structural" / "fired_both" / "no_mixture"
    status: String,
}

const SCAN_HEAD: &str = "locus\tname\tchrom\tstart\tend\tn_reads\tstatus\tm\tde_high\tdelta\tn_sub\tn_host\tn_psv\tshared_frac\tediting_frac\trun_p\trun_top\trun_top_frac\tn_runs\tig_tr\tcons_len\tcons_blocks\tsub_hash\tpsv_blocks_frac\tn_bigins\tn_rearr\tn_dup\tstruct_cluster\trearr_exon\trearr_site";

impl Row {
    fn to_scan_line(&self) -> String {
        [
            self.id.clone(),
            self.name.clone(),
            self.chrom.clone(),
            self.start.to_string(),
            self.end.to_string(),
            self.n_reads.to_string(),
            self.status.clone(),
            format!("{:.6}", self.m),
            format!("{:.6}", self.d_high),
            format!("{:.6}", self.delta),
            self.n_sub.to_string(),
            self.n_host.to_string(),
            self.n_psv.to_string(),
            format!("{:.6}", self.shared_frac),
            format!("{:.6}", self.editing_frac),
            format!("{:.3e}", self.run_p),
            self.run_top.clone(),
            format!("{:.6}", self.run_top_frac),
            self.n_runs.to_string(),
            (self.is_ig_tr as u8).to_string(),
            self.cons_len.to_string(),
            self.cons_blocks.to_string(),
            self.sub_hash.clone(),
            format!("{:.3}", self.psv_blocks_frac),
            self.n_bigins.to_string(),
            self.n_rearr.to_string(),
            self.n_dup.to_string(),
            self.struct_cluster.to_string(),
            self.rearr_exon.clone(),
            self.rearr_site.to_string(),
        ]
        .join("\t")
    }
    fn from_scan_line(line: &str) -> Option<Row> {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 30 {
            return None;
        }
        Some(Row {
            id: f[0].into(),
            name: f[1].into(),
            chrom: f[2].into(),
            start: f[3].parse().ok()?,
            end: f[4].parse().ok()?,
            n_reads: f[5].parse().ok()?,
            fired: f[6].starts_with("fired"),
            status: f[6].to_string(),
            m: f[7].parse().ok()?,
            d_high: f[8].parse().ok()?,
            delta: f[9].parse().ok()?,
            n_sub: f[10].parse().ok()?,
            n_host: f[11].parse().ok()?,
            n_psv: f[12].parse().ok()?,
            shared_frac: f[13].parse().ok()?,
            editing_frac: f[14].parse().ok()?,
            run_p: f[15].parse().ok()?,
            run_top: f[16].into(),
            run_top_frac: f[17].parse().ok()?,
            n_runs: f[18].parse().ok()?,
            is_ig_tr: f[19] == "1",
            cons_len: f[20].parse().ok()?,
            cons_blocks: f[21].parse().ok()?,
            sub_hash: f[22].into(),
            psv_blocks_frac: f[23].parse().ok()?,
            n_bigins: f[24].parse().ok()?,
            n_rearr: f[25].parse().ok()?,
            n_dup: f[26].parse().ok()?,
            struct_cluster: f[27].parse().ok()?,
            rearr_exon: f[28].into(),
            rearr_site: f[29].parse().ok()?,
        })
    }
}

fn scan(args: &Args) -> Result<Vec<Row>> {
    let loci = load_loci(&args.loci)?;
    let loci: Vec<_> = match &args.contigs {
        Some(cs) => loci.into_iter().filter(|l| cs.contains(&l.1)).collect(),
        None => loci,
    };
    eprintln!("[missing_copy_flag] {} loci", loci.len());
    let assignments: Option<HashMap<String, Assignment>> = match &args.assignments {
        Some(p) => Some(load_assignments(p)?),
        None => None,
    };
    let locus_keys: Vec<Option<(String, usize)>> = loci
        .iter()
        .map(|(id, _c, _s, _e, name)| locus_key_for_locus(id, name))
        .collect();
    if assignments.is_some() {
        let n_keyed = locus_keys.iter().filter(|k| k.is_some()).count();
        eprintln!("[missing_copy_flag] --assignments active; {n_keyed}/{} loci encode family_id/copy_index", loci.len());
    }
    let ig: rustle::types::DetHashMap<String, Vec<(u64, u64)>> = match &args.gff {
        Some(g) => load_ig_tr(g)?,
        None => Default::default(),
    };
    let contigs: rustle::types::DetHashSet<String> = loci.iter().map(|l| l.1.clone()).collect();
    let genome = rustle::genome::GenomeIndex::from_fasta_contigs(&args.fasta, &contigs)?;
    let bai = format!("{}.bai", args.bam);
    let open_reader = |workers: usize| -> Result<noodles_bam::io::Reader<noodles_bgzf::MultithreadedReader<std::io::BufReader<std::fs::File>>>> {
        let file = std::fs::File::open(&args.bam)?;
        let bgzf = noodles_bgzf::MultithreadedReader::with_worker_count(
            std::num::NonZeroUsize::new(workers.max(1)).unwrap(),
            std::io::BufReader::with_capacity(1 << 20, file),
        );
        Ok(noodles_bam::io::Reader::from(bgzf))
    };
    let header = open_reader(1)?.read_header()?;
    let index = noodles_bam::bai::read(&bai)?;
    let cons_path = format!("{}.consensus.fa", args.out);
    // an earlier scan table must not outlive its consensus: a killed re-scan would leave it beside an emptied FASTA
    let scan_path = format!("{}.scan.tsv", args.out);
    match std::fs::remove_file(&scan_path) {
        Ok(()) => {}
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
        Err(e) => return Err(e.into()),
    }
    let mut cons_fa = std::fs::File::create(&cons_path)?;
    let mut rows: Vec<Row> = Vec::new();
    let (mut n_scanned, mut n_enough, mut n_fired) = (0usize, 0usize, 0usize);
    // input checks (audit 2026-11-07): loci on contigs the BAM lacks, and pile records without =/X ops or a de tag
    let (mut n_no_contig, mut n_rec, mut n_eqx, mut n_de) = (0usize, 0usize, 0usize, 0usize);
    // PASS 1 (per contig, one sequential sweep): (name, de) per locus, so the mixture test never pays a
    // per-locus index query or a RecordBuf decode. PASS 2 decodes only the loci that fired.
    let mut by_contig: Vec<(String, Vec<usize>)> = Vec::new();
    for (i, l) in loci.iter().enumerate() {
        match by_contig.iter_mut().find(|(c, _)| *c == l.1) {
            Some((_, v)) => v.push(i),
            None => by_contig.push((l.1.clone(), vec![i])),
        }
    }
    // round 20: split each contig's position-sorted loci into groups starting every 30 Mb. Loci are independent, so groups
    // scan in parallel and, joined in order, give the same rows in the same order. Whole-genome A119b 509 -> 283 s
    // (10 Mb: 294 s but 511 GB read vs 267 GB), byte-identical.
    let group_bp: u64 = 30_000_000;
    {
        let mut split: Vec<(String, Vec<usize>)> = Vec::new();
        for (c, mut idxs) in by_contig {
            idxs.sort_by_key(|&i| (loci[i].2, loci[i].3));
            let mut g0 = u64::MAX;
            for i in idxs {
                if g0 == u64::MAX || loci[i].2 >= g0 + group_bp {
                    g0 = loci[i].2;
                    split.push((c.clone(), Vec::new()));
                }
                split.last_mut().unwrap().1.push(i);
            }
        }
        by_contig = split;
    }
    // Contigs are independent (each has its own BAM query, piles and rows): scanned in parallel, each with its own reader,
    // and joined in by_contig order, so scan.tsv and consensus.fa are byte-identical to the serial sweep.
    struct ContigOut { rows: Vec<Row>, cons: Vec<u8>, n: [usize; 7] }
    let scan_contig = |chrom: &String, idxs: &Vec<usize>| -> Result<ContigOut> {
        let mut rows: Vec<Row> = Vec::new();
        let mut cons_fa: Vec<u8> = Vec::new();
        let (mut n_scanned, mut n_enough, mut n_fired) = (0usize, 0usize, 0usize);
        let (mut n_no_contig, mut n_rec, mut n_eqx, mut n_de) = (0usize, 0usize, 0usize, 0usize);
        let mut reader = open_reader(2)?;
        let Some(len) = header
            .reference_sequences()
            .get(chrom.as_bytes())
            .map(|r| usize::from(r.length()))
        else {
            n_no_contig += idxs.len();
            return Ok(ContigOut { rows, cons: cons_fa, n: [0, 0, 0, n_no_contig, 0, 0, 0] });
        };
        let mut order: Vec<usize> = idxs.clone();
        order.sort_by_key(|&i| (loci[i].2, loci[i].3));
        let mut piles: Vec<Vec<(String, f64, u32)>> = vec![Vec::new(); order.len()];
        // insertion-carrying reads (>= 50 bp), decoded ONCE here while the record is in hand and attached to every
        // locus they overlap; the structural branch reads them from here instead of re-querying the BAM per locus
        let mut ins_reads: Vec<Vec<std::sync::Arc<PileRead>>> = vec![Vec::new(); order.len()];
        const INS_CAP: usize = 300;
        // the sweep spans this call's loci only (one round-20 group of a contig)
        let (q0, q1) = (loci[order[0]].2, order.iter().map(|&i| loci[i].3).max().unwrap_or(0).min(len as u64));
        let region: noodles_core::Region = format!("{chrom}:{}-{}", q0 + 1, q1.max(q0 + 1)).parse()?;
        let (mut ptr, mut active): (usize, Vec<usize>) = (0, Vec::new());
        for result in reader.query(&header, &index, &region)? {
            let record = result?;
            let flags = record.flags();
            if flags.is_unmapped() {
                continue;
            }
            // Without --assignments we keep the historical primary-only behaviour.  With --assignments
            // we also admit secondary/supplementary records whose copies-resolved copy matches a locus,
            // because the primary overlap alone can contradict the assignment.
            let admit_non_primary = assignments.is_some();
            if !admit_non_primary && (flags.is_secondary() || flags.is_supplementary()) {
                continue;
            }
            let Some(start) = record.alignment_start() else {
                continue;
            };
            let rs = (usize::from(start?) as u64).saturating_sub(1);
            let mut span = 0u64;
            let mut max_ins = 0u32;
            let mut eqx = false;
            for op in record.cigar().iter() {
                let op = op?;
                use noodles_sam::alignment::record::cigar::op::Kind;
                eqx |= matches!(op.kind(), Kind::SequenceMatch | Kind::SequenceMismatch);
                match op.kind() {
                    Kind::Match
                    | Kind::SequenceMatch
                    | Kind::SequenceMismatch
                    | Kind::Deletion
                    | Kind::Skip => span += op.len() as u64,
                    Kind::Insertion => max_ins = max_ins.max(op.len() as u32),
                    _ => {}
                }
            }
            let re = rs + span;
            while ptr < order.len() && loci[order[ptr]].2 < re {
                active.push(ptr);
                ptr += 1;
            }
            active.retain(|&k| loci[order[k]].3 > rs);
            if active.is_empty() {
                continue;
            }
            let de_tag = rustle::bam::record_de(&record);
            n_rec += 1;
            n_eqx += eqx as usize;
            n_de += de_tag.is_some() as usize;
            let de = de_tag.map_or(0.0, |v| v as f64);
            let name = record.name().map(|n| n.to_string()).unwrap_or_default();
            let decoded: Option<std::sync::Arc<PileRead>> = if max_ins >= 50 {
                let rb = RecordBuf::try_from_alignment_record(&header, &record)?;
                aligned_read_from_record(&rb).map(|(read, _mapq, name, _as, de, _sup, _sec)| {
                    std::sync::Arc::new(PileRead {
                        name,
                        de: de as f64,
                        ref_start: read.ref_start,
                        ops: read.cigar,
                        seq: read.seq,
                    })
                })
            } else {
                None
            };
            for &k in &active {
                let l = &loci[order[k]];
                if l.2 < re && l.3 > rs {
                    if !record_may_attribute_to_locus(
                        &name,
                        &flags,
                        locus_keys[order[k]].as_ref(),
                        assignments.as_ref(),
                    ) {
                        continue;
                    }
                    piles[k].push((name.clone(), de, max_ins));
                    // one read's second record (a supplementary under --assignments) must not take a second slot
                    if let Some(d) = decoded.as_ref().filter(|d| ins_reads[k].iter().all(|r| r.name != d.name)) {
                        // keep the INS_CAP reads with the smallest cap_key, as the mixture path's `pile` does (was the
                        // first INS_CAP in coordinate order: the structural-only call then depended on read position)
                        if ins_reads[k].len() < INS_CAP {
                            ins_reads[k].push(d.clone());
                        } else {
                            let key = |r: &PileRead| (cap_key(&r.name), r.name.clone());
                            let (wi, w) = ins_reads[k]
                                .iter()
                                .enumerate()
                                .map(|(i, r)| (i, key(r)))
                                .max_by(|a, b| a.1.cmp(&b.1))
                                .expect("INS_CAP > 0");
                            if key(d) < w {
                                ins_reads[k][wi] = d.clone();
                            }
                        }
                    }
                }
            }
        }
        let mut ins_reads = ins_reads;
        // PASS 2 as ONE more sweep of the contig (audit round 17): a mixture-firing locus needs its pile decoded. Querying
        // the BAM per locus re-read the same blocks for every overlapping locus (A119b chr13 hotspot: 4.4 TB read from a
        // 96 GB BAM, one thread waiting on I/O). pile()'s capped set is pass 1's capped set (same records admitted, same
        // overlap rule, same name-hash order and cap), so the sweep keeps only those names; sorted, deduped and capped
        // below exactly as pile() does, so the piles are the same.
        let mut piles = piles;
        for p in piles.iter_mut() {
            p.sort_by_cached_key(|x| (cap_key(&x.0), x.0.clone()));
            p.dedup_by(|a, b| a.0 == b.0); // one entry per molecule (as in `pile`)
        }
        let wanted: Vec<Option<std::collections::HashSet<String>>> = piles
            .iter()
            .map(|p| {
                let top = &p[..p.len().min(args.max_reads)];
                (p.len() >= args.min_reads && mixture_fires(&top.iter().map(|x| x.1).collect::<Vec<_>>(), args))
                    .then(|| top.iter().map(|x| x.0.clone()).collect())
            })
            .collect();
        let mut got: Vec<Vec<PileRead>> = vec![Vec::new(); order.len()];
        if wanted.iter().any(|w| w.is_some()) {
            let fired: Vec<usize> = (0..order.len()).filter(|&k| wanted[k].is_some()).collect();
            // rounds 18-19: one query from the first fired locus to the last. Per-span queries (100 kb merge gap) re-read
            // the BAI's coarse bins each time: A119b chr13 read 84 GB for its 9 GB of reads (455 s), one span 15 GB (370 s).
            let (s0, e0) = (loci[order[fired[0]]].2, fired.iter().map(|&k| loci[order[k]].3).max().unwrap_or(0));
            let span_region: noodles_core::Region = format!("{chrom}:{}-{}", s0 + 1, e0.max(s0 + 1)).parse()?;
            let (mut ptr, mut active): (usize, Vec<usize>) = (0, Vec::new());
            for result in reader.query(&header, &index, &span_region)? {
                let record = result?;
                let flags = record.flags();
                if flags.is_unmapped() {
                    continue;
                }
                let Some(start) = record.alignment_start() else {
                    continue;
                };
                let rs = (usize::from(start?) as u64).saturating_sub(1);
                let mut span = 0u64;
                for op in record.cigar().iter() {
                    use noodles_sam::alignment::record::cigar::op::Kind;
                    let op = op?;
                    if matches!(op.kind(), Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch | Kind::Deletion | Kind::Skip) {
                        span += op.len() as u64;
                    }
                }
                let re = rs + span;
                while ptr < fired.len() && loci[order[fired[ptr]]].2 < re {
                    active.push(fired[ptr]);
                    ptr += 1;
                }
                active.retain(|&k| loci[order[k]].3 > rs);
                if active.is_empty() {
                    continue;
                }
                let name = record.name().map(|n| n.to_string()).unwrap_or_default();
                let mut decoded: Option<Option<PileRead>> = None;
                for &k in &active {
                    let l = &loci[order[k]];
                    if !(l.2 < re && l.3 > rs) || !wanted[k].as_ref().is_some_and(|w| w.contains(&name)) {
                        continue;
                    }
                    if !record_may_attribute_to_locus(&name, &flags, locus_keys[order[k]].as_ref(), assignments.as_ref()) {
                        continue;
                    }
                    if decoded.is_none() {
                        let rb = RecordBuf::try_from_alignment_record(&header, &record)?;
                        decoded = Some(aligned_read_from_record(&rb).map(|(read, _mapq, name, _as, de, _sup, _sec)| PileRead {
                            name,
                            de: de as f64,
                            ref_start: read.ref_start,
                            ops: read.cigar,
                            seq: read.seq,
                        }));
                    }
                    if let Some(Some(r)) = decoded.as_ref() {
                        got[k].push(r.clone());
                    }
                }
            }
        }
        for (k, mut pile1) in piles.into_iter().enumerate() {
            let mut ins_here: Vec<PileRead> = std::mem::take(&mut ins_reads[k])
                .into_iter()
                .map(|a| (*a).clone())
                .collect();
            ins_here.sort_by_cached_key(|r| (cap_key(&r.name), r.name.clone()));
            ins_here.dedup_by(|a, b| a.name == b.name);
            let (id, chrom, start, end, name) = &loci[order[k]];
            n_scanned += 1;
            if pile1.len() < args.min_reads {
                continue;
            }
            n_enough += 1;
            pile1.truncate(args.max_reads);
            let de: Vec<f64> = pile1.iter().map(|x| x.1).collect();
            let fires_mixture = mixture_fires(&de, args);
            let bigins: std::collections::HashSet<&str> = pile1
                .iter()
                .filter(|x| x.2 >= 50)
                .map(|x| x.0.as_str())
                .collect();
            let fires = fires_mixture || bigins.len() >= 3;
            let is_ig_tr = ig
                .get(chrom)
                .map_or(false, |v| v.iter().any(|(s, e)| *s < *end && *e > *start));
            let mut row = Row {
                id: id.clone(),
                name: name.clone(),
                chrom: chrom.clone(),
                start: *start,
                end: *end,
                n_reads: pile1.len(),
                fired: false,
                m: 0.0,
                d_high: 0.0,
                delta: 0.0,
                n_sub: 0,
                n_host: 0,
                n_psv: 0,
                shared_frac: 0.0,
                editing_frac: 0.0,
                run_p: 1.0,
                run_top: String::new(),
                run_top_frac: 0.0,
                n_runs: 0,
                is_ig_tr,
                cons_len: 0,
                cons_blocks: 0,
                sub_hash: String::new(),
                psv_blocks_frac: 0.0,
                n_bigins: bigins.len(),
                n_rearr: 0,
                n_dup: 0,
                struct_cluster: 0,
                rearr_exon: String::new(),
                rearr_site: 0,
                status: "no_mixture".to_string(),
            };
            if !fires {
                rows.push(row);
                continue;
            }
            // PASS 2: decode this locus's reads (same cap, same name order => the same pile as pass 1). A locus that
            // fires only on the structural trigger decodes just its insertion-carrying reads; the mixture branch
            // needs every read (host and sub-pile), so it decodes the whole pile.
            let reads = if fires_mixture {
                let mut r = std::mem::take(&mut got[k]);
                r.sort_by_cached_key(|r| (cap_key(&r.name), r.name.clone()));
                r.dedup_by(|a, b| a.name == b.name);
                r.truncate(args.max_reads);
                r
            } else {
                ins_here // structural-only: the insertion reads captured in pass 1, no second BAM query
            };
            let span_of = |r: &PileRead| {
                r.ref_start
                    + r.ops
                        .iter()
                        .filter(|(o, _)| matches!(o, '=' | 'X' | 'M' | 'D' | 'N'))
                        .map(|(_, n)| *n)
                        .sum::<u64>()
            };
            let mut wrote_consensus = false;
            let mut mixture_fired = false;
            if fires_mixture {
                if let Some(split) = split_pile(&reads, args.m_min, args.delta_min, args.min_sub) {
                    mixture_fired = true;
                    let sub: Vec<&PileRead> = split.sub.iter().map(|&i| &reads[i]).collect();
                    let host: Vec<&PileRead> = split.host.iter().map(|&i| &reads[i]).collect();
                    let lo = sub
                        .iter()
                        .map(|r| r.ref_start)
                        .min()
                        .unwrap_or(*start)
                        .min(*start);
                    let hi = sub
                        .iter()
                        .map(|r| span_of(r))
                        .max()
                        .unwrap_or(*end)
                        .max(*end);
                    let ref_seq = genome
                        .fetch_sequence(chrom, lo, hi)
                        .with_context(|| format!("reference {chrom}:{lo}-{hi} is not in the FASTA (wrong --fasta for this BAM?)"))?;
                    let c = consistency(&sub, &host, &ref_seq, lo);
                    let (run_p, run_top, run_top_frac, n_runs) = run_screen(&sub, &host);
                    if let Some(t) = template_read(&sub) {
                        let (seq, blocks) = patched_consensus(t, &c.sites, &ref_seq, lo);
                        row.cons_len = seq.len();
                        row.cons_blocks = blocks.len();
                        if !blocks.is_empty() {
                            let with = blocks
                                .iter()
                                .filter(|(a, b)| c.sites.iter().any(|s| s.pos >= *a && s.pos < *b))
                                .count();
                            row.psv_blocks_frac = with as f64 / blocks.len() as f64;
                        }
                        if !seq.is_empty() {
                            writeln!(cons_fa, ">{id}")?;
                            cons_fa.write_all(&seq)?;
                            writeln!(cons_fa)?;
                            wrote_consensus = true;
                        }
                    }
                    let mut names: Vec<&str> = sub.iter().map(|r| r.name.as_str()).collect();
                    names.sort();
                    use std::hash::{Hash, Hasher};
                    let mut h = std::collections::hash_map::DefaultHasher::new();
                    names.hash(&mut h);
                    row.m = split.m;
                    row.d_high = split.d_high;
                    row.delta = split.delta;
                    row.n_sub = sub.len();
                    row.n_host = host.len();
                    row.n_psv = c.sites.len();
                    row.shared_frac = c.shared_frac;
                    row.editing_frac = c.editing_frac;
                    row.run_p = run_p;
                    row.run_top = run_top;
                    row.run_top_frac = run_top_frac;
                    row.n_runs = n_runs;
                    row.sub_hash = format!("{:016x}", h.finish());
                }
            }
            // STRUCTURAL branch (addendum 2): reads with an insertion >= 50 bp whose inserted sequence is an exon
            // they skip; a cluster of >= 3 sharing the same exon and insertion site fires the locus
            let mut structural_fired = false;
            if bigins.len() >= 3 {
                let big: Vec<&PileRead> = reads
                    .iter()
                    .filter(|r| bigins.contains(r.name.as_str()))
                    .collect();
                let lo = big
                    .iter()
                    .map(|r| r.ref_start)
                    .min()
                    .unwrap_or(*start)
                    .min(*start);
                let hi = big
                    .iter()
                    .map(|r| span_of(r))
                    .max()
                    .unwrap_or(*end)
                    .max(*end);
                let ref_seq = genome
                    .fetch_sequence(chrom, lo, hi)
                    .with_context(|| format!("reference {chrom}:{lo}-{hi} is not in the FASTA (wrong --fasta for this BAM?)"))?;
                let rs = find_rearrangements(&big, &ref_seq, lo, 50);
                row.n_rearr = rs.iter().filter(|r| !r.duplicated).count();
                row.n_dup = rs.iter().filter(|r| r.duplicated).count();
                let clusters = rearrangement_clusters(&rs, 20, 3);
                if let Some(cl) = clusters.first() {
                    structural_fired = true;
                    row.struct_cluster = cl.len();
                    row.rearr_exon = format!("{}:{}-{}", chrom, cl[0].exon.0, cl[0].exon.1);
                    row.rearr_site = cl[0].ins_ref_pos;
                    let names: std::collections::HashSet<&str> =
                        cl.iter().map(|r| r.name.as_str()).collect();
                    let sub: Vec<&PileRead> = reads
                        .iter()
                        .filter(|r| names.contains(r.name.as_str()))
                        .collect();
                    let host: Vec<&PileRead> = reads
                        .iter()
                        .filter(|r| !names.contains(r.name.as_str()))
                        .collect();
                    // structural-only loci decoded just the insertion reads: n_host below counts those, not the pile;
                    // the pile size is n_reads and the run screen compares the cluster against the other decoded reads
                    if !mixture_fired {
                        let (run_p, run_top, run_top_frac, n_runs) = run_screen(&sub, &host);
                        row.run_p = run_p;
                        row.run_top = run_top;
                        row.run_top_frac = run_top_frac;
                        row.n_runs = n_runs;
                        row.n_sub = sub.len();
                        row.n_host = host.len();
                        let mut nm: Vec<&str> = sub.iter().map(|r| r.name.as_str()).collect();
                        nm.sort();
                        use std::hash::{Hash, Hasher};
                        let mut h = std::collections::hash_map::DefaultHasher::new();
                        nm.hash(&mut h);
                        row.sub_hash = format!("{:016x}", h.finish());
                    }
                    if !wrote_consensus {
                        // the copy's transcript in READ order: the longest rearranged read's own sequence
                        if let Some(t) = sub
                            .iter()
                            .max_by_key(|r| (r.seq.len(), std::cmp::Reverse(r.name.clone())))
                        {
                            if !t.seq.is_empty() {
                                writeln!(cons_fa, ">{id}")?;
                                cons_fa.write_all(&t.seq)?;
                                writeln!(cons_fa)?;
                                row.cons_len = t.seq.len();
                                row.cons_blocks = 0;
                                wrote_consensus = true;
                            }
                        }
                    }
                }
            }
            row.fired = mixture_fired || structural_fired;
            row.status = match (mixture_fired, structural_fired) {
                (true, true) => "fired_both",
                (true, false) => "fired",
                (false, true) => "fired_structural",
                (false, false) => "no_mixture",
            }
            .to_string();
            if row.fired {
                n_fired += 1;
            }
            rows.push(row);
        }
        eprintln!("[missing_copy_flag] {chrom}: {n_scanned} loci, {n_enough} with reads, {n_fired} fired");
        Ok(ContigOut { rows, cons: cons_fa, n: [n_scanned, n_enough, n_fired, n_no_contig, n_rec, n_eqx, n_de] })
    };
    let pool = rayon::ThreadPoolBuilder::new().num_threads(args.threads.max(1)).build()?;
    let outs: Vec<Result<ContigOut>> = pool.install(|| {
        use rayon::prelude::*;
        by_contig.par_iter().map(|(c, i)| scan_contig(c, i)).collect()
    });
    for o in outs {
        let o = o?;
        rows.extend(o.rows);
        cons_fa.write_all(&o.cons)?;
        n_scanned += o.n[0]; n_enough += o.n[1]; n_fired += o.n[2]; n_no_contig += o.n[3];
        n_rec += o.n[4]; n_eqx += o.n[5]; n_de += o.n[6];
    }
    // warnings, not errors: a hand-made or non-minimap2 BAM still runs, but the reader sees why nothing fires
    if n_rec > 0 && n_eqx == 0 {
        eprintln!("[missing_copy_flag] WARNING none of {n_rec} pile records has =/X CIGAR ops: PSV tallies are empty (realign with minimap2 --eqx)");
    }
    if n_rec > 0 && n_de == 0 {
        eprintln!("[missing_copy_flag] WARNING none of {n_rec} pile records has a de tag: every read counts as de 0, the mixture cannot fire");
    }
    if n_no_contig > 0 {
        anyhow::ensure!(
            n_no_contig < loci.len(),
            "none of the {} loci is on a contig of the BAM header (different reference naming?)",
            loci.len()
        );
        eprintln!("[missing_copy_flag] WARNING {n_no_contig} of {} loci are on contigs absent from the BAM header; skipped", loci.len());
    }
    eprintln!(
        "[missing_copy_flag] scanned {n_scanned}, with >= {} reads {n_enough}, fired {n_fired}",
        args.min_reads
    );
    let mut f = std::io::BufWriter::new(std::fs::File::create(&scan_path)?);
    writeln!(f, "{SCAN_HEAD}")?;
    for r in &rows {
        writeln!(f, "{}", r.to_scan_line())?;
    }
    f.flush()?;
    eprintln!("[missing_copy_flag] wrote {scan_path} and {cons_path}");
    Ok(rows)
}

fn main() -> Result<()> {
    let args = parse_args()?;
    // read before the scan, so a bad table fails in the first second (the scan-only phase writes no verdict table)
    let cands: Option<Vec<FlaggedCandidate>> = match (&args.candidates, args.scan_only) {
        (Some(p), false) => Some(parse_flagged_candidates(
            &std::fs::read_to_string(p).with_context(|| format!("reading --candidates {p}"))?,
        )?),
        _ => None,
    };
    // phase 1: scan (this call's batch), unless resuming from earlier scans
    let (rows, cons_fasta): (Vec<Row>, std::path::PathBuf) = match &args.from_scan {
        None => {
            // judged from the written precision, as the resumed (--from-scan) path does: one verdict per row either way
            let rows: Vec<Row> = scan(&args)?.iter().filter_map(|r| Row::from_scan_line(&r.to_scan_line())).collect();
            if args.scan_only {
                return Ok(());
            }
            (
                rows,
                std::path::PathBuf::from(format!("{}.consensus.fa", args.out)),
            )
        }
        Some(prefixes) => {
            use std::io::BufRead;
            let mut rows = Vec::new();
            let merged = std::path::PathBuf::from(format!("{}.consensus.fa", args.out));
            anyhow::ensure!(
                !prefixes.contains(&args.out),
                "--from-scan {} is also --out: the merged consensus would overwrite that scan's; use another --out",
                args.out
            );
            let mut out_fa = std::fs::File::create(&merged)?;
            for p in prefixes {
                let f = std::fs::File::open(format!("{p}.scan.tsv"))
                    .with_context(|| format!("{p}.scan.tsv"))?;
                // another build's scan.tsv (other columns) used to resume 0 rows silently, or rows read out of alignment
                let mut lines = std::io::BufReader::new(f).lines();
                let head = lines.next().transpose()?.unwrap_or_default();
                anyhow::ensure!(head == SCAN_HEAD, "{p}.scan.tsv: header is not this build's scan header (made by another build?)");
                for (i, line) in lines.enumerate() {
                    let line = line?;
                    let r = Row::from_scan_line(&line).with_context(|| format!("{p}.scan.tsv line {}: not a scan row", i + 2))?;
                    rows.push(r);
                }
                let fa = std::fs::read(format!("{p}.consensus.fa"))
                    .with_context(|| format!("{p}.consensus.fa"))?;
                out_fa.write_all(&fa)?;
            }
            eprintln!(
                "[missing_copy_flag] resumed {} rows from {} scan batches",
                rows.len(),
                prefixes.len()
            );
            (rows, merged)
        }
    };
    let n_fired = rows.iter().filter(|r| r.fired).count();

    // phase 2: home search + confirmation, one minimap2 run per genome
    let mut hits_by: Vec<(String, HashMap<String, Vec<Hit>>)> = Vec::new();
    let mut genomes: Vec<(String, String)> = vec![("primary".to_string(), args.index.clone())];
    genomes.extend(args.confirm.iter().cloned());
    genomes.extend(args.foreign.iter().cloned());
    let n_conf = args.confirm.len();
    for (gname, gidx) in &genomes {
        let mut by: HashMap<String, Vec<Hit>> = HashMap::new();
        if n_fired > 0 {
            eprintln!(
                "[missing_copy_flag] aligning {n_fired} consensus sequences to {gname} ({gidx})"
            );
            for h in parse_paf_hits(&minimap2_batch(gidx, &cons_fasta, args.threads.max(2), args.index_gb)?) {
                by.entry(h.query.clone()).or_default().push(h);
            }
        }
        hits_by.push((gname.clone(), by));
    }

    let tsv_path = format!("{}.missing_copy.tsv", args.out);
    let mut tsv = std::io::BufWriter::new(std::fs::File::create(&tsv_path)?);
    let mut head: Vec<String> = SCAN_HEAD.split('\t').map(String::from).collect();
    head.extend(
        [
            "class",
            "delta_over_pi",
            "consistency",
            "host_identity",
            "other_identity",
            "other_locus",
            "verdict",
            "expected_dna_depth_ratio",
        ]
        .into_iter()
        .map(String::from),
    );
    for (g, _) in hits_by.iter().skip(1).take(n_conf) {
        head.push(format!("conf_{g}_identity"));
        head.push(format!("conf_{g}_locus"));
        head.push(format!("conf_{g}"));
    }
    for (g, _) in hits_by.iter().skip(1 + n_conf) {
        head.push(format!("foreign_{g}_identity"));
        head.push(format!("foreign_{g}_locus"));
    }
    let n_extra = head.len() - SCAN_HEAD.split('\t').count();
    if cands.is_some() {
        head.push("missing_candidate".to_string());
    }
    writeln!(tsv, "{}", head.join("\t"))?;
    let mut counts: HashMap<&'static str, usize> = HashMap::new();
    let (mut n_confirmed, mut n_candidates) = (0usize, 0usize);
    let mut n_corroborated = 0usize;
    for r in &rows {
        let mut f: Vec<String> = vec![r.to_scan_line()];
        if r.fired {
            let (at, other) = home(
                hits_by[0].1.get(&r.id).map(|v| v.as_slice()).unwrap_or(&[]),
                &r.chrom,
                r.start,
                r.end,
                0.8,
            );
            let host_id = at.as_ref().map(|h| h.identity);
            let other_id = other.as_ref().map(|h| h.identity);
            let best_in = |by: &HashMap<String, Vec<Hit>>| {
                by.get(&r.id).and_then(|hs| {
                    hs.iter()
                        .filter(|h| h.qcov >= 0.8)
                        .max_by(|a, b| a.identity.partial_cmp(&b.identity).unwrap())
                        .cloned()
                })
            };
            let foreign_best: Vec<Option<Hit>> = hits_by
                .iter()
                .skip(1 + n_conf)
                .map(|(_, by)| best_in(by))
                .collect();
            let foreign_id = foreign_best
                .iter()
                .filter_map(|h| h.as_ref().map(|h| h.identity))
                .fold(None, |m: Option<f64>, x| Some(m.map_or(x, |m| m.max(x))));
            let structural_only = r.status == "fired_structural";
            let class = match r.status.as_str() {
                "fired_both" => "both",
                "fired_structural" => "structural",
                _ => "divergent",
            };
            let v = verdict(&VerdictInput {
                run_p: r.run_p,
                run_top_frac: r.run_top_frac,
                is_ig_tr: r.is_ig_tr,
                n_psv: r.n_psv,
                shared_frac: r.shared_frac,
                editing_frac: r.editing_frac,
                host_identity: host_id,
                other_identity: other_id,
                foreign_identity: foreign_id,
                delta: r.delta.max(if structural_only { 0.02 } else { 0.0 }),
                structural_only,
            });
            *counts.entry(v.as_str()).or_insert(0) += 1;
            // a structural-only row has no mixture (m, delta, n_psv are 0 by construction): its mixture cells are NA
            let na_if = |v: String| if structural_only { "NA".to_string() } else { v };
            let consistent = if r.n_psv >= 3 && r.shared_frac >= 0.5 {
                "copy_consistent"
            } else {
                "scattered"
            };
            f.extend([
                class.to_string(),
                na_if(format!("{:.1}", r.delta / args.pi)),
                na_if(consistent.to_string()),
                host_id
                    .map(|x| format!("{x:.4}"))
                    .unwrap_or_else(|| "NA".into()),
                other_id
                    .map(|x| format!("{x:.4}"))
                    .unwrap_or_else(|| "NA".into()),
                other
                    .as_ref()
                    .map(|h| format!("{}:{}-{}", h.chrom, h.start, h.end))
                    .unwrap_or_else(|| "NA".into()),
                v.as_str().to_string(),
                na_if(format!("{:.2}", 1.0 / (1.0 - r.m))),
            ]);
            let is_cand = v == Verdict::ReferenceAbsentCandidate;
            n_candidates += is_cand as usize;
            let mut any_conf = false;
            for (_, by) in hits_by.iter().skip(1).take(n_conf) {
                let best = best_in(by);
                // the same delta floor the verdict used, so a structural-only candidate is confirmed by the same bar
                let ok = confirmed(best.as_ref().map(|h| h.identity), host_id, r.delta.max(if structural_only { 0.02 } else { 0.0 }));
                any_conf |= ok;
                f.push(
                    best.as_ref()
                        .map(|h| format!("{:.4}", h.identity))
                        .unwrap_or_else(|| "NA".into()),
                );
                f.push(
                    best.as_ref()
                        .map(|h| format!("{}:{}-{}", h.chrom, h.start, h.end))
                        .unwrap_or_else(|| "NA".into()),
                );
                f.push((ok as u8).to_string());
            }
            for best in &foreign_best {
                f.push(
                    best.as_ref()
                        .map(|h| format!("{:.4}", h.identity))
                        .unwrap_or_else(|| "NA".into()),
                );
                f.push(
                    best.as_ref()
                        .map(|h| format!("{}:{}-{}", h.chrom, h.start, h.end))
                        .unwrap_or_else(|| "NA".into()),
                );
            }
            n_confirmed += (is_cand && any_conf) as usize;
        } else {
            f.extend(std::iter::repeat("NA".to_string()).take(n_extra));
        }
        if let Some(c) = &cands {
            let cell = missing_candidate_column(c, r);
            n_corroborated += (cell != "-") as usize;
            f.push(cell);
        }
        writeln!(tsv, "{}", f.join("\t"))?;
    }
    tsv.flush()?;
    let mut vc: Vec<_> = counts.iter().collect();
    vc.sort();
    eprintln!("[missing_copy_flag] verdicts: {vc:?}");
    if n_conf > 0 {
        eprintln!("[missing_copy_flag] reference_absent_candidate {n_candidates}, confirmed by a confirm genome {n_confirmed}");
    }
    if let (Some(c), Some(p)) = (&cands, &args.candidates) {
        eprintln!("[missing_copy_flag] --candidates {p}: {} flagged candidates with a nearest locus; {n_corroborated} rows name one (missing_candidate)", c.len());
    }
    eprintln!("[missing_copy_flag] wrote {tsv_path}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A scan-phase row with the locus fields set and every statistic 0 (only the locus matters to `--candidates`).
    fn row(id: &str, chrom: &str, start: u64, end: u64) -> Row {
        let mut f: Vec<String> = vec![
            id.into(),
            id.into(),
            chrom.into(),
            start.to_string(),
            end.to_string(),
            "40".into(),
            "fired".into(),
        ];
        f.resize(SCAN_HEAD.split('\t').count(), "0".into());
        Row::from_scan_line(&f.join("\t")).expect("a well-formed scan line")
    }

    const CAND_HEAD: &str = "family\tcandidate\tn_clusters\tn_reads\tflagged\tunion_len\tnearest_locus\td\tn_net\tn_used";

    /// `--candidates P.cand.candidates.tsv` (spec 2026-10-02 §7): the `missing_candidate` column names the FLAGGED candidates
    /// whose nearest locus (0-based half-open, the consensus's best genome hit) lies on the row's chromosome and overlaps
    /// its span, else `-`; an unflagged candidate, one with no genome hit (`none`) and a span that only touches the
    /// locus do not corroborate.
    #[test]
    fn minimap2_always_merges_index_parts() {
        let a = minimap2_args("g.mmi", std::path::Path::new("/tmp/out/x.consensus.fa"), 4, None);
        let k = a.iter().position(|x| x == "--split-prefix").expect("--split-prefix is passed");
        assert_eq!(a[k + 1], "/tmp/out/x.consensus.fa.mm2split");
        assert_eq!(&a[a.len() - 2..], &["g.mmi".to_string(), "/tmp/out/x.consensus.fa".to_string()]);
        assert!(!a.iter().any(|x| x == "-I"), "no -I unless --index-gb is given");
    }

    #[test]
    fn index_gb_indexes_a_fasta_target_in_parts() {
        let a = minimap2_args("genome.fa", std::path::Path::new("c.fa"), 2, Some(1));
        let k = a.iter().position(|x| x == "-I").expect("-I is passed");
        assert_eq!(a[k + 1], "1G");
        assert!(a.iter().any(|x| x == "--split-prefix"));
    }

    #[test]
    fn the_missing_candidate_column_names_a_flagged_candidate_whose_nearest_locus_overlaps_the_row() {
        let text = format!(
            "{CAND_HEAD}\n\
             MCL0\tcand_MCL0_0\t1\t60\t1\t895\tchrT:10005-13100\t0.03017\t120\t120\n\
             MCL0\tcand_MCL0_1\t1\t4\t0\t700\tchrT:10005-13100\t0.05000\t120\t120\n\
             MCL1\tcand_MCL1_0\t2\t9\t1\t600\tnone\t1.00000\t30\t30\n"
        );
        let cands = parse_flagged_candidates(&text).unwrap();
        assert_eq!(
            cands.len(),
            1,
            "only flagged candidates with a nearest locus: {cands:?}"
        );
        // the two synthetic rows: the deleted copy's surviving sibling, and a locus elsewhere on the chromosome
        assert_eq!(
            missing_candidate_column(&cands, &row("geneA", "chrT", 10000, 13100)),
            "cand_MCL0_0"
        );
        assert_eq!(
            missing_candidate_column(&cands, &row("geneB", "chrT", 20000, 21000)),
            "-"
        );
        // same coordinates on another chromosome, and a span that only touches the hit (half-open), do not corroborate
        assert_eq!(
            missing_candidate_column(&cands, &row("geneC", "chrU", 10000, 13100)),
            "-"
        );
        assert_eq!(
            missing_candidate_column(&cands, &row("geneD", "chrT", 13100, 14000)),
            "-"
        );
        // two flagged candidates on one locus: both, in table order
        let two =
            format!("{text}MCL2\tcand_MCL2_0\t1\t7\t1\t500\tchrT:12000-12500\t0.02000\t10\t10\n");
        let cands = parse_flagged_candidates(&two).unwrap();
        assert_eq!(
            missing_candidate_column(&cands, &row("geneA", "chrT", 10000, 13100)),
            "cand_MCL0_0,cand_MCL2_0"
        );
    }

    /// The table is read by column NAME, and a malformed one is an error, not an empty corroboration.
    #[test]
    fn a_candidates_table_without_its_columns_or_with_a_bad_locus_is_an_error() {
        let e = parse_flagged_candidates("family\tcandidate\tflagged\nMCL0\tcand_MCL0_0\t1\n")
            .unwrap_err()
            .to_string();
        assert!(e.contains("nearest_locus"), "{e}");
        let bad =
            format!("{CAND_HEAD}\nMCL0\tcand_MCL0_0\t1\t60\t1\t895\tchrT:10005\t0.03\t120\t120\n");
        let e = parse_flagged_candidates(&bad).unwrap_err().to_string();
        assert!(e.contains("chrT:10005"), "{e}");
        assert!(
            parse_flagged_candidates("").is_err(),
            "an empty file has no header"
        );
    }

    const ASSIGN_HEAD: &str = "read_name\tfamily_id\tassigned_copy\tstatus\tn_decisive\tmargin\tp_value\tmin_p_value\tas_best\tas_second\tas_margin\tas_per_base_best\tas_per_base_2nd\tin_copy\tcatalog_copy_idx\torigin_rejected\tn_candidates\tsole_candidate\tcontested\treadthrough_into\tprimary_local";

    /// `load_assignments` keeps only assigned/tied rows, requires the expected columns, and parses in_copy.
    #[test]
    fn assignments_parser_keeps_assigned_and_tied_and_skips_abstained_and_ambiguous() {
        let text = format!(
            "{ASSIGN_HEAD}\n\
             r1\tMCL0\t0\tassigned\t5\t1.0\t1e-5\t1e-5\t100\t80\t20\t0.1\t0.08\t1\t0\t0\t1\t1\t0\t-\t1\n\
             r2\tMCL0\t1\ttied\t2\t0.0\t1e-2\t1e-2\t90\t90\t0\t0.09\t0.09\t1\t1\t0\t2\t0\t1\t-\t1\n\
             r3\tMCL0\t0\tabstained\t0\t0.0\t1.0\t1.0\t0\t0\t0\t0.0\t0.0\t0\tNA\t0\t0\t0\t0\t-\t0\n\
             r4\tMCL0\t1\tambiguous\t1\t0.0\t1e-1\t1e-1\t70\t70\t0\t0.07\t0.07\t1\t1\t0\t2\t0\t1\t-\t1\n"
        );
        let am = parse_assignments(&text).unwrap();
        assert_eq!(am.len(), 2, "only assigned and tied are kept");
        let a1 = am.get("r1").unwrap();
        assert_eq!(a1.family_id, "MCL0");
        assert_eq!(a1.assigned_copy, 0);
        assert_eq!(a1.status, "assigned");
        assert!(a1.in_copy);
        let a2 = am.get("r2").unwrap();
        assert_eq!(a2.assigned_copy, 1);
        assert_eq!(a2.status, "tied");
        assert!(a2.in_copy);
        assert!(parse_assignments("").is_err(), "empty file has no header");
    }

    /// Locus labels with an explicit `COPY` marker parse to (family, copy); plain labels do not.
    #[test]
    fn locus_family_copy_parses_explicit_copy_markers_only() {
        assert_eq!(
            locus_family_copy("MCL0_COPY_1"),
            Some(("MCL0".to_string(), 1))
        );
        assert_eq!(
            locus_family_copy("MCL0_copy_1"),
            Some(("MCL0".to_string(), 1))
        );
        assert_eq!(
            locus_family_copy("FAM_0_COPY_12"),
            Some(("FAM_0".to_string(), 12))
        );
        assert_eq!(
            locus_family_copy("FAM-0-COPY-3"),
            Some(("FAM-0".to_string(), 3))
        );
        assert_eq!(locus_family_copy("MCL0"), None);
        assert_eq!(locus_family_copy("MCL0_1"), None);
        assert_eq!(locus_family_copy("geneA"), None);
        // the name/id fallback
        assert_eq!(
            locus_key_for_locus("geneA", "MCL0_COPY_2"),
            Some(("MCL0".to_string(), 2))
        );
    }

    /// Assignment-aware attribution: a confidently assigned read only attributes to its own copy locus;
    /// unassigned reads and loci without a clean copy key fall back to primary overlap.
    #[test]
    fn attribution_respects_assignment_when_locus_encodes_copy_and_falls_back_otherwise() {
        let mut am = HashMap::new();
        am.insert(
            "r1".to_string(),
            Assignment {
                family_id: "MCL0".to_string(),
                assigned_copy: 1,
                status: "assigned".to_string(),
                in_copy: true,
            },
        );
        let lk_copy1 = Some(("MCL0".to_string(), 1));
        let lk_copy2 = Some(("MCL0".to_string(), 2));
        let lk_none: Option<&(String, usize)> = None;
        let am_ref = Some(&am);

        // assigned read matches its copy
        assert!(read_may_attribute_to_locus("r1", lk_copy1.as_ref(), am_ref));
        // assigned read does NOT match a different copy
        assert!(!read_may_attribute_to_locus(
            "r1",
            lk_copy2.as_ref(),
            am_ref
        ));
        // unassigned read keeps primary-overlap behaviour regardless of locus key
        assert!(read_may_attribute_to_locus("rX", lk_copy1.as_ref(), am_ref));
        // locus with no clean copy key falls back to primary overlap
        assert!(read_may_attribute_to_locus("r1", lk_none, am_ref));
    }

    /// Pass 2's `pile()` (BAI region query) must return exactly the reads pass 1 counts for a locus. Pass 1's rule is
    /// inline in `scan()` (`rs < end && start < re`, `re = rs + span of M/=/X/D/N`, primaries only without
    /// `--assignments`), so the expected set is computed here from that same rule over the records.
    #[test]
    fn pile_region_query_matches_pass1_overlap_rule_at_locus_edges() {
        use noodles_core::Position;
        use noodles_sam::alignment::record::cigar::{op::Kind, Op};
        use noodles_sam::alignment::record::Flags;
        use noodles_sam::header::record::value::{map::ReferenceSequence, Map};
        use noodles_sam::alignment::io::Write as _;
        use noodles_sam::alignment::Record as _;
        let m = |n| Op::new(Kind::Match, n);
        let rec = |name: &str, flags: Flags, pos: usize, ops: Vec<Op>| {
            RecordBuf::builder()
                .set_name(name)
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(pos).unwrap())
                .set_cigar(ops.into_iter().collect())
                .build()
        };
        let (lo, hi) = (1_000u64, 2_000u64); // locus, 0-based half-open
        let recs = vec![
            // 0-based [500,1100): blocks [500,600) [900,1100), the second straddles the locus start
            rec("splice", Flags::default(), 501, vec![m(100), Op::new(Kind::Skip, 300), m(200)]),
            rec("abut", Flags::default(), 901, vec![m(100)]), // [900,1000): ends at the locus start, no overlap
            rec("sec", Flags::SECONDARY, 1_201, vec![m(100)]),
            rec("sup", Flags::SUPPLEMENTARY, 1_301, vec![m(100)]),
            rec("last", Flags::default(), 2_000, vec![m(50)]), // [1999,2049): starts at end - 1
            rec("past", Flags::default(), 2_001, vec![m(50)]), // [2000,2050): starts at the locus end
        ];
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("p.bam");
        let header = noodles_sam::Header::builder()
            .add_reference_sequence("c1", Map::<ReferenceSequence>::new(std::num::NonZeroUsize::new(10_000).unwrap()))
            .build();
        {
            let mut w = noodles_bam::io::Writer::new(std::fs::File::create(&path).unwrap());
            w.write_header(&header).unwrap();
            for r in &recs {
                w.write_alignment_record(&header, r).unwrap();
            }
            w.try_finish().unwrap();
        }
        // .bai built with noodles' indexer, as src/family.rs's `write_indexed_bam`
        let mut r = noodles_bam::io::Reader::new(std::fs::File::open(&path).unwrap());
        r.read_header().unwrap();
        let mut indexer = noodles_csi::binning_index::Indexer::default();
        let mut chunk_start = r.get_ref().virtual_position();
        let mut record = noodles_bam::Record::default();
        while r.read_record(&mut record).unwrap() != 0 {
            let chunk_end = r.get_ref().virtual_position();
            let ctx = (
                record.reference_sequence_id().transpose().unwrap().unwrap(),
                record.alignment_start().transpose().unwrap().unwrap(),
                record.alignment_end().transpose().unwrap().unwrap(),
                true,
            );
            use noodles_csi::binning_index::index::reference_sequence::bin::Chunk;
            indexer.add_record(Some(ctx), Chunk::new(chunk_start, chunk_end)).unwrap();
            chunk_start = chunk_end;
        }
        let index: noodles_bam::bai::Index = indexer.build(1);

        // pass 1's rule, applied to the same records
        let mut expect: Vec<String> = recs
            .iter()
            .filter(|r| !r.flags().is_secondary() && !r.flags().is_supplementary())
            .filter(|r| {
                let rs = r.alignment_start().unwrap().get() as u64 - 1;
                let span: u64 = r
                    .cigar()
                    .as_ref()
                    .iter()
                    .filter(|o| matches!(o.kind(), Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch | Kind::Deletion | Kind::Skip))
                    .map(|o| o.len() as u64)
                    .sum();
                rs < hi && lo < rs + span
            })
            .map(|r| r.name().unwrap().to_string())
            .collect();
        expect.sort();
        assert_eq!(expect, ["last", "splice"], "hand check of the rule itself");

        let bgzf = noodles_bgzf::MultithreadedReader::with_worker_count(
            std::num::NonZeroUsize::new(1).unwrap(),
            std::io::BufReader::new(std::fs::File::open(&path).unwrap()),
        );
        let mut reader = noodles_bam::io::Reader::from(bgzf);
        let header = reader.read_header().unwrap();
        let got = pile(&mut reader, &header, &index, "c1", lo, hi, 100, None, None, None).unwrap();
        let mut names: Vec<String> = got.into_iter().map(|p| p.name).collect();
        names.sort();
        assert_eq!(names, expect, "pile() must return pass 1's reads for the locus");
    }
}
