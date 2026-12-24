//! `rustle hap-phase`: two haplotypes per gene from the reads (row 2213), and everything made of them.
//!   report    the stage `haplotypes`: PREFIX.hap.* (report.rs; the read pass is collect.rs, the tests are stats.rs)
//!   hom-rows  homozygous non-reference substitutions (hom_rows.rs)
//!   models    merged gene models, so that two samples' reports have the same genes (compare.rs)
//!   compare   two or four samples' reports on the same gene models (compare.rs)
use super::{contigs_of, int, lines, records_before, Iv};
use anyhow::{Context, Result};
use std::collections::HashMap;

pub(super) mod collect;
mod compare;
mod hom_rows;
mod report;
pub mod stats;

const Q_MAX: f64 = 0.05;

#[derive(clap::Subcommand)]
pub enum Cmd {
    /// Reads -> haplotypes per gene, isoform and junction use by haplotype, phased variants and transcripts: every PREFIX.hap.*
    Report(report::Args),
    /// Homozygous non-reference substitutions of genes outside the family loci (register 2424): OUT.hom.tsv, OUT.hom.callable.bed
    HomRows {
        gtf: String,
        fam: String,
        bam: String,
        fasta: String,
        out: String,
        #[arg(default_value_t = 16)]
        threads: usize,
    },
    /// Gene models for a comparison, on stdout: the assemblies' transcript spans, overlapping ones joined, strand ignored
    Models {
        #[arg(required = true)]
        gtfs: Vec<String>,
    },
    /// Reports (`--extra`) on the same models: `same A B OUT.tsv` one individual, haplotypes matched by the shared phased sites;
    /// `across A B OUT.tsv` two individuals; `follow A1 A2 B1 B2` individuals A, B x tissues 1, 2 (row 2215)
    Compare { mode: String, prefixes: Vec<String> },
}

pub fn main(cmd: Cmd) -> Result<()> {
    match cmd {
        Cmd::Report(a) => report::report(&a),
        Cmd::HomRows { gtf, fam, bam, fasta, out, threads } => hom_rows::run(&gtf, &fam, &bam, &fasta, &out, threads),
        Cmd::Models { gtfs } => {
            print!("{}", compare::models(&gtfs)?);
            Ok(())
        }
        Cmd::Compare { mode, prefixes } => {
            let text = match (mode.as_str(), &prefixes[..]) {
                ("same", [a, b, out]) => compare::same(a, b, out)?,
                ("across", [a, b, out]) => compare::across(a, b, out)?,
                ("follow", [a1, a2, b1, b2]) => compare::follow([a1, a2, b1, b2])?,
                _ => anyhow::bail!("hap-phase compare: same A B OUT.tsv | across A B OUT.tsv | follow A1 A2 B1 B2"),
            };
            print!("{text}");
            Ok(())
        }
    }
}

/// The family loci of several tables joined by commas (none for an empty name).
fn family_spans(paths: &str) -> Result<HashMap<String, Vec<Iv>>> {
    let mut text = String::new();
    for f in paths.split(',').filter(|f| !f.is_empty()) {
        text += &std::io::read_to_string(lines(f)?).with_context(|| format!("read {f}"))?;
        text.push('\n');
    }
    Ok(spans(&text))
}

/// every `chrom:start-end` token (1-based inclusive) -> 0-based half-open, per chrom
fn spans(text: &str) -> HashMap<String, Vec<Iv>> {
    let mut s: HashMap<String, Vec<Iv>> = HashMap::new();
    for x in text.split_whitespace() {
        let Some((c, r)) = x.rsplit_once(':') else { continue };
        let Some((a, b)) = r.split_once('-') else { continue };
        let num = |t: &str| (!t.is_empty() && t.bytes().all(|b| b.is_ascii_digit())).then(|| t.parse::<i64>().ok()).flatten();
        if let (false, Some(a), Some(b)) = (c.is_empty(), num(a), num(b)) {
            s.entry(c.to_string()).or_default().push((a - 1, b));
        }
    }
    s
}
