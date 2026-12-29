//! `rustle usage`: differential isoform and junction usage from a multi-sample run, in one call, and its steps one by one.
use anyhow::{Context, Result};
use clap::{Args, Parser, Subcommand};
use indexmap::IndexMap;
use std::collections::HashMap;
use std::path::Path;

use crate::bam_tables::{eq_classes::{load_ties, Band, Ties}, hap::{collect::Rules, report}, psi::psi_bunches};
use stats::die;

mod haplotypes;
mod junctions;
mod plot;
pub mod stats;

const FILES: &str = "\
PREFIX      of `rustle_pipeline.sh all --bam a.bam,b.bam,... --samples A,B,... --out PREFIX`: reads PREFIX.counts.tsv,
            PREFIX.final.gtf (else PREFIX.gtf) and, for the junction level, PREFIX.molecules.tsv (the score table).
DESIGN      first line `sample condition [bam] [covariate ...]`, then one line per library; sample = a column of
            PREFIX.counts.tsv. With the bam column the junction level runs too. With covariate columns (say donor, for a paired
            design; numbers enter as numbers, anything else as categories) every usage test is `glm`, else `test`.

Per contrast, in OUT_DIR:
    transcripts.B_vs_A.table.tsv   the tested transcripts x libraries: the table the standard packages take
                                   (bench/dtu/standard_tools.R runs satuRn, DRIMSeq, DEXSeq, edgeR on it)
    transcripts.B_vs_A.tsv         p-values, FDR and usage difference (B - A) per transcript; shares_reads_with = on a call, other
                                   genes with a call that >= 0.2 of this gene's reads fit equally well (a label: look at both genes)
    transcripts.B_vs_A.genes.tsv   per gene: Simes over its transcripts, BH over genes (gene_FDR), top transcript
    transcripts.B_vs_A.volcano.svg usage difference against the FDR of the calls
    junctions.B_vs_A.table.tsv     the same shape for junctions: unit = intron at a splice site, \"gene\" = the site
    junctions.B_vs_A.tsv           per unit: counts, PSI difference, Fisher, rMATS (with --rmats) and, for sites that keep
                                   >= 2 units, the usage test (usage_pval, usage_FDR, usage_empirical_FDR)
    haplotypes.B_vs_A.{counts,table}.tsv, .tsv   with --haplotypes: junction usage per phased haplotype
Once per run:
    junctions/SAMPLE.introns.tsv   reads per intron and library (made once, then reused while it is newer than the BAM, the GTF and the score table)
    transcripts.joint.{table,tsv,genes.tsv}      with >= 3 conditions: all at once, F-test (read regular_FDR)
    leafcutter_perind_numers.counts.gz, leafcutter_groups.txt   with the bam column: leafcutter_ds input, all libraries

A call = FDR <= 0.05 and |difference| >= 0.1. The FDR is the empirical one from 500 tests on, as in satuRn; with two libraries a
side that step left no call on tissue data (register rows 2308, 2323). When it keeps calls in
less than a quarter (or none) of >= 10 genes that pass plain FDR, the log says so and RESULT.tsv.warning is written (rows 2342 / 2349 /
2679); calls and tables are the same with --no-warn.
A folder named like a step (`test`, `gene`, ...) as PREFIX: write ./test.";

#[derive(Parser)]
#[command(name = "rustle usage", about = "Differential isoform and junction usage from a multi-sample run (docs/WALKTHROUGH.md)", after_long_help = FILES, args_conflicts_with_subcommands = true, subcommand_negates_reqs = true)]
struct Cli {
    #[command(subcommand)]
    step: Option<Step>,
    #[command(flatten)]
    run: Option<Run>,
}

#[derive(Args)]
struct Run {
    /// the multi-sample run
    prefix: String,
    /// sample condition [bam] [covariate ...]
    design: String,
    out: String,
    /// condition B against A (difference = B - A); repeatable. Default: every pair, later condition against earlier
    #[arg(long, value_name = "B:A")]
    contrast: Vec<String>,
    #[arg(long, default_value_t = 4)]
    threads: usize,
    /// rMATSexe of an rMATS install: adds its replicate model to the junction table
    #[arg(long, default_value = "")]
    rmats: String,
    /// how reads tied between places count at junctions (placed_w: only where every tied place has the intron)
    #[arg(long, default_value = "placed_w", value_parser = junctions::COLUMNS)]
    col: String,
    /// no warning when the empirical step keeps less than a quarter of the >= 10 genes that pass plain FDR
    #[arg(long)]
    no_warn: bool,
    /// no volcano plot per contrast
    #[arg(long)]
    no_plots: bool,
    /// junction usage per phased haplotype; needs the bam column and libraries of ONE individual (register row 2343)
    #[arg(long)]
    haplotypes: bool,
}

#[derive(Subcommand)]
enum Step {
    /// count table -> the tested transcripts: >= 5 reads in >= 2 libraries, in genes with >= 2 such and >= 10 reads per library
    Prep {
        counts: String,
        table: String,
        /// these columns only, comma-separated
        #[arg(long)]
        samples: Option<String>,
    },
    /// usage test of two groups of libraries, b against a
    Test {
        table: String,
        out: String,
        /// comma-separated libraries
        #[arg(long)]
        a: String,
        #[arg(long)]
        b: String,
        /// OUT.warning when the empirical step keeps less than a quarter of the >= 10 genes that pass plain FDR
        #[arg(long)]
        warn: bool,
    },
    /// count the calls of a result: this program's, or a standard package's
    Calls {
        result: String,
        #[arg(long, default_value = "empirical_FDR")]
        fdr_col: String,
    },
    /// usage test with a design matrix (covariates, pairs, > 2 conditions)
    Glm {
        table: String,
        design: String,
        out: String,
        #[arg(long, value_name = "B:A", conflicts_with = "joint", required_unless_present = "joint")]
        contrast: Option<String>,
        /// every condition against the first at once (F-test)
        #[arg(long)]
        joint: bool,
        #[arg(long)]
        warn: bool,
    },
    /// gene-level summary: Simes over a gene's units, BH over genes
    Gene {
        result: String,
        out: String,
        #[arg(long, default_value = "pval")]
        p_col: String,
    },
    /// plot of a result: usage difference against the FDR
    Volcano {
        result: String,
        /// OUT.svg
        out: String,
        /// auto = empirical_FDR when the result has one, else regular_FDR
        #[arg(long, default_value = "auto")]
        fdr_col: String,
    },
    /// plot of one gene: the share of each of its units per library
    Bars {
        table: String,
        design: String,
        gene_id: String,
        /// OUT.svg
        out: String,
    },
    /// leafcutter_ds input from the per-sample intron tables (SAMPLE=SAMPLE.introns.tsv ...)
    Leafcutter {
        out_prefix: String,
        #[arg(required = true)]
        inputs: Vec<String>,
        #[arg(long, default_value = "placed_w", value_parser = junctions::COLUMNS)]
        col: String,
        #[arg(long)]
        design: Option<String>,
        #[arg(long, default_value_t = 30.0)]
        min_reads: f64,
    },
}

pub fn main(argv: Vec<String>) -> Result<()> {
    let cli = Cli::parse_from(argv);
    match cli.step {
        Some(Step::Prep { counts, table, samples }) => stats::prep(&counts, &table, samples.as_deref()),
        Some(Step::Test { table, out, a, b, warn }) => stats::test(&table, &out, &a, &b, warn),
        Some(Step::Calls { result, fdr_col }) => stats::calls(&result, &fdr_col),
        Some(Step::Glm { table, design, out, contrast, joint, warn }) => stats::glm(&table, &design, &out, contrast.as_deref(), joint, warn),
        Some(Step::Gene { result, out, p_col }) => stats::gene(&result, &out, &p_col),
        Some(Step::Volcano { result, out, fdr_col }) => plot::volcano(&result, &out, &fdr_col)?,
        Some(Step::Bars { table, design, gene_id, out }) => plot::bars(&table, &design, &gene_id, &out)?,
        Some(Step::Leafcutter { out_prefix, inputs, col, design, min_reads }) => stats::leafcutter(&out_prefix, &inputs, &col, design.as_deref(), min_reads),
        None => return run(&cli.run.context("rustle usage PREFIX DESIGN OUT_DIR, or a step (--help)")?),
    }
    Ok(())
}

struct Design {
    /// condition -> its libraries, in file order
    cond: IndexMap<String, Vec<String>>,
    /// library -> BAM, empty without the bam column
    bam: IndexMap<String, String>,
    covariates: Vec<String>,
    /// library -> its covariates' values
    values: HashMap<String, Vec<String>>,
}

fn read_design(path: &str, columns: &[&str]) -> Design {
    let rows = stats::design_rows(path);
    let h: &[String] = rows.first().map_or(&[], |r| r);
    let twice = (1..h.len()).any(|i| h[..i].contains(&h[i]));
    if h.len() < 2 || h[0] != "sample" || h[1] != "condition" || h.iter().skip(3).any(|c| c == "bam") || twice {
        die(format!("usage: {path}: the first line must be `sample condition [bam] [covariate ...]` (bam, when there, third; names once)"));
    }
    let has_bam = h.get(2).is_some_and(|c| c == "bam");
    let from = 2 + has_bam as usize;
    let mut d = Design { cond: IndexMap::new(), bam: IndexMap::new(), covariates: h[from..].to_vec(), values: HashMap::new() };
    for r in &rows[1..] {
        if r.len() != h.len() {
            die(format!("usage: {path}: line `{}` has {} fields, the header {}", r.join(" "), r.len(), h.len()));
        }
        if !columns.contains(&r[0].as_str()) {
            die(format!("usage: {path}: sample {} is not a column of the count table ({})", r[0], columns.join(", ")));
        }
        if d.values.insert(r[0].clone(), r[from..].to_vec()).is_some() {
            die(format!("usage: {path}: sample {} is listed twice", r[0]));
        }
        d.cond.entry(r[1].clone()).or_default().push(r[0].clone());
        if has_bam {
            if !Path::new(&format!("{}.bai", r[2])).exists() {
                die(format!("usage: {path}: no {}.bai (the BAM of {} must exist and be indexed)", r[2], r[0]));
            }
            d.bam.insert(r[0].clone(), r[2].clone());
        }
    }
    d
}

fn contrasts(wanted: &[String], cond: &IndexMap<String, Vec<String>>) -> Vec<(String, String)> {
    let names: Vec<&String> = cond.keys().collect();
    let pairs: Vec<(String, String)> = if wanted.is_empty() {
        (0..names.len()).flat_map(|i| (i + 1..names.len()).map(move |j| (j, i))).map(|(j, i)| (names[j].clone(), names[i].clone())).collect()
    } else {
        let bad = |c: &str| die(format!("usage: --contrast {c}: write B:A with two of the design's conditions ({})", cond.keys().cloned().collect::<Vec<_>>().join(", ")));
        wanted.iter().map(|c| c.split_once(':').filter(|(b, a)| a != b && cond.contains_key(*a) && cond.contains_key(*b)).map_or_else(|| bad(c), |(b, a)| (b.into(), a.into()))).collect()
    };
    for (b, a) in &pairs {
        if cond[b].len() + cond[a].len() < 3 {
            die(format!("usage: contrast {b}:{a} has one library a side: no replicate variance, no test"));
        }
    }
    pairs
}

/// The checkout: that of the driver that started this command ($RUSTLE_DRIVER), else the one this program was built in.
fn checkout() -> String {
    std::env::var("RUSTLE_DRIVER").ok().and_then(|d| Some(Path::new(&d).parent()?.parent()?.display().to_string())).unwrap_or_else(|| env!("CARGO_MANIFEST_DIR").into())
}

/// Reads per intron of one library, made once; `scores` = the score table read last (the pooled one serves every library).
fn intron_table(a: &Run, gtf: &str, sample: &str, bam: &str, scores: &mut Option<(String, Ties)>) -> Result<String> {
    let dump = format!("{}/junctions/{sample}.introns.tsv", a.out);
    let tables = [format!("{}.molecules.tsv", a.prefix), format!("{bam}.as_table.tsv")];
    let ties = tables.iter().find(|t| Path::new(t).exists());
    if !rustle::up_to_date(&dump, &[gtf, bam, ties.map_or("", |t| t)]) {
        let Some(ties) = ties else {
            die(format!("usage: no score table {} or {} (the pooled run writes the first; `rustle as-table --bam` the second)", tables[0], tables[1]))
        };
        println!("== {sample}: reads per intron");
        let band = Band { window: 10.0, ratio: None };
        if scores.as_ref().is_none_or(|s| s.0 != *ties) {
            *scores = Some((ties.clone(), load_ties(ties, band)?));
        }
        psi_bunches(gtf, bam, &scores.as_ref().unwrap().1, &format!("{}/junctions/{sample}.psi.tsv", a.out), band, 3, a.threads, None, Some(&dump))?;
    }
    Ok(dump)
}

/// The haplotypes stage's phasing of one library -> its prefix.
fn phase(a: &Run, gtf: &str, sample: &str, bam: &str) -> Result<String> {
    let prefix = format!("{}/haplotypes/{sample}", a.out);
    let fam = Some(format!("{}.fam.loci.tsv", a.prefix)).filter(|f| Path::new(f).exists()).unwrap_or_default();
    if !["usage", "genes"].iter().all(|x| rustle::up_to_date(&format!("{prefix}.hap.{x}.tsv"), &[gtf, bam, &fam])) {
        let rules = Rules { link: rustle::env_parse("HAP_LINK", 3), link_share: rustle::env_parse("HAP_LINK_SHARE", 0.8), max_subs: rustle::env_parse("HAP_MAX_SUBS", 0.0), indels: false, min_alt: 5, share_lo: 0.2, cap: 2000.0 };
        report::report(&report::Args { gtf: gtf.into(), bam: bam.into(), prefix: prefix.clone(), threads: a.threads, fam, extra: true, fasta: String::new(), one_copy: String::new(), keep_clean_third: false, rules })?;
    }
    Ok(prefix)
}

fn run(a: &Run) -> Result<()> {
    let out = &a.out;
    let counts = format!("{}.counts.tsv", a.prefix);
    if !Path::new(&counts).exists() {
        die(format!("usage: no {counts}: run `rustle_pipeline.sh all --bam a.bam,b.bam --samples A,B --out {}` first", a.prefix));
    }
    // written beside the count table when tied reads are shared; an older run has none and its results no such column
    let shared = format!("{}.counts.shared.tsv", a.prefix);
    let label = |result: &str| if Path::new(&shared).exists() { stats::label_shared(result, &shared) };
    let mut head = String::new();
    std::io::BufRead::read_line(&mut rustle::open_text(&counts)?, &mut head)?;
    let d = read_design(&a.design, &head.trim_end_matches('\n').split('\t').skip(2).collect::<Vec<_>>());
    let pairs = contrasts(&a.contrast, &d.cond);
    if a.haplotypes && d.bam.is_empty() {
        die("usage: --haplotypes needs the bam column in the design".into());
    }
    let gtf = ["final.gtf", "gtf"].iter().map(|x| format!("{}.{x}", a.prefix)).find(|g| Path::new(g).exists());
    if gtf.is_none() && !d.bam.is_empty() {
        die(format!("usage: no {0}.final.gtf or {0}.gtf for the junction level", a.prefix));
    }
    let gtf = gtf.unwrap_or_default();
    for (sub, wanted) in [("", true), ("/junctions", !d.bam.is_empty()), ("/haplotypes", a.haplotypes)] {
        if wanted {
            std::fs::create_dir_all(format!("{out}{sub}")).with_context(|| format!("create {out}{sub}"))?;
        }
    }
    // sample, condition and, with `values`, the covariates: what glm and leafcutter read
    let write_design = |path: &str, values: bool| {
        let line = |s: &str, c: &str, v: &[String]| [&[s.to_string(), c.to_string()][..], if values { v } else { &[] }].concat().join(" ") + "\n";
        let rows = d.cond.iter().flat_map(|(c, ss)| ss.iter().map(move |s| (s, c)));
        rustle::put_file(path, &(line("sample", "condition", &d.covariates) + &rows.map(|(s, c)| line(s, c, &d.values[s])).collect::<String>()))
    };
    let model = format!("{out}/design.model.tsv");
    let covariates = !d.covariates.is_empty();
    if covariates {
        write_design(&model, true)?;
        println!("design with covariates ({}): the usage tests are `rustle usage glm` on {model}", d.covariates.join(", "));
    }
    let (mut tx, mut dumps) = (vec![], HashMap::new());
    if !d.bam.is_empty() {
        tx = junctions::transcripts(&gtf)?;
        let mut scores = None;
        for (s, bam) in &d.bam {
            dumps.insert(s, junctions::load_dump(&intron_table(a, &gtf, s, bam, &mut scores)?, &a.col)?);
        }
    }
    for (b, c) in &pairs {
        let (la, lb) = (d.cond[c].join(","), d.cond[b].join(","));
        let all = format!("{la},{lb}");
        // the usage test of this contrast: two groups or, with covariates, the design matrix (same columns)
        let test = |table: &str, result: &str, warn: bool| {
            if covariates {
                stats::glm(table, &model, result, Some(&format!("{b}:{c}")), false, warn)
            } else {
                stats::test(table, result, &la, &lb, warn)
            }
        };
        println!("== {b} against {c}: transcripts");
        let t = format!("{out}/transcripts.{b}_vs_{c}");
        stats::prep(&counts, &format!("{t}.table.tsv"), Some(&all));
        test(&format!("{t}.table.tsv"), &format!("{t}.tsv"), !a.no_warn);
        stats::gene(&format!("{t}.tsv"), &format!("{t}.genes.tsv"), "pval");
        label(&format!("{t}.tsv"));
        if !a.no_plots {
            plot::volcano(&format!("{t}.tsv"), &format!("{t}.volcano.svg"), "auto")?;
        }
        println!("standard packages on the same tables, e.g.: Rscript {}/bench/dtu/standard_tools.R saturn {t}.table.tsv {t}.saturn.tsv {la} {lb}", checkout());
        if d.bam.is_empty() {
            continue;
        }
        println!("== {b} against {c}: junctions");
        let groups = [c, b].map(|x| d.cond[x].iter().map(|s| &dumps[s]).collect::<Vec<_>>());
        junctions::contrast(&tx, &groups, &all.replace(',', "\t"), &a.col, &a.rmats, &format!("{out}/junctions.{b}_vs_{c}"), |table, result| test(table, result, false))?;
        if a.haplotypes {
            println!("== {b} against {c}: junctions per haplotype (the libraries must be of one individual)");
            let h = format!("{out}/haplotypes.{b}_vs_{c}");
            let libs = d.cond[c].iter().chain(&d.cond[b]).map(|s| Ok((s.as_str(), phase(a, &gtf, s, &d.bam[s])?))).collect::<Result<Vec<_>>>()?;
            if haplotypes::table(&format!("{h}.counts.tsv"), &tx, &libs)? == 0 {
                println!("no gene has two haplotypes matched in every library: no per-haplotype test for this contrast");
                continue;
            }
            stats::prep(&format!("{h}.counts.tsv"), &format!("{h}.table.tsv"), None);
            test(&format!("{h}.table.tsv"), &format!("{h}.tsv"), !a.no_warn);
        }
    }
    let everyone: Vec<&str> = d.cond.values().flatten().map(String::as_str).collect();
    if d.cond.len() >= 3 {
        println!("== all {} conditions at once: transcripts (F-test, read regular_FDR)", d.cond.len());
        let t = format!("{out}/transcripts.joint");
        if !covariates {
            write_design(&model, false)?;
        }
        stats::prep(&counts, &format!("{t}.table.tsv"), Some(&everyone.join(",")));
        stats::glm(&format!("{t}.table.tsv"), &model, &format!("{t}.tsv"), None, true, false);
        stats::gene(&format!("{t}.tsv"), &format!("{t}.genes.tsv"), "pval");
        label(&format!("{t}.tsv"));
    }
    if !d.bam.is_empty() {
        println!("== leafcutter input (all libraries)");
        let groups = format!("{out}/leafcutter.design.tsv");
        write_design(&groups, false)?;
        let inputs: Vec<String> = everyone.iter().map(|s| format!("{s}={out}/junctions/{s}.introns.tsv")).collect();
        stats::leafcutter(&format!("{out}/leafcutter"), &inputs, &a.col, Some(&groups), 30.0);
    }
    Ok(())
}
