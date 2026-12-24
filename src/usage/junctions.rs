//! The junction level of `rustle usage`: the units of a contrast from the libraries' intron tables, Fisher's test, rMATS's
//! model through its own program (docs/PREREG_differential_usage_2026-12-10.md, row 2309).
//!
//! Unit = an intron at one of its sites (donor or acceptor) where the site has >= 2 introns with reads; inclusion = the intron's
//! reads, exclusion = the other introns' reads at that site. Tested: >= 10 reads at the site in every library and >= 5 reads of
//! the intron in >= 2 libraries (without it most units are single stray reads).
use super::stats::{bh, Intron, FDR, MIN_DIFF};
use crate::bam_tables::hap_report::fisher_p;
use crate::bam_tables::recurrence::py_sum;
use crate::utilities::one_read::pyrepr;
use anyhow::{ensure, Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use rustle::{int, put_file, quoted};
use std::collections::{BTreeSet, HashMap};
use std::fmt::Write as _;
use std::io::BufRead as _;

const MIN_READS: i64 = 10;
const MIN_INTRON: i64 = 5;
const MIN_INTRON_LIBS: usize = 2;
pub const COLUMNS: [&str; 4] = ["placed", "max", "placed_w", "max_w"];

pub type Dump = HashMap<Intron, i64>;

/// One count column of `psi-bunches --introns`.
pub fn load_dump(path: &str, column: &str) -> Result<Dump> {
    let k = 4 + COLUMNS.iter().position(|c| *c == column).unwrap();
    let mut out = Dump::new();
    for l in rustle::open_text(path)?.lines().skip(1) {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() == 8, "{path}: line `{l}` has {} fields, not 8", f.len());
        out.insert((f[0].into(), f[1].into(), int(f[2])?, int(f[3])?), int(f[k])?);
    }
    Ok(out)
}

pub struct Tx {
    pub chrom: String,
    pub strand: String,
    pub gene: String,
    pub exons: Vec<(i64, i64)>,
}

/// The transcripts of a GTF by their exon lines, in file order, exons sorted.
pub fn transcripts(gtf: &str) -> Result<Vec<Tx>> {
    let mut out: IndexMap<(String, String), Tx> = IndexMap::new(); // an id can recur on another contig
    for l in rustle::open_text(gtf)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            let attr = |k: &str| quoted(f[8], k).with_context(|| format!("{gtf}: an exon line without {k}: {l}"));
            let key = (f[0].to_string(), attr("transcript_id \"")?.to_string());
            let gene = attr("gene_id \"")?;
            let t = out.entry(key).or_insert_with(|| Tx { chrom: f[0].into(), strand: f[6].into(), gene: gene.into(), exons: vec![] });
            t.exons.push((int(f[3])?, int(f[4])?));
        }
    }
    let mut out: Vec<Tx> = out.into_values().collect();
    out.iter_mut().for_each(|t| t.exons.sort_unstable());
    Ok(out)
}

/// intron (last base of an exon, base before the next) -> the first transcript's gene
fn intron_genes(tx: &[Tx]) -> HashMap<Intron, &str> {
    let mut out = HashMap::new();
    for t in tx {
        let strands: &[&str] = if t.strand == "." { &["+", "-"] } else { &[&t.strand] }; // the dump's strand is the read's
        for (a, b) in rustle::introns_of(&t.exons) {
            for s in strands {
                out.entry((t.chrom.clone(), s.to_string(), a, b - 1)).or_insert(t.gene.as_str());
            }
        }
    }
    out
}

struct Unit {
    intron: Intron,
    donor: bool,
    site: usize,
    gene: String,
    inc: [Vec<i64>; 2], // per group and library
    skip: [Vec<i64>; 2],
}

impl Unit {
    fn anchor(&self) -> &'static str {
        if self.donor { "donor" } else { "acceptor" }
    }
    fn psi(&self, g: usize) -> f64 {
        py_sum(self.inc[g].iter().zip(&self.skip[g]).map(|(i, s)| *i as f64 / (i + s) as f64)) / self.inc[g].len() as f64
    }
}

fn site_position(k: &Intron, donor: bool) -> i64 {
    if donor == (k.1 == "+") { k.2 } else { k.3 }
}

fn units(groups: &[Vec<&Dump>; 2], genes: &HashMap<Intron, &str>) -> (Vec<Unit>, (i64, i64)) {
    let flat: Vec<&Dump> = groups.iter().flatten().copied().collect();
    let introns: BTreeSet<&Intron> = flat.iter().flat_map(|d| d.keys()).collect(); // sorted: the same row order every run (row 2351)
    let mut sites: IndexMap<(&str, &str, bool, i64), Vec<&Intron>> = IndexMap::new();
    for &k in &introns {
        for donor in [true, false] {
            sites.entry((&k.0, &k.1, donor, site_position(k, donor))).or_default().push(k);
        }
    }
    // the dump's coordinates against the GTF's: whichever convention matches more introns, the first of equals
    let gene_at = |k: &Intron, o: (i64, i64)| genes.get(&(k.0.clone(), k.1.clone(), k.2 + o.0, k.3 + o.1)).copied();
    let (mut off, mut most) = ((0, 0), 0);
    for o in [(0, 0), (1, 0), (0, 1), (1, 1), (-1, 0), (0, -1)] {
        let n = introns.iter().take(20000).filter(|k| gene_at(k, o).is_some()).count();
        if n > most {
            (off, most) = (o, n);
        }
    }
    let mut out = vec![];
    for (site, ((_, _, donor, _), ks)) in sites.iter().enumerate() {
        let count = |k: &Intron| groups.each_ref().map(|g| g.iter().map(|d| d.get(k).copied().unwrap_or(0)).collect::<Vec<i64>>());
        let counts: Vec<[Vec<i64>; 2]> = ks.iter().map(|k| count(k)).collect();
        let total = [0, 1].map(|g| (0..groups[g].len()).map(|j| counts.iter().map(|c| c[g][j]).sum()).collect::<Vec<i64>>());
        let seen = counts.iter().filter(|c| c.iter().flatten().any(|v| *v != 0)).count();
        if total.iter().flatten().any(|t| *t < MIN_READS) || seen < 2 {
            continue;
        }
        let first = ks.iter().find_map(|k| gene_at(k, off)).unwrap_or(".");
        for (k, inc) in ks.iter().zip(counts) {
            if inc.iter().flatten().filter(|v| **v >= MIN_INTRON).count() < MIN_INTRON_LIBS {
                continue;
            }
            let skip = [0, 1].map(|g| total[g].iter().zip(&inc[g]).map(|(t, i)| t - i).collect());
            out.push(Unit { intron: (*k).clone(), donor: *donor, site, gene: gene_at(k, off).unwrap_or(first).to_string(), inc, skip });
        }
    }
    (out, off)
}

fn list(v: &[i64]) -> String {
    v.iter().map(i64::to_string).collect::<Vec<_>>().join(",")
}

/// rMATS's likelihood-ratio test (rMATSexe -c 0.0001) with the libraries of a group as replicates.
fn rmats(exe: &str, units: &[Unit], out: &str) -> Result<Vec<f64>> {
    let mut text = String::from("ID\tIJC_SAMPLE_1\tSJC_SAMPLE_1\tIJC_SAMPLE_2\tSJC_SAMPLE_2\tIncFormLen\tSkipFormLen\n");
    for (i, u) in units.iter().enumerate() {
        writeln!(text, "{i}\t{}\t{}\t{}\t{}\t1\t1", list(&u.inc[0]), list(&u.skip[0]), list(&u.inc[1]), list(&u.skip[1]))?;
    }
    let (fin, fout) = (format!("{out}.in"), format!("{out}.out"));
    std::fs::write(&fin, text).with_context(|| format!("write {fin}"))?;
    let lib = std::path::Path::new(exe).parent().unwrap_or(std::path::Path::new("")).join("../../lib");
    let st = std::process::Command::new(exe).args(["-i", &fin, "-t", "16", "-o", &fout, "-c", "0.0001"]).env("LD_LIBRARY_PATH", lib).stdout(std::process::Stdio::null()).status().with_context(|| format!("start {exe}"))?;
    ensure!(st.success(), "{exe} failed on {fin}");
    let mut p = vec![f64::NAN; units.len()];
    let mut n = 0;
    for l in std::fs::read_to_string(&fout).with_context(|| format!("read {fout}"))?.lines().skip(1) {
        let (id, v) = l.split_once('\t').zip(l.rsplit_once('\t')).map(|(a, b)| (a.0, b.1)).with_context(|| format!("{fout}: line `{l}`"))?;
        *p.get_mut(id.parse::<usize>()?).with_context(|| format!("{fout}: unknown row {id}"))? = v.parse().with_context(|| format!("{fout}: no p-value in `{l}`"))?;
        n += 1;
    }
    ensure!(n == units.len(), "{fout}: {n} rows for {} units", units.len());
    Ok(p)
}

/// The columns of the usage test joined to the units, in OUT.tsv.
const USAGE: [&str; 3] = ["pval", "regular_FDR", "empirical_FDR"];

/// Contrast of group 1 against group 0 -> OUT.tsv, OUT.table.tsv (units of sites that keep >= 2, "gene" = the site) and, through
/// `test(TABLE, RESULT)`, the usage test's columns in OUT.tsv (nan where the site kept one unit).
pub fn contrast(tx: &[Tx], groups: &[Vec<&Dump>; 2], names: &str, column: &str, exe: &str, out: &str, test: impl Fn(&str, &str)) -> Result<()> {
    let (units, off) = units(groups, &intron_genes(tx));
    let (tsv, table) = (format!("{out}.tsv"), format!("{out}.table.tsv"));
    let have = !exe.is_empty() && std::path::Path::new(exe).exists();
    let pr = if have { rmats(exe, &units, &tsv)? } else { vec![f64::NAN; units.len()] };
    let sum = |v: &[i64]| v.iter().sum::<i64>() as u64;
    let pf: Vec<f64> = units.par_iter().map(|u| fisher_p(sum(&u.inc[0]), sum(&u.skip[0]), sum(&u.inc[1]), sum(&u.skip[1]))).collect();
    let (qr, qf) = (bh(&pr), bh(&pf));
    let num = |v: f64| if v.is_nan() { "nan".to_string() } else { pyrepr(v) };
    let mut head = String::from("chrom\tstrand\tstart\tend\tanchor\tgene_id\tinc_a\tskip_a\tinc_b\tskip_b\tpsi_diff\tp_rmats\tfdr_rmats\tp_fisher\tfdr_fisher");
    let (mut lines, mut n) = (vec![], [0; 3]);
    for (i, u) in units.iter().enumerate() {
        let d = u.psi(1) - u.psi(0);
        n[0] += (qr[i] <= FDR && d.abs() >= MIN_DIFF) as usize;
        n[1] += (qf[i] <= FDR && d.abs() >= MIN_DIFF) as usize;
        n[2] += (qf[i] <= FDR && d.abs() >= 0.3) as usize;
        let (k, rounded) = (&u.intron, format!("{d:.4}").parse::<f64>()?); // Python's round(d, 4)
        lines.push(format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            k.0, k.1, k.2, k.3, u.anchor(), u.gene, list(&u.inc[0]), list(&u.skip[0]), list(&u.inc[1]), list(&u.skip[1]), num(rounded), num(pr[i]), num(qr[i]), num(pf[i]), num(qf[i])
        ));
    }
    let write = |head: &str, lines: &[String]| put_file(&tsv, &(head.to_string() + "\n" + &lines.iter().map(|l| l.clone() + "\n").collect::<String>()));
    write(&head, &lines)?; // kept when the test below ends the run
    let t = units.len();
    println!("{tsv}: column {column}, coordinate offset {off:?}, units tested {t}, in a GTF gene {}", units.iter().filter(|u| u.gene != ".").count());
    if !have {
        println!("    no rMATSexe at '{exe}': rMATS columns are nan");
    }
    for (name, n) in ["rmats", "fisher", "fisher03"].iter().zip(n).skip(!have as usize) {
        println!("    calls {name}: {n} = {:.5}", n as f64 / t.max(1) as f64);
    }

    let mut per_site: HashMap<usize, usize> = HashMap::new();
    units.iter().for_each(|u| *per_site.entry(u.site).or_default() += 1);
    let id = |u: &Unit| format!("{}:{}:{}:{}:{}", u.intron.0, u.intron.1, u.intron.2, u.intron.3, u.anchor());
    let (mut text, mut kept) = (format!("transcript_id\tgene_id\t{names}\n"), 0);
    for u in units.iter().filter(|u| per_site[&u.site] >= 2) {
        let counts = list(&[&u.inc[0][..], &u.inc[1][..]].concat()).replace(',', "\t");
        writeln!(text, "{}\t{}|{}|{}|{}\t{counts}", id(u), u.intron.0, u.intron.1, u.anchor(), site_position(&u.intron, u.donor))?;
        kept += 1;
    }
    put_file(&table, &text)?;
    println!("junction_table: {kept} of {t} units in sites with >= 2 units");

    let result = format!("{out}.usage.tmp");
    test(&table, &result);
    let (h, rows) = super::stats::load_result(&result);
    let cols = USAGE.map(|c| super::stats::col(&h, c, &result));
    let by: HashMap<&str, String> = rows.iter().map(|r| (r[0].as_str(), cols.map(|c| r[c].as_str()).join("\t"))).collect();
    head += "\tusage_pval\tusage_FDR\tusage_empirical_FDR";
    for (l, u) in lines.iter_mut().zip(&units) {
        *l += "\t";
        *l += by.get(id(u).as_str()).map_or("nan\tnan\tnan", String::as_str);
    }
    write(&head, &lines)?;
    std::fs::remove_file(&result).with_context(|| format!("remove {result}"))
}
