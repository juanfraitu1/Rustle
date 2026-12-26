//! `rustle protein-members PREFIX GENOME.fa PROTEINS.faa` (stage `famgtf` with RUSTLE_PROTEIN_MEMBERS; miniprot on PATH): unspliced
//! loci that joined no spliced locus, placed by a translated search (workspace r_annotfam_2026-12-16, lever L3).
//!
//! A locus of PREFIX.gtf whose transcripts are all single-exon and that PREFIX.fam.unspliced.tsv did not join is searched with
//! every protein and its reverse (`miniprot -S`, as stage `bridge`). It joins the gene of its best protein when that score is
//! above the locus's best reversed-protein score, the hit covers >= --cover of the protein, and the gene does not overlap the
//! locus. Proteins are named by gene_id or by a transcript_id of the GTF. Old processed pseudogenes that no longer align to
//! their parent as nucleotides are reached this way (held-out pseudogene -> parent recall 0.326 -> 0.395, 0.90 of new joins
//! supported; annotation level, annotated proteins).
//! Writes PREFIX.fam.protein_members.tsv (unspliced_locus, joined_to, evidence). Nothing else is changed.
use super::transcript_proteins::tool;
use anyhow::{ensure, Context, Result};
use rustle::{create, int, quoted, read_text};
use rustle::types::{HashMap, HashSet};
use std::collections::BTreeMap;
use std::io::Write;

#[derive(clap::Args)]
pub struct Args {
    prefix: String,
    /// with its .fai
    genome: String,
    proteins: String,
    /// default PREFIX.gtf
    #[arg(long)]
    gtf: Option<String>,
    #[arg(long, default_value_t = 4)]
    threads: usize,
    /// share of the protein the hit must cover
    #[arg(long, default_value_t = 0.35)]
    cover: f64,
    /// miniprot's --outs; its defaults (0.99, -N 30) print only a protein's near-best places: a parent of many pseudogenes
    /// reaches few of them, `--outs 0.2 --max-hits 1000` lifts that
    #[arg(long)]
    outs: Option<String>,
    /// miniprot's -N
    #[arg(long)]
    max_hits: Option<String>,
    /// shorter proteins are not searched. With open frames of de novo transcripts as proteins use 250: below it the joins are
    /// chance hits of short frames of non-coding transcripts (A119b: 0.40 of judged joins supported without it)
    #[arg(long, default_value_t = 30)]
    min_protein: usize,
}

struct Locus<'a> {
    chrom: &'a str,
    start: i64,
    end: i64,
    /// every transcript has one exon
    single: bool,
}

/// gene -> locus, and transcript -> gene (every gene_id is also a name of itself)
fn loci(gtf: &str) -> Result<(BTreeMap<&str, Locus<'_>>, HashMap<&str, &str>)> {
    let (mut exons, mut of, mut at) = (HashMap::<&str, usize>::default(), HashMap::default(), BTreeMap::<&str, Locus>::new());
    for l in gtf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || f[2] != "exon" {
            continue;
        }
        let id = |k| quoted(f[8], k).with_context(|| format!("no {k}: {l}"));
        let (g, t, s, e) = (id("gene_id \"")?, id("transcript_id \"")?, int(f[3])? - 1, int(f[4])?);
        *exons.entry(t).or_default() += 1;
        of.insert(t, g);
        let o = at.entry(g).or_insert(Locus { chrom: f[0], start: s, end: e, single: true });
        *o = Locus { chrom: f[0], start: s.min(o.start), end: e.max(o.end), single: true };
    }
    for t in exons.iter().filter(|(_, n)| **n > 1).map(|(t, _)| t) {
        at.get_mut(of[t]).unwrap().single = false;
    }
    of.extend(at.keys().map(|g| (*g, *g)));
    Ok((at, of))
}

/// miniprot's PAF -> locus: (score, gene, cover); the best `rev_` protein of a locus is its floor.
fn choose<'a>(paf: &'a str, of: &HashMap<&str, &'a str>, at: &BTreeMap<&str, Locus>, cover: f64) -> Result<BTreeMap<&'a str, (i64, &'a str, f64)>> {
    let (mut best, mut floor) = (BTreeMap::<&str, (i64, &str, f64)>::new(), HashMap::<&str, i64>::default());
    for l in paf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let Some(score) = f.iter().find_map(|x| x.strip_prefix("AS:i:")).filter(|_| f.len() >= 12 && !l.starts_with('#')) else { continue };
        let (score, u) = (int(score)?, f[5]);
        if f[0].starts_with("rev_") {
            let x = floor.entry(u).or_default();
            *x = score.max(*x);
            continue;
        }
        let Some(&g) = of.get(f[0]).filter(|g| **g != u) else { continue };
        let (a, b) = (&at[g], at.get(u).with_context(|| format!("miniprot: unknown locus {u}"))?);
        let c = (int(f[3])? - int(f[2])?) as f64 / int(f[1])? as f64;
        let overlap = a.chrom == b.chrom && a.start < b.end && a.end > b.start;
        if !overlap && c >= cover && best.get(u).is_none_or(|o| (score, g) > (o.0, o.1)) {
            best.insert(u, (score, g, c));
        }
    }
    best.retain(|u, v| v.0 > *floor.get(u).unwrap_or(&0));
    Ok(best)
}

/// Columns of a tab-separated table; a file that is not there has no rows.
fn columns<const N: usize>(path: &str, names: [&str; N]) -> Result<Vec<[String; N]>> {
    if !std::path::Path::new(path).exists() {
        return Ok(vec![]);
    }
    let text = read_text(path)?;
    let mut rows = text.lines().map(|l| l.split('\t').collect::<Vec<_>>());
    let head = rows.next().unwrap_or_default();
    let mut at = [0; N];
    for (a, n) in at.iter_mut().zip(names) {
        *a = head.iter().position(|h| *h == n).with_context(|| format!("{path}: no column {n}"))?;
    }
    rows.map(|r| { ensure!(r.len() == head.len(), "{path}: short row {r:?}"); Ok(at.map(|i| r[i].to_string())) }).collect()
}

/// GENE.p3 -> GENE
fn whole(member: &str) -> &str {
    match member.rsplit_once(".p") {
        Some((g, n)) if !n.is_empty() && n.bytes().all(|c| c.is_ascii_digit()) => g,
        _ => member,
    }
}

pub fn run(a: Args) -> Result<()> {
    let path = a.gtf.clone().unwrap_or_else(|| format!("{}.gtf", a.prefix));
    let text = read_text(&path)?;
    let (at, of) = loci(&text)?;
    let mut joined: HashSet<String> = columns(&format!("{}.fam.unspliced.tsv", a.prefix), ["unspliced_locus"])?.into_iter().map(|[u]| u).collect();
    // loci already in a family of >= 2 (pieces GENE.pK as GENE): family-relations-gtf drops their joins, so they are not searched
    let mingled = columns(&format!("{}.fam.mingled.tsv", a.prefix), ["family", "member"])?;
    let mut size: HashMap<&str, usize> = HashMap::default();
    mingled.iter().for_each(|[f, _]| *size.entry(f).or_default() += 1);
    joined.extend(mingled.iter().filter(|[f, _]| size[f.as_str()] >= 2).map(|[_, m]| whole(m).to_string()));
    let searched: Vec<(&&str, &Locus)> = at.iter().filter(|(g, v)| v.single && !joined.contains(**g)).collect();
    let out = format!("{}.fam.protein_members.tsv", a.prefix);
    let (mut paf, mut n) = (String::new(), 0); // no unjoined single-exon locus: a valid state, an empty table
    if !searched.is_empty() {
        let (fa, faa) = (format!("{out}.loci.fa"), format!("{out}.query.faa"));
        let search = || -> Result<(String, usize)> {
            let genome = rustle::genome::IndexedFasta::open(&a.genome).with_context(|| format!("open {} (+ .fai)", a.genome))?;
            let mut w = create(&fa)?;
            for (g, v) in &searched {
                let s = genome.fetch(v.chrom, v.start, v.end).with_context(|| format!("contig {} is not in {}", v.chrom, a.genome))?;
                writeln!(w, ">{g}\n{}", String::from_utf8_lossy(&s))?;
            }
            w.flush()?;
            let n = queries(&read_text(&a.proteins)?, &faa, |name, s| of.contains_key(name) && s.len() >= a.min_protein, &['*', '.'])?;
            ensure!(n > 0, "{}: no protein is named by a gene_id or transcript_id of {path}", a.proteins);
            let threads = a.threads.to_string();
            let outs = a.outs.as_ref().map(|x| format!("--outs={x}"));
            let mut args = vec!["-S", "-t", &threads];
            args.extend(outs.as_deref());
            args.extend(a.max_hits.iter().flat_map(|x| ["-N", x.as_str()]));
            args.extend([fa.as_str(), &faa]);
            Ok((tool("miniprot", &args)?, n))
        };
        let r = search();
        let _ = (std::fs::remove_file(&fa), std::fs::remove_file(&faa));
        (paf, n) = r?;
    }
    let new = choose(&paf, &of, &at, a.cover)?;
    let rows: String = new.iter().map(|(u, (sc, g, c))| format!("{u}\t{g}\tcover {c:.3}, score {sc}\n")).collect();
    rustle::put_file(&out, &format!("unspliced_locus\tjoined_to\tevidence\n{rows}"))?;
    let genes: HashSet<&str> = new.values().map(|v| v.1).collect();
    println!("protein_members: {} of {} unjoined unspliced loci joined to {} genes ({n} proteins) -> {out}", new.len(), searched.len(), genes.len());
    Ok(())
}

/// Every wanted protein of a FASTA text (`trim` off its end) and its reverse, `rev_NAME`, into `path`; the number of proteins.
pub(super) fn queries(text: &str, path: &str, want: impl Fn(&str, &str) -> bool, trim: &[char]) -> Result<usize> {
    let (mut w, mut n) = (create(path)?, 0);
    for rec in text.strip_prefix('>').unwrap_or(text).split("\n>") {
        let (head, body) = rec.split_once('\n').unwrap_or((rec, ""));
        let (name, s) = (head.split_whitespace().next().unwrap_or(""), body.lines().map(str::trim).collect::<String>());
        let s = s.trim_end_matches(trim);
        if want(name, s) {
            writeln!(w, ">{name}\n{s}\n>rev_{name}\n{}", s.chars().rev().collect::<String>())?;
            n += 1;
        }
    }
    w.flush()?;
    Ok(n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn best_protein_above_the_reversed_floor_outside_the_locus() {
        let l = |chrom, start, end| Locus { chrom, start, end, single: true };
        let at = BTreeMap::from([("A", l("c", 0, 100)), ("B", l("c", 50, 80)), ("U", l("d", 0, 500)), ("V", l("c", 60, 70))]);
        let of = HashMap::from_iter([("A", "A"), ("tB", "B")]);
        let p = |q, u, s, e, sc| format!("{q}\t100\t{s}\t{e}\t+\t{u}\t500\t0\t300\t90\t100\t0\tAS:i:{sc}\n");
        let paf = p("A", "U", 0, 90, 200) + &p("tB", "U", 0, 90, 150) + &p("rev_A", "U", 0, 90, 60) + &p("A", "V", 0, 90, 300) + "junk\n";
        assert_eq!(choose(&paf, &of, &at, 0.35).unwrap(), BTreeMap::from([("U", (200, "A", 0.9))]), "V overlaps A: no join");
        assert!(choose(&p("A", "U", 0, 30, 200), &of, &at, 0.35).unwrap().is_empty());
        assert!(choose(&(p("A", "U", 0, 90, 50) + &p("rev_tB", "U", 0, 90, 60)), &of, &at, 0.35).unwrap().is_empty());
        assert_eq!((whole("G.1.p12"), whole("G.p"), whole("G.px")), ("G.1", "G.p", "G.px"));
    }
}
