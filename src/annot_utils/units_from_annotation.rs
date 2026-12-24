//! `rustle units-from-annotation ANNOT.gff GTF > list.tsv`: the GUIDED detector of `copy-assign --bridge-regroup f1units
//! --bridge-units-list`: which transcripts of an assembled GTF are fusions of two annotated genes, and where to cut them.
//!
//!   * GENES = the `gene` / `pseudogene` / `ncRNA_gene` records of ANNOT.gff (GFF3 with ID / Parent / Name / description, NCBI
//!     RefSeq style); a gene's exons are the union of every `exon` record whose Parent chain (<= 8 levels) reaches it, merged
//!     where they overlap or abut; a record without exons is dropped, and so is a readthrough gene (the fusions, not their
//!     parts): `--readthrough labels` (default) = an attribute of the GENE record contains `readthrough` (RefSeq description,
//!     GENCODE tag=readthrough_gene); `structural` = a transcript joins exons of two separate, non-small-RNA genes (opt-in:
//!     GENCODE recall 0.757, RefSeq 0.828, register 1492); `both`; `--readthrough-list FILE` always.
//!   * For every SPLICED transcript T of GTF (>= 2 exons): G(T) = the genes on T's strand whose exon union shares >= 1 base with
//!     an exon of T; E_g = the indices of T's exons they overlap; the index intervals [min E_g, max E_g] are merged where they
//!     overlap (a gene nested in another's interval, or two models over the same exons, are one block and never cut).
//!   * T has >= 2 blocks: between two consecutive blocks the cut is the WIDEST intron between the last exon of the upstream block
//!     and the first exon of the downstream one (ties: the first in genomic order). T with one block but >= 2 genes is
//!     UNCUTTABLE (shared exons or nested genes) and goes to the side report, never to the list.
//!
//! stdout (or `--out FILE`): `tid chrom strand junctions label gene`, junctions `S-E;S-E` (1-based closed introns, genomic
//! order). ANNOT.gff and GTF may be gzipped. With nothing to cut the list is HEADER-ONLY, exit 0 and a note on stderr;
//! `copy-assign --bridge-units-list` refuses such a list, so a per-sample loop passes the flag only when the list has a row.
//! `--replace-genes FILE`: curated gene records that REPLACE a same-named record or are added: `name chrom strand exons`,
//! exons `S-E,S-E` 1-based closed. Until 2026-12-24 tools/units_from_annotation.py, same output bytes.

use super::Iv;
use anyhow::{Context, Result};
use indexmap::IndexMap;
use rustle::{gtf_attr, int, merge_ivs, open_text};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::{BufRead, Write};

#[derive(clap::Args)]
pub struct Args {
    gff: String,
    gtf: String,
    /// comma list: only these contigs of both files
    #[arg(long, default_value = "")]
    contigs: String,
    /// curated gene records: name, chrom, strand, exons S-E,S-E (1-based closed)
    #[arg(long, default_value = "")]
    replace_genes: String,
    #[arg(long, default_value = "ann:")]
    label_prefix: String,
    /// one row per uncuttable transcript: tid chrom strand genes reason
    #[arg(long, default_value = "")]
    report: String,
    #[arg(long, default_value = "")]
    out: String,
    #[arg(long, default_value = "labels", value_parser = ["labels", "structural", "both"])]
    readthrough: String,
    /// gene IDs or names that are always readthrough genes
    #[arg(long, default_value = "")]
    readthrough_list: String,
    /// cut private-to-shared exon introns (register 1496)
    #[arg(long)]
    cut_shared_exon: bool,
    /// dropped readthrough genes: gene, reason
    #[arg(long, default_value = "")]
    readthrough_report: String,
}

const SMALL_RNA: [&str; 10] = ["mirna", "snorna", "snrna", "scarna", "trna", "rrna", "misc_rna", "y_rna", "vault_rna", "vaultrna"];

fn is_gene(t: &str) -> bool {
    matches!(t, "gene" | "pseudogene" | "ncRNA_gene")
}

/// the first non-empty value of KEY=VALUE in a GFF3 attribute column
fn attr<'a>(a: &'a str, keys: &[&str]) -> Option<&'a str> {
    a.split(';').find_map(|x| x.split_once('=').filter(|(k, v)| !v.is_empty() && keys.contains(k)).map(|x| x.1))
}

#[derive(Clone)]
struct Gene {
    id: String, // name|start
    name: String,
    chrom: String,
    strand: String,
    ex: Vec<Iv>, // merged, 0-based half-open
}

impl Gene {
    fn lo(&self) -> i64 {
        self.ex[0].0
    }
    fn hi(&self) -> i64 {
        self.ex[self.ex.len() - 1].1
    }
}

type Contigs = Option<HashSet<String>>;

fn columns(path: &str, contigs: &Contigs, mut f: impl FnMut(&[&str]) -> Result<()>) -> Result<()> {
    for l in open_text(path)?.lines() {
        let l = l?;
        let c: Vec<&str> = l.split('\t').collect();
        if !l.starts_with('#') && c.len() >= 9 && contigs.as_ref().is_none_or(|k| k.contains(c[0])) {
            f(&c).with_context(|| format!("{path}: {l}"))?;
        }
    }
    Ok(())
}

/// The non-readthrough gene records with exons, in file order, and the dropped ones {name|start: reason}. Readthrough genes
/// (register 1492): `labels` = any attribute value of the gene record contains `readthrough`; `structural` = a transcript of
/// the gene has an intron from an exon of gene A to an exon of gene B (same strand, A and B do not overlap, neither a small
/// RNA: exon union >= 200 bp and biotype not in SMALL_RNA); `listed` = gene IDs / names always dropped.
fn read_genes(gff: &str, contigs: &Contigs, mode: &str, listed: &HashSet<String>) -> Result<(Vec<Gene>, IndexMap<String, String>)> {
    let (mut ftype, mut parent): (HashMap<String, String>, HashMap<String, String>) = Default::default();
    let mut exons: IndexMap<String, Vec<Iv>> = IndexMap::new();
    let mut labelled: HashSet<String> = HashSet::new(); // a gene is labelled by its OWN record only (register 1493)
    let mut records: Vec<(String, Gene, String)> = Vec::new(); // ID, gene, biotype
    columns(gff, contigs, |f| {
        let (id, up) = (attr(f[8], &["ID"]), attr(f[8], &["Parent"]).map(|p| p.split(',').next().unwrap().to_string()));
        let hit = f[8].to_lowercase().contains("readthrough");
        if let Some(id) = id {
            ftype.insert(id.to_string(), f[2].to_string());
            if let Some(p) = &up {
                parent.insert(id.to_string(), p.clone());
            }
            if hit {
                labelled.insert(id.to_string());
            }
            if is_gene(f[2]) {
                let name = attr(f[8], &["Name"]).unwrap_or(id).to_string();
                let bt = attr(f[8], &["gene_biotype", "gene_type", "biotype"]).unwrap_or("").to_lowercase();
                records.push((id.to_string(), Gene { id: format!("{name}|{}", f[3]), name, chrom: f[0].into(), strand: f[6].into(), ex: Vec::new() }, bt));
                return Ok(());
            }
        }
        if let (true, Some(p)) = (f[2] == "exon", up) {
            if hit {
                labelled.insert(p.clone());
            }
            exons.entry(p).or_default().push((int(f[3])? - 1, int(f[4])?));
        }
        Ok(())
    })?;
    let gene = |x: &str| ftype.get(x).is_some_and(|t| is_gene(t));
    let mut tx_of: HashMap<&str, Vec<Vec<Iv>>> = HashMap::new();
    for (p, mut ex) in exons {
        let mut at = parent.get_key_value(&p).map(|x| x.0.as_str()).or(ftype.get_key_value(&p).map(|x| x.0.as_str()));
        for _ in 0..8 {
            match at {
                Some(x) if !gene(x) => at = parent.get(x).map(String::as_str),
                _ => break,
            }
        }
        if let Some(g) = at.filter(|x| gene(x)) {
            ex.sort_unstable();
            tx_of.entry(g).or_default().push(ex);
        }
    }
    records.retain_mut(|(id, g, _)| {
        g.ex = merge_ivs(tx_of.get(id.as_str()).into_iter().flatten().flatten().copied().collect());
        !g.ex.is_empty()
    });
    let genes: Vec<Gene> = records.iter().map(|r| r.1.clone()).collect();
    let mut structural: HashSet<&str> = HashSet::new();
    if mode != "labels" {
        let parts = GeneIndex::new(&genes, |i| !SMALL_RNA.contains(&records[i].2.as_str()) && genes[i].ex.iter().map(|x| x.1 - x.0).sum::<i64>() >= 200);
        for (i, (id, g, _)) in records.iter().enumerate() {
            let joins = |w: &[Iv]| {
                let side = |e: Iv| parts.hits(&g.chrom, e.0, e.1, &g.strand).into_iter().filter(|&h| h != i).map(|h| &genes[h]).collect::<Vec<_>>();
                let right = side(w[1]);
                side(w[0]).iter().any(|x| right.iter().any(|y| x.hi() <= y.lo() || y.hi() <= x.lo()))
            };
            if tx_of.get(id.as_str()).into_iter().flatten().any(|t| t.windows(2).any(joins)) {
                structural.insert(id);
            }
        }
    }
    let (mut out, mut calls) = (Vec::new(), IndexMap::new());
    for (id, g, _) in &records {
        let why = [
            ("list", listed.contains(id) || listed.contains(&g.name)),
            ("label", mode != "structural" && labelled.contains(id) && gene(id)),
            ("structural", structural.contains(id.as_str())),
        ];
        let why: Vec<&str> = why.iter().filter(|x| x.1).map(|x| x.0).collect();
        if why.is_empty() {
            out.push(g.clone());
        } else {
            calls.insert(g.id.clone(), why.join("+"));
        }
    }
    Ok((out, calls))
}

fn read_replacements(path: &str) -> Result<Vec<Gene>> {
    let mut out = Vec::new();
    for l in open_text(path)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 4 || matches!(f[0], "name" | "") || l.starts_with('#') {
            continue;
        }
        let ex = f[3].split(',').filter(|x| !x.is_empty()).map(|x| {
            let (a, b) = x.split_once('-').with_context(|| format!("{path}: not S-E: {x}"))?;
            Ok((int(a)? - 1, int(b)?))
        });
        let ex = merge_ivs(ex.collect::<Result<Vec<Iv>>>()?);
        anyhow::ensure!(!ex.is_empty(), "{path}: a gene without exons: {l}");
        out.push(Gene { id: format!("copy:{}", f[0]), name: f[0].into(), chrom: f[1].into(), strand: f[2].into(), ex });
    }
    Ok(out)
}

/// genes by contig sorted by start, with their starts and the longest span
struct GeneIndex<'a> {
    genes: &'a [Gene],
    by: HashMap<&'a str, (Vec<usize>, Vec<i64>, i64)>,
}

impl<'a> GeneIndex<'a> {
    fn new(genes: &'a [Gene], keep: impl Fn(usize) -> bool) -> Self {
        let mut by: HashMap<&str, (Vec<usize>, Vec<i64>, i64)> = HashMap::new();
        for i in (0..genes.len()).filter(|&i| keep(i)) {
            by.entry(&genes[i].chrom).or_default().0.push(i);
        }
        for (v, lo, longest) in by.values_mut() {
            v.sort_by_key(|&i| genes[i].lo());
            *lo = v.iter().map(|&i| genes[i].lo()).collect();
            *longest = v.iter().map(|&i| genes[i].hi() - genes[i].lo()).max().unwrap();
        }
        GeneIndex { genes, by }
    }
    /// the genes on a strand that share >= 1 exon base with [a, b)
    fn hits(&self, chrom: &str, a: i64, b: i64, strand: &str) -> Vec<usize> {
        let Some((v, lo, longest)) = self.by.get(chrom) else { return Vec::new() };
        let from = lo.partition_point(|x| *x < a - longest);
        let on = |i: &usize| self.genes[*i].strand == strand && self.genes[*i].ex.iter().any(|&(x, y)| x < b && a < y);
        v[from..].iter().zip(&lo[from..]).take_while(|x| *x.1 < b).map(|x| *x.0).filter(on).collect()
    }
}

type Tx = (String, String, String, String, Vec<Iv>); // id, gene_id, contig, strand, exons 1-based closed

/// the spliced transcripts of a GTF, in file order
fn read_transcripts(gtf: &str, contigs: &Contigs) -> Result<Vec<Tx>> {
    let mut txs: IndexMap<String, Tx> = IndexMap::new();
    columns(gtf, contigs, |f| {
        let Some(t) = gtf_attr(f[8], "transcript_id").filter(|_| matches!(f[2], "transcript" | "exon")) else { return Ok(()) };
        if f[2] == "transcript" {
            txs.insert(t.into(), (t.into(), gtf_attr(f[8], "gene_id").unwrap_or("").into(), f[0].into(), f[6].into(), Vec::new()));
        } else if let Some(x) = txs.get_mut(t) {
            x.4.push((int(f[3])?, int(f[4])?));
        }
        Ok(())
    })?;
    Ok(txs.into_values().filter(|t| t.4.len() >= 2).map(|mut t| { t.4.sort_unstable(); t }).collect())
}

/// (cut introns, genes, uncuttable reason): see the module text. `cut_shared` (register 1496): a transcript whose genes share
/// exons is cut at every intron between a PRIVATE exon (one gene) and a SHARED exon (>= 2 genes), so a cluster of
/// alternative-promoter genes (PCDHA, UGT1A) leaves each gene's own exons as a unit apart from the shared constant exons.
fn cuts_of(exons: &[Iv], chrom: &str, strand: &str, gix: &GeneIndex, cut_shared: bool) -> (Vec<Iv>, Vec<String>, Option<&'static str>) {
    let mut on: BTreeMap<&str, (BTreeSet<usize>, &str)> = BTreeMap::new(); // gene id -> its exons of the transcript, its name
    for (j, &(a, b)) in exons.iter().enumerate() {
        for h in gix.hits(chrom, a - 1, b, strand) {
            let g = &gix.genes[h];
            let x = on.entry(&g.id).or_default();
            x.0.insert(j);
            x.1 = &g.name;
        }
    }
    if on.len() < 2 {
        return (Vec::new(), on.values().map(|x| x.1.to_string()).collect(), None);
    }
    let mut iv: Vec<(usize, usize, &str, &str)> = on.iter().map(|(id, (s, n))| (*s.first().unwrap(), *s.last().unwrap(), *id, *n)).collect();
    iv.sort_unstable();
    let genes = iv.iter().map(|x| x.3.to_string()).collect();
    let mut blocks: Vec<(usize, usize)> = Vec::new();
    for &(lo, hi, ..) in &iv {
        match blocks.last_mut() {
            Some(b) if lo <= b.1 => b.1 = b.1.max(hi),
            _ => blocks.push((lo, hi)),
        }
    }
    let intron = |i: usize| (exons[i].1 + 1, exons[i + 1].0 - 1); // between exon i and exon i + 1 (0-based)
    if blocks.len() < 2 {
        let nhit: Vec<usize> = (0..exons.len()).map(|j| on.values().filter(|x| x.0.contains(&j)).count()).collect();
        let shared = nhit.iter().any(|n| *n >= 2);
        if shared && cut_shared {
            let edge = |i: &usize| matches!((nhit[*i], nhit[i + 1]), (1, 2..) | (2.., 1));
            let cuts: Vec<Iv> = (0..exons.len() - 1).filter(edge).map(intron).collect();
            if !cuts.is_empty() {
                return (cuts, genes, None);
            }
        }
        return (Vec::new(), genes, Some(if shared { "shared_exon" } else { "nested_genes" }));
    }
    let widest = |w: &[(usize, usize)]| (w[0].1..w[1].0).map(intron).rev().max_by_key(|x| x.1 - x.0).unwrap(); // the first of equals
    (blocks.windows(2).map(widest).collect(), genes, None)
}

#[derive(Default)]
struct Found {
    rows: Vec<String>,
    uncuttable: Vec<String>,
    spliced: usize,
    ge2_genes: usize,
    cuts: usize,
    shared_exon: usize,
}

fn detect(genes: &[Gene], gtf: &str, contigs: &Contigs, prefix: &str, cut_shared: bool) -> Result<Found> {
    let gix = GeneIndex::new(genes, |_| true);
    let mut n = Found::default();
    for (tid, gene, chrom, strand, exons) in read_transcripts(gtf, contigs)? {
        let (cuts, names, reason) = cuts_of(&exons, &chrom, &strand, &gix, cut_shared);
        n.spliced += 1;
        n.ge2_genes += (names.len() >= 2) as usize;
        let names = names.join("|");
        if let Some(r) = reason {
            n.shared_exon += (r == "shared_exon") as usize;
            n.uncuttable.push(format!("{tid}\t{chrom}\t{strand}\t{names}\t{r}\n"));
        } else if !cuts.is_empty() {
            n.cuts += cuts.len();
            let j: Vec<String> = cuts.iter().map(|(s, e)| format!("{s}-{e}")).collect();
            n.rows.push(format!("{tid}\t{chrom}\t{strand}\t{}\t{prefix}{names}\t{gene}\n", j.join(";")));
        }
    }
    Ok(n)
}

/// the records of the annotation with the curated ones in place of those of the same name
fn replaced(mut genes: Vec<Gene>, new: Vec<Gene>, contigs: &Contigs) -> Vec<Gene> {
    let names: HashSet<String> = new.iter().map(|g| g.name.clone()).collect();
    genes.retain(|g| !names.contains(&g.name));
    genes.extend(new.into_iter().filter(|g| contigs.as_ref().is_none_or(|c| c.contains(&g.chrom))));
    genes
}

pub fn run(a: &Args) -> Result<()> {
    let contigs: Contigs = (!a.contigs.is_empty()).then(|| a.contigs.split(',').map(String::from).collect());
    let mut listed = HashSet::new();
    if !a.readthrough_list.is_empty() {
        for l in open_text(&a.readthrough_list)?.lines() {
            let l = l?;
            if !l.trim().is_empty() && !l.starts_with('#') {
                listed.insert(l.split('\t').next().unwrap().trim().to_string());
            }
        }
    }
    let (mut genes, calls) = read_genes(&a.gff, &contigs, &a.readthrough, &listed)?;
    if !a.replace_genes.is_empty() {
        genes = replaced(genes, read_replacements(&a.replace_genes)?, &contigs);
    }
    let n = detect(&genes, &a.gtf, &contigs, &a.label_prefix, a.cut_shared_exon)?;
    let put = |p: &str, text: String| if p.is_empty() { Ok(()) } else { std::fs::write(p, text).with_context(|| format!("write {p}")) };
    put(&a.readthrough_report, calls.iter().fold("gene\treason\n".to_string(), |t, (k, v)| t + k + "\t" + v + "\n"))?;
    eprintln!("units_from_annotation: {} readthrough genes dropped ({})", calls.len(), a.readthrough);
    let list = "tid\tchrom\tstrand\tjunctions\tlabel\tgene\n".to_string() + &n.rows.concat();
    if a.out.is_empty() {
        std::io::stdout().write_all(list.as_bytes())?;
    }
    put(&a.out, list)?;
    put(&a.report, "tid\tchrom\tstrand\tgenes\treason\n".to_string() + &n.uncuttable.concat())?;
    eprintln!(
        "units_from_annotation: {} spliced transcripts, {} over >= 2 genes: {} cut at {} introns, {} uncuttable (shared exon), {} uncuttable (nested genes)",
        n.spliced, n.ge2_genes, n.rows.len(), n.cuts, n.shared_exon, n.uncuttable.len() - n.shared_exon
    );
    if n.rows.is_empty() {
        eprintln!("units_from_annotation: no transcript to cut: the list is HEADER-ONLY (copy-assign --bridge-units-list refuses an empty list: run without it)");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const A: &[Iv] = &[(100, 200), (300, 400), (500, 600)];
    const B: &[Iv] = &[(2000, 2100), (2200, 2300)];
    const C: &[Iv] = &[(5000, 5100), (5200, 5300)];
    type G<'a> = (&'a str, &'a str, &'a str, &'a [Iv], &'a str); // name, type, strand, exons 1-based closed, more attributes

    /// each gene has one mRNA child; more attributes go on the gene record
    fn gff(genes: &[G]) -> String {
        let mut o = "##gff-version 3\n".to_string();
        for (name, typ, st, ex, more) in genes {
            let (lo, hi) = ex.first().map_or((1, 2), |f| (f.0, ex[ex.len() - 1].1));
            o += &format!("c1\tX\t{typ}\t{lo}\t{hi}\t.\t{st}\t.\tID=gene-{name};Name={name}{more}\n");
            if !ex.is_empty() {
                o += &format!("c1\tX\tmRNA\t{lo}\t{hi}\t.\t{st}\t.\tID=rna-{name};Parent=gene-{name};Name={name}\n");
            }
            ex.iter().for_each(|(a, b)| o += &format!("c1\tX\texon\t{a}\t{b}\t.\t{st}\t.\tID=exon-{name}-{a};Parent=rna-{name}\n"));
        }
        o
    }
    fn gtf(txs: &[(&str, &str, &[Iv])]) -> String {
        let mut o = String::new();
        for (tid, st, ex) in txs {
            let at = format!("\t.\t{st}\t.\tgene_id \"g\"; transcript_id \"{tid}\";\n");
            o += &format!("c1\tr\ttranscript\t{}\t{}{at}", ex[0].0, ex[ex.len() - 1].1);
            ex.iter().for_each(|(a, b)| o += &format!("c1\tr\texon\t{a}\t{b}{at}"));
        }
        o
    }
    fn write(p: &std::path::Path, text: &str) -> String {
        if p.extension().is_some_and(|e| e == "gz") {
            let mut w = flate2::write::GzEncoder::new(std::fs::File::create(p).unwrap(), flate2::Compression::fast());
            w.write_all(text.as_bytes()).unwrap();
            w.finish().unwrap();
        } else {
            std::fs::write(p, text).unwrap();
        }
        p.display().to_string()
    }
    fn found(genes: &[G], txs: &[(&str, &str, &[Iv])]) -> Found {
        let d = tempfile::tempdir().unwrap();
        let g = read_genes(&write(&d.path().join("a.gff"), &gff(genes)), &None, "labels", &HashSet::new()).unwrap().0;
        detect(&g, &write(&d.path().join("t.gtf"), &gtf(txs)), &None, "ann:", false).unwrap()
    }
    fn calls(genes: &[G], mode: &str) -> Vec<String> {
        let d = tempfile::tempdir().unwrap();
        let c = read_genes(&write(&d.path().join("a.gff"), &gff(genes)), &None, mode, &HashSet::new()).unwrap().1;
        c.into_iter().map(|(k, v)| format!("{} {v}", k.split('|').next().unwrap())).collect()
    }

    #[test]
    fn a_fusion_is_cut_at_the_widest_intron_between_the_genes() {
        let f = [A, B].concat();
        let n = found(&[("A", "gene", "+", A, ""), ("B", "gene", "+", B, "")], &[("F", "+", &f), ("A1", "+", A), ("S", "+", &A[..1])]);
        assert_eq!((n.rows.concat().as_str(), n.uncuttable.len(), n.spliced), ("F\tc1\t+\t601-1999\tann:A|B\tg\n", 0, 2)); // the single-gene and the unspliced transcripts are not listed
        // exons over no gene between them: the widest of 401-499, 601-799, 901-1199, 1301-1499
        let ex = [(100, 200), (300, 400), (500, 600), (800, 900), (1200, 1300), (1500, 1600), (1700, 1800)];
        let n = found(&[("U", "gene", "+", &ex[..2], ""), ("D", "gene", "+", &ex[5..], "")], &[("F", "+", &ex)]);
        assert!(n.rows[0].contains("\t901-1199\t"));
        // two introns of 199 bp: the first, in genomic order
        let ex = [(100, 200), (400, 500), (700, 800)];
        let n = found(&[("U", "gene", "+", &ex[..1], ""), ("D", "gene", "+", &ex[2..], "")], &[("F", "+", &ex)]);
        assert!(n.rows[0].contains("\t201-399\t"));
        let f = [A, B, C].concat();
        for st in ["+", "-"] {
            let n = found(&[("A", "gene", st, A, ""), ("B", "gene", st, B, ""), ("C", "pseudogene", st, C, "")], &[("F", st, &f)]);
            assert_eq!((n.rows.concat(), n.cuts), (format!("F\tc1\t{st}\t601-1999;2301-4999\tann:A|B|C\tg\n"), 2));
        }
    }

    #[test]
    fn what_is_not_cut() {
        let f = [A, B].concat();
        let n = found(&[("A", "gene", "+", A, ""), ("B", "gene", "-", B, "")], &[("F", "+", &f)]);
        assert_eq!((n.rows.len(), n.ge2_genes), (0, 0)); // genes of the other strand
        // B2 is a second model over B's exons: one block; its genes sort by their id name|start
        let n = found(&[("A", "gene", "+", A, ""), ("B", "gene", "+", B, ""), ("B2", "pseudogene", "+", B, "")], &[("F", "+", &f)]);
        assert!(n.rows.len() == 1 && n.rows[0].contains("\tann:A|B2|B\t"));
        let n = found(&[("A", "gene", "+", A, ""), ("A2", "pseudogene", "+", A, "")], &[("F", "+", A)]);
        assert_eq!((n.rows.len(), n.uncuttable.concat().as_str(), n.shared_exon), (0, "F\tc1\t+\tA2|A\tshared_exon\n", 1));
        // nested: X overlaps exons 0 and 3, Y exons 1 and 2
        let t = [(100, 200), (300, 400), (500, 600), (700, 800)];
        let n = found(&[("X", "gene", "+", &[t[0], t[3]], ""), ("Y", "gene", "+", &t[1..3], "")], &[("F", "+", &t)]);
        assert_eq!((n.rows.len(), n.uncuttable.concat().as_str()), (0, "F\tc1\t+\tX|Y\tnested_genes\n"));
        // the annotation's own fused model, and a gene without exons, are no genes
        let n = found(&[("A", "gene", "+", A, ""), ("B", "gene", "+", B, ""), ("A-B", "gene", "+", &f, ";description=A-B readthrough%2C x")], &[("F", "+", &f)]);
        assert!(n.rows.len() == 1 && n.rows[0].contains("\tann:A|B\t"));
        let n = found(&[("A", "gene", "+", A, ""), ("A-B", "gene", "+", &f, ";description=ReadThrough")], &[("F", "+", &f)]);
        assert_eq!((n.rows.len(), n.ge2_genes), (0, 0));
        let n = found(&[("A", "gene", "+", A, ""), ("E", "gene", "+", &[], "")], &[("F", "+", &f)]);
        assert_eq!((n.rows.len(), n.ge2_genes), (0, 0));
    }

    #[test]
    fn curated_records_and_the_command() {
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str| d.path().join(n);
        let f = [A, B].concat();
        let genes = [("A", "gene", "+", A, ""), ("B", "gene", "+", &[(9000, 9100)][..], "")];
        let (g, t) = (write(&p("a.gff.gz"), &gff(&genes)), write(&p("t.gtf.gz"), &gtf(&[("F", "+", &f)])));
        let r = write(&p("r.tsv"), "name\tchrom\tstrand\texons\nB\tc1\t+\t2000-2100,2200-2300\nC\tc1\t+\t5000-5100\n");
        let out = p("list.tsv").display().to_string();
        let go = |more: &[&str]| {
            #[derive(clap::Parser)]
            struct T {
                #[command(flatten)]
                a: Args,
            }
            let argv = [&["x", &g, &t, "--out", &out], more].concat();
            run(&<T as clap::Parser>::parse_from(argv).a).unwrap();
            std::fs::read_to_string(&out).unwrap()
        };
        let head = "tid\tchrom\tstrand\tjunctions\tlabel\tgene\n";
        assert_eq!(go(&[]), head); // B is elsewhere in the annotation: a header-only list, not an error
        assert_eq!(go(&["--replace-genes", &r, "--label-prefix", "H:"]), format!("{head}F\tc1\t+\t601-1999\tH:A|B\tg\n"));
        assert_eq!(go(&["--replace-genes", &r, "--contigs", "c2"]), head); // --contigs filters both files
        let rep = p("unc.tsv").display().to_string();
        write(&p("a.gff.gz"), &gff(&[("A", "gene", "+", A, ""), ("A2", "gene", "+", A, "")]));
        go(&["--report", &rep]);
        assert_eq!(std::fs::read_to_string(&rep).unwrap(), "tid\tchrom\tstrand\tgenes\treason\nF\tc1\t+\tA2|A\tshared_exon\n");
    }

    #[test]
    fn readthrough_genes_on_any_convention() {
        let (a, b): (&[Iv], &[Iv]) = (&[(100, 400), (600, 900)], &[(2000, 2300), (2500, 2800)]);
        let r = [a, b].concat();
        let two = |c: G<'static>| vec![("A", "gene", "+", a, ""), ("B", "gene", "+", b, ""), c];
        let r: &'static [Iv] = Box::leak(r.into_boxed_slice());
        assert_eq!(calls(&two(("A-B", "gene", "+", r, ";tag=readthrough_gene")), "labels"), ["A-B label"]);
        assert_eq!(calls(&two(("LOC1", "gene", "+", r, "")), "structural"), ["LOC1 structural"]);
        assert!(calls(&two(("LOC1", "gene", "+", r, "")), "labels").is_empty());
        assert_eq!(calls(&two(("A-B", "gene", "+", r, ";description=A-B readthrough")), "both"), ["A-B label+structural"]);
        // the host of two microRNAs is no readthrough; nor is a gene whose parts overlap
        let mir = ";gene_biotype=miRNA";
        assert!(calls(&[("M1", "gene", "+", &[(150, 220)], mir), ("M2", "gene", "+", &[(2050, 2120)], mir), ("H", "gene", "+", r, ";gene_biotype=lncRNA")], "both").is_empty());
        assert!(!calls(&[("A", "gene", "+", &[(100, 400), (2000, 2300)], ""), ("B", "gene", "+", b, ""), ("R", "gene", "+", r, "")], "structural").contains(&"R structural".to_string()));
        // a readthrough tag on a transcript alone does not label its gene
        let d = tempfile::tempdir().unwrap();
        let t = gff(&[("C", "gene", "+", a, "")]).replace("ID=rna-C;", "ID=rna-C;tag=readthrough_transcript;");
        assert!(read_genes(&write(&d.path().join("a.gff"), &t), &None, "labels", &HashSet::new()).unwrap().1.is_empty());
    }

    #[test]
    fn alternative_promoters_are_cut_from_the_shared_exons() {
        let gene = |n: &str, ex: &[Iv]| Gene { id: n.into(), name: n.into(), chrom: "c1".into(), strand: "+".into(), ex: ex.iter().map(|x| (x.0 - 1, x.1)).collect() };
        let genes = [gene("P1", &[(1000, 1500), (5000, 5200), (6000, 6300)]), gene("P2", &[(2000, 2500), (5000, 5200), (6000, 6300)])];
        let (ix, t) = (GeneIndex::new(&genes, |_| true), [(1000, 1500), (5000, 5200), (6000, 6300)]);
        assert_eq!(cuts_of(&t, "c1", "+", &ix, false).2, Some("shared_exon"));
        let (cuts, _, why) = cuts_of(&t, "c1", "+", &ix, true);
        assert_eq!((cuts, why), (vec![(1501, 4999)], None));
    }
}
