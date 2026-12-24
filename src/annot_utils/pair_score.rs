//! `pair-score`: precision and recall of gene PAIRS put in one family (the standing family metric; before 2026-12-24
//! bench/denovo_eval/pairscore.py + famtruth.py), and with `--tools` which copies of the named families each assembler
//! models (toolcompare.py).
//!
//! Truth = Ensembl Compara paralogue pairs at `--level` between protein-coding genes with a de novo transcript in `--gtf`.
//! Predicted = gene pairs inside one family, a copy standing for the annotated gene it shares most exon bases with on its
//! strand (protein-coding genes first). A predicted pair with a gene that is not protein-coding, or that Compara does not
//! know, is ignored. So is a pair of two annotation ids of one symbol (row 1530; PAIRSCORE_SAME_SYMBOL=count scores it,
//! precision_raw / recall_raw always do). `related`: a false pair that Compara knows at another level, or of one HGNC group.
//!
//! Truth files: DENOVO_CAT_GFF, DENOVO_CAT_TSV (CHM13 CAT genes), DENOVO_GGO_GFF, DENOVO_HG002_GFF, DENOVO_HG002_XREF (the
//! presets), DENOVO_PARALOGS, DENOVO_HGNC (optional), DENOVO_GGO_ENS_MAP (gene id -> human Ensembl id for genes whose symbol
//! gives none; optional). Tables per run: PAIRSCORE_FALSEDUMP, _HITDUMP, _FAMDUMP = PREFIX -> PREFIX.COPIES.{false,hits,famdump}.tsv.
//!
//! `rustle family-score` is another measure: whole families against one table of named genes, matched one to one.

use anyhow::{bail, ensure, Context, Result};
use indexmap::{IndexMap, IndexSet};
use rustle::{attr_pairs, create, int, introns_of, last_attr, merge_ivs, open_text, quoted};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::{BufRead, Write};

type Iv = (i64, i64);
type Pair = (usize, usize);

#[derive(clap::Args)]
pub struct Args {
    /// Family tables (x.fam.copies.tsv); with --tools LABEL=GTF per assembler
    #[arg(required = true)]
    inputs: Vec<String>,
    /// human (CHM13 CAT), gorilla, hg002, or any name with --annotation
    #[arg(long, default_value = "human")]
    species: String,
    /// GTF, Ensembl GFF3 or RefSeq GFF3 of the sample's genome [.gz]
    #[arg(long)]
    annotation: Option<String>,
    /// Ensembl xref table with the HGNC symbols of an Ensembl GFF3
    #[arg(long)]
    xref: Option<String>,
    /// symbol: a gene has the Ensembl ids of the human gene of its symbol; own: its own id (with that species' --paralogs)
    #[arg(long, default_value = "symbol", value_parser = ["symbol", "own"])]
    ids: String,
    /// Compara paralogue table: gene, paralogue, type, last common ancestor (default DENOVO_PARALOGS)
    #[arg(long)]
    paralogs: Option<String>,
    /// The run's families.gtf: a gene with a transcript there is expressed
    #[arg(long, required_unless_present = "tools")]
    gtf: Option<String>,
    /// recent, simiiformes, primates, eutheria, mammalia, or the taxa themselves, comma-separated
    #[arg(long, default_value = "simiiformes")]
    level: String,
    /// An older level: a false pair that is a pair there counts as correct in precision_wide
    #[arg(long)]
    wide_level: Option<String>,
    /// Truth pairs among the genes that carry a copy of the table, in place of the expressed ones
    #[arg(long)]
    universe_copies: bool,
    /// Copies of the named families (human, gorilla) each assembler models with a spliced transcript, and its junctions
    #[arg(long)]
    tools: bool,
    /// With --tools: family, class, gene id (one header line) in place of the named families
    #[arg(long, requires = "tools")]
    targets: Option<String>,
    /// With --tools: also write family, gene, tool per modelled copy
    #[arg(long, requires = "tools", value_name = "OUT.tsv")]
    sets: Option<String>,
}

// ---------- genes ----------

#[derive(Default, Debug, Clone)]
pub(super) struct Gene {
    pub id: String,
    pub name: String,
    pub biotype: String,
    pub chrom: String,
    pub strand: String,
    pub exons: Vec<Iv>,
    pub ens: BTreeSet<String>, // unversioned Ensembl ids
    pub desc: String,
}

impl Gene {
    pub fn coding(&self) -> bool {
        self.biotype == "protein_coding"
    }
}

type Genes = IndexMap<String, Gene>; // in file order

pub(super) fn env(var: &str) -> Option<String> {
    std::env::var(var).ok().filter(|v| !v.is_empty())
}

pub(super) fn need(path: Option<String>, what: &str) -> Result<String> {
    path.with_context(|| format!("pair-score: set {what}"))
}

/// The columns of the lines of `path` that are no comment and have at least `n`, through `f`.
pub(super) fn rows(path: &str, n: usize, mut f: impl FnMut(&[&str]) -> Result<()>) -> Result<()> {
    for l in open_text(path)?.lines() {
        let l = l.with_context(|| format!("read {path}"))?;
        if !l.starts_with('#') {
            let c: Vec<&str> = l.split('\t').collect();
            if c.len() >= n {
                f(&c).with_context(|| format!("{path}: {l}"))?;
            }
        }
    }
    Ok(())
}

pub(super) fn exon(c: &[&str]) -> Result<Iv> {
    Ok((int(c[3])? - 1, int(c[4])?))
}

fn bare(id: &str) -> &str {
    id.split('.').next().unwrap()
}

/// CHM13 CAT / Liftoff genes: the gene table, and the Ensembl ids from the gene lines of the GFF3.
fn load_cat() -> Result<Genes> {
    ensure!(env("DENOVO_SPLIT_REFSEQ").is_none(), "pair-score does not know DENOVO_SPLIT_REFSEQ (register 1494)");
    let mut ens: HashMap<String, BTreeSet<String>> = HashMap::new();
    rows(&need(env("DENOVO_CAT_GFF"), "DENOVO_CAT_GFF")?, 9, |c| {
        if c[2] == "gene" {
            let a = attr_pairs(c[8]).1;
            let ids = last_attr(&a, "collapsed_gene_ids").unwrap_or("").split(',').chain(last_attr(&a, "source_gene"));
            ens.insert(last_attr(&a, "gene_id").context("no gene_id")?.into(), ids.map(bare).filter(|x| x.starts_with("ENSG")).map(String::from).collect());
        }
        Ok(())
    })?;
    cat_table(ens)
}

/// The gene table (DENOVO_CAT_TSV) with these Ensembl ids.
pub(super) fn cat_table(mut ens: HashMap<String, BTreeSet<String>>) -> Result<Genes> {
    let mut genes = Genes::new();
    rows(&need(env("DENOVO_CAT_TSV"), "DENOVO_CAT_TSV")?, 1, |c| {
        if c[0] != "gene_id" {
            ensure!(c.len() > 9, "fewer than ten columns");
            let g = Gene { name: c[1].into(), biotype: c[2].into(), chrom: c[4].into(), strand: c[7].into(), exons: blocks(c[9])?, ens: ens.remove(c[0]).unwrap_or_default(), ..Default::default() };
            genes.insert(c[0].into(), g);
        }
        Ok(())
    })?;
    Ok(genes)
}

/// `s-e,s-e` (0-based half-open)
fn blocks(s: &str) -> Result<Vec<Iv>> {
    s.split(',').filter(|b| !b.is_empty()).map(|b| b.split_once('-').context("not START-END").and_then(|(s, e)| Ok((int(s)?, int(e)?)))).collect()
}

#[derive(PartialEq, Clone, Copy, Debug)]
enum Kind {
    Gtf,
    Ensembl, // GFF3 with ID=gene:...
    Gff3,    // RefSeq / NCBI / Liftoff style
}

const GENE_TYPES: [&str; 3] = ["gene", "pseudogene", "ncRNA_gene"];

fn sniff(path: &str) -> Result<Kind> {
    for l in open_text(path)?.lines() {
        let l = l?;
        let c: Vec<&str> = l.split('\t').collect();
        if l.starts_with('#') || c.len() < 9 {
            continue;
        }
        if c[8].contains("gene_id \"") {
            return Ok(Kind::Gtf);
        }
        if c[8].contains("ID=gene:") {
            return Ok(Kind::Ensembl);
        }
        if GENE_TYPES.contains(&c[2]) {
            break;
        }
    }
    Ok(Kind::Gff3)
}

/// The genes of an annotation with the union of their exons; `ens` still empty. A GTF gene without a gene biotype (RefSeq)
/// is coding when it has a coding transcript.
fn load_annotation(path: &str, kind: Kind) -> Result<Genes> {
    let mut genes = Genes::new();
    let mut parent: HashMap<String, String> = HashMap::new(); // transcript -> gene
    let mut exons: HashMap<String, Vec<Iv>> = HashMap::new(); // per gene (GTF) or parent (GFF3)
    rows(path, 9, |c| {
        let a = attr_pairs(c[8]).1;
        let gene = |name: &str, biotype: &str, desc: &str| Gene { name: name.into(), biotype: biotype.into(), chrom: c[0].into(), strand: c[6].into(), desc: desc.replace("%2C", ","), ..Default::default() };
        let first = |keys: &[&str]| keys.iter().find_map(|k| last_attr(&a, k));
        if kind == Kind::Gtf {
            if c[2] == "exon" {
                let id = last_attr(&a, "gene_id").context("no gene_id")?;
                let g = genes.entry(id.into()).or_insert_with(|| gene(last_attr(&a, "gene_name").unwrap_or(id), last_attr(&a, "gene_biotype").or(last_attr(&a, "gene_type")).unwrap_or("other"), ""));
                let t = last_attr(&a, "transcript_id").unwrap_or("");
                let t = t.strip_prefix("rna-").unwrap_or(t);
                if g.biotype == "other" && (t.starts_with("NM_") || t.starts_with("XM_") || last_attr(&a, "transcript_biotype").or(last_attr(&a, "transcript_type")) == Some("protein_coding")) {
                    g.biotype = "protein_coding".into();
                }
                exons.entry(id.into()).or_default().push(exon(c)?);
            }
            return Ok(());
        }
        let (id, up) = (last_attr(&a, "ID"), last_attr(&a, "Parent"));
        let is_gene = if kind == Kind::Ensembl { id.is_some_and(|x| x.starts_with("gene:")) } else { GENE_TYPES.contains(&c[2]) };
        let is_tx = if kind == Kind::Ensembl { id.is_some_and(|x| x.starts_with("transcript:")) && up.is_some_and(|x| x.starts_with("gene:")) } else { c[2] != "exon" && up.is_some_and(|x| genes.contains_key(x)) };
        if is_gene {
            let id = id.context("a gene without ID")?;
            let g = if kind == Kind::Ensembl { gene(last_attr(&a, "Name").unwrap_or(""), last_attr(&a, "biotype").unwrap_or("other"), "") } else { gene(first(&["gene", "gene_name", "Name"]).unwrap_or(id), first(&["gene_biotype", "biotype", "gene_type"]).unwrap_or("other"), last_attr(&a, "description").unwrap_or("")) };
            genes.insert(id.into(), g);
        } else if is_tx {
            parent.insert(id.context("a transcript without ID")?.into(), up.unwrap().into());
        } else if c[2] == "exon" {
            exons.entry(up.unwrap_or("").into()).or_default().push(exon(c)?);
        }
        Ok(())
    })?;
    for (t, v) in exons {
        // an exon may name its gene as its parent (not in an Ensembl file)
        let g = parent.get(&t).or((kind != Kind::Ensembl).then_some(&t));
        if let Some(g) = g.and_then(|g| genes.get_mut(g)) {
            g.exons.extend(v);
        }
    }
    genes.retain(|_, g| {
        g.exons = merge_ivs(std::mem::take(&mut g.exons));
        !g.exons.is_empty()
    });
    Ok(genes)
}

/// ENS[A-Z]*G[0-9]{6,}: an Ensembl gene without a symbol
fn ensembl_id(name: &str) -> bool {
    name.strip_prefix("ENS").is_some_and(|r| {
        let d = r.trim_start_matches(|c: char| c.is_ascii_uppercase());
        r[..r.len() - d.len()].ends_with('G') && d.bytes().take_while(u8::is_ascii_digit).count() >= 6
    })
}

/// The annotated genes a run is scored against, sorted by id: the order of two indices is the order of the ids.
fn load_genes(a: &Args) -> Result<Vec<Gene>> {
    let (var, xvar) = match a.species.as_str() {
        "gorilla" => ("DENOVO_GGO_GFF", None),
        "hg002" => ("DENOVO_HG002_GFF", Some("DENOVO_HG002_XREF")),
        _ => ("", None),
    };
    let genes = if a.species == "human" && a.annotation.is_none() {
        load_cat()?
    } else {
        let path = need(a.annotation.clone().or(env(var)), &format!("--annotation{}", if var.is_empty() { String::new() } else { format!(" (or {var})") }))?;
        let kind = sniff(&path)?;
        let mut genes = load_annotation(&path, kind)?;
        if kind == Kind::Ensembl {
            let mut symbol: HashMap<String, String> = HashMap::new();
            let xref = a.xref.clone().or(xvar.and_then(env));
            if let Some(x) = &xref {
                rows(x, 7, |c| {
                    if c[6] == "HGNC Symbol" {
                        symbol.insert(c[0].into(), c[4].into());
                    }
                    Ok(())
                })?;
            }
            for (id, g) in &mut genes {
                let id = id.rsplit(':').next().unwrap();
                match symbol.get(id) {
                    Some(s) => g.name = s.clone(),
                    None if xref.is_some() || g.name.is_empty() => g.name = id.into(),
                    None => {}
                }
            }
        }
        if a.ids == "own" {
            for (id, g) in &mut genes {
                g.ens = [bare(id.strip_prefix("gene:").or(id.strip_prefix("gene-")).unwrap_or(id)).to_string()].into();
            }
        } else {
            let mut of: HashMap<String, BTreeSet<String>> = HashMap::new();
            load_cat()?.into_values().for_each(|g| of.entry(g.name).or_default().extend(g.ens));
            for g in genes.values_mut().filter(|g| !(g.name.starts_with("LOC") || kind != Kind::Gff3 && ensembl_id(&g.name))) {
                g.ens = of.get(&g.name).cloned().unwrap_or_default();
            }
            if let (Kind::Gff3, Some(map)) = (kind, env("DENOVO_GGO_ENS_MAP")) {
                for l in open_text(&map)?.lines() {
                    let l = l?;
                    let mut c = l.split_whitespace();
                    if let (Some(g), Some(e)) = (c.next().and_then(|g| genes.get_mut(g)), c.next()) {
                        if g.ens.is_empty() {
                            g.ens.insert(e.into());
                        }
                    }
                }
            }
        }
        genes
    };
    Ok(by_id(genes))
}

pub(super) fn by_id(genes: Genes) -> Vec<Gene> {
    let mut v: Vec<Gene> = genes.into_iter().map(|(id, g)| Gene { id, ..g }).collect();
    v.sort_by(|a, b| a.id.cmp(&b.id));
    v
}

/// The place of a gene id in genes sorted by id.
pub(super) fn position(genes: &[Gene], id: &str) -> Option<usize> {
    genes.binary_search_by(|x| x.id.as_str().cmp(id)).ok()
}

// ---------- a copy or transcript -> its gene ----------

pub(super) struct Index<'a> {
    genes: &'a [Gene],
    /// contig, strand -> exons (start, end, gene) sorted, and the longest one
    exons: HashMap<(&'a str, &'a str), (Vec<(i64, i64, usize)>, i64)>,
}

impl<'a> Index<'a> {
    pub fn new(genes: &'a [Gene]) -> Self {
        let mut exons: HashMap<_, (Vec<_>, i64)> = HashMap::new();
        for (i, g) in genes.iter().enumerate() {
            for &(s, e) in &g.exons {
                let x = exons.entry((g.chrom.as_str(), g.strand.as_str())).or_default();
                x.0.push((s, e, i));
                x.1 = x.1.max(e - s);
            }
        }
        exons.values_mut().for_each(|x| x.0.sort_unstable());
        Index { genes, exons }
    }

    /// The gene that shares the most exon bases, protein-coding genes first (a long non-coding model over a coding gene would
    /// take the copy from the gene the truth is about); the larger id on a tie. A strand that is not `-` stands for `+`.
    pub fn gene(&self, chrom: &str, strand: &str, ex: &[Iv]) -> Option<usize> {
        let strand = if strand == "-" { "-" } else { "+" };
        let (v, longest) = self.exons.get(&(chrom, strand))?;
        let mut share: HashMap<usize, i64> = HashMap::new();
        for &(s, e) in ex {
            for &(a, b, g) in v[v.partition_point(|x| x.0 < s - longest)..].iter().take_while(|x| x.0 < e) {
                if b > s {
                    *share.entry(g).or_default() += b.min(e) - a.max(s);
                }
            }
        }
        // `gene_id ""` (a RefSeq GTF writes it for every pseudogene without a transcript) is no gene
        share.into_iter().max_by_key(|&(g, n)| (self.genes[g].coding(), n, g)).map(|x| x.0).filter(|g| !self.genes[*g].id.is_empty())
    }
}

/// transcript -> contig, strand as written, sorted exons
pub(super) fn transcripts(path: &str) -> Result<IndexMap<String, (String, String, Vec<Iv>)>> {
    let mut tx: IndexMap<String, (String, String, Vec<Iv>)> = IndexMap::new();
    rows(path, 9, |c| {
        if c[2] == "exon" {
            let t = quoted(c[8], "transcript_id \"").context("an exon without transcript_id")?;
            let x = match tx.get_mut(t) {
                Some(x) => x,
                None => tx.entry(t.into()).or_default(),
            };
            if x.0 != c[0] {
                x.0 = c[0].into();
            }
            if x.1 != c[6] {
                x.1 = c[6].into();
            }
            x.2.push(exon(c)?);
        }
        Ok(())
    })?;
    tx.values_mut().for_each(|x| x.2.sort_unstable());
    Ok(tx)
}

/// family -> its genes
fn load_families(path: &str, idx: &Index) -> Result<BTreeMap<String, BTreeSet<usize>>> {
    let (mut col, mut fams) = (None, BTreeMap::<String, BTreeSet<usize>>::new());
    rows(path, 1, |c| {
        if c[0] == "family_id" {
            let at = |n: &str| c.iter().position(|x| *x == n).with_context(|| format!("no column {n}"));
            col = Some([at("family_id")?, at("chrom")?, at("strand")?, at("exons")?]);
            return Ok(());
        }
        let [f, ch, st, ex] = col.context("no header line")?;
        ensure!(c.len() > f.max(ch).max(st).max(ex), "a short line");
        if let Some(g) = idx.gene(c[ch], c[st], &blocks(c[ex])?) {
            fams.entry(c[f].into()).or_default().insert(g);
        }
        Ok(())
    })?;
    Ok(fams)
}

// ---------- the truth ----------

/// The first taxa of the chain, up to a named level; or the taxa themselves.
fn taxa(level: &str) -> Vec<&str> {
    const CHAIN: [&str; 13] = ["Homo sapiens", "Homininae", "Hominidae", "Hominoidea", "Catarrhini", "Simiiformes", "Haplorrhini", "Primates", "Euarchontoglires", "Boreoeutheria", "Eutheria", "Theria", "Mammalia"];
    let n = match level {
        "recent" => 5,
        "simiiformes" => 6,
        "primates" => 8,
        "eutheria" => 11,
        "mammalia" => 13,
        _ => return level.split(',').collect(),
    };
    CHAIN[..n].to_vec()
}

fn sorted(a: usize, b: usize) -> Pair {
    (a.min(b), a.max(b))
}

struct Truth {
    pairs: HashSet<Pair>,         // at --level
    wide: HashSet<Pair>,          // at --wide-level
    any: HashSet<(String, String)>, // Ensembl ids of coding genes that are paralogues at any level, both orders as given
    universe: HashSet<usize>,     // coding genes Compara knows
}

fn load_truth(genes: &[Gene], paralogs: &str, level: &str, wide: Option<&str>) -> Result<Truth> {
    let (mut by, mut ids) = (HashMap::<&str, Vec<usize>>::new(), HashSet::new());
    for (i, g) in genes.iter().enumerate().filter(|x| x.1.coding()) {
        for e in &g.ens {
            by.entry(e).or_default().push(i);
            ids.insert(bare(e));
        }
    }
    let (level, wide) = (taxa(level), wide.map(taxa).unwrap_or_default());
    let mut t = Truth { pairs: HashSet::new(), wide: HashSet::new(), any: HashSet::new(), universe: HashSet::new() };
    let none = Vec::new();
    rows(paralogs, 1, |c| {
        if c[0].starts_with("Gene") {
            return Ok(());
        }
        let (x, y) = (bare(c[0]), bare(c.get(1).copied().unwrap_or("")));
        let gx = by.get(x).unwrap_or(&none);
        t.universe.extend(gx);
        if ids.contains(x) && ids.contains(y) {
            t.any.insert((x.into(), y.into()));
        }
        if c.len() > 3 && !y.is_empty() {
            let (at, older) = (level.contains(&c[3]), wide.contains(&c[3]));
            for &a in gx.iter().filter(|_| at || older) {
                for &b in by.get(y).unwrap_or(&none).iter().filter(|b| **b != a) {
                    if at {
                        t.pairs.insert(sorted(a, b));
                    }
                    if older {
                        t.wide.insert(sorted(a, b));
                    }
                }
            }
        }
        Ok(())
    })?;
    Ok(t)
}

/// Ensembl id -> HGNC gene group ids
fn load_groups() -> Result<HashMap<String, HashSet<String>>> {
    let (mut col, mut out) = (None, HashMap::<String, HashSet<String>>::new());
    let Some(path) = env("DENOVO_HGNC") else { return Ok(out) };
    rows(&path, 1, |c| {
        let Some((e, g)) = col else {
            let at = |n: &str| c.iter().position(|x| *x == n).with_context(|| format!("no column {n}"));
            col = Some((at("ensembl_gene_id")?, at("gene_group_id")?));
            return Ok(());
        };
        if let (Some(e), Some(g)) = (c.get(e).filter(|x| !x.is_empty()), c.get(g)) {
            out.entry(e.to_string()).or_default().extend(g.trim_matches('"').split('|').filter(|x| !x.is_empty()).map(String::from));
        }
        Ok(())
    })?;
    Ok(out)
}

// ---------- pair precision and recall ----------

fn over(a: usize, b: usize) -> f64 {
    if b == 0 { 0.0 } else { a as f64 / b as f64 }
}

/// A symbol without its last number and letter: the family key of PAIRSCORE_FAMDUMP.
fn stem(name: &str) -> &str {
    let s = name.split('-').next().unwrap();
    let t = s.strip_suffix(|c: char| c.is_ascii_uppercase()).unwrap_or(s);
    let t = t.trim_end_matches(|c: char| c.is_ascii_digit());
    if t.is_empty() { name } else { t }
}

fn score(a: &Args) -> Result<()> {
    let mut files = HashSet::new();
    let twice = a.inputs.iter().find(|p| !files.insert(p.rsplit('/').next().unwrap()));
    if let (Some(p), true) = (twice, ["PAIRSCORE_FAMDUMP", "PAIRSCORE_FALSEDUMP", "PAIRSCORE_HITDUMP"].iter().any(|v| env(v).is_some())) {
        bail!("pair-score: two inputs have the file name of {p}, and the tables are named after it: score them one at a time");
    }
    let genes = load_genes(a)?;
    let idx = Index::new(&genes);
    let mut expressed: HashSet<usize> = transcripts(a.gtf.as_deref().unwrap())?.values().filter_map(|(c, s, ex)| idx.gene(c, s, ex)).collect();
    let t = load_truth(&genes, &need(a.paralogs.clone().or(env("DENOVO_PARALOGS")), "DENOVO_PARALOGS or --paralogs")?, &a.level, a.wide_level.as_deref())?;
    let groups = load_groups()?;
    let related = |&(x, y): &Pair| {
        genes[x].name == genes[y].name
            || genes[x].ens.iter().map(|p| bare(p)).any(|p| {
                genes[y].ens.iter().map(|q| bare(q)).any(|q| {
                    let pair = |a: &str, b: &str| t.any.contains(&(a.to_string(), b.to_string()));
                    pair(p, q) || pair(q, p) || matches!((groups.get(p), groups.get(q)), (Some(a), Some(b)) if !a.is_disjoint(b))
                })
            })
    };
    let truth_of = |on: &HashSet<usize>| -> BTreeSet<Pair> { t.pairs.iter().filter(|p| on.contains(&p.0) && on.contains(&p.1)).copied().collect() };
    let mut truth = truth_of(&expressed);
    let set_aside = std::env::var("PAIRSCORE_SAME_SYMBOL").map_or(true, |v| v == "ignore");
    println!("# level {}: truth pairs among expressed protein-coding genes {} (universe {})", a.level, truth.len(), t.universe.intersection(&expressed).count());
    println!(
        "run\tpred_pairs\tignored_noncoding\thit\tfalse\tof_which_related\tprecision\trecall{}{}{}",
        if set_aside { "\tignored_same_symbol" } else { "" },
        if a.wide_level.is_some() { "\tfalse_older\tprecision_wide" } else { "" },
        if set_aside { "\tprecision_raw\trecall_raw" } else { "" }
    );
    for path in &a.inputs {
        let fams = load_families(path, &idx)?;
        if a.universe_copies {
            expressed = fams.values().flatten().copied().collect();
            truth = truth_of(&expressed);
        }
        let mut pred: BTreeSet<Pair> = BTreeSet::new();
        for v in fams.values() {
            pred.extend(v.iter().flat_map(|&x| v.range(x + 1..).map(move |&y| (x, y))));
        }
        let judged = |g: usize| genes[g].coding() && t.universe.contains(&g);
        let (same, coding): (Vec<Pair>, Vec<Pair>) = pred.iter().filter(|p| judged(p.0) && judged(p.1)).partition(|p| set_aside && genes[p.0].name == genes[p.1].name);
        let (hits, wrong): (Vec<Pair>, Vec<Pair>) = coding.iter().partition(|p| truth.contains(p));
        let (hit, n) = (hits.len(), coding.len());
        dumps(path, &genes, &truth, &hits, &wrong, &related)?;
        let mut row = format!(
            "{path}\t{n}\t{}\t{hit}\t{}\t{}\t{:.3}\t{:.3}",
            pred.len() - n - same.len(),
            wrong.len(),
            wrong.iter().filter(|p| related(p)).count(),
            over(hit, n),
            over(hit, truth.len())
        );
        if set_aside {
            row += &format!("\t{}", same.len());
        }
        if a.wide_level.is_some() {
            let older = wrong.iter().filter(|p| t.wide.contains(p)).count();
            row += &format!("\t{older}\t{:.3}", over(hit + older, n));
        }
        if set_aside {
            let raw = hit + same.iter().filter(|p| truth.contains(p)).count();
            row += &format!("\t{:.3}\t{:.3}", over(raw, n + same.len()), over(raw, truth.len()));
        }
        println!("{row}");
    }
    Ok(())
}

/// The tables PAIRSCORE_FAMDUMP, PAIRSCORE_FALSEDUMP and PAIRSCORE_HITDUMP ask for.
fn dumps(path: &str, genes: &[Gene], truth: &BTreeSet<Pair>, hits: &[Pair], wrong: &[Pair], related: &dyn Fn(&Pair) -> bool) -> Result<()> {
    let base = path.rsplit('/').next().unwrap();
    let file = |var: &str, end: &str| env(var).map(|p| create(&format!("{p}.{base}.{end}.tsv"))).transpose();
    let row = |&(x, y): &Pair| format!("{}\t{}\t{}\t{}", genes[x].id, genes[y].id, genes[x].name, genes[y].name);
    if let Some(mut w) = file("PAIRSCORE_FAMDUMP", "famdump")? {
        let mut fam: BTreeMap<String, [usize; 3]> = BTreeMap::new();
        let missed = truth.iter().filter(|p| hits.binary_search(p).is_err());
        for (&(x, y), i) in hits.iter().map(|p| (p, 0)).chain(missed.map(|p| (p, 1))).chain(wrong.iter().map(|p| (p, 2))) {
            let (kx, ky) = (stem(&genes[x].name), stem(&genes[y].name));
            fam.entry(if kx == ky { kx.into() } else { format!("{kx}/{ky}") }).or_default()[i] += 1;
        }
        let mut fam: Vec<_> = fam.into_iter().collect();
        fam.sort_by_key(|(_, n)| std::cmp::Reverse(n.iter().sum::<usize>()));
        writeln!(w, "family\thit\tmissed\tfalse")?;
        for (k, [h, m, f]) in fam {
            writeln!(w, "{k}\t{h}\t{m}\t{f}")?;
        }
        w.flush()?;
    }
    if let Some(mut w) = file("PAIRSCORE_FALSEDUMP", "false")? {
        for p in wrong {
            writeln!(w, "{}\t{}", row(p), related(p) as u8)?;
        }
        w.flush()?;
    }
    if let Some(mut w) = file("PAIRSCORE_HITDUMP", "hits")? {
        for p in hits {
            writeln!(w, "{}", row(p))?;
        }
        w.flush()?;
    }
    Ok(())
}

// ---------- --tools ----------

/// The ape expansions of Yoo 2025 in gorilla: the copies are RefSeq LOC genes, so a family is a symbol OR a description.
fn gorilla_family(g: &Gene) -> Option<&'static str> {
    const FAMILIES: [(&str, &[&str], &[&str]); 4] = [
        ("LRPAP1", &["LRPAP1"], &["alpha-2-macroglobulin receptor-associated protein"]),
        ("MAPKBP1", &["MAPKBP1"], &["mitogen-activated protein kinase-binding protein 1", "mitogen-activated protein kinase binding protein 1"]),
        ("JMJD7-PLA2G4B", &["JMJD7", "PLA2G4B"], &["lysyl hydroxylase JMJD7", "cytosolic phospholipase A2 beta"]), // one readthrough unit
        ("SPTBN5", &["SPTBN5"], &["spectrin beta chain, non-erythrocytic 5"]),
    ];
    let is = |s: &str, names: &[&str], texts: &[&str]| names.contains(&s) || texts.iter().any(|t| s.contains(t));
    FAMILIES.iter().rev().find(|(_, n, t)| is(&g.name, n, t) || is(&g.desc, n, t)).map(|f| f.0)
}

/// The LABEL=GTF arguments.
pub(super) fn labelled(arms: &[String]) -> Result<Vec<(&str, &str)>> {
    arms.iter().map(|x| x.split_once('=').with_context(|| format!("not LABEL=GTF: {x}"))).collect()
}

/// (family, gene id) of a table family, class, gene with one header line
pub(super) fn listed(path: &str) -> Result<Vec<(String, String)>> {
    open_text(path)?.lines().skip(1).map(|l| {
        let l = l?;
        let [f, _, g] = l.splitn(4, '\t').take(3).collect::<Vec<_>>()[..] else { bail!("{path}: fewer than three columns: {l}") };
        Ok((f.into(), g.into()))
    }).collect()
}

/// [`listed`] as places in `genes`; every gene must be there.
pub(super) fn targets(path: &str, genes: &[Gene]) -> Result<Vec<(String, usize)>> {
    listed(path)?.into_iter().map(|(f, g)| Ok((f, position(genes, &g).with_context(|| format!("{path}: {g} is no gene of the annotation"))?))).collect()
}

/// Per family and assembler: copies with a spliced transcript, share of its junctions whose two ends are exon block ends of
/// the copy, spliced transcripts. A copy is expressed when any assembler models it.
fn tools(a: &Args) -> Result<()> {
    ensure!(a.targets.is_some() || matches!(a.species.as_str(), "human" | "gorilla"), "pair-score --tools: no named families for {} (give --targets)", a.species);
    let runs = labelled(&a.inputs)?;
    let genes = load_genes(a)?;
    let idx = Index::new(&genes);
    let mut fams: IndexSet<String> = IndexSet::new();
    let mut member: HashMap<usize, usize> = HashMap::new(); // gene -> family
    if let Some(t) = &a.targets {
        let mut listed: IndexMap<String, BTreeSet<usize>> = IndexMap::new();
        for (f, i) in targets(t, &genes)? {
            listed.entry(f).or_default().insert(i);
        }
        for (f, gs) in listed {
            let f = fams.insert_full(f).0;
            member.extend(gs.into_iter().map(|g| (g, f)));
        }
    } else {
        let human = a.species == "human";
        fams = if human { crate::bam_tables::copies_bench::FAMILIES.map(String::from).into() } else { ["LRPAP1", "MAPKBP1", "JMJD7-PLA2G4B", "SPTBN5"].map(String::from).into() };
        for (i, g) in genes.iter().enumerate() {
            let f = if human { g.coding().then(|| crate::bam_tables::copies_bench::named_family(&g.name)).flatten() } else { gorilla_family(g) };
            member.extend(f.map(|f| (i, fams.get_index_of(f).unwrap())));
        }
    }
    // per assembler: gene -> spliced transcripts, junctions
    let mut found: Vec<BTreeMap<usize, (usize, HashSet<Iv>)>> = Vec::new();
    for (_, path) in &runs {
        let mut m: BTreeMap<usize, (usize, HashSet<Iv>)> = BTreeMap::new();
        for (c, s, ex) in transcripts(path)?.values().filter(|x| x.2.len() > 1) {
            if let Some(g) = idx.gene(c, s, ex).filter(|g| member.contains_key(g)) {
                let x = m.entry(g).or_default();
                x.0 += 1;
                x.1.extend(introns_of(ex));
            }
        }
        found.push(m);
    }
    if let Some(out) = &a.sets {
        let mut w = create(out)?;
        writeln!(w, "family\tgene\ttool")?;
        for (m, (lab, _)) in found.iter().zip(&runs) {
            for g in m.keys() {
                writeln!(w, "{}\t{}\t{lab}", fams[member[g]], genes[*g].id)?;
            }
        }
        w.flush()?;
    }
    let cell = |[copies, annotated, junctions, tx]: [usize; 4]| format!("\t{copies} / {:.2} / {tx}", over(annotated, junctions));
    println!("family\tannotated\texpressed(any tool)\t{}", runs.iter().map(|r| format!("{}: modeled / junc_prec / spliced_tx", r.0)).collect::<Vec<_>>().join("\t"));
    let (mut total, mut all) = (vec![[0; 4]; runs.len()], [0; 2]);
    for (f, name) in fams.iter().enumerate() {
        let of: Vec<usize> = member.iter().filter(|x| *x.1 == f).map(|x| *x.0).collect();
        let on = of.iter().filter(|g| found.iter().any(|m| m.contains_key(g))).count();
        if on == 0 {
            continue;
        }
        let mut row = format!("{name}\t{}\t{on}", of.len());
        for (m, sum) in found.iter().zip(&mut total) {
            let mut n = [0; 4];
            for (g, (tx, junctions)) in of.iter().filter_map(|g| Some((g, m.get(g)?))) {
                let ex = &genes[*g].exons;
                let annotated = junctions.iter().filter(|(d, a)| ex.iter().any(|x| x.1 == *d) && ex.iter().any(|x| x.0 == *a)).count();
                n = [n[0] + 1, n[1] + annotated, n[2] + junctions.len(), n[3] + tx];
            }
            (0..4).for_each(|i| sum[i] += n[i]);
            row += &cell(n);
        }
        all = [all[0] + of.len(), all[1] + on];
        println!("{row}");
    }
    println!("ALL\t{}\t{}{}", all[0], all[1], total.into_iter().map(cell).collect::<String>());
    Ok(())
}

pub fn run(a: Args) -> Result<()> {
    if a.tools { tools(&a) } else { score(&a) }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn write(d: &tempfile::TempDir, name: &str, text: &str) -> String {
        let p = d.path().join(name);
        std::fs::write(&p, text).unwrap();
        p.to_str().unwrap().into()
    }

    fn gene(id: &str, biotype: &str, exons: &[Iv], ens: &str) -> Gene {
        Gene { id: id.into(), name: id.into(), biotype: biotype.into(), chrom: "c".into(), strand: "+".into(), exons: exons.to_vec(), ens: [ens.to_string()].into(), ..Default::default() }
    }

    #[test]
    fn a_copy_goes_to_the_coding_gene_then_to_the_most_bases() {
        let g = [gene("a", "lncRNA", &[(0, 1000)], ""), gene("b", "protein_coding", &[(100, 200)], ""), gene("c", "protein_coding", &[(100, 200)], ""), gene("d", "lncRNA", &[(1500, 1600)], ""), gene("", "other", &[(2000, 2100)], "")];
        let i = Index::new(&g);
        assert_eq!(i.gene("c", "+", &[(0, 150)]), Some(2)); // coding before 150 bases; the larger id of equals
        assert_eq!(i.gene("c", "+", &[(300, 1550)]), Some(0));
        assert_eq!(i.gene("c", "+", &[(200, 300)]), Some(0)); // touching is not sharing
        assert_eq!(i.gene("c", "-", &[(0, 150)]), None);
        assert_eq!(i.gene("c", "+", &[(1000, 1500)]), None);
        assert_eq!(i.gene("c", "+", &[(2000, 2100)]), None);
    }

    #[test]
    fn annotations_of_every_format() {
        let d = tempfile::tempdir().unwrap();
        let load = |p: &str| {
            let k = sniff(p).unwrap();
            (k, load_annotation(p, k).unwrap())
        };
        let (k, g) = load(&write(&d, "a.gtf", "c\tx\texon\t11\t20\t.\t+\t.\tgene_id \"g\"; transcript_id \"NM_1\"; ref_gene_id \"z\";\nc\tx\texon\t15\t30\t.\t+\t.\tgene_id \"g\"; transcript_id \"NR_1\";\n"));
        assert_eq!((k, g.len(), &g["g"].biotype[..], &g["g"].exons[..]), (Kind::Gtf, 1, "protein_coding", &[(10, 30)][..]));
        let (k, g) = load(&write(&d, "r.gff", "#x\nc\tx\tpseudogene\t1\t90\t.\t-\t.\tID=gene-A;gene=A;gene_biotype=pseudogene;description=a%2C b\nc\tx\texon\t1\t9\t.\t-\t.\tID=e;Parent=gene-A\nc\tx\tgene\t1\t90\t.\t-\t.\tID=gene-B;Name=B\nc\tx\tmRNA\t1\t9\t.\t-\t.\tID=t;Parent=gene-B\nc\tx\texon\t1\t9\t.\t-\t.\tParent=t\nc\tx\tgene\t1\t90\t.\t-\t.\tID=gene-C\n"));
        assert_eq!((k, g.len(), &g["gene-A"].desc[..], &g["gene-B"].name[..], &g["gene-B"].biotype[..]), (Kind::Gff3, 2, "a, b", "B", "other"));
        let (k, g) = load(&write(&d, "e.gff3", "c\tx\tgene\t1\t90\t.\t+\t.\tID=gene:E1;biotype=protein_coding\nc\tx\tmRNA\t1\t9\t.\t+\t.\tID=transcript:t;Parent=gene:E1\nc\tx\texon\t1\t9\t.\t+\t.\tParent=transcript:t\n"));
        assert_eq!((k, &g["gene:E1"].exons[..]), (Kind::Ensembl, &[(0, 9)][..]));
    }

    #[test]
    fn truth_pairs_levels_and_versions() {
        let d = tempfile::tempdir().unwrap();
        let p = write(&d, "p.tsv", "Gene stable ID\tx\ty\tz\nE1.3\tE2.1\tt\tHomininae\nE1\tE3\tt\tMammalia\nE3\t\t\t\nE4\tE1\tt\tHomininae\n");
        let g = [gene("a", "protein_coding", &[], "E1"), gene("b", "protein_coding", &[], "E2"), gene("c", "protein_coding", &[], "E3"), gene("d", "lncRNA", &[], "E4")];
        let t = load_truth(&g, &p, "recent", Some("mammalia")).unwrap();
        assert_eq!((t.pairs, t.wide), ([(0, 1)].into(), [(0, 1), (0, 2)].into()));
        assert_eq!(t.universe, [0, 2].into()); // b is only ever the paralogue, d is not coding
        assert_eq!(load_truth(&g, &p, "Mammalia", None).unwrap().pairs, [(0, 2)].into());
    }

    #[test]
    fn names() {
        assert_eq!(["GOLGA8A", "NPIPB12", "TBC1D3", "GAGE12J", "A", "CT47A1-X", "ZNF"].map(stem), ["GOLGA", "NPIPB", "TBC1D", "GAGE", "A", "CT47A", "ZN"]);
        assert!(ensembl_id("ENSG00000123456") && ensembl_id("ENSMUSG000001") && !ensembl_id("ENSA") && !ensembl_id("ENSG12"));
        let g = |name: &str, desc: &str| gorilla_family(&Gene { name: name.into(), desc: desc.into(), ..Default::default() });
        assert_eq!((g("JMJD7", ""), g("JMJD7X", ""), g("LOC1", "spectrin beta chain, non-erythrocytic 5-like")), (Some("JMJD7-PLA2G4B"), None, Some("SPTBN5")));
        assert!(crate::bam_tables::copies_bench::FAMILIES.contains(&"NPIP"));
    }
}
