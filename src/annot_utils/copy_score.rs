//! `copy-score MODE`: which copies of the gene families, and which RefSeq intron chains at them, assemblies find: the tables
//! of the page tabs "SD genes" (pages/soto) and "Multimapper switches on" (pages/comparison/tables/mm). `pair-score --tools`
//! counts the copies with a spliced transcript; here are the single-exon ones, the reads and the exact chains.
//!
//! Truth files: DENOVO_CAT_TSV (CHM13 CAT genes), DENOVO_GGO_GFF (gorilla RefSeq GFF3, for y-genes).

use super::pair_score::{by_id, cat_table, env, exon, labelled, listed, need, position, rows, targets, transcripts, Gene, Index};
use crate::bam_tables::copies_bench::named_family;
use anyhow::{ensure, Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use rustle::{attr_pairs, create, introns_of, last_attr, merge_ivs, open_text, quoted, read_text, shared_bases};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::{BufRead, Write};

type Iv = (i64, i64);

#[derive(clap::Subcommand)]
pub enum Mode {
    /// Single-exon copies each assembly models (a single-exon transcript on the strand, overlap >= half of either), per family
    MonoCopies {
        /// family, class, gene id (one header line)
        targets: String,
        /// LABEL=GTF per assembly
        #[arg(required = true)]
        arms: Vec<String>,
    },
    /// Why Rustle lacks a single-exon copy another tool models: the polish rule that dropped it, or what was built there
    MonoCauses {
        targets: String,
        /// The Rustle run whose PREFIX.gtf and PREFIX.polish_reasons.tsv give the causes
        prefix: String,
        /// Rustle's final GTF
        rustle: String,
        /// LABEL=GTF per other tool
        #[arg(required = true)]
        arms: Vec<String>,
    },
    /// Per member of the family sets: its reads, and per assembly F found, c covered, a touched, o other strand only, - nothing
    MemberReads {
        bam: String,
        /// Folder with t_compara.tsv, t_hand.tsv, data80.json
        truth: String,
        out: String,
        #[arg(required = true)]
        arms: Vec<String>,
    },
    /// Members found (F or c) per assembly in a table of member-reads, by full-length reads and family set
    MemberTotals { table: String },
    /// Genes with >= 5 reads covered to half of their exon bases + touched, of all: full-length, partial, lncRNA
    GeneCover {
        /// Folder with {f80,lnc}.exons.m.bed, partial.json, SAMPLE.reads.tsv
        truth: String,
        /// SAMPLE=LABEL=GTF per assembly
        #[arg(required = true)]
        arms: Vec<String>,
    },
    /// Family and gene id of the Y-ampliconic genes of a RefSeq GTF: human by symbol, gorilla by product description
    YGenes {
        #[arg(value_parser = ["human", "gorilla"])]
        species: String,
        reference: String,
        y_contig: String,
    },
    /// The coding Y-ampliconic genes of the CHM13 CAT table as --targets of pair-score
    YTargets,
    /// RefSeq multi-exon intron chains of the listed genes found exactly / copies with one, per family and assembly
    YChains {
        reference: String,
        /// Output of y-genes
        genes: String,
        #[arg(required = true)]
        arms: Vec<String>,
    },
    /// Copies and chains only Rustle finds, only others find, and default seeding gains over primary only, as JSON
    YSets {
        sample: String,
        reference: String,
        genes: String,
        /// Output of pair-score --tools --sets
        copies: String,
        out: String,
        /// LABEL=GTF: Rustle primary only, Rustle default, then the other tools
        #[arg(required = true, num_args = 3..)]
        arms: Vec<String>,
    },
    /// The exon lines of a CAT GFF3 as GTF
    CatGtf { gff: String, out: String },
}

pub fn run(mode: Mode) -> Result<()> {
    match mode {
        Mode::MonoCopies { targets, arms } => mono_copies(&targets, &arms),
        Mode::MonoCauses { targets, prefix, rustle, arms } => mono_causes(&targets, &prefix, &rustle, &arms),
        Mode::MemberReads { bam, truth, out, arms } => member_reads(&bam, &truth, &out, &arms),
        Mode::MemberTotals { table } => member_totals(&table),
        Mode::GeneCover { truth, arms } => gene_cover(&truth, &arms),
        Mode::YGenes { species, reference, y_contig } => y_genes(&species, &reference, &y_contig),
        Mode::YTargets => {
            println!("target\tclass\tgene");
            for (id, g) in cat_table(HashMap::new())?.iter().filter(|x| x.1.coding()) {
                y_family(&g.name).inspect(|f| println!("{f}\tyag\t{id}"));
            }
            Ok(())
        }
        Mode::YChains { reference, genes, arms } => y_chains(&reference, &genes, &arms),
        Mode::YSets { sample, reference, genes, copies, out, arms } => y_sets(&sample, &reference, &genes, &copies, &out, &arms),
        Mode::CatGtf { gff, out } => cat_gtf(&gff, &out),
    }
}

/// `f` of every GTF, read at the same time.
fn each<'a, T: Send>(paths: impl IntoIterator<Item = &'a str>, f: impl Fn(&str) -> Result<T> + Send + Sync) -> Result<Vec<T>> {
    paths.into_iter().collect::<Vec<_>>().into_par_iter().map(f).collect()
}

fn cat_genes() -> Result<Vec<Gene>> {
    Ok(by_id(cat_table(HashMap::new())?))
}

fn bases(v: &[Iv]) -> i64 {
    v.iter().map(|x| x.1 - x.0).sum()
}

// ---------- single-exon copies ----------

/// contig, strand, exon
type Mono = (String, String, Iv);

fn mono(path: &str) -> Result<Vec<Mono>> {
    Ok(transcripts(path)?.into_values().filter(|x| x.2.len() == 1).map(|(c, s, e)| (c, s, e[0])).collect())
}

/// The listed genes whose exons are one block -> family, block
fn single_exon(path: &str, genes: &[Gene]) -> Result<BTreeMap<usize, (String, Iv)>> {
    Ok(targets(path, genes)?
        .into_iter()
        .filter_map(|(f, g)| match merge_ivs(genes[g].exons.clone())[..] {
            [block] => Some((g, (f, block))),
            _ => None,
        })
        .collect())
}

fn covers_half(x: Iv, of: Iv) -> bool {
    2 * (x.1.min(of.1) - x.0.max(of.0)) >= of.1 - of.0
}

/// The single-exon genes with one of these transcripts on their strand, the overlap at least half of either.
fn modelled(genes: &[Gene], single: &BTreeMap<usize, (String, Iv)>, models: &[Mono]) -> BTreeSet<usize> {
    let mut at: HashMap<(&str, &str), Vec<(usize, Iv)>> = HashMap::new();
    for (&g, &(_, block)) in single {
        at.entry((&genes[g].chrom, &genes[g].strand)).or_default().push((g, block));
    }
    models
        .iter()
        .flat_map(|(c, s, x)| at.get(&(c.as_str(), s.as_str())).into_iter().flatten().filter(|(_, b)| covers_half(*x, *b) && covers_half(*b, *x)))
        .map(|x| x.0)
        .collect()
}

fn mono_copies(list: &str, arms: &[String]) -> Result<()> {
    let (arms, genes) = (labelled(arms)?, cat_genes()?);
    let single = single_exon(list, &genes)?;
    let found = each(arms.iter().map(|a| a.1), |p| Ok(modelled(&genes, &single, &mono(p)?)))?;
    let mut fams: BTreeMap<&str, BTreeSet<usize>> = BTreeMap::new();
    for (&g, (f, _)) in &single {
        fams.entry(f).or_default().insert(g);
    }
    println!("family\tsingle_exon_copies\texpressed\t{}", arms.iter().map(|a| a.0).collect::<Vec<_>>().join("\t"));
    for (f, of) in fams.into_iter().chain([("ALL", single.keys().copied().collect())]) {
        let on = of.iter().filter(|g| found.iter().any(|m| m.contains(g))).count();
        if on > 0 || f == "ALL" {
            println!("{f}\t{}\t{on}{}", of.len(), found.iter().map(|m| format!("\t{}", m.intersection(&of).count())).collect::<String>());
        }
    }
    Ok(())
}

fn mono_causes(list: &str, prefix: &str, rustle: &str, arms: &[String]) -> Result<()> {
    let (arms, genes) = (labelled(arms)?, cat_genes()?);
    let single = single_exon(list, &genes)?;
    let built = format!("{prefix}.gtf");
    let mut models = each([rustle, &built].into_iter().chain(arms.iter().map(|a| a.1)), mono)?;
    let found: Vec<BTreeSet<usize>> = models.iter().map(|m| modelled(&genes, &single, m)).collect();
    let (ours, in_built, others) = (&found[0], &found[1], &found[2..]);
    let built = models.swap_remove(1);
    // the single-exon transcripts the polishing dropped, with the rule
    let mut dropped: Vec<(Mono, String)> = Vec::new();
    rows(&format!("{prefix}.polish_reasons.tsv"), 6, |c| {
        if c[0] != "transcript" && !c[3].contains(',') {
            let (s, e) = c[3].split_once('-').context("exons are not START-END")?;
            dropped.push(((c[1].into(), c[2].into(), exon(&["", "", "", s, e])?), c[5].into()));
        }
        Ok(())
    })?;
    let mut causes: IndexMap<String, usize> = IndexMap::new();
    let mut out = Vec::new();
    for g in others.iter().flatten().collect::<BTreeSet<_>>().difference(&ours.iter().collect()) {
        let (gene, (family, block)) = (&genes[**g], &single[*g]);
        let why = cause(gene, *block, &built, &dropped, in_built.contains(g));
        let who: Vec<&str> = arms.iter().zip(others).filter(|x| x.1.contains(g)).map(|x| x.0 .0).collect();
        out.push(format!("{family}\t{}\t{}:{}-{}{}\t{why}\t{}", gene.name, gene.chrom, block.0 + 1, block.1, gene.strand, who.join(",")));
        *causes.entry(why).or_default() += 1;
    }
    println!("{}", out.join("\n"));
    causes.iter().for_each(|(why, n)| eprintln!("# {n}\t{why}"));
    Ok(())
}

/// The rules that dropped a transcript that is the copy (overlap at least half of either), else what became of the
/// transcripts that cover at least half of the copy.
fn cause(gene: &Gene, block: Iv, built: &[Mono], dropped: &[(Mono, String)], in_built: bool) -> String {
    let near = |m: &&Mono| m.0 == gene.chrom && covers_half(m.2, block);
    let kept: Vec<&Mono> = built.iter().filter(near).collect();
    let lost: Vec<&(Mono, String)> = dropped.iter().filter(|d| near(&&d.0)).collect();
    let rules = |fits: &dyn Fn(Iv) -> bool| lost.iter().filter(|d| d.0 .1 == gene.strand && fits(d.0 .2)).map(|d| d.1.as_str()).collect::<BTreeSet<_>>().into_iter().collect::<Vec<_>>().join("+");
    let (same, longer) = (rules(&|x| covers_half(block, x)), rules(&|_| true));
    if !same.is_empty() {
        format!("dropped: {same}")
    } else if in_built {
        "in x.gtf, lost after assembly".into()
    } else if !longer.is_empty() {
        format!("built too long and dropped: {longer}")
    } else if kept.iter().any(|m| m.1 == gene.strand) {
        "built too long".into()
    } else if !kept.is_empty() || !lost.is_empty() {
        "only on the other strand".into()
    } else {
        "no single-exon model".into()
    }
}

// ---------- members: reads and calls ----------

struct Member {
    gene: usize,
    sets: BTreeSet<&'static str>,
    family: String,
    exons: Vec<Iv>, // disjoint
}

/// The members of the three family sets, by gene id; the family is the one of the first set that has the gene.
fn members(truth: &str, genes: &[Gene]) -> Result<Vec<Member>> {
    let mut all: Vec<(&str, String, String)> = Vec::new();
    for set in ["compara", "hand"] {
        all.extend(listed(&format!("{truth}/t_{set}.tsv"))?.into_iter().map(|(f, g)| (set, f, g)));
    }
    // [{"id":"FAMILY","g":[["GENE","NAME",...],...]},...]; shortcut: no escapes, no spaces between the marks; upgrade if the file is made anew
    let first = |s: &str| s.split('"').next().unwrap().to_string();
    for f in read_text(&format!("{truth}/data80.json"))?.split("{\"id\":\"").skip(1) {
        all.extend(f.split("[\"").skip(1).map(|g| ("soto", first(f), first(g))));
    }
    ensure!(all.last().is_some_and(|x| x.0 == "soto"), "{truth}/data80.json: no genes");
    let (mut of, mut missing) = (BTreeMap::new(), BTreeSet::new());
    for (set, family, g) in all {
        match position(genes, &g) {
            Some(i) => {
                of.entry(i).or_insert_with(|| Member { gene: i, sets: BTreeSet::new(), family, exons: merge_ivs(genes[i].exons.clone()) }).sets.insert(set);
            }
            None => {
                missing.insert(g);
            }
        }
    }
    eprintln!("not in annotation: {}", missing.len());
    Ok(of.into_values().collect())
}

/// Per member: F = a single-exon gene has a single-exon transcript on its strand, the overlap at least half of either; a
/// spliced gene a spliced transcript that `Index::gene` gives to it. c = a transcript on its strand covers at least half of
/// its exon bases, and has half of its own bases there (or is spliced and given to it). a = an exon inside its span; o = on
/// the other strand only.
fn calls(path: &str, members: &[Member], genes: &[Gene], idx: &Index) -> Result<Vec<char>> {
    let mut at: HashMap<&str, Vec<usize>> = HashMap::new();
    members.iter().enumerate().for_each(|(i, m)| at.entry(&genes[m.gene].chrom).or_default().push(i));
    const CALLS: [char; 5] = ['F', 'c', 'a', 'o', '-'];
    let mut best = vec![4; members.len()];
    for (c, s, ex) in transcripts(path)?.values() {
        let touched = |m: &Member| ex.iter().any(|x| x.0 < m.exons[m.exons.len() - 1].1 && x.1 > m.exons[0].0);
        let near: Vec<usize> = at.get(c.as_str()).into_iter().flatten().copied().filter(|&i| touched(&members[i])).collect();
        if near.is_empty() {
            continue;
        }
        let given = if ex.len() > 1 { idx.gene(c, s, ex) } else { None };
        for i in near {
            let m = &members[i];
            // exon by exon: two transcripts of one id would overlap
            let shared: i64 = ex.iter().map(|x| shared_bases(&[*x], &m.exons)).sum();
            let (most, own, mine) = (2 * shared >= bases(&m.exons), 2 * shared >= bases(ex), given == Some(m.gene));
            let same = *s == genes[m.gene].strand;
            let found = if m.exons.len() > 1 { mine } else { ex.len() == 1 && same && most && own };
            let call = if found { 0 } else if !same { 3 } else if most && (own || mine) { 1 } else { 2 };
            best[i] = best[i].min(call);
        }
    }
    Ok(best.into_iter().map(|i| CALLS[i]).collect())
}

const READ_COLUMNS: &str = "anti\treads\tuniq\tfull\tspl\tfullspl\tfulluns";

/// The primary records over a member, as READ_COLUMNS: anti = against its strand; reads = at least half of their aligned
/// bases in its exons; of these uniq = MAPQ > 0, full = at least half of its exon bases covered, spl = with an intron.
fn reads(bam: &str, m: &Member, gene: &Gene) -> Result<[usize; 7]> {
    let mut n = [0; 7];
    crate::bam_tables::fetch(bam, &gene.chrom, m.exons[0].0, m.exons[m.exons.len() - 1].1, |r, _| {
        let Some(x) = crate::bam_tables::parse(r)?.filter(|x| !x.secondary) else { return Ok(()) };
        if x.strand != gene.strand {
            n[0] += 1;
            return Ok(());
        }
        let blocks: Vec<Iv> = x.blocks.iter().map(|b| (b.0 - 1, b.1)).collect();
        let shared = shared_bases(&blocks, &m.exons);
        if 2 * shared >= bases(&blocks) {
            let (full, spliced) = (2 * shared >= bases(&m.exons), !x.junctions.is_empty());
            let unique = r.mapping_quality().is_none_or(|q| q.get() > 0); // none = 255
            for (n, on) in n[1..].iter_mut().zip([true, unique, full, spliced, spliced && full, full && !spliced]) {
                *n += on as usize;
            }
        }
        Ok(())
    })?;
    Ok(n)
}

fn member_reads(bam: &str, truth: &str, out: &str, arms: &[String]) -> Result<()> {
    let (arms, genes) = (labelled(arms)?, cat_genes()?);
    let (idx, members) = (Index::new(&genes), members(truth, &genes)?);
    let (calls, counts) = rayon::join(
        || each(arms.iter().map(|a| a.1), |p| calls(p, &members, &genes, &idx)),
        || members.par_iter().map(|m| reads(bam, m, &genes[m.gene])).collect::<Result<Vec<_>>>(),
    );
    let (calls, counts) = (calls?, counts?);
    let mut w = create(out)?;
    writeln!(w, "gene\tname\tbiotype\tsets\tfamily\tlocus\texons\t{READ_COLUMNS}\t{}", arms.iter().map(|a| a.0).collect::<Vec<_>>().join("\t"))?;
    for (i, (m, n)) in members.iter().zip(counts).enumerate() {
        let (g, u) = (&genes[m.gene], &m.exons);
        let sets = m.sets.iter().copied().collect::<Vec<_>>().join(",");
        write!(w, "{}\t{}\t{}\t{sets}\t{}\t{}:{}-{}{}\t{}", g.id, g.name, g.biotype, m.family, g.chrom, u[0].0 + 1, u[u.len() - 1].1, g.strand, u.len())?;
        n.iter().try_for_each(|x| write!(w, "\t{x}"))?;
        calls.iter().try_for_each(|c| write!(w, "\t{}", c[i]))?;
        writeln!(w)?;
    }
    Ok(w.flush()?)
}

fn member_totals(path: &str) -> Result<()> {
    print!("{}", totals(&read_text(path)?)?);
    Ok(())
}

fn totals(table: &str) -> Result<String> {
    const FIRST_ARM: usize = 14;
    let mut lines = table.lines().map(|l| l.split('\t').collect::<Vec<_>>());
    let head = lines.next().context("an empty table")?;
    ensure!(head.len() > FIRST_ARM && head[3] == "sets" && head[6] == "exons" && head[10] == "full", "not a table of member-reads");
    // sets, single exon, full-length reads, calls
    let rows: Vec<(&str, bool, i64, Vec<&str>)> = lines.map(|c| {
        ensure!(c.len() == head.len(), "a line of {} columns", c.len());
        Ok((c[3], c[6] == "1", rustle::int(c[10])?, c[FIRST_ARM..].to_vec()))
    }).collect::<Result<_>>()?;
    let found = |of: &[&(&str, bool, i64, Vec<&str>)], cell: &dyn Fn(&str, usize) -> String| -> String {
        head[FIRST_ARM..].iter().enumerate().map(|(i, a)| cell(a, of.iter().filter(|r| matches!(r.3[i], "F" | "c")).count())).collect()
    };
    let mut out = String::new();
    for set in ["all", "compara", "hand", "soto"] {
        for floor in [3, 10] {
            let of: Vec<_> = rows.iter().filter(|r| r.2 >= floor && (set == "all" || r.0.contains(set))).collect();
            if !of.is_empty() {
                out += &format!("{set} full>={floor}: {}{}\n", of.len(), found(&of, &|a, n| format!("  {a} {n} ({:.3})", n as f64 / of.len() as f64)));
            }
        }
    }
    let one: Vec<_> = rows.iter().filter(|r| r.2 >= 3 && r.1).collect();
    if !one.is_empty() {
        out += &format!("single-exon {}{}\n", one.len(), found(&one, &|a, n| format!(" {a} {n}")));
    }
    out += &format!("members {} detectable (>=3 full reads) {} no full read {}\n", rows.len(), rows.iter().filter(|r| r.2 >= 3).count(), rows.iter().filter(|r| r.2 == 0).count());
    Ok(out)
}

// ---------- exon bases of the Soto genes ----------

/// gene -> contig, disjoint exons, of a BED with the gene in column 4
fn gene_exons(path: &str) -> Result<IndexMap<String, (String, Vec<Iv>)>> {
    let mut out: IndexMap<String, (String, Vec<Iv>)> = IndexMap::new();
    rows(path, 4, |c| {
        let g = out.entry(c[3].into()).or_insert_with(|| (c[0].into(), Vec::new()));
        ensure!(g.0 == c[0], "a gene on two contigs");
        g.1.push((rustle::int(c[1])?, rustle::int(c[2])?));
        Ok(())
    })?;
    out.values_mut().for_each(|g| g.1 = merge_ivs(std::mem::take(&mut g.1)));
    Ok(out)
}

/// Transcript lines, and the exon bases per contig, of a GTF
fn exon_union(path: &str) -> Result<(usize, HashMap<String, Vec<Iv>>)> {
    let (mut n, mut on) = (0, HashMap::<String, Vec<Iv>>::new());
    rows(path, 9, |c| {
        n += (c[2] == "transcript") as usize;
        if c[2] == "exon" {
            match on.get_mut(c[0]) {
                Some(v) => v.push(exon(c)?),
                None => drop(on.insert(c[0].into(), vec![exon(c)?])),
            }
        }
        Ok(())
    })?;
    on.values_mut().for_each(|v| *v = merge_ivs(std::mem::take(v)));
    Ok((n, on))
}

/// Covered to at least half, touched
fn covered<'a>(genes: impl Iterator<Item = &'a (String, Vec<Iv>)>, on: &HashMap<String, Vec<Iv>>) -> (usize, usize) {
    let share = |(c, ex): &(String, Vec<Iv>)| (2 * on.get(c).map_or(0, |v| shared_bases(ex, v)), bases(ex));
    genes.map(share).fold((0, 0), |(half, some), (twice, all)| if twice >= all { (half + 1, some) } else { (half, some + (twice > 0) as usize) })
}

fn gene_cover(truth: &str, arms: &[String]) -> Result<()> {
    let soto = gene_exons(&format!("{truth}/f80.exons.m.bed"))?;
    let lnc = gene_exons(&format!("{truth}/lnc.exons.m.bed"))?;
    // {"GENE": {"name": ..., "partial": true, ...}, ...}; shortcut: flat objects as json.dump writes them; upgrade if the file is made anew
    let (mut full, mut partial) = (Vec::new(), Vec::new());
    for g in read_text(&format!("{truth}/partial.json"))?.split('}') {
        if let Some(id) = g.split('"').nth(1) {
            if g.contains("\"partial\": true") { &mut partial } else { &mut full }.push(id.to_string());
        }
    }
    ensure!(!full.is_empty() && !partial.is_empty(), "{truth}/partial.json: no full or no partial genes");
    let groups = [(&soto, full), (&soto, partial), (&lnc, lnc.keys().cloned().collect())];
    let arms: Vec<[&str; 3]> = arms.iter().map(|a| a.splitn(3, '=').collect::<Vec<_>>().try_into().ok().with_context(|| format!("not SAMPLE=LABEL=GTF: {a}"))).collect::<Result<_>>()?;
    let found = each(arms.iter().map(|a| a[2]), exon_union)?;
    for ([sample, label, _], (n, on)) in arms.iter().zip(found) {
        let mut reads: HashMap<String, i64> = HashMap::new();
        for l in read_text(&format!("{truth}/{sample}.reads.tsv"))?.lines() {
            let (g, n) = l.split_once('\t').context("not GENE, READS")?;
            reads.insert(g.into(), rustle::int(n)?);
        }
        print!("{sample}\t{label}\t{n}");
        for (exons, ids) in &groups {
            let of: Vec<&String> = ids.iter().filter(|g| reads.get(*g).is_some_and(|n| *n >= 5)).collect();
            let (half, some) = covered(of.iter().filter_map(|g| exons.get(*g)), &on);
            print!("\t{half} + {some} of {}", of.len());
        }
        println!();
    }
    Ok(())
}

// ---------- Y-ampliconic genes ----------

/// IsoCon's nine Y-ampliconic families, with the RefSeq product description of the gorilla copies (LOC genes)
const Y_FAMILIES: [(&str, &str); 9] = [
    ("BPY2", "testis-specific basic protein Y"),
    ("CDY", "chromodomain protein Y"),
    ("DAZ", "deleted in azoospermia"),
    ("HSFY", "heat shock transcription factor, Y-linked"),
    ("PRY", "PTPN13 like Y-linked"),
    ("RBMY", "RNA-binding motif protein, Y chromosome"),
    ("TSPY", "testis-specific Y-encoded protein"),
    ("VCY", "variable charge Y"),
    ("XKRY", "XK-related protein, Y-linked"),
];

fn y_family(symbol: &str) -> Option<&'static str> {
    named_family(symbol).filter(|f| Y_FAMILIES.iter().any(|y| y.0 == *f))
}

fn y_genes(species: &str, reference: &str, y: &str) -> Result<()> {
    let mut described: HashMap<String, &str> = HashMap::new();
    if species == "gorilla" {
        rows(&need(env("DENOVO_GGO_GFF"), "DENOVO_GGO_GFF")?, 9, |c| {
            if c[0] == y && matches!(c[2], "gene" | "pseudogene") {
                let a = attr_pairs(c[8]).1;
                let text = last_attr(&a, "description").unwrap_or("").replace("%2C", ",");
                if let Some(f) = Y_FAMILIES.iter().find(|f| text.contains(f.1)) {
                    described.insert(last_attr(&a, "ID").context("a gene without ID")?.into(), f.0);
                }
            }
            Ok(())
        })?;
    }
    let mut seen = HashSet::new();
    rows(reference, 9, |c| {
        if c[0] == y && c[2] == "transcript" {
            if let (Some(id), Some(name)) = (quoted(c[8], "gene_id \""), quoted(c[8], "gene_name \"")) {
                let f = if species == "human" { y_family(name) } else { described.get(id).copied() };
                if let Some(f) = f.filter(|_| seen.insert(id.to_string())) {
                    println!("{f}\t{id}");
                }
            }
        }
        Ok(())
    })?;
    ensure!(!seen.is_empty(), "no Y-ampliconic gene found");
    Ok(())
}

/// contig, introns; without the strand (FLAIR and IsoQuant write `.` for some models)
type Chain = (String, Vec<Iv>);

fn chain((c, _, ex): (String, String, Vec<Iv>)) -> Option<Chain> {
    (ex.len() > 1).then(|| (c, introns_of(&ex).collect()))
}

fn chains(path: &str) -> Result<HashSet<Chain>> {
    Ok(transcripts(path)?.into_values().filter_map(chain).collect())
}

/// The listed genes -> family, and the RefSeq chains of these genes -> gene (the smallest id when two genes share a chain)
fn y_truth(reference: &str, list: &str) -> Result<(HashMap<String, String>, BTreeMap<Chain, String>)> {
    let mut family = HashMap::new();
    for l in open_text(list)?.lines() {
        let l = l?;
        let (f, g) = l.split_once('\t').context("not FAMILY, GENE")?;
        family.insert(g.to_string(), f.to_string());
    }
    let mut gene: HashMap<String, String> = HashMap::new();
    rows(reference, 9, |c| {
        if let Some(g) = quoted(c[8], "gene_id \"").filter(|g| c[2] == "exon" && family.contains_key(*g)) {
            gene.insert(quoted(c[8], "transcript_id \"").context("an exon without transcript_id")?.into(), g.into());
        }
        Ok(())
    })?;
    let mut truth: BTreeMap<Chain, String> = BTreeMap::new();
    for (t, x) in transcripts(reference)? {
        if let (Some(g), Some(c)) = (gene.get(&t), chain(x)) {
            let first = truth.entry(c).or_insert_with(|| g.clone());
            if g < first {
                *first = g.clone();
            }
        }
    }
    Ok((family, truth))
}

fn y_chains(reference: &str, list: &str, arms: &[String]) -> Result<()> {
    let arms = labelled(arms)?;
    let (truth, found) = rayon::join(|| y_truth(reference, list), || each(arms.iter().map(|a| a.1), chains));
    let ((family, truth), found) = (truth?, found?);
    println!("family\tgenes\tgenes with a multi-exon RefSeq chain\tRefSeq chains\t{}", arms.iter().map(|a| format!("{}: chains / copies", a.0)).collect::<Vec<_>>().join("\t"));
    let fams: BTreeSet<&str> = family.values().map(String::as_str).collect();
    for f in fams.into_iter().chain(["ALL"]) {
        let is = |g: &str| f == "ALL" || family[g] == f;
        // chains, and the genes they are of
        let count = |on: &dyn Fn(&Chain) -> bool| {
            let of: Vec<&String> = truth.iter().filter(|(c, g)| is(g) && on(c)).map(|x| x.1).collect();
            (of.len(), of.iter().collect::<HashSet<_>>().len())
        };
        let (n, genes) = count(&|_| true);
        let cells: String = found.iter().map(|m| count(&|c| m.contains(c))).map(|(n, genes)| format!("\t{n} / {genes}")).collect();
        println!("{f}\t{}\t{genes}\t{n}{cells}", family.keys().filter(|g| is(g)).count());
    }
    Ok(())
}

/// json.dumps(dict, indent=1) of keys and values that are JSON already
fn object<K: std::fmt::Display>(items: impl IntoIterator<Item = (K, String)>) -> String {
    let v: Vec<String> = items.into_iter().map(|(k, v)| format!(" \"{k}\": {}", v.replace('\n', "\n "))).collect();
    if v.is_empty() { "{}".into() } else { format!("{{\n{}\n}}", v.join(",\n")) }
}

/// What the arms (Rustle primary only, Rustle default, the other tools) found, compared.
fn compared<K: Ord>(found: &[BTreeSet<K>], tools: &[&str], family: impl Fn(&K) -> String) -> Vec<(&'static str, String)> {
    let (primary, default, others) = (&found[0], &found[1], &found[2..]);
    let by_family = |v: &BTreeSet<&K>| {
        let mut n: BTreeMap<String, usize> = BTreeMap::new();
        v.iter().for_each(|k| *n.entry(family(k)).or_default() += 1);
        object(n.into_iter().map(|(f, n)| (f, n.to_string())))
    };
    let per_tool = |n: &dyn Fn(&BTreeSet<K>) -> usize| object(tools.iter().zip(others).map(|(t, o)| (t, n(o).to_string())));
    let gained: BTreeSet<&K> = default.difference(primary).collect();
    let alone = |k: &&K| !others.iter().any(|o| o.contains(k));
    let only: BTreeSet<&K> = default.iter().filter(alone).collect();
    let missed: BTreeSet<&K> = others.iter().flatten().filter(|k| !default.contains(k)).collect();
    vec![
        ("rustle", default.len().to_string()),
        ("primary", primary.len().to_string()),
        ("gained", gained.len().to_string()),
        ("lost", primary.difference(default).count().to_string()),
        ("gained_fam", by_family(&gained)),
        ("gained_also", per_tool(&|o| gained.iter().filter(|k| o.contains(k)).count())),
        ("gained_no_other", gained.iter().filter(|k| alone(k)).count().to_string()),
        ("only_rustle", only.len().to_string()),
        ("only_rustle_fam", by_family(&only)),
        ("missed", missed.len().to_string()),
        ("missed_fam", by_family(&missed)),
        ("missed_by", per_tool(&|o| o.difference(default).count())),
        ("tools", per_tool(&|o| o.len())),
        ("rustle_not_tool", per_tool(&|o| default.difference(o).count())),
    ]
}

fn y_sets(sample: &str, reference: &str, list: &str, copies: &str, out: &str, arms: &[String]) -> Result<()> {
    let arms = labelled(arms)?;
    let tools: Vec<&str> = arms[2..].iter().map(|a| a.0).collect();
    let (mut modelled, mut family_of) = (vec![BTreeSet::new(); arms.len()], HashMap::new());
    for l in open_text(copies)?.lines().skip(1) {
        let l = l?;
        let [f, g, arm] = l.split('\t').collect::<Vec<_>>()[..] else { anyhow::bail!("{copies}: not three columns: {l}") };
        family_of.insert(g.to_string(), f.to_string());
        if let Some(i) = arms.iter().position(|a| a.0 == arm) {
            modelled[i].insert(g.to_string());
        }
    }
    let (truth, all) = rayon::join(|| y_truth(reference, list), || each(arms.iter().map(|a| a.1), chains));
    let ((family, truth), all) = (truth?, all?);
    let found: Vec<BTreeSet<&Chain>> = all.iter().map(|m| truth.keys().filter(|c| m.contains(*c)).collect()).collect();
    let mut chains = compared(&found, &tools, |c| family[&truth[*c]].clone());
    // a RefSeq chain Rustle has and the tool lacks: does the tool have another chain with one of its introns
    let lacks = tools.iter().enumerate().map(|(i, t)| {
        let introns: HashSet<(&str, Iv)> = all[i + 2].iter().flat_map(|c| c.1.iter().map(|x| (c.0.as_str(), *x))).collect();
        let (other, nothing): (Vec<&Chain>, Vec<&Chain>) = found[1].difference(&found[i + 2]).partition(|c| c.1.iter().any(|x| introns.contains(&(c.0.as_str(), *x))));
        (t, object([("different_chain_there", other.len().to_string()), ("nothing_there", nothing.len().to_string())]))
    });
    chains.push(("tool_lacks", object(lacks)));
    let copies = compared(&modelled, &tools, |g| family_of[g].clone());
    let text = object([("sample", format!("\"{sample}\"")), ("copies", object(copies)), ("chains", object(chains))]);
    std::fs::write(out, &text).with_context(|| format!("write {out}"))?;
    println!("{text}");
    Ok(())
}

// ---------- the CAT reference ----------

fn cat_gtf(gff: &str, out: &str) -> Result<()> {
    let (tmp, mut seen) = (format!("{out}.tmp"), HashSet::new());
    let mut w = create(&tmp)?;
    rows(gff, 9, |c| {
        if c[2] == "exon" {
            let a = attr_pairs(c[8]).1;
            let t = last_attr(&a, "transcript_id").filter(|t| !t.is_empty()).or(last_attr(&a, "Parent")).context("an exon without transcript")?;
            writeln!(w, "{}\ttranscript_id \"{t}\"; gene_id \"{}\";", c[..8].join("\t"), last_attr(&a, "gene_id").unwrap_or(t))?;
            if !seen.contains(t) {
                seen.insert(t.to_string());
            }
        }
        Ok(())
    })?;
    ensure!(!seen.is_empty(), "no exon lines");
    w.flush()?;
    std::fs::rename(&tmp, out)?;
    println!("{out} {} transcripts", seen.len());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gene(id: &str, strand: &str, exons: &[Iv]) -> Gene {
        Gene { id: id.into(), name: id.into(), biotype: "protein_coding".into(), chrom: "c".into(), strand: strand.into(), exons: exons.to_vec(), ..Default::default() }
    }

    fn write(d: &tempfile::TempDir, name: &str, text: &str) -> String {
        let p = d.path().join(name);
        std::fs::write(&p, text).unwrap();
        p.to_str().unwrap().into()
    }

    /// GTF exon lines of (transcript, strand, 0-based exons)
    fn gtf(tx: &[(&str, &str, &[Iv])]) -> String {
        tx.iter().flat_map(|(t, s, ex)| ex.iter().map(move |e| format!("c\tx\texon\t{}\t{}\t.\t{s}\t.\tgene_id \"g{t}\"; transcript_id \"{t}\";\n", e.0 + 1, e.1))).collect()
    }

    #[test]
    fn single_exon_copies_and_why_one_is_missing() {
        let d = tempfile::tempdir().unwrap();
        let genes = [gene("a", "+", &[(100, 150), (150, 200)]), gene("b", "+", &[(100, 200), (300, 400)]), gene("c", "-", &[(100, 200)])];
        let single = single_exon(&write(&d, "t", "target\tclass\tgene\nF\tx\ta\nF\tx\tb\nG\tx\tc\n"), &genes).unwrap();
        assert_eq!(single, [(0, ("F".into(), (100, 200))), (2, ("G".into(), (100, 200)))].into()); // touching exons are one block
        let m = |s: &str, x: Iv| (String::from("c"), s.to_string(), x);
        let on = |x: &[Mono]| modelled(&genes, &single, x);
        assert_eq!(on(&[m("+", (150, 250))]), [0].into()); // exactly half of either
        assert!(on(&[m("+", (151, 251)), m("+", (0, 201)), m(".", (100, 200))]).is_empty());
        let why = |built: &[Mono], dropped: &[(Mono, &str)], has: bool| cause(&genes[0], (100, 200), built, &dropped.iter().map(|x| (x.0.clone(), x.1.to_string())).collect::<Vec<_>>(), has);
        let (fits, long, across) = (m("+", (100, 200)), m("+", (0, 900)), m("-", (100, 200)));
        assert_eq!(why(&[], &[(fits.clone(), "overlap"), (fits.clone(), "floor"), (long.clone(), "z")], true), "dropped: floor+overlap");
        assert_eq!(why(&[fits], &[(long.clone(), "z")], true), "in x.gtf, lost after assembly");
        assert_eq!(why(&[], &[(long.clone(), "z"), (across.clone(), "y")], false), "built too long and dropped: z");
        assert_eq!(why(&[long], &[(across.clone(), "y")], false), "built too long");
        assert_eq!(why(&[], &[(across, "y")], false), "only on the other strand");
        assert_eq!(why(&[m("+", (0, 149))], &[], false), "no single-exon model");
    }

    #[test]
    fn members_calls_reads_and_totals() {
        let d = tempfile::tempdir().unwrap();
        let genes = [gene("a", "+", &[(100, 200), (300, 400)]), gene("b", "-", &[(1000, 1100)])];
        write(&d, "t_compara.tsv", "target\tclass\tgene\nC\tx\tb\n");
        write(&d, "t_hand.tsv", "target\tclass\tgene\nH\tx\tb\nH\tx\tgone\n");
        write(&d, "data80.json", r#"[{"id":"S1","g":[["b","B","pc","c:1-2",1,2,0,7],["a","A","pc","c:1-2",1,2,0,7]]}]"#);
        let m = members(d.path().to_str().unwrap(), &genes).unwrap();
        assert_eq!(m.iter().map(|m| (m.gene, &m.family[..], m.sets.len())).collect::<Vec<_>>(), [(0, "S1", 1), (1, "C", 3)]);
        let idx = Index::new(&genes);
        let call = |tx: &[(&str, &str, &[Iv])]| calls(&write(&d, "x.gtf", &gtf(tx)), &m, &genes, &idx).unwrap().into_iter().collect::<String>();
        assert_eq!(call(&[("1", ".", &[(100, 110), (350, 360)]), ("2", "-", &[(1000, 1100)])]), "FF"); // `.` stands for + in Index::gene
        assert_eq!(call(&[("1", "+", &[(100, 300)]), ("2", "-", &[(1000, 1060), (1090, 1100)])]), "cc"); // one exon over a spliced gene, spliced over one exon
        assert_eq!(call(&[("1", "+", &[(210, 220)]), ("2", "+", &[(1000, 1100)])]), "ao");
        assert_eq!(call(&[("1", "+", &[(400, 420)]), ("2", "-", &[(900, 1000)])]), "--"); // touching is not inside
        let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:5000\n\
            r1\t0\tc\t101\t0\t100M100N100M\t*\t0\t0\t*\t*\n\
            r2\t16\tc\t101\t9\t60M\t*\t0\t0\t*\t*\tts:A:-\n\
            r3\t16\tc\t101\t9\t60M\t*\t0\t0\t*\t*\n\
            r4\t256\tc\t101\t9\t60M\t*\t0\t0\t*\t*\n\
            r5\t0\tc\t151\t9\t150M\t*\t0\t0\t*\t*\n";
        let bam = crate::bam_tables::toy_bam(&d.path().join("x.bam"), sam);
        assert_eq!(reads(&bam, &m[0], &genes[0]).unwrap(), [1, 2, 1, 1, 1, 1, 0]); // r5 has a third of its bases in the exons
        let head = format!("gene\tname\tbiotype\tsets\tfamily\tlocus\texons\t{READ_COLUMNS}\tX\tY\n");
        let t = totals(&format!("{head}a\t\t\tsoto\t\t\t2\t0\t9\t9\t3\t0\t0\t0\tF\to\nb\t\t\tcompara,soto\t\t\t1\t0\t9\t9\t10\t0\t0\t0\tc\t-\nd\t\t\thand\t\t\t1\t0\t0\t0\t0\t0\t0\t0\tF\tF\n")).unwrap();
        assert_eq!(t, "all full>=3: 2  X 2 (1.000)  Y 0 (0.000)\nall full>=10: 1  X 1 (1.000)  Y 0 (0.000)\ncompara full>=3: 1  X 1 (1.000)  Y 0 (0.000)\ncompara full>=10: 1  X 1 (1.000)  Y 0 (0.000)\n\
            soto full>=3: 2  X 2 (1.000)  Y 0 (0.000)\nsoto full>=10: 1  X 1 (1.000)  Y 0 (0.000)\nsingle-exon 1 X 1 Y 0\nmembers 3 detectable (>=3 full reads) 2 no full read 1\n");
    }

    #[test]
    fn exon_bases_covered_by_any_transcript() {
        let d = tempfile::tempdir().unwrap();
        let (n, on) = exon_union(&write(&d, "x.gtf", &format!("#h\nc\tx\ttranscript\t1\t9\t.\t+\t.\t.\n{}", gtf(&[("1", "+", &[(0, 30)]), ("2", "-", &[(20, 50)])])))).unwrap();
        let g = |c: &str, a, b| (c.to_string(), vec![(a, b)]);
        assert_eq!((n, covered([g("c", 0, 100), g("c", 49, 100), g("c", 50, 100), g("d", 0, 9)].iter(), &on)), (1, (1, 1)));
    }

    #[test]
    fn exact_chains_and_who_finds_them() {
        let d = tempfile::tempdir().unwrap();
        let text = gtf(&[("1", "+", &[(0, 10), (20, 30), (40, 50)]), ("0", "+", &[(5, 10), (20, 30), (40, 45)]), ("2", "+", &[(100, 110), (120, 130)]), ("3", "+", &[(0, 9)]), ("9", "+", &[(1, 2), (3, 4)])]);
        let (family, truth) = y_truth(&write(&d, "r.gtf", &text), &write(&d, "g", "F\tg1\nF\tg0\nG\tg2\nG\tg3\n")).unwrap();
        // g0 and g1 share a chain, g3 has none, g9 is not listed
        assert_eq!(truth.iter().map(|(c, g)| (c.1.clone(), &g[..])).collect::<Vec<_>>(), [(vec![(10, 20), (30, 40)], "g0"), (vec![(110, 120)], "g2")]);
        assert_eq!(family.len(), 4);
        assert_eq!(chains(&write(&d, "t.gtf", &gtf(&[("x", ".", &[(3, 10), (20, 30), (40, 99)])]))).unwrap().iter().filter(|c| truth.contains_key(c)).count(), 1);
        let v = compared(&[[1, 2].into(), [2, 3, 4].into(), [3, 5].into()], &["T"], |k| format!("f{}", k % 2));
        let get = |k: &str| v.iter().find(|x| x.0 == k).unwrap().1.replace(['\n', ' '], "");
        assert_eq!(["gained", "lost", "gained_fam", "gained_also", "gained_no_other", "only_rustle", "missed_fam", "missed_by", "rustle_not_tool"].map(get), ["2", "1", "{\"f0\":1,\"f1\":1}", "{\"T\":1}", "1", "2", "{\"f1\":1}", "{\"T\":1}", "{\"T\":2}"]);
        assert_eq!(object([("a", object([("b", "1".into())])), ("c", object::<&str>([])), ("d", "2".into())]), "{\n \"a\": {\n  \"b\": 1\n },\n \"c\": {},\n \"d\": 2\n}");
    }

    #[test]
    fn y_families_by_symbol_and_the_cat_gtf() {
        assert_eq!(["CDY1B", "TSPY10", "RBMY1A1", "NPIPB3", "DAZL"].map(y_family), [Some("CDY"), Some("TSPY"), Some("RBMY"), None, None]);
        let d = tempfile::tempdir().unwrap();
        let out = d.path().join("o.gtf").to_str().unwrap().to_string();
        cat_gtf(&write(&d, "x.gff3", "#\nc\tx\tmRNA\t1\t9\t.\t+\t.\tID=t\nc\tx\texon\t1\t9\t.\t+\t.\tParent=p;transcript_id=t;gene_id=g\nc\tx\texon\t1\t9\t.\t+\t.\tParent=p;transcript_id=\n"), &out).unwrap();
        assert_eq!(read_text(&out).unwrap(), "c\tx\texon\t1\t9\t.\t+\t.\ttranscript_id \"t\"; gene_id \"g\";\nc\tx\texon\t1\t9\t.\t+\t.\ttranscript_id \"p\"; gene_id \"p\";\n");
    }
}
