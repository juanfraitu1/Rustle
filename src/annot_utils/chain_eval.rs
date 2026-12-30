//! `chain-eval MODE`: assemblies scored by their intron chains, and the small tables of the public pages made from them
//! (before 2026-12-24 the Python scripts of pages/lib, pages/comparison/jobs/lib and pages/pseudocode/*/jobs; tag
//! `python-2026-12-23`). A chain = contig, strand and the introns (0-based half-open) of a transcript with two or more exons.
//! `rustle chain-score` is something else: the filter of the pipeline.

use super::pair_score::rows;
use crate::graph::tree::Mt;
use anyhow::{bail, ensure, Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use rustle::guide::{verdict, GuideSet, Verdict};
use rustle::{create, gtf_attr, int, introns_of, last_attr, put_file, quoted, whole_attr};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::Write;
use std::path::Path;

type Iv = (i64, i64);
type Key = (String, String, Vec<Iv>);
type Keys = HashSet<Key>;

#[derive(clap::Subcommand)]
pub enum Mode {
    /// Chains per assembly, those of REF, sensitivity over the union of all assemblies' correct chains, precision
    Table {
        reference: String,
        /// a NAME that starts with `-` is scored but left out of the union
        #[arg(required = true, allow_hyphen_values = true, value_name = "NAME=GTF")]
        gtfs: Vec<String>,
    },
    /// PREFIX.guide.gtf = REF without 5/16 of its transcripts (md5 of the id), PREFIX.guide_decoy.gtf = with decoys, PREFIX.decoys.tsv
    Split { reference: String, prefix: String },
    /// Primary and secondary alignments that carry a guide chain whole, per chain (indexed BAM)
    Support { bam: String, guide: String, out: String },
    /// Guided assemblies on the hidden transcripts of `split`; the first GTF is Rustle's de novo one
    Guided {
        reference: String,
        prefix: String,
        support: String,
        #[arg(required = true, value_name = "NAME=GTF")]
        gtfs: Vec<String>,
    },
    /// Hidden chains, and how many of them at least one GTF has
    GuidedUnion {
        reference: String,
        prefix: String,
        #[arg(required = true)]
        gtfs: Vec<String>,
    },
    /// `guided` split by where a chain outside the guide sits: frag = contiguous run of one guide chain; ret = ordered subset
    /// of one; combo = only guide introns, new combination; newintron = guide introns and a new one; apart = no guide intron
    GuidedClasses {
        reference: String,
        prefix: String,
        #[arg(required = true, value_name = "NAME=GTF")]
        gtfs: Vec<String>,
    },
    /// RUSTLE's precision when cut by reads to the number of correct chains of OTHER, and OTHER's precision
    Cut { reference: String, rustle: String, other: String },
    /// Loci of DEFAULT without an exon in PRIMARY, STRINGTIE or FLAIR on the strand (a locus = overlapping transcripts)
    SeededLoci { reference: String, default: String, primary: String, stringtie: String, flair: String, out: String },
    /// Transcript and exon lines of the transcripts with a strand and well-formed exons, under new ids (SQANTI3 input)
    Prep { gtf: String, out: String },
    /// RefSeq GFF3 -> the truth GTF: one transcript per exon parent
    RefseqGtf { gff: String, out: String },
    /// Four tools against the truth of each set of SETS.tsv, and the correct chains any of them finds
    Sets { sets: String, run: String, arm: String },
    /// The SIRV spike-ins of set `es`: found and false per tool, and who has the ones Rustle lacks
    Sirv { sets: String, run: String, arm: String },
    /// ERCC spike-ins per tool: found = one exon, + strand, 0.8 of the contig; other = every further model on an ERCC contig
    Ercc {
        bam: String,
        /// primary alignments that make a spike-in expressed
        min_reads: usize,
        #[arg(required = true, value_name = "NAME=GTF")]
        gtfs: Vec<String>,
    },
    /// gffcompare class codes of the multi-exon transcripts, from DIR/SET/cmp.TOOL.gtf.tmap
    ClassCodes { dir: String },
    /// SQANTI3 categories of the multi-exon transcripts, from DIR/SET/TOOL/x_classification.txt
    SqantiCodes { dir: String },
    /// Which rule arms (RUN_DIR/ARM/x.final.gtf, else x.gtf) and the truth hold each chain: chains per combination
    RulePatterns {
        set: String,
        run_dir: String,
        truth: String,
        /// prefix of the contigs to score, `-` = all
        #[arg(allow_hyphen_values = true)]
        keep: String,
        out: String,
    },
    /// Effect of every decision and the ladder, from the table of `rule-patterns`
    RuleTable { patterns: String },
}

pub fn run(mode: Mode) -> Result<()> {
    match mode {
        Mode::Table { reference, gtfs } => table(&reference, &named(&gtfs)?),
        Mode::Split { reference, prefix } => split(&reference, &prefix),
        Mode::Support { bam, guide, out } => support(&bam, &guide, &out),
        Mode::Guided { reference, prefix, support, gtfs } => guided(&reference, &prefix, &support, &named(&gtfs)?),
        Mode::GuidedUnion { reference, prefix, gtfs } => guided_union(&reference, &prefix, &gtfs),
        Mode::GuidedClasses { reference, prefix, gtfs } => guided_classes(&reference, &prefix, &named(&gtfs)?),
        Mode::Cut { reference, rustle, other } => cut(&reference, &rustle, &other),
        Mode::SeededLoci { reference, default, primary, stringtie, flair, out } => seeded_loci(&reference, &default, [&primary, &stringtie, &flair], &out),
        Mode::Prep { gtf, out } => prep(&gtf, &out),
        Mode::RefseqGtf { gff, out } => refseq_gtf(&gff, &out),
        Mode::Sets { sets, run, arm } => score_sets(&sets, &run, &arm),
        Mode::Sirv { sets, run, arm } => sirv(&sets, &run, &arm),
        Mode::Ercc { bam, min_reads, gtfs } => ercc(&bam, min_reads, &named(&gtfs)?),
        Mode::ClassCodes { dir } => codes(&dir, |t| format!("cmp.{t}.gtf.tmap"), "class_code", "num_exons", "code"),
        Mode::SqantiCodes { dir } => codes(&dir, |t| format!("{t}/x_classification.txt"), "structural_category", "exons", "structural_category"),
        Mode::RulePatterns { set, run_dir, truth, keep, out } => rule_patterns(&set, &run_dir, &truth, &keep, &out),
        Mode::RuleTable { patterns } => {
            print!("{}", rule_table(&std::fs::read_to_string(&patterns).with_context(|| format!("read {patterns}"))?)?);
            Ok(())
        }
    }
}

// ---------- transcripts and chains ----------

struct Tx {
    id: String,
    chrom: String,
    strand: String,
    /// attribute column of its first exon line
    attrs: String,
    /// sorted, 1-based inclusive
    exons: Vec<Iv>,
}

impl Tx {
    fn key(&self) -> Key {
        (self.chrom.clone(), self.strand.clone(), chain(&self.exons))
    }
}

/// Introns, 0-based half-open.
fn chain(e: &[Iv]) -> Vec<Iv> {
    introns_of(e).map(|(a, b)| (a, b - 1)).collect()
}

/// The transcripts of a GTF in file order. A transcript = one id on one contig and strand, or with `by_id` one id.
fn transcripts(path: &str, by_id: bool) -> Result<Vec<Tx>> {
    let (mut out, mut at, mut cur): (Vec<Tx>, HashMap<(String, String, String), usize>, usize) = Default::default();
    rows(path, 9, |f| {
        if f[2] != "exon" {
            return Ok(());
        }
        let id = if by_id { gtf_attr(f[8], "transcript_id") } else { quoted(f[8], "transcript_id \"") }.context("no transcript_id")?;
        if !out.get(cur).is_some_and(|t| t.id == id && (by_id || (t.chrom == f[0] && t.strand == f[6]))) {
            let place = if by_id { ("", "") } else { (f[0], f[6]) };
            cur = *at.entry((place.0.into(), place.1.into(), id.into())).or_insert_with(|| {
                out.push(Tx { id: id.into(), chrom: f[0].into(), strand: f[6].into(), attrs: f[8].into(), exons: vec![] });
                out.len() - 1
            });
        }
        out[cur].exons.push((int(f[3])?, int(f[4])?));
        Ok(())
    })?;
    out.iter_mut().for_each(|t| t.exons.sort_unstable());
    Ok(out)
}

fn keys<'a>(t: impl IntoIterator<Item = &'a Tx>) -> Keys {
    t.into_iter().filter(|t| t.exons.len() > 1).map(Tx::key).collect()
}

/// The chains of several GTFs, read at the same time.
fn load<P: AsRef<str> + Sync>(paths: &[P], by_id: bool) -> Result<Vec<Keys>> {
    paths.par_iter().map(|p| Ok(keys(&transcripts(p.as_ref(), by_id)?))).collect()
}

fn named(args: &[String]) -> Result<Vec<(&str, &str)>> {
    args.iter().map(|a| a.split_once('=').with_context(|| format!("not NAME=GTF: {a}"))).collect()
}

fn both(a: &Keys, b: &Keys) -> usize {
    a.intersection(b).count()
}

fn part(a: usize, b: usize) -> f64 {
    a as f64 / b.max(1) as f64
}

/// a / b where nothing to divide by means a broken input
fn share(a: i64, b: usize, what: &str) -> Result<f64> {
    ensure!(b > 0, "no chains: {what}");
    Ok(a as f64 / b as f64)
}

fn table(reference: &str, gtfs: &[(&str, &str)]) -> Result<()> {
    let paths: Vec<&str> = std::iter::once(reference).chain(gtfs.iter().map(|g| g.1)).collect();
    let sets = load(&paths, false)?;
    let r = &sets[0];
    let found: HashSet<&Key> = gtfs.iter().zip(&sets[1..]).filter(|(g, _)| !g.0.starts_with('-')).flat_map(|(_, s)| s.intersection(r)).collect();
    println!("union {}", found.len());
    for ((name, _), s) in gtfs.iter().zip(&sets[1..]) {
        let c = both(s, r);
        println!("{name}\t{}\t{c}\t{:.4}\t{:.4}", s.len(), part(c, found.len()), part(c, s.len()));
    }
    Ok(())
}

// ---------- guided assembly on hidden transcripts ----------

fn hidden(id: &str) -> bool {
    rustle::md5(id.as_bytes())[15] & 15 < 5
}

/// Chains of the hidden transcripts that no transcript of the guide has.
fn hidden_chains(reference: &[Tx], guide: &Keys) -> Keys {
    let mut h = keys(reference.iter().filter(|t| hidden(&t.id)));
    h.retain(|k| !guide.contains(k));
    h
}

fn put_tx(w: &mut impl Write, prefix: &str, t: &Tx, exons: &[Iv]) -> Result<()> {
    let gene = gtf_attr(&t.attrs, "gene_id").filter(|g| !g.is_empty()).unwrap_or(&t.id);
    let span = [("transcript", (exons[0].0, exons[exons.len() - 1].1))];
    for (kind, (a, b)) in span.into_iter().chain(exons.iter().map(|e| ("exon", *e))) {
        writeln!(w, "{}\tguide\t{kind}\t{a}\t{b}\t.\t{}\t.\ttranscript_id \"{prefix}{}\"; gene_id \"{gene}\";", t.chrom, t.strand, t.id)?;
    }
    Ok(())
}

/// An intron whose genomic right end is moved 4-10 bases to a place no transcript uses: (exon it ends at, shift). The draws
/// are those of Python's random module, as in the guides of the published runs.
fn decoy(rnd: &mut Mt, t: &Tx, introns: &HashSet<(&str, Iv)>) -> Option<(usize, i64)> {
    let e = &t.exons;
    (0..20).find_map(|_| {
        let j = 1 + rnd.randbelow(e.len() as u64 - 1) as usize;
        let sign = [-1, 1][rnd.randbelow(2) as usize];
        let d = sign * (4 + rnd.randbelow(7) as i64);
        let (a, b) = e[j];
        let ok = e[j - 1].1 + 20 < a + d && a + d < b - 10 && !introns.contains(&(t.chrom.as_str(), (e[j - 1].1, a + d - 1)));
        ok.then_some((j, d))
    })
}

fn split(reference: &str, prefix: &str) -> Result<()> {
    let mut txs = transcripts(reference, true)?;
    txs.sort_by(|a, b| a.id.cmp(&b.id));
    let introns: HashSet<(&str, Iv)> = txs.iter().flat_map(|t| chain(&t.exons).into_iter().map(|i| (t.chrom.as_str(), i))).collect();
    let mut rnd = Mt::seed_int(1622);
    let (mut w, mut wd, mut list) = (create(&format!("{prefix}.guide.gtf"))?, create(&format!("{prefix}.guide_decoy.gtf"))?, create(&format!("{prefix}.decoys.tsv"))?);
    let (mut spliced, mut decoys) = (0, 0);
    for t in txs.iter().filter(|t| !hidden(&t.id)) {
        put_tx(&mut w, "", t, &t.exons)?;
        put_tx(&mut wd, "", t, &t.exons)?;
        spliced += (t.exons.len() >= 3) as usize;
        if t.exons.len() < 3 || spliced % 20 != 0 {
            continue;
        }
        if let Some((j, d)) = decoy(&mut rnd, t, &introns) {
            let mut e = t.exons.clone();
            e[j].0 += d;
            put_tx(&mut wd, "DECOY_", t, &e)?;
            writeln!(list, "DECOY_{}\t{}\t{}\t{j}\t{d}", t.id, t.chrom, t.strand)?;
            decoys += 1;
        }
    }
    for f in [&mut w, &mut wd, &mut list] {
        f.flush()?;
    }
    eprintln!("transcripts {}; hidden {}; decoys {decoys}", txs.len(), txs.iter().filter(|t| hidden(&t.id)).count());
    Ok(())
}

fn support(bam: &str, guide: &str, out: &str) -> Result<()> {
    let mut want: IndexMap<String, IndexMap<Vec<Iv>, [usize; 2]>> = IndexMap::new();
    for t in transcripts(guide, true)?.into_iter().filter(|t| t.exons.len() > 1) {
        want.entry(t.chrom).or_default().insert(chain(&t.exons), [0, 0]);
    }
    want.iter_mut().par_bridge().try_for_each(|(contig, chains)| {
        rustle::bam::each_record(bam, contig, 0, u64::MAX, |r, start| {
            let f = r.flags();
            if !f.is_unmapped() && !f.is_supplementary() {
                if let Some(n) = chains.get_mut(&rustle::bam::cigar_introns(start, r)?.0) {
                    n[f.is_secondary() as usize] += 1;
                }
            }
            Ok(())
        })
    })?;
    let mut w = create(out)?;
    for (contig, chains) in &want {
        for (ch, [primary, secondary]) in chains {
            let ch: Vec<String> = ch.iter().map(|(a, b)| format!("{a}-{b}")).collect();
            writeln!(w, "{contig}\t{}\t{primary}\t{secondary}", ch.join(","))?;
        }
    }
    Ok(w.flush()?)
}

/// The reference's transcripts, the chains of the guide and those of the decoys that are in the guide file with decoys.
fn guide_files(reference: &str, prefix: &str) -> Result<(Vec<Tx>, Keys, Keys)> {
    let mut t: Vec<Vec<Tx>> = [reference, &format!("{prefix}.guide_decoy.gtf")].par_iter().map(|p| transcripts(p, true)).collect::<Result<_>>()?;
    let (dec, gui): (Vec<Tx>, Vec<Tx>) = t.pop().unwrap().into_iter().partition(|t| t.id.starts_with("DECOY_"));
    Ok((t.pop().unwrap(), keys(&gui), keys(&dec)))
}

fn guided(reference: &str, prefix: &str, support: &str, gtfs: &[(&str, &str)]) -> Result<()> {
    let mut primary: HashMap<(String, Vec<Iv>), usize> = HashMap::new();
    rows(support, 4, |f| {
        let ch = f[1].split(',').map(|x| x.split_once('-').context("no intron").and_then(|(a, b)| Ok((int(a)?, int(b)?)))).collect::<Result<_>>()?;
        primary.insert((f[0].into(), ch), int(f[2])? as usize);
        Ok(())
    })?;
    let reads = |k: &Key| primary.get(&(k.0.clone(), k.2.clone())).copied().unwrap_or(0);
    let (reference, gui, dec) = guide_files(reference, prefix)?;
    let hid = hidden_chains(&reference, &gui);
    let supported: Keys = gui.iter().filter(|k| reads(k) >= 1).cloned().collect();
    println!(
        "guide chains {} (with >= 1 full-chain primary alignment {}); hidden chains {}; decoys {} (with a full-chain primary alignment {})",
        gui.len(), supported.len(), hid.len(), dec.len(), dec.iter().filter(|k| reads(k) >= 1).count()
    );
    let mut arms: Vec<(&str, Keys)> = gtfs.iter().map(|g| g.0).zip(load(&gtfs.iter().map(|g| g.1).collect::<Vec<_>>(), true)?).collect();
    let mut rescued: BTreeMap<usize, usize> = BTreeMap::new();
    for k in supported.difference(&arms[0].1) {
        *rescued.entry(reads(k).min(5)).or_default() += 1;
    }
    arms.insert(1, ("ours G1 (prototype)", arms[0].1.union(&supported).cloned().collect()));
    println!("arm\tchains\tguide chains found\tof supported\thidden found\tnon-guide chains\tnon-guide precision\tdecoys emitted");
    for (name, s) in &arms {
        let outside = s.iter().filter(|k| !gui.contains(*k) && !dec.contains(*k));
        let (n, good) = outside.fold((0, 0), |(n, g), k| (n + 1, g + hid.contains(k) as usize));
        println!("{name}\t{}\t{}\t{:.3}\t{}\t{n}\t{:.3}\t{}", s.len(), both(s, &gui), part(both(s, &supported), supported.len()), both(s, &hid), part(good, n), both(s, &dec));
    }
    let rescued: Vec<(usize, usize)> = rescued.into_iter().collect();
    // G1 holds every de novo chain by construction: the 0 is part of the published line
    println!("G1: de novo chains missing from G1 0; rescued {} by primary alignments: {rescued:?}", rescued.iter().map(|r| r.1).sum::<usize>());
    Ok(())
}

fn guided_union(reference: &str, prefix: &str, gtfs: &[String]) -> Result<()> {
    let hid = hidden_chains(&transcripts(reference, true)?, &load(&[format!("{prefix}.guide.gtf")], true)?[0]);
    let sets = load(gtfs, true)?;
    gtfs.iter().zip(&sets).for_each(|(p, s)| eprintln!("{} {p}", both(s, &hid)));
    println!("{} {}", hid.len(), hid.iter().filter(|k| sets.iter().any(|s| s.contains(*k))).count());
    Ok(())
}

const CLASSES: [&str; 5] = ["frag", "ret", "combo", "newintron", "apart"];

/// Index into CLASSES of a chain that is not a guide chain; `guide` = the guide on its contig and strand.
fn class(guide: Option<&GuideSet>, ch: &Vec<Iv>) -> usize {
    match verdict(guide, ch, 0) {
        Verdict::Fragment => 0,
        Verdict::Retained => 1,
        Verdict::NewIntronLow => 3,
        _ if guide.is_some_and(|g| g.has_intron(&ch[0])) => 2,
        _ => 4,
    }
}

fn guided_classes(reference: &str, prefix: &str, gtfs: &[(&str, &str)]) -> Result<()> {
    let (reference, gui, dec) = guide_files(reference, prefix)?;
    let hid = hidden_chains(&reference, &gui);
    let mut by: HashMap<(&str, &str), GuideSet> = HashMap::new();
    for (c, s, ch) in &gui {
        by.entry((c, s)).or_default().insert(ch.clone());
    }
    let count = |ks: &mut dyn Iterator<Item = &Key>| {
        let mut n = [0usize; 5];
        ks.for_each(|k| n[class(by.get(&(k.0.as_str(), k.1.as_str())), &k.2)] += 1);
        n
    };
    let line = |what: &str, n: [usize; 5]| println!("{what}\t{}\t{}", n.iter().sum::<usize>(), CLASSES.iter().zip(n).map(|(c, n)| format!("{c}={n}")).collect::<Vec<_>>().join("\t"));
    let arms: Vec<(&str, Keys)> = gtfs.iter().map(|g| g.0).zip(load(&gtfs.iter().map(|g| g.1).collect::<Vec<_>>(), true)?).collect();
    line("hidden", count(&mut hid.iter()));
    line("union", count(&mut hid.iter().filter(|k| arms.iter().any(|a| a.1.contains(*k)))));
    let with_guide: Vec<&Keys> = arms.iter().filter(|a| a.0.ends_with(" guided") || a.0.ends_with(" -G")).map(|a| &a.1).collect();
    println!("guided\t{}", gui.iter().chain(&hid).filter(|k| with_guide.iter().any(|s| s.contains(*k))).count());
    println!("arm\tchains\tguide\thidden\tnonguide\tprec_out\tprec_all\t{}", CLASSES.map(|c| format!("{c}:n/hid")).join("\t"));
    for (name, s) in &arms {
        let outside: Vec<&Key> = s.iter().filter(|k| !gui.contains(*k) && !dec.contains(*k)).collect();
        let (all, good) = (count(&mut outside.iter().copied()), count(&mut outside.iter().copied().filter(|k| hid.contains(*k))));
        let (g, h) = (both(s, &gui), both(s, &hid));
        let cells: Vec<String> = all.iter().zip(good).map(|(a, b)| format!("{a}/{b}")).collect();
        println!("{name}\t{}\t{g}\t{h}\t{}\t{:.3}\t{:.3}\t{}", s.len(), outside.len(), part(good.iter().sum(), outside.len()), part(g + h, s.len()), cells.join("\t"));
    }
    Ok(())
}

// ---------- the comparison page ----------

/// Precision of the chains (reads, correct) at the highest read cut that keeps `target` correct ones.
fn precision_at(mut v: Vec<(f64, bool)>, target: usize) -> Option<f64> {
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut good = v.iter().filter(|x| x.1).count();
    let mut best = None;
    for (i, x) in v.iter().enumerate() {
        if i == 0 || v[i - 1].0 < x.0 {
            if good < target {
                break;
            }
            best = Some(good as f64 / (v.len() - i) as f64);
        }
        good -= x.1 as usize;
    }
    best
}

fn cut(reference: &str, rustle: &str, other: &str) -> Result<()> {
    let sets = load(&[reference, other], false)?;
    let mut reads: HashMap<(String, String, String), f64> = HashMap::new();
    rows(rustle, 9, |f| {
        if f[2] == "transcript" {
            let id = quoted(f[8], "transcript_id \"").context("no transcript_id")?;
            let n = whole_attr(f[8], "reads").map_or(Ok(0.0), |x| x.parse()).context("reads")?;
            reads.insert((f[0].into(), f[6].into(), id.into()), n);
        }
        Ok(())
    })?;
    ensure!(!reads.is_empty(), "{rustle}: no transcript line, cannot cut on reads");
    let mut best: HashMap<Key, f64> = HashMap::new();
    for t in transcripts(rustle, false)?.into_iter().filter(|t| t.exons.len() > 1) {
        let k = t.key();
        let n = reads.get(&(t.chrom, t.strand, t.id)).copied().unwrap_or(0.0);
        let b = best.entry(k).or_insert(n);
        *b = b.max(n);
    }
    let target = both(&sets[0], &sets[1]);
    let ours = precision_at(best.into_iter().map(|(k, n)| (n, sets[0].contains(&k))).collect(), target);
    println!("{}\t{:?}", ours.map_or("None".into(), |x| format!("{x:?}")), share(target as i64, sets[1].len(), other)?);
    Ok(())
}

/// Exons per contig and strand, sorted, with their transcript; and the longest exon.
type ExonIndex<'a> = HashMap<(&'a str, &'a str), (Vec<(i64, i64, usize)>, i64)>;

fn exon_index(t: &[Tx]) -> ExonIndex<'_> {
    let mut out = ExonIndex::new();
    for (i, t) in t.iter().enumerate() {
        let v = out.entry((&t.chrom, &t.strand)).or_default();
        for (a, b) in &t.exons {
            v.0.push((a - 1, *b, i));
            v.1 = v.1.max(b - a + 1);
        }
    }
    out.values_mut().for_each(|v| v.0.sort_unstable());
    out
}

/// The transcripts with an exon on one of `exons`; a `.` strand on either side matches both.
fn on_exons(ix: &ExonIndex, chrom: &str, strand: &str, exons: &BTreeSet<Iv>) -> BTreeSet<usize> {
    let strands: &[&str] = match strand {
        "+" => &["+", "."],
        "-" => &["-", "."],
        _ => &["+", "-", "."],
    };
    let mut out = BTreeSet::new();
    for (v, longest) in strands.iter().filter_map(|s| ix.get(&(chrom, *s))) {
        for (a, b) in exons.iter().map(|e| (e.0 - 1, e.1)) {
            let i = v.partition_point(|x| x.0 < a - longest);
            out.extend(v[i..].iter().take_while(|x| x.0 < b).filter(|x| x.1 > a).map(|x| x.2));
        }
    }
    out
}

fn seeded_loci(reference: &str, default: &str, others: [&str; 3], out: &str) -> Result<()> {
    let gtfs: Vec<Vec<Tx>> = [reference, default, others[0], others[1], others[2]].par_iter().map(|p| transcripts(p, false)).collect::<Result<_>>()?;
    let ix: Vec<ExonIndex> = gtfs.iter().map(|t| exon_index(t)).collect();
    let reference = &gtfs[0];
    let known: HashSet<(&str, Vec<Iv>)> = reference.iter().filter(|t| t.exons.len() > 1).map(|t| (t.chrom.as_str(), chain(&t.exons))).collect();
    // an id used on several strands of a contig names the genes of all of them
    let mut genes: HashMap<(&str, &str), BTreeSet<&str>> = HashMap::new();
    for t in reference {
        genes.entry((&t.chrom, &t.id)).or_default().insert(quoted(&t.attrs, "gene \"").or_else(|| quoted(&t.attrs, "gene_id \"")).unwrap_or(""));
    }
    let mut by: IndexMap<(&str, &str), Vec<&Tx>> = IndexMap::new();
    for t in &gtfs[1] {
        by.entry((&t.chrom, &t.strand)).or_default().push(t);
    }
    let mut loci: Vec<(&str, &str, Vec<&Tx>)> = vec![];
    for ((c, s), mut ts) in by {
        ts.sort_by_key(|t| t.exons[0].0);
        let mut end = i64::MIN;
        for t in ts {
            let last = t.exons[t.exons.len() - 1].1;
            if t.exons[0].0 - 1 < end {
                loci.last_mut().unwrap().2.push(t);
                end = end.max(last);
            } else {
                loci.push((c, s, vec![t]));
                end = last;
            }
        }
    }
    let mut n: IndexMap<&str, usize> = IndexMap::new(); // printed in the order of the first locus that touches a line
    let mut count = |what, yes: bool| *n.entry(what).or_default() += yes as usize;
    let mut table = vec![];
    for (c, s, ts) in loci {
        let exons: BTreeSet<Iv> = ts.iter().flat_map(|t| t.exons.iter().copied()).collect();
        let [p, st, fl] = [2, 3, 4].map(|i| !on_exons(&ix[i], c, s, &exons).is_empty());
        count("loci", true);
        count("not in StringTie and not in FLAIR", !st && !fl);
        if p || st || fl {
            count("in primary-only run", p);
            continue;
        }
        let on: BTreeSet<&str> = on_exons(&ix[0], c, s, &exons).into_iter().flat_map(|i| genes[&(c, reference[i].id.as_str())].iter().copied()).collect();
        let exact = ts.iter().any(|t| t.exons.len() > 1 && known.contains(&(c, chain(&t.exons))));
        count("new with seeding, absent from StringTie and FLAIR", true);
        count("  of those on an annotated gene", !on.is_empty());
        count("  with an exact RefSeq intron chain", exact);
        let longest = ts.iter().map(|t| t.exons.len()).max().unwrap();
        count("  spliced", longest > 1);
        let names: String = on.into_iter().collect::<Vec<_>>().join(",").chars().take(80).collect();
        table.push((c, exons.first().unwrap().0 - 1, exons.last().unwrap().1, s, ts.len(), longest, names, exact as u8));
    }
    table.sort();
    let mut w = create(out)?;
    writeln!(w, "chrom\tstart\tend\tstrand\ttranscripts\tmax_exons\trefseq_genes\texact_chain")?;
    for (c, a, b, s, n, longest, names, exact) in table {
        writeln!(w, "{c}\t{a}\t{b}\t{s}\t{n}\t{longest}\t{names}\t{exact}")?;
    }
    w.flush()?;
    n.iter().for_each(|(k, v)| println!("{k}\t{v}"));
    Ok(())
}

fn prep(gtf: &str, out: &str) -> Result<()> {
    let mut txs: IndexMap<(String, String), (String, bool, Vec<Iv>)> = IndexMap::new();
    rows(gtf, 9, |f| {
        if f[2] == "exon" {
            let id = gtf_attr(f[8], "transcript_id").context("no transcript_id")?;
            let e = (int(f[3])?, int(f[4])?);
            let t = txs.entry((f[0].into(), id.into())).or_insert_with(|| (f[6].into(), true, vec![]));
            t.1 &= matches!(f[6], "+" | "-") && e.0 <= e.1;
            t.2.push(e);
        }
        Ok(())
    })?;
    let mut w = create(out)?;
    let mut n = 0;
    for ((c, _), (s, _, exons)) in txs.iter_mut().filter(|t| t.1 .1) {
        n += 1;
        exons.sort_unstable();
        let span = [("transcript", (exons[0].0, exons[exons.len() - 1].1))];
        for (kind, (a, b)) in span.into_iter().chain(exons.iter().map(|e| ("exon", *e))) {
            writeln!(w, "{c}\tprep\t{kind}\t{a}\t{b}\t.\t{s}\t.\tgene_id \"g{n}\"; transcript_id \"t{n}\";")?;
        }
    }
    w.flush()?;
    eprintln!("{gtf} kept {n} dropped {}", txs.len() - n); // comparison/jobs/lib/reduce.py reads `dropped N` from the log
    Ok(())
}

fn refseq_gtf(gff: &str, out: &str) -> Result<()> {
    ensure!(!out.ends_with(".gz"), "{out}: written as plain text, name it without .gz");
    let mut above: HashMap<String, (String, String)> = HashMap::new(); // id -> parent, gene name
    let mut exons: IndexMap<(String, String, String), Vec<(i64, i64, String)>> = IndexMap::new();
    rows(gff, 9, |f| {
        let a: Vec<(&str, &str)> = f[8].split(';').filter_map(|x| x.split_once('=')).collect();
        let get = |k| last_attr(&a, k);
        if f[2] == "exon" {
            for p in get("Parent").context("an exon without Parent")?.split(',') {
                exons.entry((f[0].into(), f[6].into(), p.into())).or_default().push((int(f[3])?, int(f[4])?, f[1].into()));
            }
        } else if let Some(id) = get("ID") {
            above.insert(id.into(), (get("Parent").unwrap_or("").into(), get("gene").or(get("Name")).unwrap_or("").into()));
        }
        Ok(())
    })?;
    let mut w = create(out)?;
    for ((c, s, t), e) in &mut exons {
        let gene = above.get(t).map_or("", |x| &x.0);
        let attrs = format!("transcript_id \"{t}\"; gene_id \"{gene}\"; gene_name \"{}\"", above.get(gene).map_or("", |x| &x.1));
        e.sort();
        writeln!(w, "{c}\t{}\ttranscript\t{}\t{}\t.\t{s}\t.\t{attrs}", e[0].2, e[0].0, e[e.len() - 1].1)?;
        if s != "+" {
            e.reverse();
        }
        for (i, (a, b, source)) in e.iter().enumerate() {
            writeln!(w, "{c}\t{source}\texon\t{a}\t{b}\t.\t{s}\t.\t{attrs}; exon_number \"{}\";", i + 1)?;
        }
    }
    Ok(w.flush()?)
}

// ---------- the simulations page ----------

/// One line of simulations/jobs/sets.tsv: name, truth, contig prefix (`-` = all), and each tool's de novo GTF.
struct Set {
    name: String,
    truth: String,
    keep: String,
    tools: [(&'static str, String); 4],
}

fn read_sets(path: &str, run: &str, arm: &str) -> Result<Vec<Set>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("read {path}"))?;
    let lines = text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty());
    lines
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            ensure!(f.len() >= 10, "{path}: fewer than ten columns: {l}");
            let or = |v: &str, file: &str| if v == "-" { format!("{run}/other/{}/{file}", f[0]) } else { v.into() };
            let tools = [
                ("Rustle", format!("{run}/runs/{}/{arm}/x.final.gtf", f[0])),
                ("StringTie", or(f[7], "st_dn.gtf")),
                ("IsoQuant", or(f[8], "iq_dn/x/x.transcript_models.gtf")),
                ("FLAIR", or(f[9], "fl_dn.isoforms.gtf")),
            ];
            Ok(Set { name: f[0].into(), truth: f[3].into(), keep: f[4].into(), tools })
        })
        .collect()
}

/// The chains of a GTF on contigs that start with `keep` (`-` = all).
fn kept(path: &str, keep: &str) -> Result<Keys> {
    let mut k = load(&[path], false)?.remove(0);
    k.retain(|k| keep == "-" || k.0.starts_with(keep));
    Ok(k)
}

fn score_sets(sets: &str, run: &str, arm: &str) -> Result<()> {
    let score = |s: &Set| -> Result<String> {
        let truth = kept(&s.truth, &s.keep)?;
        let found: Vec<Option<Keys>> = s.tools.par_iter().map(|(_, p)| Path::new(p).exists().then(|| kept(p, &s.keep)).transpose()).collect::<Result<_>>()?;
        let mut out = String::new();
        for ((tool, path), got) in s.tools.iter().zip(&found) {
            out += &match got {
                None => format!("{}\t{tool}\tMISSING\t{path}\n", s.name),
                Some(k) => {
                    let c = both(k, &truth);
                    format!("{}\t{tool}\t{}\t{c}\t{:.4}\t{:.4}\t{}\n", s.name, k.len(), part(c, k.len()), share(c as i64, truth.len(), &s.truth)?, truth.len())
                }
            };
        }
        let union = truth.iter().filter(|k| found.iter().flatten().any(|s| s.contains(*k))).count();
        Ok(out + &format!("{}\tunion\t{union}\n", s.name))
    };
    let out: Vec<String> = read_sets(sets, run, arm)?.par_iter().map(score).collect::<Result<_>>()?;
    print!("{}", out.concat());
    Ok(())
}

fn sirv(sets: &str, run: &str, arm: &str) -> Result<()> {
    let set = read_sets(sets, run, arm)?.into_iter().find(|s| s.name == "es").with_context(|| format!("{sets}: no set es"))?;
    let mut reference = transcripts(&set.truth, false)?;
    reference.retain(|t| t.chrom.starts_with("SIRV") && t.exons.len() > 1);
    let truth = keys(&reference);
    let got: Vec<Keys> = set.tools.par_iter().map(|t| kept(&t.1, "SIRV")).collect::<Result<_>>()?;
    for ((tool, _), k) in set.tools.iter().zip(&got) {
        let c = both(k, &truth);
        println!("{tool}\tfound\t{c}\tof\t{}\tfalse\t{}", truth.len(), k.len() - c);
    }
    let ours: Vec<&Key> = got[0].intersection(&truth).collect();
    let lack: Vec<String> = set.tools.iter().zip(&got).map(|(t, k)| format!("'{}': {}", t.0, ours.iter().filter(|x| !k.contains(**x)).count())).collect();
    println!("lack of Rustle {{{}}} Rustle alone {}", lack.join(", "), ours.iter().filter(|x| !got[1..].iter().any(|k| k.contains(**x))).count());
    reference.sort_by(|a, b| a.id.cmp(&b.id));
    for t in &reference {
        let k = t.key();
        if !got[0].contains(&k) {
            let who: Vec<&str> = set.tools.iter().zip(&got).filter(|(_, g)| g.contains(&k)).map(|(t, _)| t.0).collect();
            println!("missing\t{}\t{}", t.id, if who.is_empty() { "no tool".into() } else { who.join(", ") });
        }
    }
    Ok(())
}

fn ercc(bam: &str, min_reads: usize, gtfs: &[(&str, &str)]) -> Result<()> {
    let mut contigs = rustle::bam::contig_lengths(bam)?;
    contigs.retain(|c, _| c.starts_with("ERCC"));
    let names: Vec<&String> = contigs.keys().collect();
    let reads: Vec<usize> = names
        .par_iter()
        .map(|c| {
            let mut n = 0;
            rustle::bam::each_record(bam, c, 0, u64::MAX, |r, _| {
                n += (r.flags().bits() & 0x904 == 0) as usize;
                Ok(())
            })?;
            Ok(n)
        })
        .collect::<Result<_>>()?;
    let expressed: HashSet<&str> = names.iter().zip(&reads).filter(|x| *x.1 >= min_reads).map(|x| x.0.as_str()).collect();
    println!("# {} ERCC contigs, {} primary reads, {} with {min_reads} or more reads", contigs.len(), reads.iter().sum::<usize>(), expressed.len());
    println!("tool\tfound\tof\tother models\tof them spliced\ton ERCCs under the read bar");
    for (name, path) in gtfs {
        let mut txs = transcripts(path, false)?;
        txs.retain(|t| t.chrom.starts_with("ERCC"));
        let (mut found, mut other, mut spliced, mut low) = (HashSet::new(), 0, 0, 0);
        for t in &txs {
            let on = expressed.contains(t.chrom.as_str());
            let whole = on && t.strand == "+" && t.exons.len() == 1 && (t.exons[0].1 - t.exons[0].0 + 1) as f64 >= 0.8 * contigs[&t.chrom] as f64;
            if !(whole && found.insert(&t.chrom)) {
                other += 1;
                spliced += (t.exons.len() > 1) as usize;
                low += !on as usize;
            }
        }
        println!("{name}\t{}\t{}\t{other}\t{spliced}\t{low}", found.len(), expressed.len());
    }
    Ok(())
}

/// Multi-exon transcripts per value of column `code`, for each set and tool of the page.
fn codes(dir: &str, file: impl Fn(&str) -> String, code: &str, exons: &str, title: &str) -> Result<()> {
    println!("set\ttool\t{title}\ttranscripts");
    for set in ["dme", "mmu", "dre", "es", "heart"] {
        ensure!(Path::new(&format!("{dir}/{set}/done")).exists(), "{dir}/{set}/done is not there: the set is not finished");
        for tool in ["rustle", "stringtie", "flair", "isoquant"] {
            let path = format!("{dir}/{set}/{}", file(tool));
            let (mut at, mut n): (Option<(usize, usize)>, BTreeMap<String, usize>) = (None, BTreeMap::new());
            rows(&path, 1, |f| {
                if let Some((c, e)) = at {
                    ensure!(f.len() > c.max(e), "a short line");
                    if f[e] != "1" {
                        *n.entry(f[c].into()).or_default() += 1;
                    }
                } else {
                    let column = |k: &str| f.iter().position(|x| *x == k).with_context(|| format!("no column {k}"));
                    at = Some((column(code)?, column(exons)?));
                }
                Ok(())
            })?;
            n.iter().for_each(|(k, v)| println!("{set}\t{tool}\t{k}\t{v}"));
        }
    }
    Ok(())
}

// ---------- the rules page ----------

/// One decision off (or on) per arm, as in rules/jobs/arms.sbatch.
const OFF: [&str; 37] = [
    "floor1", "dup0", "gate_off", "snap_off", "jratio0", "frac0", "share0", "ism0", "ret0", "tss_off", "trunc5_off", "sub_off", "cs_off", "ext_on", "frac_resc0", "mis0", "cont0", "sep0", "prim0", "unsp0",
    "end_resc0", "oneread0", "fam0", "longi0", "endx0", "frac2", "own0", "own3", "overlap0", "primed_end0",
    "mfloor0", "primed0", "clust0", "nested0", "len0", "strand0", "sx0",
];
const LADDER: [&str; 11] = ["L0", "L1", "L2", "L3", "L4", "L5", "L6", "L7", "csr", "resc_off", "base"];

fn rule_patterns(set: &str, run_dir: &str, truth: &str, keep: &str, out: &str) -> Result<()> {
    // the ladder arms have their final layers off and are read from x.gtf
    let gtf = |a: &str| [format!("{run_dir}/{a}/x.final.gtf"), format!("{run_dir}/{a}/x.gtf")].into_iter().find(|p| Path::new(p).exists());
    let arms: Vec<(&str, String)> = OFF.iter().chain(&LADDER).filter_map(|a| Some((*a, gtf(a)?))).collect();
    let paths: Vec<&str> = std::iter::once(truth).chain(arms.iter().map(|a| a.1.as_str())).collect();
    let mut held: HashMap<Key, u64> = HashMap::new();
    for (i, s) in paths.par_iter().map(|p| kept(p, keep)).collect::<Result<Vec<_>>>()?.into_iter().enumerate() {
        s.into_iter().for_each(|k| *held.entry(k).or_default() |= 1 << i);
    }
    let mut n: HashMap<u64, usize> = HashMap::new();
    held.values().for_each(|b| *n.entry(*b).or_default() += 1);
    let mut n: Vec<(u64, usize)> = n.into_iter().collect();
    n.sort_by_key(|(bits, c)| (std::cmp::Reverse(*c), *bits));
    let head: String = arms.iter().map(|a| format!("\t{}", a.0)).collect();
    put_file(out, &(format!("# {set}\ttruth{head}\n") + &n.iter().map(|(b, c)| format!("{b:x}\t{c}\n")).collect::<String>()))
}

fn rule_table(patterns: &str) -> Result<String> {
    let mut lines = patterns.lines();
    let mut head = lines.next().and_then(|l| l.strip_prefix("# ")).context("not a table of rule-patterns")?.split('\t');
    let set = head.next().unwrap();
    let bit: HashMap<&str, u64> = head.enumerate().map(|(i, a)| (a, 1 << i)).collect();
    let rows: Vec<(u64, usize)> = lines.map(|l| l.split_once('\t').and_then(|(b, c)| Some((u64::from_str_radix(b, 16).ok()?, c.parse().ok()?))).with_context(|| format!("not a pattern: {l}"))).collect::<Result<_>>()?;
    let (Some(&t), Some(&b)) = (bit.get("truth"), bit.get("base")) else { bail!("{set}: no base arm") };
    // chains that every arm of `yes` holds and none of `no`
    let n = |yes: u64, no: u64| rows.iter().filter(|r| r.0 & yes == yes && r.0 & no == 0).map(|r| r.1).sum::<usize>();
    let bp = share(n(b | t, 0) as i64, n(b, 0), "base")?;
    let mut out = format!("## {set}\ttruth {}\nbase\t{}\t{}\t{bp:.4}\n", n(t, 0), n(b, 0), n(b | t, 0));
    out += "arm\treported\tcorrect\tprecision\tprecision the decision adds\twrong it removes\tcorrect it loses\tcorrect it gains\tshare of correct it costs\n";
    for arm in OFF {
        let Some(&a) = bit.get(arm) else {
            out += &format!("{arm}\tMISSING\n");
            continue;
        };
        let (all, good, lost, gain) = (n(a, 0), n(a | t, 0), n(a | t, b), n(b | t, a));
        let wrong = n(a, t | b) as i64 - n(b, t | a) as i64;
        let p = share(good as i64, all, arm)?;
        out += &format!("{arm}\t{all}\t{good}\t{p:.4}\t{:+.4}\t{wrong}\t{lost}\t{gain}\t{:.4}\n", bp - p, share(lost as i64 - gain as i64, good, arm)?);
    }
    out += "ladder\treported\tcorrect\tprecision\trecall\n";
    for arm in LADDER {
        if let Some(&a) = bit.get(arm) {
            let (all, good) = (n(a, 0), n(a | t, 0));
            out += &format!("{arm}\t{all}\t{good}\t{:.4}\t{:.4}\n", share(good as i64, all, arm)?, share(good as i64, n(t, 0), "truth")?);
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gtf(path: &Path, txs: &[(&str, &str, &str, &[Iv])]) -> String {
        let mut s = String::new();
        for (id, c, strand, exons) in txs {
            for (a, b) in *exons {
                s += &format!("{c}\tx\texon\t{a}\t{b}\t.\t{strand}\t.\tgene_id \"G{id}\"; transcript_id \"{id}\";\n");
            }
        }
        std::fs::write(path, s).unwrap();
        path.to_str().unwrap().into()
    }

    #[test]
    fn chains_and_how_ids_are_joined() {
        let d = tempfile::tempdir().unwrap();
        let p = gtf(&d.path().join("a.gtf"), &[("t", "1", "+", &[(300, 400), (100, 200)]), ("m", "1", "+", &[(5, 9)]), ("t", "2", "-", &[(500, 600), (700, 800)])]);
        let by_place = load(&[&p], false).unwrap().remove(0);
        assert_eq!(by_place, [("1".into(), "+".into(), vec![(200, 299)]), ("2".into(), "-".into(), vec![(600, 699)])].into_iter().collect());
        assert_eq!(load(&[&p], true).unwrap()[0].iter().next().unwrap().2.len(), 3); // one transcript of four exons
    }

    #[test]
    fn a_chain_outside_the_guide_has_one_class() {
        let mut g = GuideSet::default();
        g.insert(vec![(1, 2), (3, 4), (5, 6)]);
        g.insert(vec![(1, 2), (7, 8)]);
        let name = |ch: &[Iv]| CLASSES[class(Some(&g), &ch.to_vec())];
        assert_eq!([name(&[(3, 4), (5, 6)]), name(&[(1, 2), (5, 6)]), name(&[(1, 2), (9, 9)]), name(&[(8, 8), (9, 9)])], ["frag", "ret", "newintron", "apart"]);
        assert_eq!((name(&[(5, 6), (7, 8)]), CLASSES[class(None, &vec![(1, 2)])]), ("combo", "apart"));
    }

    #[test]
    fn hidden_transcripts_and_decoys_are_those_of_the_python_script() {
        // int(hashlib.md5(x).hexdigest()[-1], 16) < 5
        assert_eq!(["", "a", "abc"].map(hidden), [false, true, true]); // digests end in e, 1, 2
        let t = Tx { id: "t".into(), chrom: "1".into(), strand: "+".into(), attrs: String::new(), exons: vec![(1, 100), (1000, 1100), (2000, 2100)] };
        let draw = |r: &mut Mt| (1 + r.randbelow(2) as usize, [-1, 1][r.randbelow(2) as usize] * (4 + r.randbelow(7) as i64));
        let (first, second) = {
            let mut r = Mt::seed_int(1622);
            (draw(&mut r), draw(&mut r))
        };
        assert_eq!(decoy(&mut Mt::seed_int(1622), &t, &HashSet::new()), Some(first));
        let taken = [("1", (t.exons[first.0 - 1].1, t.exons[first.0].0 + first.1 - 1))].into_iter().collect();
        assert_eq!(decoy(&mut Mt::seed_int(1622), &t, &taken), Some(second)); // an annotated intron is no decoy
    }

    #[test]
    fn the_cut_is_the_highest_that_keeps_the_target() {
        let v = vec![(1.0, false), (1.0, true), (2.0, false), (3.0, true), (3.0, true)];
        assert_eq!(precision_at(v.clone(), 3), Some(0.6));
        assert_eq!(precision_at(v.clone(), 2), Some(1.0));
        assert_eq!(precision_at(v, 4), None);
    }

    #[test]
    fn seeded_loci_are_new_only_without_an_exon_of_the_others() {
        let d = tempfile::tempdir().unwrap();
        let f = |n: &str| d.path().join(n);
        let r = gtf(&f("r"), &[("r1", "1", "+", &[(1001, 1100), (1201, 1300)])]);
        let def = gtf(&f("d"), &[("a", "1", "+", &[(1050, 1100), (1201, 1250)]), ("b", "1", "+", &[(1240, 1400)]), ("c", "1", "+", &[(5000, 5100)])]);
        let pri = gtf(&f("p"), &[("x", "1", "-", &[(1000, 1400)]), ("y", "1", ".", &[(5100, 5200)])]);
        let none = gtf(&f("n"), &[]);
        let out = f("o").to_str().unwrap().to_string();
        seeded_loci(&r, &def, [&pri, &none, &none], &out).unwrap();
        let t = std::fs::read_to_string(out).unwrap();
        assert_eq!(t.lines().skip(1).collect::<Vec<_>>(), ["1\t1049\t1400\t+\t2\t2\tGr1\t1"]);
    }

    #[test]
    fn prep_drops_transcripts_without_a_strand_or_with_a_backward_exon() {
        let d = tempfile::tempdir().unwrap();
        let p = gtf(&d.path().join("a"), &[("a", "1", ".", &[(1, 5)]), ("b", "1", "-", &[(20, 30), (1, 5)]), ("c", "1", "+", &[(9, 8)]), ("b", "2", "+", &[(1, 5)])]);
        let out = d.path().join("o");
        prep(&p, out.to_str().unwrap()).unwrap();
        let t = std::fs::read_to_string(out).unwrap();
        let l: Vec<&str> = t.lines().collect();
        assert_eq!((l.len(), l[0]), (5, "1\tprep\ttranscript\t1\t30\t.\t-\t.\tgene_id \"g1\"; transcript_id \"t1\";"));
        assert_eq!(l[4], "2\tprep\texon\t1\t5\t.\t+\t.\tgene_id \"g2\"; transcript_id \"t2\";");
    }

    #[test]
    fn a_refseq_gene_without_transcripts_is_its_own_transcript() {
        let d = tempfile::tempdir().unwrap();
        let (gff, out) = (d.path().join("a.gff"), d.path().join("o.gtf"));
        let l = |kind: &str, a: i64, b: i64, attrs: &str| format!("c\tS\t{kind}\t{a}\t{b}\t.\t-\t.\t{attrs}\n");
        let text = l("gene", 1, 50, "ID=g;Name=N") + &l("mRNA", 1, 50, "ID=t;Parent=g") + &l("exon", 1, 10, "ID=e1;Parent=t") + &l("exon", 40, 50, "ID=e2;Parent=t") + &l("exon", 1, 50, "ID=e3;Parent=g");
        std::fs::write(&gff, text).unwrap();
        refseq_gtf(gff.to_str().unwrap(), out.to_str().unwrap()).unwrap();
        let t = std::fs::read_to_string(out).unwrap();
        let l: Vec<&str> = t.lines().collect();
        assert_eq!(l[0], "c\tS\ttranscript\t1\t50\t.\t-\t.\ttranscript_id \"t\"; gene_id \"g\"; gene_name \"N\"");
        assert_eq!(l[1], "c\tS\texon\t40\t50\t.\t-\t.\ttranscript_id \"t\"; gene_id \"g\"; gene_name \"N\"; exon_number \"1\";");
        assert!(l[3].ends_with("transcript_id \"g\"; gene_id \"\"; gene_name \"\""));
    }

    #[test]
    fn the_rule_table_follows_from_the_patterns() {
        // truth = 1, floor1 = 2, base = 4
        let t = rule_table("# s\ttruth\tfloor1\tbase\n7\t6\n6\t2\n2\t4\n3\t1\n5\t1\n1\t2\n").unwrap();
        let l: Vec<&str> = t.lines().collect();
        assert_eq!(l[..2], ["## s\ttruth 10", "base\t9\t7\t0.7778"]);
        assert_eq!(l[3], "floor1\t13\t7\t0.5385\t+0.2393\t4\t1\t1\t0.0000");
        assert_eq!((l[4], *l.last().unwrap()), ("dup0\tMISSING", "base\t9\t7\t0.7778\t0.7000"));
        assert!(rule_table("# s\ttruth\n1\t1\n").is_err());
    }
}
