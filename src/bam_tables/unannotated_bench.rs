//! `rustle unannotated-bench STEP`: how many copies `rustle unannotated-copies` finds when the answer is known (register 2621).
//!
//! `hide`    a part of an annotation taken away: every pseudogene with a listed parent and half of the members of each group of
//!           recent paralogs, in the groups of one half (--half dev | test: md5 parity of the group) -> PREFIX.visible.gtf, PREFIX.truth.tsv
//! `plant`   copies written over gene-free sequence of a genome, so that no coordinate changes -> PREFIX.fa(.fai), PREFIX.truth.tsv
//!           PREFIX.pairs.copies.tsv (the paralog groups behind the mosaics, for `rustle graph stage`) and PREFIX.fq, simulated reads of the transcribed copies and of every source gene (error model of `copies-bench plant`).
//!           Kinds: full (the gene with its introns), partial (a run of 0.4 of its exons), intronless (its transcript + poly(A)),
//!           partial_paralog (the same of a gene with a recent paralog: must not be called complete by way of a relative),
//!           mosaic (the first half of one recent paralog, the second of another, joined inside an intron)
//! `score`   PREFIX of a run against a truth table: per kind and divergence the copies found (>= half of their exon bases in one
//!           place, same strand), with the right structure, the right source and the right call of `expressed`; with --annot the
//!           share of all places on an exon of that annotation (same strand), and of the same places moved 50 kb
//!
//! Truth table: id, kind, divergence, contig, strand, exons (0-based half-open, a-b,a-b), sources, structure, expressed, hidden_by
//! (share of the exon bases on a visible exon: a copy with >= 0.1 cannot be called and is counted apart),
//! transcripts (exons per transcript, `;` between them): `found_one_transcript` asks for half of any one of them.
use super::copies_bench::{mutate, Plant};
use super::unannotated::{bases, read_models, Models, Tx};
use super::Iv;
use crate::graph::tree::Mt;
use anyhow::{bail, ensure, Context, Result};
use indexmap::IndexMap;
use rustle::genome::IndexedFasta;
use rustle::{create, int, md5, merge_ivs, open_text, read_text, shared_bases, uf_find, uf_union};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::{BufRead, Write};

const HEAD: &str = "id\tkind\tdivergence\tcontig\tstrand\texons\tsources\tstructure\texpressed\thidden_by\ttranscripts\n";
const DIV: [f64; 6] = [0.005, 0.02, 0.05, 0.10, 0.15, 0.20];
const PAD: i64 = 10_000;

#[derive(clap::Subcommand)]
pub enum Step {
    /// take annotated copies away: --annot GTF --relations TSV (gene_a, name_a, gene_b, name_b, relation)
    Hide {
        #[arg(long)]
        annot: String,
        #[arg(long)]
        relations: String,
        #[arg(long)]
        half: String,
        #[arg(long)]
        out: String,
    },
    /// write copies into gene-free sequence and simulate reads
    Plant {
        #[arg(long)]
        annot: String,
        #[arg(long)]
        relations: String,
        #[arg(long)]
        fasta: String,
        #[arg(long)]
        out: String,
        #[arg(long)]
        seed: i64,
        /// copies per kind and divergence
        #[arg(long, default_value_t = 40)]
        each: usize,
    },
    /// a run of `unannotated-copies` against a truth table
    Score {
        #[arg(long)]
        run: String,
        #[arg(long)]
        truth: Option<String>,
        #[arg(long)]
        annot: Option<String>,
        /// the same run without the planted copies: its places are not counted against the precision
        #[arg(long)]
        base: Option<String>,
    },
}

pub fn run(s: Step) -> Result<()> {
    match s {
        Step::Hide { annot, relations, half, out } => hide(&annot, &relations, &half, &out),
        Step::Plant { annot, relations, fasta, out, seed, each } => plant(&annot, &relations, &fasta, &out, seed, each),
        Step::Score { run, truth, annot, base } => score(&run, truth.as_deref(), annot.as_deref(), base.as_deref()),
    }
}

/// (gene_a, gene_b, relation) of the two relations used
fn pairs(path: &str) -> Result<Vec<(String, String, bool)>> {
    let mut v = Vec::new();
    for l in open_text(path)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() > 4, "{path}: fewer than five columns: {l}");
        if f[4] == "pseudogene_of" || f[4] == "paralog_recent" {
            v.push((f[0].into(), f[2].into(), f[4] == "pseudogene_of"));
        }
    }
    ensure!(!v.is_empty(), "{path} has no pseudogene_of or paralog_recent row");
    Ok(v)
}

/// groups of genes joined by `links`
fn components<'a>(links: impl Iterator<Item = (&'a str, &'a str)>) -> Vec<BTreeSet<&'a str>> {
    let mut id: IndexMap<&str, usize> = IndexMap::new();
    let mut p = Vec::new();
    for (a, b) in links {
        let [x, y] = [a, b].map(|g| {
            let n = id.len();
            let i = *id.entry(g).or_insert(n);
            if i == n {
                p.push(n);
            }
            i
        });
        uf_union(&mut p, x, y);
    }
    let mut g: BTreeMap<usize, BTreeSet<&str>> = BTreeMap::new();
    for (n, i) in &id {
        g.entry(uf_find(&mut p, *i)).or_default().insert(n);
    }
    g.into_values().collect()
}

fn list(ex: &[Iv]) -> String {
    ex.iter().map(|e| format!("{}-{}", e.0, e.1)).collect::<Vec<_>>().join(",")
}

/// gene -> contig, strand, merged exons of all its transcripts
fn genes(m: &Models) -> IndexMap<&str, (&str, bool, Vec<Iv>)> {
    let mut g: IndexMap<&str, (&str, bool, Vec<Iv>)> = IndexMap::new();
    for x in m.tx.values() {
        g.entry(&x.gene).or_insert((&x.contig, x.plus, vec![])).2.extend(&x.exons);
    }
    for b in &m.bare {
        g.entry(&b.3).or_insert((&b.0, b.1, vec![])).2.push(b.2);
    }
    g.values_mut().for_each(|x| x.2 = merge_ivs(std::mem::take(&mut x.2)));
    g
}

type Known<'a> = HashMap<(&'a str, bool), Vec<Iv>>;
fn by_strand<'a>(g: impl Iterator<Item = (&'a str, bool, &'a [Iv])>) -> Known<'a> {
    let mut k: Known = HashMap::new();
    for (c, p, ex) in g {
        k.entry((c, p)).or_default().extend(ex);
    }
    k.values_mut().for_each(|v| *v = merge_ivs(std::mem::take(v)));
    k
}

fn on(k: &Known, c: &str, plus: bool, ex: &[Iv]) -> i64 {
    let Some(v) = k.get(&(c, plus)) else { return 0 };
    let i = v.partition_point(|x| x.1 <= ex[0].0);
    let j = v.partition_point(|x| x.0 < ex[ex.len() - 1].1);
    shared_bases(&v[i..j.max(i)], ex)
}

fn bp(ex: &[Iv]) -> i64 {
    ex.iter().map(|e| e.1 - e.0).sum()
}

fn hide(annot: &str, relations: &str, half: &str, out: &str) -> Result<()> {
    let parity = match half {
        "dev" => 0,
        "test" => 1,
        _ => bail!("--half is dev or test"),
    };
    let (m, rel) = (read_models(annot)?, pairs(relations)?);
    let all = genes(&m);
    let rel: Vec<_> = rel.into_iter().filter(|r| all.contains_key(r.0.as_str()) && all.contains_key(r.1.as_str())).collect();
    let mine: HashSet<&str> = components(rel.iter().map(|r| (r.0.as_str(), r.1.as_str()))).into_iter().filter(|g| md5(g.first().unwrap().as_bytes())[0] % 2 == parity).flatten().collect();
    let mut gone: BTreeMap<&str, &str> = rel.iter().filter(|r| r.2 && mine.contains(r.0.as_str())).map(|r| (r.0.as_str(), "pseudogene")).collect();
    for g in components(rel.iter().filter(|r| !r.2 && mine.contains(r.0.as_str())).map(|r| (r.0.as_str(), r.1.as_str()))) {
        let mut v: Vec<&str> = g.into_iter().filter(|x| !gone.contains_key(x)).collect();
        v.sort_by_key(|x| md5(x.as_bytes()));
        v.truncate(v.len() / 2);
        gone.extend(v.into_iter().map(|x| (x, "paralog")));
    }
    let mut txs: HashMap<&str, Vec<String>> = HashMap::new();
    m.tx.values().filter(|x| gone.contains_key(x.gene.as_str())).for_each(|x| txs.entry(&x.gene).or_default().push(list(&x.exons)));
    let left = by_strand(all.iter().filter(|x| !gone.contains_key(x.0)).map(|x| (x.1 .0, x.1 .1, &x.1 .2[..])));
    let mut near: HashMap<&str, BTreeSet<&str>> = HashMap::new();
    for (a, b, _) in &rel {
        for (x, y) in [(a, b), (b, a)] {
            if gone.contains_key(x.as_str()) && !gone.contains_key(y.as_str()) {
                near.entry(x).or_default().insert(y);
            }
        }
    }
    let mut w = create(&format!("{out}.truth.tsv"))?;
    w.write_all(HEAD.as_bytes())?;
    for (g, kind) in &gone {
        let (c, plus, ex) = &all[g];
        // a gene without a visible relative has nothing to be found with
        let Some(src) = near.get(g) else { continue };
        let st = if ex.len() > 1 { "spliced" } else { "one_block" };
        writeln!(w, "{g}\t{kind}\t.\t{c}\t{}\t{}\t{}\t{st}\t.\t{:.3}\t{}", if *plus { '+' } else { '-' }, list(ex), src.iter().copied().collect::<Vec<_>>().join(","), on(&left, c, *plus, ex) as f64 / bp(ex) as f64, txs.get(g).map_or(list(ex), |v| v.join(";")))?;
    }
    w.flush()?;
    let mut w = create(&format!("{out}.visible.gtf"))?;
    for l in open_text(annot)?.lines() {
        let l = l?;
        if l.starts_with('#') || rustle::gtf_attr(&l, "gene_id").is_none_or(|g| !gone.contains_key(g)) {
            writeln!(w, "{l}")?;
        }
    }
    w.flush()?;
    println!("hidden {} pseudogenes, {} recent paralogs", gone.values().filter(|k| **k == "pseudogene").count(), gone.values().filter(|k| **k == "paralog").count());
    Ok(())
}

// ---------- plant ----------

/// A copy before it is written: sequence on its own strand and its exons there.
#[derive(Clone, Debug)]
struct Piece {
    seq: Vec<u8>,
    exons: Vec<Iv>,
}

/// genome [s, e) on the strand of `x`, with exons lo..hi (transcript order) of it
fn cut(fa: &IndexedFasta, x: &Tx, s: i64, e: i64, lo: usize, hi: usize) -> Result<Piece> {
    let n = x.exons.len();
    let mut ex: Vec<Iv> = if x.plus { x.exons[lo..hi].iter().map(|a| (a.0 - s, a.1 - s)).collect() } else { x.exons[n - hi..n - lo].iter().map(|a| (e - a.1, e - a.0)).collect() };
    ex.sort_unstable();
    Ok(Piece { seq: bases(fa, &x.contig, x.plus, &[(s, e)])?, exons: ex })
}

/// genome span of exons lo..hi (transcript order)
fn span(x: &Tx, lo: usize, hi: usize) -> Iv {
    let n = x.exons.len();
    let v = if x.plus { &x.exons[lo..hi] } else { &x.exons[n - hi..n - lo] };
    (v[0].0, v[v.len() - 1].1)
}

/// The first k exons of a, the rest of b, joined in the middle of intron k of each.
fn mosaic(fa: &IndexedFasta, a: &Tx, b: &Tx, k: usize) -> Result<Piece> {
    let middle = |x: &Tx| {
        let (l, r) = (span(x, 0, k), span(x, k, x.exons.len()));
        if x.plus { (l.1 + r.0) / 2 } else { (r.1 + l.0) / 2 }
    };
    let (ma, mb) = (middle(a), middle(b));
    let (sa, sb) = (span(a, 0, k), span(b, k, b.exons.len()));
    let mut p = if a.plus { cut(fa, a, sa.0, ma, 0, k)? } else { cut(fa, a, ma, sa.1, 0, k)? };
    let q = if b.plus { cut(fa, b, mb, sb.1, k, b.exons.len())? } else { cut(fa, b, sb.0, mb, k, b.exons.len())? };
    let n = p.seq.len() as i64;
    p.seq.extend(q.seq);
    p.exons.extend(q.exons.iter().map(|e| (e.0 + n, e.1 + n)));
    Ok(p)
}

/// Substitutions 0.9, one-base insertions and deletions 0.05 each, at `rate` per base; exons follow.
fn diverge(p: &Piece, rate: f64, rng: &mut Mt) -> Piece {
    let (mut s, mut to) = (Vec::with_capacity(p.seq.len() + 64), Vec::with_capacity(p.seq.len() + 1));
    for &b in &p.seq {
        to.push(s.len() as i64);
        let u = rng.res53();
        if u >= rate {
            s.push(b);
            continue;
        }
        let other: Vec<u8> = b"ACGT".iter().copied().filter(|x| *x != b.to_ascii_uppercase()).collect();
        let o = other[rng.randbelow(other.len() as u64) as usize];
        let o = if b.is_ascii_lowercase() { o.to_ascii_lowercase() } else { o };
        if u < rate * 0.9 {
            s.push(o);
        } else if u < rate * 0.95 {
            s.extend([b, o]);
        }
    }
    to.push(s.len() as i64);
    Piece { exons: p.exons.iter().map(|e| (to[e.0 as usize], to[e.1 as usize])).collect(), seq: s }
}

/// `seq` written over PATH at 0-based `start` of a contig whose .fai row is (offset, bases per line, bytes per line)
fn overwrite(f: &std::fs::File, fai: (u64, u64, u64), start: i64, seq: &[u8]) -> Result<()> {
    use std::os::unix::fs::FileExt;
    let (off, lb, lw) = fai;
    let (mut p, mut i) = (start as u64, 0);
    while i < seq.len() {
        let n = ((lb - p % lb) as usize).min(seq.len() - i);
        f.write_all_at(&seq[i..i + n], off + p / lb * lw + p % lb)?;
        p += n as u64;
        i += n;
    }
    Ok(())
}

fn plant(annot: &str, relations: &str, fasta: &str, out: &str, seed: i64, each: usize) -> Result<()> {
    let (m, rel, fa) = (read_models(annot)?, pairs(relations)?, IndexedFasta::open(fasta).with_context(|| format!("open {fasta}"))?);
    let mut rng = Mt::seed_int(seed);
    // one model per gene: most exons, then longest
    let mut top: BTreeMap<&str, &Tx> = BTreeMap::new();
    for x in m.tx.values() {
        let t = top.entry(&x.gene).or_insert(x);
        if (x.exons.len(), x.len()) > (t.exons.len(), t.len()) {
            *t = x;
        }
    }
    let fits = |x: &Tx| x.exons.len() >= 5 && (600..=6000).contains(&x.len()) && x.exons[x.exons.len() - 1].1 - x.exons[0].0 <= 40_000;
    let coding: HashSet<String> = open_text(annot)?.lines().map_while(|l| l.ok()).filter(|l| l.contains("\tgene\t") && l.contains("gene_biotype \"protein_coding\"")).filter_map(|l| rustle::gtf_attr(&l, "gene_id").map(str::to_string)).collect();
    let src: Vec<&str> = top.iter().filter(|x| fits(x.1) && coding.contains(*x.0)).map(|x| *x.0).collect();
    let duo: Vec<(&str, &str)> = rel.iter().filter(|r| !r.2).filter_map(|r| {
        let (a, b) = (top.get_key_value(r.0.as_str())?, top.get_key_value(r.1.as_str())?);
        (fits(a.1) && fits(b.1) && a.1.exons.len() == b.1.exons.len() && a.1.len() * 5 > b.1.len() * 4 && b.1.len() * 5 > a.1.len() * 4).then_some((*a.0, *b.0))
    }).collect();
    let need = 3 * DIV.len() * each;
    ensure!(src.len() >= need && !duo.is_empty(), "{} source genes for {need} copies, {} paralog pairs", src.len(), duo.len());

    let mut plan: Vec<(&str, f64, Vec<&str>)> = Vec::new();
    let drawn = rng.sample(src.len(), need);
    for (i, &g) in drawn.iter().enumerate() {
        plan.push((["full", "partial", "intronless"][i % 3], DIV[i / 3 % DIV.len()], vec![src[g]]));
    }
    // at most three pairs of one group of paralogs: pairs grow with the square of a family (TSPY was a third of them)
    let group: HashMap<&str, usize> = components(duo.iter().copied()).into_iter().enumerate().flat_map(|(i, g)| g.into_iter().map(move |x| (x, i))).collect();
    let mut taken: HashMap<usize, usize> = HashMap::new();
    let mut few = rng.sample(duo.len(), duo.len());
    few.retain(|&g| { let n = taken.entry(group[duo[g].0]).or_default(); *n += 1; *n <= 3 });
    few.truncate(3 * each);
    let k = few.len();
    for (i, g) in few.into_iter().enumerate() {
        plan.push(("mosaic", DIV[i % 3], vec![duo[g].0, duo[g].1]));
        plan.push(("partial_paralog", DIV[i % 3], vec![duo[g].0]));
    }

    // the groups of paralogs the mosaics come from, as a copy table for `rustle graph stage`
    let mut w = create(&format!("{out}.pairs.copies.tsv"))?;
    writeln!(w, "family_id\tcopy_idx\tchrom\tstart\tend\tstrand")?;
    for (f, g) in components(duo.iter().copied()).iter().enumerate() {
        for (i, x) in g.iter().map(|g| top[g]).enumerate() {
            writeln!(w, "PAIR{f}\t{i}\t{}\t{}\t{}\t{}", x.contig, x.exons[0].0 + 1, x.exons[x.exons.len() - 1].1, if x.plus { '+' } else { '-' })?;
        }
    }
    w.flush()?;

    // gene-free stretches, both strands, PAD away from any gene
    let mut span_of: BTreeMap<&str, Vec<Iv>> = BTreeMap::new();
    for (c, _, ex) in genes(&m).values() {
        span_of.entry(c).or_default().push(((ex[0].0 - PAD).max(0), ex[ex.len() - 1].1 + PAD));
    }
    let mut free: Vec<(&str, Iv)> = Vec::new();
    for (c, v) in span_of {
        let v = merge_ivs(v);
        free.extend(v.windows(2).map(|w| (c, (w[0].1, w[1].0))).filter(|x| x.1 .1 - x.1 .0 > 1000));
    }
    let path = format!("{out}.fa");
    std::fs::copy(fasta, &path).with_context(|| format!("copy {fasta} to {path}"))?;
    std::fs::copy(format!("{fasta}.fai"), format!("{path}.fai"))?;
    let fai: HashMap<String, (u64, u64, u64)> = read_text(&format!("{fasta}.fai"))?.lines().map(|l| {
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() >= 5, "{fasta}.fai: {l}");
        Ok((f[0].to_string(), (f[2].parse()?, f[3].parse()?, f[4].parse()?)))
    }).collect::<Result<_>>()?;
    let file = std::fs::OpenOptions::new().write(true).open(&path)?;
    let (mut truth, mut fq) = (create(&format!("{out}.truth.tsv"))?, create(&format!("{out}.fq"))?);
    truth.write_all(HEAD.as_bytes())?;
    let model = Plant::errors();
    let mut reads = |name: &str, s: &[u8], n: u64, rng: &mut Mt| -> Result<()> {
        let s = s.to_ascii_uppercase();
        for i in 0..n {
            let r = mutate(&s, rng, &model);
            writeln!(fq, "@{name}|{i}\n{}\n+\n{}", std::str::from_utf8(&r)?, "I".repeat(r.len()))?;
        }
        Ok(())
    };
    let mut used: BTreeSet<&str> = BTreeSet::new();
    for (i, (kind, div, from)) in plan.iter().enumerate() {
        let x = top[from[0]];
        let n = x.exons.len();
        let p = match *kind {
            "full" => { let s = span(x, 0, n); cut(&fa, x, s.0, s.1, 0, n)? }
            "partial" | "partial_paralog" => {
                let k = (n * 2).div_ceil(5);
                let lo = rng.randbelow((n - k + 1) as u64) as usize;
                let s = span(x, lo, lo + k);
                cut(&fa, x, s.0, s.1, lo, lo + k)?
            }
            "intronless" => {
                let mut seq = bases(&fa, &x.contig, x.plus, &x.exons)?;
                let n = seq.len() as i64;
                seq.extend([b'A'; 20]);
                Piece { seq, exons: vec![(0, n)] }
            }
            _ => mosaic(&fa, x, top[from[1]], n / 2)?,
        };
        let p = diverge(&p, *div, &mut rng);
        let len = p.seq.len() as i64;
        // a free stretch, any place in it; what is left of it stays free
        let (c, s) = loop {
            let j = rng.randbelow(free.len() as u64) as usize;
            let (c, (a, b)) = free[j];
            if b - a < len {
                ensure!(free.iter().any(|x| x.1 .1 - x.1 .0 >= len), "no gene-free stretch of {len} bases is left");
                continue;
            }
            let s = a + rng.randbelow((b - a - len + 1) as u64) as i64;
            if fa.fetch(c, s, s + len).context("contig")?.iter().any(|b| b.eq_ignore_ascii_case(&b'N')) {
                free[j].1 = (a, a); // a gap of the assembly: leave the stretch
                continue;
            }
            free[j].1 = (a, s);
            free.push((c, (s + len, b)));
            break (c, s);
        };
        let plus = rng.randbelow(2) == 0;
        let expressed = i % 2 == rng.randbelow(2) as usize;
        let ex: Vec<Iv> = if plus { p.exons.iter().map(|e| (s + e.0, s + e.1)).collect() } else { p.exons.iter().rev().map(|e| (s + len - e.1, s + len - e.0)).collect() };
        overwrite(&file, *fai.get(c).with_context(|| format!("{c} is not in the .fai"))?, s, &if plus { p.seq.clone() } else { rustle::seq_utils::revcomp_keep_case(&p.seq) })?;
        let st = if *kind == "intronless" { "intronless" } else { "spliced" };
        writeln!(truth, "P{i:04}\t{kind}\t{div}\t{c}\t{}\t{}\t{}\t{st}\t{}\t0\t{}", if plus { '+' } else { '-' }, list(&ex), from.join(","), if expressed { "yes" } else { "no" }, list(&ex))?;
        if expressed {
            let t: Vec<u8> = p.exons.iter().flat_map(|e| p.seq[e.0 as usize..e.1 as usize].iter().copied()).collect();
            let n = 5 + rng.randbelow(26);
            reads(&format!("P{i:04}"), &t, n, &mut rng)?;
        }
        used.extend(from);
    }
    for g in used {
        let x = top[g];
        reads(g, &bases(&fa, &x.contig, x.plus, &x.exons)?, 30, &mut rng)?;
    }
    fq.flush()?;
    truth.flush()?;
    file.sync_all()?;
    println!("planted {} copies ({} mosaics from {} pairs, as many partial paralogs) -> {path}", plan.len(), k, duo.len());
    Ok(())
}

// ---------- score ----------

struct Call {
    contig: String,
    plus: bool,
    blocks: Vec<Iv>,
    row: HashMap<String, String>,
}

fn calls(prefix: &str) -> Result<Vec<Call>> {
    let t = read_text(&format!("{prefix}.unannotated.tsv"))?;
    let mut l = t.lines();
    let head: Vec<&str> = l.next().context("an empty table")?.split('\t').collect();
    let m = read_models(&format!("{prefix}.unannotated.gtf"))?;
    let by = genes(&m);
    l.map(|l| {
        let row: HashMap<String, String> = head.iter().map(|h| h.to_string()).zip(l.split('\t').map(str::to_string)).collect();
        let (c, plus, blocks) = by.get(row["copy"].as_str()).with_context(|| format!("{} is not in the GTF", row["copy"]))?;
        Ok(Call { contig: c.to_string(), plus: *plus, blocks: blocks.clone(), row })
    }).collect()
}

fn score(run: &str, truth: Option<&str>, annot: Option<&str>, base: Option<&str>) -> Result<()> {
    let c = calls(run)?;
    let mut at: HashMap<(&str, bool), Vec<&Call>> = HashMap::new();
    c.iter().for_each(|x| at.entry((&x.contig, x.plus)).or_default().push(x));
    let mut right: HashSet<&str> = HashSet::new();
    if let Some(t) = truth {
        // n, found, complete, structure, source, expressed right / asked, graph only
        let mut s: BTreeMap<(String, String), [usize; 10]> = BTreeMap::new();
        for l in read_text(t)?.lines().skip(1) {
            let f: Vec<&str> = l.split('\t').collect();
            ensure!(f.len() == 11, "{t}: eleven columns expected: {l}");
            let e = s.entry((f[1].into(), f[2].into())).or_default();
            if f[9].parse::<f64>()? >= 0.1 {
                e[8] += 1;
                continue;
            }
            let parse = |s: &str| -> Result<Vec<Iv>> { s.split(',').map(|x| { let (a, b) = x.split_once('-').context("exons")?; Ok((int(a)?, int(b)?)) }).collect() };
            let ex = parse(f[5])?;
            let one = f[10].split(';').map(parse).collect::<Result<Vec<_>>>()?;
            e[0] += 1;
            let hit = at.get(&(f[3], f[4] == "+")).into_iter().flatten().map(|x| (shared_bases(&x.blocks, &ex), *x)).filter(|x| x.0 > 0).collect::<Vec<_>>();
            right.extend(hit.iter().map(|x| x.1.row["copy"].as_str()));
            let Some((n, h)) = hit.into_iter().max_by_key(|x| x.0) else { continue };
            e[9] += one.iter().any(|t| 2 * shared_bases(&h.blocks, t) >= bp(t)) as usize;
            if 2 * n < bp(&ex) {
                continue;
            }
            let r = |k: &str| h.row[k].as_str();
            e[1] += 1;
            e[2] += (r("extent") == "complete") as usize;
            e[3] += (r("structure") == f[7]) as usize;
            e[4] += f[6].split(',').any(|g| g == r("source_gene")) as usize;
            e[5] += (f[8] == "yes" && r("expressed") == "yes") as usize;
            e[6] += (f[8] == "no" && r("expressed") == "yes") as usize;
            e[7] += (r("evidence") == "graph") as usize;
        }
        println!("kind\tdivergence\tcopies\tfound\tshare\tcomplete\tstructure_right\tsource_right\texpressed_true\texpressed_false\tby_graph_only\tnot_scored\tfound_one_transcript\tshare");
        for ((k, d), e) in &s {
            println!("{k}\t{d}\t{}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}", e[0], e[1], e[1] as f64 / e[0].max(1) as f64, e[2], e[3], e[4], e[5], e[6], e[7], e[8], e[9], e[9] as f64 / e[0].max(1) as f64);
        }
    }
    let old = base.map(calls).transpose()?.unwrap_or_default();
    let old = by_strand(old.iter().map(|x| (x.contig.as_str(), x.plus, &x.blocks[..])));
    let m = annot.map(read_models).transpose()?.unwrap_or_default();
    let known = genes(&m);
    let known = by_strand(known.values().map(|x| (x.0, x.1, &x.2[..])));
    let mut n: BTreeMap<String, [usize; 4]> = BTreeMap::new();
    for x in &c {
        let moved: Vec<Iv> = x.blocks.iter().map(|b| (b.0 + 50_000, b.1 + 50_000)).collect();
        let half = |b: &[Iv], k: &Known| 2 * on(k, &x.contig, x.plus, b) >= bp(b);
        let v = [right.contains(x.row["copy"].as_str()), half(&x.blocks, &old), half(&x.blocks, &known), half(&moved, &known)];
        let kinds = ["all".to_string(), format!("extent {}", x.row["extent"]), format!("structure {}", x.row["structure"]), format!("evidence {}", x.row["evidence"]), format!("support {}", x.row["support"]), format!("expressed {}", x.row["expressed"])];
        for k in kinds {
            let e = n.entry(k).or_default();
            e[0] += 1;
            e[1] += (v[0] && !v[1]) as usize;
            e[2] += (v[0] || v[1] || v[2]) as usize;
            e[3] += v[3] as usize;
        }
    }
    println!("\nplaces\tn\ton_truth\ton_truth_base_or_annotation\tshare\tmoved_50kb");
    for (k, e) in &n {
        println!("{k}\t{}\t{}\t{}\t{:.3}\t{}", e[0], e[1], e[2], e[2] as f64 / e[0] as f64, e[3]);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn diverged_exons_keep_their_ends_and_a_minus_cut_reads_from_the_transcript() {
        let p = Piece { seq: b"ACGT".repeat(500), exons: vec![(0, 100), (1000, 2000)] };
        let same = diverge(&p, 0.0, &mut Mt::seed_int(1));
        assert_eq!((same.seq == p.seq, same.exons), (true, p.exons.clone()));
        let d = diverge(&p, 0.2, &mut Mt::seed_int(1));
        assert_eq!((d.exons[0].0, d.exons[1].1), (0, d.seq.len() as i64));
        let t = tempfile::tempdir().unwrap();
        let f = t.path().join("g.fa").to_str().unwrap().to_string();
        std::fs::write(&f, ">c\nAACCGGTTAC\nGTACGTTTTT\n").unwrap();
        std::fs::write(format!("{f}.fai"), "c\t20\t3\t10\t11\n").unwrap();
        let fa = IndexedFasta::open(&f).unwrap();
        let x = Tx { gene: "g".into(), contig: "c".into(), plus: false, exons: vec![(0, 4), (8, 12)], reads: 0.0 };
        let c = cut(&fa, &x, 0, 12, 0, 2).unwrap();
        assert_eq!((c.seq.as_slice(), c.exons), (&b"ACGTAACCGGTT"[..], vec![(0, 4), (8, 12)]));
        assert_eq!(span(&x, 0, 1), (8, 12)); // the first exon of a minus transcript is the last on the genome
        let w = std::fs::OpenOptions::new().write(true).open(&f).unwrap();
        overwrite(&w, (3, 10, 11), 8, b"tttt").unwrap();
        assert_eq!(std::fs::read_to_string(&f).unwrap(), ">c\nAACCGGTTtt\nttACGTTTTT\n");
    }

    #[test]
    fn components_join_through_a_shared_gene() {
        let g = components([("a", "b"), ("c", "d"), ("b", "e")].into_iter());
        assert_eq!(g.iter().map(|x| x.len()).collect::<BTreeSet<_>>(), BTreeSet::from([2, 3]));
    }
}
