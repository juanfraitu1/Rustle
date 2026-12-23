//! `annot_utils relative-link-rule --sedef BED [--exclude-bed BED] [--model JSON] FAM_PREFIX OUT.tsv`: tools/relative_link_rule.py
//! in Rust (register 2570), same bytes; stage `relatives` (register 1676, opt-in): locus pairs the family edge rule refused
//! that the row-1676 score calls related. With it the functions the script takes from bench/denovo_eval: edgefeat.py
//! (load_loci, pair_features, sd_index, sd_held, cover), edgemiss.py (Pair, order) and protedge.py (read_loci). The script
//! stays the readable reference and says what a link means and what was measured.
//! The default model is tools/data/relative_links_model.json, built into the binary.
//! Numbers: the features are quotients of whole numbers in the script's order; the score is Python's sum() (compensated
//! since 3.12) of the terms in feature order; log1p / log10 are the C library's, as Python's.
use super::exon_map::{inter, project};
use anyhow::{bail, Context, Result};
use indexmap::IndexMap;
use rustle::{cigar_blocks, create, int, merge_ivs, py_g, read_text, seg_map};
use std::collections::{BTreeSet, HashMap, HashSet};
use std::io::Write;

const MODEL: &str = include_str!("../../tools/data/relative_links_model.json");
const BIN: i64 = 100_000;

#[derive(clap::Args)]
pub struct Args {
    /// SEDEF BED of this genome (`sd_held` is a model feature)
    #[arg(long)]
    sedef: String,
    /// loci lying >= 50% inside its intervals are set aside (the satellite BED assign uses)
    #[arg(long)]
    exclude_bed: Option<String>,
    #[arg(long)]
    model: Option<String>,
    /// PREFIX.fam (reads .loci.gff3, .loci.gated.paf, .copies.tsv)
    prefix: String,
    out: String,
}

type Iv = (i64, i64);
type Pos = HashMap<String, (String, i64, i64)>;
type Rel = HashMap<String, Vec<Iv>>;
type SdIndex<'a> = HashMap<(&'a str, i64), Vec<(i64, i64, &'a str, i64, i64)>>;

struct Model {
    features: Vec<String>,
    log1p: HashSet<String>,
    mean: Vec<f64>,
    sd: Vec<f64>,
    weights: Vec<f64>,
    train_min: Vec<f64>,
    train_max: Vec<f64>,
    intercept: f64,
    threshold: f64,
    train_score_max: f64,
}

/// shortcut: reads the layout json.dump writes for this model (each name once, flat arrays of plain numbers or of strings
/// without commas, brackets or escapes); serde_json is no build dependency. Numbers go through Rust's parser, which rounds
/// correctly, as Python's does.
fn model(t: &str) -> Result<Model> {
    fn value<'a>(t: &'a str, key: &str) -> Result<&'a str> {
        let i = t.find(&format!("\"{key}\":")).with_context(|| format!("the model has no {key}"))? + key.len() + 3;
        let v = t[i..].trim_start();
        Ok(match v.strip_prefix('[') {
            Some(a) => &a[..a.find(']').with_context(|| format!("the model's {key} does not end"))?],
            None => v[..v.find([',', '}', '\n']).unwrap_or(v.len())].trim(),
        })
    }
    fn items<'a>(t: &'a str, key: &str) -> Result<Vec<&'a str>> {
        Ok(value(t, key)?.split(',').map(str::trim).filter(|x| !x.is_empty()).collect())
    }
    let nums = |key: &str| -> Result<Vec<f64>> { items(t, key)?.into_iter().map(|x| x.parse::<f64>().with_context(|| format!("the model's {key}: {x:?}"))).collect() };
    let num = |key: &str| -> Result<f64> { value(t, key)?.parse::<f64>().with_context(|| format!("the model's {key}")) };
    let strs = |key: &str| -> Result<Vec<String>> { Ok(items(t, key)?.into_iter().map(|x| x.trim_matches('"').to_string()).collect()) };
    let m = Model {
        features: strs("features")?,
        log1p: strs("log1p")?.into_iter().collect(),
        mean: nums("mean")?,
        sd: nums("sd")?,
        weights: nums("weights")?,
        train_min: nums("train_min")?,
        train_max: nums("train_max")?,
        intercept: num("intercept")?,
        threshold: num("threshold")?,
        train_score_max: num("train_score_max")?,
    };
    let n = m.features.len();
    if n == 0 || [&m.mean, &m.sd, &m.weights, &m.train_min, &m.train_max].iter().any(|v| v.len() != n) {
        bail!("the model's lists do not have one value per feature ({n})");
    }
    Ok(m)
}

/// the features of one locus pair (edgefeat.pair_features); whole numbers stay whole, as in the script's dict
struct Feat {
    share: f64,
    share_union: f64,
    identity: f64,
    aln_bp: i64,
    n_records: i64,
    exon_bp: i64,
    exon_frac: f64,
    span_cov_min: f64,
    span_cov_max: f64,
    nonexon_frac: f64,
    exons_min: i64,
    exons_max: i64,
    exon_len_ratio: f64,
    span_ratio: f64,
    same_chrom: i64,
    log_dist: f64,
    sd_held: i64,
    rank_max: i64,
    degree_min: i64,
    degree_max: i64,
}

impl Feat {
    fn get(&self, name: &str) -> Result<f64> {
        Ok(match name {
            "share" => self.share,
            "share_union" => self.share_union,
            "identity" => self.identity,
            "aln_bp" => self.aln_bp as f64,
            "n_records" => self.n_records as f64,
            "exon_bp" => self.exon_bp as f64,
            "exon_frac" => self.exon_frac,
            "span_cov_min" => self.span_cov_min,
            "span_cov_max" => self.span_cov_max,
            "nonexon_frac" => self.nonexon_frac,
            "exons_min" => self.exons_min as f64,
            "exons_max" => self.exons_max as f64,
            "exon_len_ratio" => self.exon_len_ratio,
            "span_ratio" => self.span_ratio,
            "same_chrom" => self.same_chrom as f64,
            "log_dist" => self.log_dist,
            "sd_held" => self.sd_held as f64,
            "rank_max" => self.rank_max as f64,
            "degree_min" => self.degree_min as f64,
            "degree_max" => self.degree_max as f64,
            "neutral_bp" | "neutral_id" | "neutral_frac" => 0.0, // row 1679 features: only with a genome, which this rule never has
            _ => bail!("the model names a feature the rule does not compute: {name}"),
        })
    }
}

/// Python's sum() of floats (3.12: Neumaier's compensated sum)
fn py_sum(x: impl Iterator<Item = f64>) -> f64 {
    let (mut s, mut c) = (0.0f64, 0.0f64);
    for x in x {
        let t = s + x;
        c += if s.abs() >= x.abs() { (s - t) + x } else { (x - t) + s };
        s = t;
    }
    if c != 0.0 && c.is_finite() {
        s += c;
    }
    s
}

fn score(m: &Model, d: &Feat) -> Result<f64> {
    let mut terms = Vec::with_capacity(m.features.len());
    for (i, f) in m.features.iter().enumerate() {
        let v = d.get(f)?;
        let v = if m.log1p.contains(f) { v.ln_1p() } else { v };
        terms.push(m.weights[i] * (v - m.mean[i]) / m.sd[i]);
    }
    Ok(m.intercept + py_sum(terms.into_iter()))
}

/// re.search(KEY + r'([^;]+)'): the first non-empty value of KEY in a GFF3 attribute column
fn gff_value<'a>(s: &'a str, key: &str) -> Option<&'a str> {
    let mut from = 0;
    while let Some(p) = s[from..].find(key) {
        let v = from + p + key.len();
        let n = s[v..].find(';').unwrap_or(s.len() - v);
        if n > 0 {
            return Some(&s[v..v + n]);
        }
        from += p + 1;
    }
    None
}

/// edgefeat.load_loci on protedge.read_loci: locus name `contig:start-end` -> (contig, start, end) and its exons relative
/// to the locus (half-open). Only loci with an exon; a name two genes share keeps the later gene's exons.
fn load_loci(gff: &str) -> Result<(Pos, Rel)> {
    let (mut loci, mut ex): (IndexMap<&str, String>, HashMap<&str, Vec<Iv>>) = Default::default();
    for l in gff.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        if f[2] == "gene" {
            loci.insert(gff_value(f[8], "ID=").with_context(|| format!("a gene line without ID: {l}"))?, format!("{}:{}-{}", f[0], f[3], f[4]));
        } else if f[2] == "exon" {
            ex.entry(gff_value(f[8], "Parent=").with_context(|| format!("an exon line without Parent: {l}"))?).or_default().push((int(f[3])? - 1, int(f[4])?));
        }
    }
    let (mut pos, mut rel): (Pos, Rel) = Default::default();
    for (id, name) in loci {
        let Some(e) = ex.get(id) else { continue };
        let (c, span) = name.rsplit_once(':').with_context(|| format!("locus name {name}"))?;
        let (s, end) = span.split_once('-').with_context(|| format!("locus name {name}"))?;
        let (s, end) = (int(s)?, int(end)?);
        let mut e = e.clone();
        e.sort_unstable();
        pos.insert(name.clone(), (c.to_string(), s, end));
        rel.insert(name, e.into_iter().map(|(a, b)| (a - s + 1, b - s + 1)).collect());
    }
    Ok((pos, rel))
}

/// locus name -> family ids. A copy row's gene_id is its locus's GFF3 Name; a famreps piece is `<locus>.pN`.
fn families(copies: &str, copies_path: &str, gff: &str, gff_path: &str) -> Result<HashMap<String, BTreeSet<String>>> {
    let mut name: HashMap<&str, String> = HashMap::new();
    for l in gff.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "gene" {
            name.insert(gff_value(f[8], "Name=").with_context(|| format!("a gene line without Name: {l}"))?, format!("{}:{}-{}", f[0], f[3], f[4]));
        }
    }
    let mut lines = copies.lines();
    let head: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let col = |k: &str| head.iter().position(|h| *h == k).with_context(|| format!("{copies_path}: no column {k}"));
    let (g, t, fid) = (col("gene_id")?, col("tid")?, col("family_id")?);
    let mut fam: HashMap<String, BTreeSet<String>> = HashMap::new();
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        anyhow::ensure!(f.len() > g.max(t).max(fid), "{copies_path}: a short row: {l}");
        let Some(n) = name.get(super::locus_base(f[g])) else { bail!("{copies_path}: copy {} has gene_id {}, which is no locus of {gff_path}", f[t], f[g]) };
        fam.entry(n.clone()).or_default().insert(f[fid].to_string());
    }
    Ok(fam)
}

/// loci with at least half of their span inside the BED's intervals (rows named ct* are not counted: centromeric
/// transition of the CHM13 censat BED, where NBPF, GOLGA and AGAP live)
fn excluded<'a>(bed: &str, pos: &'a Pos) -> Result<HashSet<&'a str>> {
    let mut iv: HashMap<&str, Vec<Iv>> = HashMap::new();
    for l in bed.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 2 && digits(f[1]) && !(f.len() > 3 && f[3].starts_with("ct")) {
            iv.entry(f[0]).or_default().push((int(f[1])?, int(f[2])?));
        }
    }
    iv.values_mut().for_each(|v| v.sort_unstable());
    let mut out = HashSet::new();
    for (n, (c, s, e)) in pos {
        let (s, e, mut sum, mut last) = (s - 1, *e, 0, None::<Iv>); // merged overlap, so stacked BED rows are not counted twice
        for &(a, b) in iv.get(c.as_str()).map_or(&[][..], |v| v.as_slice()) {
            if a >= e {
                break; // sorted by start: nothing further reaches the locus
            }
            let (a, b) = (a.max(s), b.min(e));
            if a >= b {
                continue;
            }
            match last {
                Some((m0, m1)) if a <= m1 => last = Some((m0, m1.max(b))),
                _ => {
                    sum += last.map_or(0, |m| m.1 - m.0);
                    last = Some((a, b));
                }
            }
        }
        sum += last.map_or(0, |m| m.1 - m.0);
        if 2 * sum >= e - s {
            out.insert(n.as_str());
        }
    }
    Ok(out)
}

/// str.isdigit for the ASCII a BED holds
fn digits(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit())
}

/// (contig, 100 kb bin) -> SD mates (start, end, mate contig, mate start, mate end) overlapping the bin
fn sd_index(bed: &str) -> Result<SdIndex<'_>> {
    let mut ix: SdIndex = HashMap::new();
    for l in bed.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 5 && digits(f[1]) {
            let (s, e, s2, e2) = (int(f[1])?, int(f[2])?, int(f[4])?, int(f[5])?);
            for (c, s, e, c2, s2, e2) in [(f[0], s, e, f[3], s2, e2), (f[3], s2, e2, f[0], s, e)] {
                for b in s.div_euclid(BIN)..=e.div_euclid(BIN) {
                    ix.entry((c, b)).or_default().push((s, e, c2, s2, e2));
                }
            }
        }
    }
    Ok(ix)
}

/// a, b = (contig, start, end): one SD pair has a mate of at least `MINOV` bases over each
fn sd_held(ix: &SdIndex, a: (&str, i64, i64), b: (&str, i64, i64)) -> bool {
    const MINOV: i64 = 300;
    (a.1.div_euclid(BIN)..=a.2.div_euclid(BIN)).any(|k| ix.get(&(a.0, k)).is_some_and(|v| v.iter().any(|&(s, e, c2, s2, e2)| e.min(a.2) - s.max(a.1) >= MINOV && c2 == b.0 && e2.min(b.2) - s2.max(b.1) >= MINOV)))
}

/// edgefeat.cover: bases of the merged intervals, and of those inside the exons
fn cover(iv: Vec<Iv>, exons: &[Iv]) -> (i64, i64) {
    let m = merge_ivs(iv);
    (m.iter().map(|(s, e)| e - s).sum(), m.iter().map(|&(s, e)| exons.iter().map(|&(c, d)| (e.min(d) - s.max(c)).max(0)).sum::<i64>()).sum())
}

fn exon_len(e: &[Iv]) -> i64 {
    e.iter().map(|(a, b)| b - a).sum()
}

/// edgemiss.order: true when ea is the counted side (fewer exons, then fewer exon bases)
fn order(ea: &[Iv], eb: &[Iv]) -> bool {
    (ea.len(), exon_len(ea)) <= (eb.len(), exon_len(eb))
}

/// edgemiss.Pair: the pooled records of one locus pair, a = the side whose exons are counted
#[derive(Default)]
struct Pair {
    nm: i64,
    bl: i64,
    ee: i64,
    single: usize,
    union: HashSet<usize>,
    iv: Vec<(Iv, Iv)>,
    nrec: i64,
}

impl Pair {
    /// one PAF record (`f` its fields, `cg` its CIGAR); `a_is_query`: the counted side is the query
    fn add(&mut self, ea: &[Iv], eb: &[Iv], f: &[&str], cg: &str, a_is_query: bool) -> Result<()> {
        let (qs, qe, ts, te, plus) = (int(f[2])?, int(f[3])?, int(f[7])?, int(f[8])?, f[4] == "+");
        let bl = cigar_blocks(cg, qs, qe, ts, plus);
        self.nm += int(f[9])?;
        self.bl += int(f[10])?;
        let (q, t) = if a_is_query { (ea, eb) } else { (eb, ea) };
        let segs = seg_map(&bl, plus, true); // exonshare.exon_bases_both: aligned bases with an exon on both sides
        for &(a, b) in q {
            let p = project(&segs, a, b);
            self.ee += t.iter().map(|&(c, d)| inter(&p, c, d)).sum::<i64>();
        }
        // edgemiss.shared_idx: exons of a whose projection overlaps one exon of b by >= 50% of both lengths
        let segs = seg_map(&bl, plus, a_is_query);
        let mut n = 0;
        for (k, &(a, b)) in ea.iter().enumerate() {
            let p = project(&segs, a, b);
            if eb.iter().any(|&(c, d)| {
                let i = inter(&p, c, d);
                2 * i >= b - a && 2 * i >= d - c
            }) {
                n += 1;
                self.union.insert(k);
            }
        }
        self.single = self.single.max(n);
        self.iv.push(if a_is_query { ((qs, qe), (ts, te)) } else { ((ts, te), (qs, qe)) });
        self.nrec += 1;
        Ok(())
    }

    /// (stage, single SHARE, union SHARE, identity)
    fn stage(&self, ea: &[Iv], eb: &[Iv]) -> (&'static str, f64, f64, f64) {
        let n = ea.len() as f64;
        let (sg, un) = (self.single as f64 / n, self.union.len() as f64 / n);
        let (la, lb) = (exon_len(ea), exon_len(eb));
        let side: Vec<Iv> = self.iv.iter().map(|v| if la >= lb { v.0 } else { v.1 }).collect();
        let cov = merge_ivs(side).iter().map(|(s, e)| e - s).sum::<i64>() as f64 / la.max(lb).max(1) as f64;
        let st = if self.bl < 300 {
            "short"
        } else if (self.nm as f64 / self.bl as f64) < 0.70 {
            "low_id"
        } else if self.ee == 0 {
            "no_exon"
        } else if sg < 0.5 {
            "low_share"
        } else if cov < 0.30 {
            "low_cov"
        } else {
            "edge"
        };
        (st, sg, un, self.nm as f64 / self.bl.max(1) as f64)
    }
}

/// edgefeat.pair_features: (a, b, stage, features) of every locus pair with a CIGAR record that `keep` admits, in
/// first-record order. Rank and degree count the records of ALL loci, kept or not.
fn pair_features<'a>(paf: &'a str, pos: &Pos, rel: &Rel, sd: &SdIndex, keep: impl Fn(&str, &str) -> bool) -> Result<Vec<(&'a str, &'a str, &'static str, Feat)>> {
    let mut acc: IndexMap<(&str, &str), Pair> = IndexMap::new();
    let mut part: IndexMap<&str, IndexMap<&str, i64>> = IndexMap::new(); // locus -> partner -> pooled matches (all loci)
    for line in paf.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        anyhow::ensure!(f.len() > 9, "a PAF line with fewer than 10 fields: {line}");
        let (a, b) = (f[0], f[5]);
        if a == b {
            continue;
        }
        let m = int(f[9])?;
        *part.entry(a).or_default().entry(b).or_default() += m;
        *part.entry(b).or_default().entry(a).or_default() += m;
        if !keep(a, b) {
            continue;
        }
        let Some(cg) = f[12.min(f.len())..].iter().find_map(|x| x.strip_prefix("cg:Z:")).filter(|c| !c.is_empty()) else { continue };
        let mut aq = if a < b { order(&rel[a], &rel[b]) } else { !order(&rel[b], &rel[a]) }; // is the counted side the query?
        let mut k = if aq { (a, b) } else { (b, a) }; // (counted locus, other locus)
        if acc.contains_key(&(k.1, k.0)) && !acc.contains_key(&k) {
            (k, aq) = ((k.1, k.0), !aq); // exact tie in (exons, length): one key
        }
        acc.entry(k).or_default().add(&rel[k.0], &rel[k.1], &f, cg, aq)?;
    }
    // rank of each partner among the locus's partners, most pooled matches first (ties in first-record order)
    let rank: Vec<Vec<usize>> = part
        .values()
        .map(|d| {
            let mut by: Vec<usize> = (0..d.len()).collect();
            by.sort_by_key(|&i| std::cmp::Reverse(d[i]));
            let mut r = vec![0; d.len()];
            by.into_iter().enumerate().for_each(|(at, i)| r[i] = at);
            r
        })
        .collect();
    let rank_of = |a: &str, b: &str| -> Result<(i64, i64)> {
        let (i, _, d) = part.get_full(a).with_context(|| format!("no record of {a}"))?;
        Ok((rank[i][d.get_index_of(b).with_context(|| format!("no record of {a} with {b}"))?] as i64, d.len() as i64))
    };
    let mut out = Vec::with_capacity(acc.len());
    for ((a, b), p) in &acc {
        let (ea, eb, pa, pb) = (&rel[*a], &rel[*b], &pos[*a], &pos[*b]);
        let (st, sg, un, idy) = p.stage(ea, eb);
        let (la, lb) = (exon_len(ea), exon_len(eb));
        let (sa, sb) = ((pa.2 - pa.1 + 1) as f64, (pb.2 - pb.1 + 1) as f64);
        let (ca, xa) = cover(p.iv.iter().map(|v| v.0).collect(), ea);
        let (cb, xb) = cover(p.iv.iter().map(|v| v.1).collect(), eb);
        let same = pa.0 == pb.0;
        let (cva, cvb) = (ca as f64 / sa, cb as f64 / sb);
        let ((ra, da), (rb, db)) = (rank_of(a, b)?, rank_of(b, a)?);
        let d = Feat {
            share: sg,
            share_union: un,
            identity: idy,
            aln_bp: p.bl,
            n_records: p.nrec,
            exon_bp: p.ee,
            exon_frac: p.ee as f64 / la.min(lb).max(1) as f64,
            span_cov_min: pymin(cva, cvb),
            span_cov_max: pymax(cva, cvb),
            nonexon_frac: 1.0 - (xa + xb) as f64 / (ca + cb).max(1) as f64,
            exons_min: ea.len().min(eb.len()) as i64,
            exons_max: ea.len().max(eb.len()) as i64,
            exon_len_ratio: la.min(lb) as f64 / la.max(lb) as f64,
            span_ratio: pymin(sa, sb) / pymax(sa, sb),
            same_chrom: same as i64,
            log_dist: if same { (((pa.1.max(pb.1) - pa.2.min(pb.2)).max(0) + 1) as f64).log10() } else { 9.0 },
            sd_held: sd_held(sd, (pa.0.as_str(), pa.1, pa.2), (pb.0.as_str(), pb.1, pb.2)) as i64,
            rank_max: ra.max(rb),
            degree_min: da.min(db),
            degree_max: da.max(db),
        };
        out.push((*a, *b, st, d));
    }
    Ok(out)
}

/// Python's min / max of two floats (the first on a tie; no NaN here)
fn pymin(a: f64, b: f64) -> f64 {
    if b < a { b } else { a }
}
fn pymax(a: f64, b: f64) -> f64 {
    if b > a { b } else { a }
}

pub fn run(a: Args) -> Result<()> {
    let model_text = match &a.model {
        Some(p) => read_text(p)?,
        None => MODEL.to_string(),
    };
    let m = model(&model_text)?;
    let (gff_path, copies_path) = (format!("{}.loci.gff3", a.prefix), format!("{}.copies.tsv", a.prefix));
    let (gff, copies, paf, sedef) = (read_text(&gff_path)?, read_text(&copies_path)?, read_text(&format!("{}.loci.gated.paf", a.prefix))?, read_text(&a.sedef)?);
    let (pos, rel) = load_loci(&gff)?;
    let fam = families(&copies, &copies_path, &gff, &gff_path)?;
    let bed = a.exclude_bed.as_deref().filter(|b| !b.is_empty());
    let skip = match bed {
        Some(b) => excluded(&read_text(b)?, &pos)?,
        None => HashSet::new(),
    };
    let keep = |x: &str, y: &str| {
        let (Some(p), Some(q)) = (pos.get(x), pos.get(y)) else { return false };
        if skip.contains(x) || skip.contains(y) || (p.0 == q.0 && p.1 <= q.2 && q.1 <= p.2) {
            return false; // set aside, or overlapping loci: pieces of one gene
        }
        !matches!((fam.get(x), fam.get(y)), (Some(f), Some(g)) if !f.is_disjoint(g))
    };
    let sd = sd_index(&sedef)?;
    let (mut n, mut rows) = (0usize, Vec::new());
    for (x, y, st, d) in pair_features(&paf, &pos, &rel, &sd, keep)? {
        n += 1;
        if st == "edge" {
            continue;
        }
        let s = score(&m, &d)?;
        if s >= m.threshold {
            let mut fitted = s <= m.train_score_max;
            for (i, f) in m.features.iter().enumerate() {
                let v = d.get(f)?;
                fitted &= m.train_min[i] <= v && v <= m.train_max[i];
            }
            rows.push((s, x, y, st, d, fitted));
        }
    }
    rows.sort_by(|p, q| q.0.partial_cmp(&p.0).expect("a score is a number").then(p.1.cmp(q.1)).then(p.2.cmp(q.2)));
    let fs = |x: &str| fam.get(x).map_or("NA".to_string(), |f| f.iter().map(String::as_str).collect::<Vec<_>>().join(","));
    let mut w = create(&a.out)?;
    writeln!(w, "locus_a\tlocus_b\tfamily_a\tfamily_b\tscore\tstage\tshare\tidentity\taln_bp\tsd_held\tin_fitted_range")?;
    for (s, x, y, st, d, fitted) in &rows {
        writeln!(w, "{x}\t{y}\t{}\t{}\t{s:.4}\t{st}\t{}\t{}\t{}\t{}\t{}", fs(x), fs(y), py_g(d.share, 4), py_g(d.identity, 4), d.aln_bp, d.sd_held, *fitted as u8)?;
    }
    w.flush()?;
    let both = rows.iter().filter(|r| fam.contains_key(r.1) && fam.contains_key(r.2)).count();
    let one = rows.iter().filter(|r| fam.contains_key(r.1) != fam.contains_key(r.2)).count();
    println!(
        "{} relative links among {n} refused locus pairs with a record (score >= {:.4}): {both} between two families, {one} family to non-family locus, {} between non-family loci; {} links outside the fitted range (in_fitted_range 0: the score is an extrapolation); {}",
        rows.len(),
        m.threshold,
        rows.len() - both - one,
        rows.iter().filter(|r| !r.5).count(),
        if bed.is_some() { format!("{} loci set aside by --exclude-bed", skip.len()) } else { "no --exclude-bed: satellite loci are NOT set aside".to_string() }
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// relative_link_rule.py --selftest
    #[test]
    fn excluded_loci_and_the_score() {
        let pos: Pos = [("x", ("c", 1, 100)), ("y", ("c", 1, 200)), ("z", ("d", 1, 10))].into_iter().map(|(n, (c, s, e))| (n.to_string(), (c.to_string(), s, e))).collect();
        assert_eq!(excluded("c\t0\t60\thsat\nc\t10\t50\nc\t200\t300\nd\t0\t10\tct_1\n", &pos).unwrap(), HashSet::from(["x"]));
        let m = model(r#"{"features": ["share", "aln_bp"], "log1p": ["aln_bp"], "mean": [1.0, 0.0], "sd": [2.0, 1.0], "weights": [2.0, 1.0], "intercept": 0.5, "threshold": 0.0, "train_min": [0, 0], "train_max": [1, 1], "train_score_max": 1}"#).unwrap();
        let mut d = feat();
        (d.share, d.aln_bp) = (3.0, 53);
        assert!((score(&m, &d).unwrap() - (0.5 + 2.0 + 54f64.ln())).abs() < 1e-12);
        let m = model(MODEL).unwrap();
        assert_eq!((m.features.len(), m.log1p.len(), m.mean[0], m.train_max[3], m.threshold), (20, 6, 0.0007695974891711711, 7534000.000000004, 0.05105613186294716));
        assert_eq!(py_sum([1e16, 1.0, -1e16].into_iter()), 1.0); // compensated, as Python >= 3.12
    }

    fn feat() -> Feat {
        Feat { share: 0.0, share_union: 0.0, identity: 0.0, aln_bp: 0, n_records: 0, exon_bp: 0, exon_frac: 0.0, span_cov_min: 0.0, span_cov_max: 0.0, nonexon_frac: 0.0, exons_min: 0, exons_max: 0, exon_len_ratio: 0.0, span_ratio: 0.0, same_chrom: 0, log_dist: 0.0, sd_held: 0, rank_max: 0, degree_min: 0, degree_max: 0 }
    }

    /// edgemiss.py --selftest and edgefeat.py --selftest (the parts the rule uses)
    #[test]
    fn stages_cover_and_sd_mates() {
        // three 100 bp exons each side, introns of different length: three records, one exon each
        let (ea, eb) = ([(0, 100), (1000, 1100), (2000, 2100)], [(0, 100), (500, 600), (900, 1000)]);
        let rec = |q: i64, t: i64, nm: &str, bl: &str| [s("a"), s(""), q.to_string(), (q + 100).to_string(), s("+"), s("b"), s(""), t.to_string(), (t + 100).to_string(), s(nm), s(bl)];
        fn s(x: &str) -> String {
            x.to_string()
        }
        let add = |p: &mut Pair, ea: &[Iv], eb: &[Iv], r: [String; 11]| p.add(ea, eb, &r.iter().map(String::as_str).collect::<Vec<_>>(), "100M", true).unwrap();
        let mut p = Pair::default();
        ea.iter().zip(&eb).for_each(|(q, t)| add(&mut p, &ea, &eb, rec(q.0, t.0, "100", "100")));
        let (st, sg, un, _) = p.stage(&ea, &eb);
        assert_eq!((st, (sg * 1000.0).round(), un), ("low_share", 333.0, 1.0));
        let mut q = Pair::default();
        add(&mut q, &ea, &eb, rec(0, 0, "60", "100"));
        assert_eq!(q.stage(&ea, &eb).0, "short");
        let mut q = Pair::default();
        add(&mut q, &ea[..1], &eb[..1], rec(0, 0, "290", "300"));
        assert_eq!(q.stage(&ea[..1], &eb[..1]).0, "edge");
        assert_eq!(cover(vec![(0, 10), (5, 20)], &[(8, 12), (30, 40)]), (20, 4));
        let ix = sd_index("c\t0\t1000\td\t0\t1000\n").unwrap();
        assert!(sd_held(&ix, ("c", 100, 900), ("d", 0, 500)) && !sd_held(&ix, ("c", 100, 900), ("e", 0, 500)));
        assert!(order(&ea[..1], &eb) && !order(&ea, &eb[..1]));
    }
}
