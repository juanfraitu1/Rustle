//! `graph aggregate PREFIX GRAPH_DIR` (register 2569): every stage's result written on the family graphs of `graph stage`:
//! per family GRAPH_DIR/FAMILY/{paths.tsv, reads.tsv.gz, family.gfa, family.sites.tsv, graph.sites.tsv} + GRAPH_DIR/aggregate.tsv.
//! Every join is optional: a table that is missing leaves its column `.`. Site classes: RUSTLE_GRAPH_SITES=1,
//! RUSTLE_GRAPH_PSV=near | anchor | bubble (the driver's header says what they mean).

use super::{flip, gfa, jobs, sites, Gfa, Place, SiteKind, Step};
use anyhow::{Context, Result};
use flate2::{read::MultiGzDecoder, Compression, GzBuilder};
use indexmap::IndexMap;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::{BufReader, BufWriter, Read, Write};

const COLS: [&str; 34] = [
    "path", "kind", "copy", "gene_id", "locus", "copy_label", "partner", "psv_label", "em_status",
    "em_reads", "in_array", "missing", "missing_status", "psv_clusters", "candidates", "editing",
    "pseudogene", "relatives", "sibling", "repeat", "eq_group", "eq_em", "psi_differs",
    "isoform_use_p", "isoform_use_call", "hap_junction_calls", "hom", "exonmap", "guided",
    "reads_primary", "reads_tied", "reads", "placed_call", "pull",
];
const TAG: [&str; 33] = [
    "KD", "CP", "GI", "LC", "CL", "PN", "PV", "ES", "ER", "IA", "MS", "FS", "PK", "CD", "ED", "PP",
    "RL", "SB", "RR", "QG", "QM", "PD", "UP", "UC", "JC", "HM", "XM", "GD", "RP", "RT", "RD", "PC",
    "PU",
];

// ---------- table reading (csv.DictReader over tsv, '#' comment lines dropped, optional gzip) ----------

fn read_table(path: &str) -> Result<Option<Vec<IndexMap<String, String>>>> {
    if !std::path::Path::new(path).exists() {
        return Ok(None);
    }
    let mut raw: Box<dyn Read> = if path.ends_with(".gz") {
        Box::new(MultiGzDecoder::new(BufReader::new(std::fs::File::open(path)?)))
    } else {
        Box::new(BufReader::new(std::fs::File::open(path)?))
    };
    let mut text = String::new();
    raw.read_to_string(&mut text)?;
    let mut lines = text.lines().filter(|l| !l.is_empty() && !l.starts_with('#'));
    let header: Vec<&str> = match lines.next() {
        Some(h) => h.split('\t').collect(),
        None => return Ok(Some(vec![])),
    };
    let mut out = vec![];
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        let mut m = IndexMap::new();
        for (i, h) in header.iter().enumerate() {
            m.insert((*h).to_string(), f.get(i).copied().unwrap_or("").to_string());
        }
        out.push(m);
    }
    Ok(Some(out))
}

fn get<'a>(r: &'a IndexMap<String, String>, k: &str) -> &'a str {
    r.get(k).map(|s| s.as_str()).unwrap_or("")
}

// ---------- locus spans ----------

/// 'CONTIG:FROM-TO' -> (contig, start0, end); else None
fn span(name: &str) -> Option<(String, i64, i64)> {
    let (c, ab) = name.rsplit_once(':')?;
    let (a, b) = ab.split_once('-')?;
    if !c.is_empty()
        && !a.is_empty()
        && a.bytes().all(|x| x.is_ascii_digit())
        && !b.is_empty()
        && b.bytes().all(|x| x.is_ascii_digit())
    {
        Some((c.to_string(), a.parse::<i64>().ok()? - 1, b.parse::<i64>().ok()?))
    } else {
        None
    }
}

fn grep_attr(s: &str, key: &str) -> Option<String> {
    let pat = format!("{key} \"");
    let i = s.find(&pat)? + pat.len();
    let j = s[i..].find('"')? + i;
    Some(s[i..j].to_string())
}

/// id (gene or transcript) -> (contig, start0, end) over the run's GTF exons
fn spans(prefix: &str) -> HashMap<String, (String, i64, i64)> {
    let mut s: HashMap<String, (String, i64, i64)> = HashMap::new();
    for g in ["final.gtf", "multicopy.gtf", "copies.gtf", "gtf"] {
        let p = format!("{prefix}.{g}");
        if !std::path::Path::new(&p).exists() {
            continue;
        }
        let Ok(text) = std::fs::read_to_string(&p) else { continue };
        for l in text.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() < 9 || f[2] != "exon" {
                continue;
            }
            let (a, e) = (f[3].parse::<i64>().unwrap_or(1) - 1, f[4].parse::<i64>().unwrap_or(0));
            for k in [grep_attr(f[8], "gene_id"), grep_attr(f[8], "transcript_id")].into_iter().flatten() {
                let o = s.get(&k);
                s.insert(
                    k,
                    match o {
                        Some((c0, a0, e0)) if c0 == f[0] => (f[0].to_string(), (*a0).min(a), (*e0).max(e)),
                        _ => (f[0].to_string(), a, e),
                    },
                );
            }
        }
    }
    s
}

// ---------- the family copies and the >= half span rule ----------

#[derive(Clone)]
struct CopyRow {
    family: String,
    gene_id: String,
    locus: String,
}

struct Copies {
    row: IndexMap<String, CopyRow>,
    by_gene: HashMap<String, String>,
    c: HashMap<String, (Vec<(i64, i64, String)>, Vec<i64>)>, // contig -> (sorted (a,b,n), starts)
    s: HashMap<String, (String, i64, i64)>,
    memo: HashMap<String, Option<String>>,
}

impl Copies {
    fn new(prefix: &str) -> Result<Copies> {
        let mut row = IndexMap::new();
        let mut by_gene = HashMap::new();
        let mut c: HashMap<String, Vec<(i64, i64, String)>> = HashMap::new();
        if let Some(rows) = read_table(&format!("{prefix}.fam.copies.tsv"))? {
            for r in rows {
                let n = format!("{}.{}", get(&r, "family_id"), get(&r, "copy_idx"));
                let ls = get(&r, "locus_start");
                let le = get(&r, "locus_end");
                let a = (if ls.is_empty() { get(&r, "start") } else { ls }).parse::<i64>()? - 1;
                let b = if le.is_empty() { get(&r, "end") } else { le }.parse::<i64>()?;
                row.insert(
                    n.clone(),
                    CopyRow {
                        family: get(&r, "family_id").to_string(),
                        gene_id: get(&r, "gene_id").to_string(),
                        locus: format!("{}:{}-{}{}", get(&r, "chrom"), a + 1, b, get(&r, "strand")),
                    },
                );
                by_gene.insert(get(&r, "gene_id").to_string(), n.clone());
                c.entry(get(&r, "chrom").to_string()).or_default().push((a, b, n));
            }
        }
        let c = c
            .into_iter()
            .map(|(k, mut v)| {
                v.sort();
                let starts = v.iter().map(|x| x.0).collect();
                (k, (v, starts))
            })
            .collect();
        Ok(Copies { row, by_gene, c, s: spans(prefix), memo: HashMap::new() })
    }

    fn of(&mut self, k: &str) -> Option<String> {
        if let Some(n) = self.by_gene.get(k) {
            return Some(n.clone());
        }
        if !self.memo.contains_key(k) {
            let v = self.s.get(k).cloned().and_then(|s| self.at(Some(&s)));
            self.memo.insert(k.to_string(), v);
        }
        self.memo[k].clone()
    }

    fn at(&self, s: Option<&(String, i64, i64)>) -> Option<String> {
        let Some((contig, sa, se)) = s else { return None };
        let Some((v, starts)) = self.c.get(contig) else { return None };
        let hi = starts.partition_point(|&a| a < *se); // bisect_left(starts, se)
        let mut best: Option<String> = None;
        let mut bj = 0.0f64;
        for (a, b, n) in &v[..hi] {
            let o = (*b).min(*se) - (*a).max(*sa);
            if o as f64 >= 0.5 * (*se - sa) as f64 && o > 0 {
                let j = o as f64 / ((*b).max(*se) - (*a).min(*sa)) as f64;
                if best.is_none() || (j, n.as_str()) > (bj, best.as_deref().unwrap_or("")) {
                    best = Some(n.clone());
                    bj = j;
                }
            }
        }
        best
    }
}

fn resolve(k: &mut Copies, key: &str) -> Option<String> {
    if let Some(n) = k.of(key) {
        return Some(n);
    }
    match span(key) {
        Some(s) => k.at(Some(&s)),
        None => None,
    }
}

// ---------- where a bubble lies ----------

type Occ<'a> = HashMap<(&'a str, Step<'a>), Vec<(usize, usize)>>;

/// (copy, oriented node) -> [(step index, end offset)] on the copy's path
fn steps<'a>(g: &'a Gfa<'a>, copies: &[&'a str]) -> Occ<'a> {
    let mut occ: Occ = HashMap::new();
    for c in copies {
        let mut t = 0;
        for (i, x) in g.paths.get(c).into_iter().flatten().enumerate() {
            t += g.seq[x.0].len();
            occ.entry((c, *x)).or_default().push((i, t));
        }
    }
    occ
}

/// (copy, offset of the first allele base) on the first copy (`copies` sorted) passing a then b, nearest pair; the copy may
/// run either direction
fn psv_position<'a>(occ: &Occ<'a>, copies: &[&'a str], a: Step<'a>, b: Step<'a>) -> Result<(&'a str, usize)> {
    for c in copies {
        let at = |x: Step<'a>| occ.get(&(*c, x)).map_or(&[][..], |v| v);
        let mut best: Option<(usize, usize)> = None; // (gap, offset)
        let mut offer = |gap: usize, off: usize| {
            if best.map_or(true, |b| gap < b.0) {
                best = Some((gap, off));
            }
        };
        for (i, e) in at(a) {
            at(b).iter().map(|x| x.0).filter(|j| j > i).min().into_iter().for_each(|j| offer(j - i, *e));
        }
        for (i, _) in at(flip(a)) {
            at(flip(b)).iter().filter(|x| x.0 < *i).max_by_key(|x| x.0).into_iter().for_each(|x| offer(i - x.0, x.1));
        }
        if let Some((_, off)) = best {
            return Ok((c, off));
        }
    }
    anyhow::bail!("no copy passes {} then {}", a.0, b.0)
}

// ---------- the joins ----------

type ATab = IndexMap<String, IndexMap<String, BTreeSet<String>>>; // copy -> column -> values
type Cnt = BTreeMap<String, u64>;

fn copy_columns(prefix: &str, k: &mut Copies) -> Result<HashMap<String, IndexMap<String, String>>> {
    let mut a: ATab = IndexMap::new();
    let mut n_cnt: IndexMap<String, Cnt> = IndexMap::new();
    let mut fr: IndexMap<String, Cnt> = IndexMap::new();
    let mut cl: IndexMap<String, Cnt> = IndexMap::new();
    let mut pg: IndexMap<String, Cnt> = IndexMap::new();
    let mut hm: IndexMap<String, Cnt> = IndexMap::new();
    let bump = |m: &mut IndexMap<String, Cnt>, n: &str, key: &str| {
        *m.entry(n.to_string()).or_default().entry(key.to_string()).or_insert(0) += 1;
    };
    if let Some(rows) = read_table(&format!("{prefix}.fam.copy_label.tsv"))? {
        for r in rows {
            if let Some(n) = k.by_gene.get(get(&r, "gene_id")).cloned() {
                a.entry(n.clone()).or_default().entry("copy_label".into()).or_default().insert(get(&r, "copy_label").into());
                a[&n].entry("partner".into()).or_default().insert(get(&r, "partner").into());
            }
        }
    }
    for (p, key, cols) in [
        ("copies.psv.tsv", "locus", &[("psv_label", "psv_label")][..]),
        ("copies.em.tsv", "locus", &[("em_status", "status"), ("em_reads", "em")][..]),
        ("copies.copies.tsv", "gene_id", &[("in_array", "in_array")][..]),
        ("eq.loci.tsv", "locus", &[("eq_group", "group"), ("eq_em", "em")][..]),
        ("hap.genes.tsv", "gene", &[("isoform_use_p", "isoform_use_p"), ("isoform_use_call", "isoform_use_call")][..]),
    ] {
        if let Some(rows) = read_table(&format!("{prefix}.{p}"))? {
            for r in rows {
                if let Some(n) = k.of(get(&r, key)) {
                    for (c, src) in cols {
                        a.entry(n.clone()).or_default().entry((*c).into()).or_default().insert(get(&r, src).into());
                    }
                }
            }
        }
    }
    if let Some(rows) = read_table(&format!("{prefix}.flag.missing_copy.tsv"))? {
        for r in rows {
            if let Some(n) = resolve(k, get(&r, "locus")) {
                a.entry(n.clone()).or_default().entry("missing_status".into()).or_default().insert(get(&r, "status").into());
                if get(&r, "status") == "fired" {
                    a.entry(n.clone()).or_default().entry("missing".into()).or_default().insert(get(&r, "verdict").into());
                }
            }
        }
    }
    if let Some(rows) = read_table(&format!("{prefix}.copies.psv_clusters.tsv"))? {
        for r in rows {
            if let Some(n) = k.by_gene.get(get(&r, "host")).cloned() {
                let key = if get(&r, "status").is_empty() { "." } else { get(&r, "status") };
                bump(&mut cl, &n, key);
            }
        }
    }
    if let Some(rows) = read_table(&format!("{prefix}.cand.candidates.tsv"))? {
        for r in rows {
            if let Some(n) = resolve(k, get(&r, "nearest_locus")) {
                bump(&mut fr, &n, get(&r, "flagged"));
            }
        }
    }
    if let Some(rows) = read_table(&format!("{prefix}.copies.sequences.editing.tsv"))? {
        for r in rows {
            if let Some(n) = resolve(k, get(&r, "locus")) {
                bump(&mut n_cnt, &n, "editing");
            }
        }
    }
    if let Some(rows) = read_table(&format!("{prefix}.pseudogene_places.tsv"))? {
        for r in rows {
            let s = (get(&r, "chrom").to_string(), get(&r, "start").parse::<i64>()?, get(&r, "end").parse::<i64>()?);
            if let Some(n) = k.at(Some(&s)) {
                let key = if get(&r, "status").is_empty() { "." } else { get(&r, "status") };
                bump(&mut pg, &n, key);
            }
        }
    }
    if let Some(rows) = read_table(&format!("{prefix}.fam.relatives.tsv"))? {
        for r in rows {
            let s = (get(&r, "chrom").to_string(), get(&r, "start").parse::<i64>()? - 1, get(&r, "end").parse::<i64>()?);
            if let Some(n) = k.at(Some(&s)) {
                bump(&mut n_cnt, &n, "relatives");
            }
        }
    }
    let sib = format!("{prefix}.sibling.gtf");
    if std::path::Path::new(&sib).exists() {
        for l in std::fs::read_to_string(&sib)?.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() > 8 && f[1] == "sibling" && f[2] == "transcript" {
                if let Some(g) = grep_attr(f[8], "gene_id") {
                    if let Some(n) = resolve(k, &g) {
                        bump(&mut n_cnt, &n, "sibling");
                    }
                }
            }
        }
    }
    if let Some(rows) = read_table(&format!("{prefix}.repeat_loci.tsv"))? {
        for r in rows {
            let n = span(get(&r, "locus")).and_then(|s| k.at(Some(&s)));
            if n.is_some() && get(&r, "repeat") == "1" {
                a.entry(n.unwrap()).or_default().entry("repeat".into()).or_default().insert("1".into());
            }
        }
    }
    if let Some(rows) = read_table(&format!("{prefix}.hap.junctions.tsv"))? {
        for r in rows {
            if let Some(n) = resolve(k, get(&r, "gene")) {
                if get(&r, "call") == "1" {
                    bump(&mut n_cnt, &n, "hap_junction_calls");
                }
            }
        }
    }
    let hp = format!("{prefix}.hom.tsv");
    if std::path::Path::new(&hp).exists() {
        let text = std::fs::read_to_string(&hp)?;
        let rows: Vec<Vec<&str>> =
            text.lines().filter(|l| !l.trim().is_empty()).map(|l| l.split('\t').collect()).collect();
        if !rows.is_empty() {
            let head: Vec<String> = rows[0].iter().map(|c| c.trim_start_matches('#').to_string()).collect();
            for f in &rows[1..] {
                let r: IndexMap<String, String> =
                    head.iter().cloned().zip(f.iter().map(|s| s.to_string())).collect();
                if let Some(n) = resolve(k, get(&r, "gene")) {
                    let key = if get(&r, "filter").is_empty() { "." } else { get(&r, "filter") };
                    bump(&mut hm, &n, key);
                }
            }
        }
    }
    let mut out: HashMap<String, IndexMap<String, String>> = HashMap::new();
    let mut names: HashSet<String> = HashSet::new();
    names.extend(a.keys().cloned());
    names.extend(n_cnt.keys().cloned());
    names.extend(fr.keys().cloned());
    names.extend(cl.keys().cloned());
    names.extend(pg.keys().cloned());
    names.extend(hm.keys().cloned());
    for n in names {
        let mut d = IndexMap::new();
        if let Some(av) = a.get(&n) {
            for (c, v) in av {
                let val = if *c == "em_reads" {
                    let xs: Vec<f64> = v.iter().filter_map(|x| x.parse::<f64>().ok()).collect();
                    format!("{:.2}", rustle::copy_phasing::stats::py_sum(xs))
                } else {
                    let kept: Vec<&String> = v.iter().filter(|x| x.as_str() != "" && x.as_str() != ".").collect();
                    if kept.is_empty() {
                        ".".to_string()
                    } else {
                        kept.iter().sorted().join(",")
                    }
                };
                d.insert(c.clone(), val);
            }
        }
        if let Some(nv) = n_cnt.get(&n) {
            for (c, v) in nv {
                if *v > 0 {
                    d.insert(c.to_string(), v.to_string());
                }
            }
        }
        if let Some(fv) = fr.get(&n) {
            let ones = fv.get("1").copied().unwrap_or(0);
            let total: u64 = fv.values().sum();
            d.insert("candidates".into(), format!("{ones}/{total}"));
        }
        for (c, m) in [("psv_clusters", &cl), ("pseudogene", &pg), ("hom", &hm)] {
            if let Some(mv) = m.get(&n) {
                let s: Vec<String> = mv.iter().sorted().map(|(key, v)| format!("{key}:{v}")).collect();
                d.insert(c.into(), if s.is_empty() { ".".into() } else { s.join(",") });
            }
        }
        out.insert(n, d);
    }
    Ok(out)
}

fn family_columns(prefix: &str, k: &mut Copies) -> Result<HashMap<(String, String), IndexMap<String, String>>> {
    let mut x: IndexMap<(String, String), Cnt> = IndexMap::new();
    let mut p: IndexMap<(String, String), u64> = IndexMap::new();
    if let Some(rows) = read_table(&format!("{prefix}.fam.exonmap.columns.tsv"))? {
        for r in rows {
            for e in get(&r, "exons").split(',').map(|x| x.split('#').next().unwrap_or("")) {
                if let Some(s) = span(e) {
                    if let Some(n) = k.at(Some(&s)) {
                        let key = if get(&r, "class").is_empty() { "." } else { get(&r, "class") };
                        *x.entry((get(&r, "family").to_string(), n)).or_default().entry(key.to_string()).or_insert(0) += 1;
                    }
                }
            }
        }
    }
    if let Some(rows) = read_table(&format!("{prefix}.fam.psi.tsv"))? {
        for r in rows {
            if let Some(s) = span(get(&r, "member")) {
                if let Some(n) = k.at(Some(&s)) {
                    if get(&r, "differs") == "1" {
                        *p.entry((get(&r, "family").to_string(), n)).or_insert(0) += 1;
                    }
                }
            }
        }
    }
    let mut out: HashMap<(String, String), IndexMap<String, String>> = HashMap::new();
    for (key, v) in x {
        let s: Vec<String> = ["accessory", "core", "private"].iter().filter(|c| v.contains_key(**c)).map(|c| format!("{c}:{}", v[*c])).collect();
        out.entry(key).or_default().insert("exonmap".into(), if s.is_empty() { ".".into() } else { s.join(",") });
    }
    for (key, v) in p {
        if v > 0 {
            out.entry(key).or_default().insert("psi_differs".into(), v.to_string());
        }
    }
    Ok(out)
}

// ---------- reads ----------

#[derive(Clone)]
struct Rec {
    primary: String,
    tied: BTreeSet<String>,
    transcript: String,
    hap: String,
    placed: String,
    class: String,
    em_share: String,
}

impl Default for Rec {
    fn default() -> Self {
        Rec {
            primary: ".".into(),
            tied: BTreeSet::new(),
            transcript: ".".into(),
            hap: ".".into(),
            placed: ".".into(),
            class: ".".into(),
            em_share: ".".into(),
        }
    }
}

type Reads = IndexMap<String, IndexMap<String, Rec>>; // family -> read -> rec

fn placed_rows(prefix: &str, k: &mut Copies) -> Result<IndexMap<String, (String, String, String)>> {
    let bed = format!("{prefix}.placed.d/contigs.bed");
    if !std::path::Path::new(&bed).exists() {
        return Ok(IndexMap::new());
    }
    let mut spans_l: HashMap<String, (String, i64, i64)> = HashMap::new();
    for l in std::fs::read_to_string(&bed)?.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 3 {
            spans_l.insert(f[3].to_string(), (f[0].to_string(), f[1].parse::<i64>().unwrap_or(0), f[2].parse::<i64>().unwrap_or(0)));
        }
    }
    let mut tab: HashMap<String, (String, String)> = HashMap::new();
    if let Some(rows) = read_table(&format!("{prefix}.placed.tsv"))? {
        for r in rows {
            tab.insert(get(&r, "contig").to_string(), (get(&r, "call").to_string(), get(&r, "pull").to_string()));
        }
    }
    let mut out = IndexMap::new();
    if let Some(rows) = read_table(&format!("{prefix}.placed.d/contigs.tsv"))? {
        for r in rows {
            let n = k.at(spans_l.get(get(&r, "locus")));
            if let Some(n) = n {
                let (call, pull) = tab.get(get(&r, "contig")).cloned().unwrap_or((".".into(), ".".into()));
                out.insert(format!("PLACED#{}", get(&r, "contig")), (n, call, pull));
            }
        }
    }
    Ok(out)
}

fn read_rows(
    prefix: &str,
    k: &mut Copies,
    fams: &HashSet<String>,
    pl: &IndexMap<String, (String, String, String)>,
) -> Result<Reads> {
    let mut r: Reads = IndexMap::new();
    fn rec<'a>(r: &'a mut Reads, f: &str, q: &str) -> &'a mut Rec {
        r.entry(f.to_string()).or_default().entry(q.to_string()).or_default()
    }
    if let Some(rows) = read_table(&format!("{prefix}.copies.ties.tsv.gz"))? {
        for row in rows {
            let n = if get(&row, "locus") == "outside" {
                None
            } else {
                k.of(get(&row, "locus"))
            };
            if let Some(n) = n {
                let fam = k.row[&n].family.clone();
                if !fams.contains(&fam) {
                    continue;
                }
                let x = rec(&mut r, &fam, get(&row, "read"));
                if get(&row, "primary") == "1" {
                    x.primary = n;
                } else {
                    x.tied.insert(n);
                }
            }
        }
    }
    if let Some(rows) = read_table(&format!("{prefix}.provenance.family_reads.tsv.gz"))? {
        for row in rows {
            if get(&row, "transcript") == "." {
                continue;
            }
            let n = k.of(get(&row, "transcript")).or_else(|| k.of(get(&row, "gene")));
            if let Some(n) = n {
                let fam = k.row[&n].family.clone();
                if fams.contains(&fam) {
                    let t = get(&row, "transcript").to_string();
                    rec(&mut r, &fam, get(&row, "read")).transcript = format!("{n}|{t}");
                }
            }
        }
    }
    if let Some(rows) = read_table(&format!("{prefix}.hap.reads.tsv.gz"))? {
        for row in rows {
            let n = k.of(get(&row, "gene"));
            if let Some(n) = n {
                let fam = k.row[&n].family.clone();
                if fams.contains(&fam) {
                    let h = get(&row, "haplotype").parse::<i64>().unwrap_or(0) + 1;
                    rec(&mut r, &fam, get(&row, "read")).hap = format!("HAP{h}#{n}");
                }
            }
        }
    }
    if let Some(rows) = read_table(&format!("{prefix}.placed.reads.tsv.gz"))? {
        for row in rows {
            let p = format!("PLACED#{}", get(&row, "contig"));
            let n = pl.get(&p).map(|v| v.0.clone());
            if let Some(n) = n {
                let fam = k.row[&n].family.clone();
                if fams.contains(&fam) {
                    rec(&mut r, &fam, get(&row, "read")).placed = p;
                }
            }
        }
    }
    if let Some(rows) = read_table(&format!("{prefix}.copies.read_class.tsv.gz"))? {
        for row in rows {
            let n = resolve(k, get(&row, "primary_locus"));
            if let Some(n) = n {
                let fam = k.row[&n].family.clone();
                if fams.contains(&fam) {
                    rec(&mut r, &fam, get(&row, "read")).class = get(&row, "class").to_string();
                }
            }
        }
    }
    let sh = format!("{prefix}.copies.shares.tsv.gz");
    if std::path::Path::new(&sh).exists() {
        let famq: HashSet<String> = r.values().flat_map(|d| d.keys()).cloned().collect();
        if let Some(rows) = read_table(&sh)? {
            for row in rows {
                if !famq.contains(get(&row, "read")) {
                    continue;
                }
                let Some(n) = resolve(k, get(&row, "locus")) else { continue };
                let fam = k.row[&n].family.clone();
                if let Some(x) = r.get_mut(&fam).and_then(|d| d.get_mut(get(&row, "read"))) {
                    if x.primary == n {
                        x.em_share = get(&row, "share").to_string();
                    }
                }
            }
        }
    }
    Ok(r)
}

// ---------- per-family outputs ----------

fn walk_to_path(w: &str) -> String {
    // GFA W walk `>1<2` -> P segment list `1+,2-`
    let mut out = vec![];
    let mut orient = '>';
    let mut node = String::new();
    for c in w.chars() {
        if c == '>' || c == '<' {
            if !node.is_empty() {
                out.push(format!("{}{}", node, if orient == '>' { "+" } else { "-" }));
            }
            orient = c;
            node.clear();
        } else {
            node.push(c);
        }
    }
    if !node.is_empty() {
        out.push(format!("{}{}", node, if orient == '>' { "+" } else { "-" }));
    }
    out.join(",")
}

#[allow(clippy::too_many_arguments)]
fn write_family(
    d: &str,
    fam: &str,
    copies: &IndexMap<String, CopyRow>,
    cols: &HashMap<String, IndexMap<String, String>>,
    reads: &IndexMap<String, Rec>,
    graph: bool,
    placed: Option<&IndexMap<String, (String, String, String)>>,
    xcols: &HashMap<(String, String), IndexMap<String, String>>,
    guided: Option<&HashSet<String>>,
) -> Result<Vec<String>> {
    let mut tx_of: IndexMap<String, String> = IndexMap::new();
    let mut hap_paths: Vec<String> = vec![];
    let mut lines: Vec<Vec<String>> = vec![];
    if graph {
        for l in std::fs::read_to_string(format!("{d}/tx.info.tsv"))?.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() > 2 && f[0] != "Name" {
                tx_of.insert(f[0].to_string(), f[2].to_string()); // vg rna path name -> COPY|TRANSCRIPT
            }
        }
        for l in std::fs::read_to_string(format!("{d}/spliced.gfa"))?.lines() {
            let f: Vec<String> = l.split('\t').map(|s| s.to_string()).collect();
            if f.first().map(|s| s.as_str()) == Some("W") {
                let n = format!("{}#{}", f[1], f[3]);
                hap_paths.push(n.clone());
                lines.push(vec!["P".into(), n, walk_to_path(&f[6]), "*".into()]);
            } else {
                lines.push(f);
            }
        }
    }
    let tx: Vec<String> = if graph {
        let mut t: BTreeSet<String> = BTreeSet::new();
        for f in &lines {
            if f[0] == "P" && f[1].contains('|') {
                t.insert(tx_of.get(&f[1]).cloned().unwrap_or_else(|| f[1].clone()));
            }
        }
        t.into_iter().collect()
    } else {
        let mut t: BTreeSet<String> = BTreeSet::new();
        for x in reads.values() {
            if x.transcript != "." {
                t.insert(x.transcript.clone());
            }
        }
        t.into_iter().collect()
    };
    let hap: Vec<String> = if graph {
        hap_paths.iter().filter(|n| n.starts_with("HAP")).sorted().cloned().collect()
    } else {
        let mut t: BTreeSet<String> = BTreeSet::new();
        for x in reads.values() {
            if x.hap != "." {
                t.insert(x.hap.clone());
            }
        }
        t.into_iter().collect()
    };
    let placed = placed.cloned().unwrap_or_default();
    let on_graph: HashSet<&str> = hap_paths.iter().map(|s| s.as_str()).filter(|n| n.starts_with("PLACED#")).collect();
    let mut cnt: IndexMap<String, Cnt> = IndexMap::new();
    for x in reads.values() {
        if x.primary != "." {
            *cnt.entry(x.primary.clone()).or_default().entry("reads_primary".to_string()).or_insert(0) += 1;
        }
        for n in x.tied.iter().filter(|n| **n != x.primary) {
            *cnt.entry(n.clone()).or_default().entry("reads_tied".to_string()).or_insert(0) += 1;
        }
        let mut all: BTreeSet<&str> = BTreeSet::new();
        all.insert(x.primary.as_str());
        all.extend(x.tied.iter().map(|s| s.as_str()));
        all.insert(x.transcript.as_str());
        all.insert(x.hap.as_str());
        all.insert(x.placed.as_str());
        for n in all {
            *cnt.entry(n.to_string()).or_default().entry("reads".to_string()).or_insert(0) += 1;
        }
    }
    let mut rows: IndexMap<String, IndexMap<String, String>> = IndexMap::new();
    for (n, cr) in copies {
        let mut r = IndexMap::new();
        r.insert("path".into(), n.clone());
        r.insert("kind".into(), "copy".into());
        r.insert("copy".into(), n.clone());
        r.insert("gene_id".into(), cr.gene_id.clone());
        r.insert("locus".into(), cr.locus.clone());
        if let Some(c) = cols.get(n) {
            for (k, v) in c {
                r.insert(k.clone(), v.clone());
            }
        }
        if let Some(x) = xcols.get(&(fam.to_string(), n.clone())) {
            for (k, v) in x {
                r.insert(k.clone(), v.clone());
            }
        }
        rows.insert(n.clone(), r);
    }
    for t in &tx {
        let mut r = IndexMap::new();
        r.insert("path".into(), t.clone());
        r.insert("kind".into(), "transcript".into());
        r.insert("copy".into(), t.split('|').next().unwrap_or("").to_string());
        r.insert("gene_id".into(), t.splitn(2, '|').nth(1).unwrap_or("").to_string());
        if let Some(g) = guided {
            if !g.contains(t.splitn(2, '|').nth(1).unwrap_or("")) {
                r.insert("guided".into(), "dropped".into());
            }
        }
        rows.insert(t.clone(), r);
    }
    for h in &hap {
        let mut r = IndexMap::new();
        r.insert("path".into(), h.clone());
        r.insert("kind".into(), "haplotype".into());
        r.insert("copy".into(), h.splitn(2, '#').nth(1).unwrap_or("").to_string());
        rows.insert(h.clone(), r);
    }
    for (p, (n, call, pull)) in placed.iter().sorted() {
        let mut r = IndexMap::new();
        r.insert("path".into(), p.clone());
        r.insert(
            "kind".into(),
            if on_graph.contains(p.as_str()) || !graph { "placed" } else { "placed_off_graph" }.into(),
        );
        r.insert("copy".into(), n.clone());
        r.insert("placed_call".into(), call.clone());
        r.insert("pull".into(), pull.clone());
        rows.insert(p.clone(), r);
    }
    for (n, r) in rows.iter_mut() {
        for k in COLS {
            if !r.contains_key(k) {
                let v = if k.starts_with("reads") {
                    cnt.get(n).and_then(|m| m.get(k)).copied().unwrap_or(0).to_string()
                } else {
                    ".".to_string()
                };
                r.insert(k.into(), v);
            }
        }
    }
    let mut w = std::fs::File::create(format!("{d}/paths.tsv"))?;
    w.write_all((COLS.join("\t") + "\n").as_bytes())?;
    for r in rows.values() {
        w.write_all((COLS.iter().map(|k| r[*k].as_str()).collect::<Vec<_>>().join("\t") + "\n").as_bytes())?;
    }
    let fw = std::fs::File::create(format!("{d}/reads.tsv.gz"))?;
    let gz = GzBuilder::new().mtime(0).write(fw, Compression::new(9)); // mtime 0: a rerun writes the same bytes
    let mut w = BufWriter::new(gz);
    w.write_all(b"read\tprimary_copy\ttied_copies\ttranscript\thaplotype\tplaced\tclass\tem_share\n")?;
    for q in reads.keys().sorted() {
        let x = &reads[q];
        let tied: Vec<&String> = x.tied.iter().filter(|n| **n != x.primary).sorted().collect();
        w.write_all(
            format!(
                "{q}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                x.primary,
                if tied.is_empty() { ".".to_string() } else { tied.iter().join(",") },
                x.transcript,
                x.hap,
                x.placed,
                x.class,
                x.em_share
            )
            .as_bytes(),
        )?;
    }
    w.flush()?;
    let mut sites_cnt: Cnt = BTreeMap::new();
    if graph {
        let mut w = std::fs::File::create(format!("{d}/family.gfa"))?;
        for f in &lines {
            let mut f = f.clone();
            if f[0] == "P" {
                if let Some(r) = rows.get(&tx_of.get(&f[1]).cloned().unwrap_or_else(|| f[1].clone())) {
                    let tags: Vec<String> = COLS[1..]
                        .iter()
                        .zip(TAG.iter())
                        .filter(|(k, _)| r[**k] != "." && r[**k] != "0")
                        .map(|(k, t)| format!("{t}:Z:{}", r[*k]))
                        .collect();
                    f.truncate(4.min(f.len()));
                    f.extend(tags);
                }
            }
            w.write_all((f.join("\t") + "\n").as_bytes())?;
        }
        for k in if rustle::env_on("RUSTLE_GRAPH_SITES") { write_sites(d, copies)? } else { vec![] } {
            *sites_cnt.entry(k.name().to_string()).or_insert(0) += 1;
        }
    }
    let missing_fired = copies.keys().filter(|n| rows[*n]["missing"] != ".").count();
    Ok(vec![
        copies.len().to_string(),
        tx.len().to_string(),
        hap.len().to_string(),
        sites_cnt.get("PSV").copied().unwrap_or(0).to_string(),
        sites_cnt.get("ALLELE").copied().unwrap_or(0).to_string(),
        sites_cnt.get("MIXED").copied().unwrap_or(0).to_string(),
        reads.len().to_string(),
        reads.values().filter(|x| x.hap != ".").count().to_string(),
        missing_fired.to_string(),
        placed.len().to_string(),
        on_graph.len().to_string(),
    ])
}

const PSV_IDENTITY: f64 = 0.99;

/// near_pairs: copy pairs (sorted) whose alignments in loci.paf hold >= PSV_IDENTITY matches per aligned column
fn near_pairs(paf: &str) -> Result<HashSet<(String, String)>> {
    let mut m: HashMap<(String, String), (u64, u64)> = HashMap::new();
    if let Ok(text) = std::fs::read_to_string(paf) {
        for l in text.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() > 10 && f[0] != f[5] {
                let k = m.entry(pair(f[0], f[5])).or_default();
                k.0 += f[9].trim().parse::<u64>().with_context(|| format!("{paf}: matches `{}`", f[9]))?;
                k.1 += f[10].trim().parse::<u64>().with_context(|| format!("{paf}: columns `{}`", f[10]))?;
            }
        }
    }
    Ok(m.into_iter().filter(|(_, (a, b))| *b > 0 && *a as f64 / *b as f64 >= PSV_IDENTITY).map(|(k, _)| k).collect())
}

fn pair(a: &str, b: &str) -> (String, String) {
    if a <= b { (a.to_string(), b.to_string()) } else { (b.to_string(), a.to_string()) }
}

/// {(copy, offset): distinct bases} where another copy (of `pairs`, when given) differs by a substitution, read base by base
/// between two consecutive nodes both share that the copy's walk passes once
fn psv_anchor<'a>(g: &'a Gfa<'a>, copies: &[&'a str], pairs: Option<&HashSet<(String, String)>>, maxseg: usize) -> BTreeMap<(&'a str, usize), usize> {
    let mut got: BTreeMap<(&str, usize), BTreeSet<u8>> = BTreeMap::new();
    for r in copies {
        let wr = &g.paths[r];
        let mut n: HashMap<&str, usize> = HashMap::new();
        wr.iter().for_each(|x| *n.entry(x.0).or_default() += 1);
        let mut o = 0;
        let end: Vec<usize> = wr.iter().map(|x| { o += g.seq[x.0].len(); o }).collect();
        let ix: HashMap<Step, usize> = wr.iter().enumerate().filter(|(_, x)| n[x.0] == 1).map(|(j, x)| (*x, j)).collect();
        let rs = g.spell(wr);
        for c in copies {
            if c == r || pairs.is_some_and(|s| !s.contains(&pair(r, c))) {
                continue;
            }
            let fwd = &g.paths[c];
            let rev: Vec<Step> = fwd.iter().rev().map(|x| flip(*x)).collect();
            for w in [fwd, &rev] {
                let mut prev: Option<(usize, usize)> = None; // (step of the other copy, step of this copy)
                for (i, x) in w.iter().enumerate() {
                    let Some(&j) = ix.get(x) else { continue };
                    if let Some((pi, pj)) = prev.filter(|p| j > p.1) {
                        let (a0, m) = (end[pj], end[j - 1] - end[pj]);
                        let h = if (1..=maxseg).contains(&m) { g.spell(&w[pi + 1..i]) } else { vec![] };
                        for t in 0..if h.len() == m { m } else { 0 } {
                            let (x, y) = (h[t].to_ascii_uppercase(), rs[a0 + t].to_ascii_uppercase());
                            if x != y {
                                got.entry((*r, a0 + t)).or_default().extend([x, y]);
                            }
                        }
                    }
                    prev = Some((i, j));
                }
            }
        }
    }
    got.into_iter().map(|(k, v)| (k, v.len())).collect()
}

fn write_sites(d: &str, copies: &IndexMap<String, CopyRow>) -> Result<Vec<SiteKind>> {
    let names: Vec<&str> = copies.keys().map(|s| s.as_str()).sorted().collect();
    let text = std::fs::read_to_string(format!("{d}/graph.gfa")).with_context(|| format!("read {d}/graph.gfa"))?;
    let g = gfa(&text)?;
    let occ = steps(&g, &names);
    let mut out: Vec<(SiteKind, &str, usize, usize, &str)> = vec![]; // class, copy, offset, alleles, copy whose haplotypes differ
    for r in sites(&g, &names.iter().copied().collect(), &format!("{d}/graph.sites.tsv"))? {
        out.push(match r.at {
            Place::Flanks(a, b) => { let (c, off) = psv_position(&occ, &names, a, b)?; (r.kind, c, off, r.alleles, ".") }
            Place::Base(c, off, _) => (r.kind, c, off, r.alleles, c),
        });
    }
    // RUSTLE_GRAPH_PSV (register 2595): unset = alleles only; near / anchor = PSV rows from the anchor reader
    // (an allele at a PSV position is MIXED); bubble = the rows above as they are
    let mode = std::env::var("RUSTLE_GRAPH_PSV").unwrap_or_default();
    let pa = match mode.as_str() {
        "" | "bubble" => BTreeMap::new(),
        "near" => psv_anchor(&g, &names, Some(&near_pairs(&format!("{d}/loci.paf"))?), 20),
        "anchor" => psv_anchor(&g, &names, None, 20),
        _ => anyhow::bail!("RUSTLE_GRAPH_PSV={mode}: near, anchor or bubble"),
    };
    if mode != "bubble" {
        out.retain(|r| r.0 != SiteKind::Psv);
        out.iter_mut().for_each(|r| r.0 = if pa.contains_key(&(r.1, r.2)) { SiteKind::Mixed } else { SiteKind::Allele });
        out.extend(pa.iter().map(|((c, off), n)| (SiteKind::Psv, *c, *off, *n, ".")));
    }
    let mut text = String::from("class\tcopy\toffset\talleles\thaplotype_copies\n");
    for (k, c, off, n, het) in &out {
        text.push_str(&format!("{}\t{c}\t{off}\t{n}\t{het}\n", k.name()));
    }
    std::fs::write(format!("{d}/family.sites.tsv"), text)?;
    Ok(out.iter().map(|r| r.0).collect())
}

// ---------- aggregate ----------

pub fn aggregate(prefix: &str, gdir: &str) -> Result<()> {
    let status_rows = read_table(&format!("{gdir}/summary.tsv"))?
        .with_context(|| format!("{gdir}/summary.tsv: the graph stage's summary is required"))?;
    let status: IndexMap<String, String> =
        status_rows.into_iter().map(|r| (get(&r, "family").to_string(), get(&r, "status").to_string())).collect();
    let mut k = Copies::new(prefix)?;
    let cols = copy_columns(prefix, &mut k)?;
    let pl = placed_rows(prefix, &mut k)?;
    let fams: HashSet<String> = status.keys().cloned().collect();
    let r = read_rows(prefix, &mut k, &fams, &pl)?;
    let xc = family_columns(prefix, &mut k)?;
    let mut guided: Option<HashSet<String>> = None;
    let gtf = format!("{prefix}.guided.gtf");
    if std::path::Path::new(&gtf).exists() {
        let mut g = HashSet::new();
        for l in std::fs::read_to_string(&gtf)?.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() > 8 && f[2] == "transcript" {
                if let Some(t) = grep_attr(f[8], "transcript_id") {
                    g.insert(t);
                }
            }
        }
        guided = Some(g);
    }
    let sd: HashMap<String, String> = read_table(&format!("{prefix}.fam.sd_context.tsv"))?
        .unwrap_or_default()
        .into_iter()
        .map(|r| (get(&r, "family_id").to_string(), get(&r, "sd_context").to_string()))
        .collect();
    let pf: HashMap<String, IndexMap<String, (String, String, String)>> = {
        let mut m: HashMap<String, IndexMap<String, (String, String, String)>> = HashMap::new();
        for (p, v) in &pl {
            let fam = k.row[&v.0].family.clone();
            m.entry(fam).or_default().insert(p.clone(), v.clone());
        }
        m
    };
    let byfam: HashMap<String, IndexMap<String, CopyRow>> = {
        let mut m: HashMap<String, IndexMap<String, CopyRow>> = HashMap::new();
        for (n, cr) in &k.row {
            m.entry(cr.family.clone()).or_default().insert(n.clone(), cr.clone());
        }
        m
    };
    let fams: Vec<String> = {
        let mut v: Vec<String> = status.keys().cloned().collect();
        v.sort_by(|a, b| (a.len(), a).cmp(&(b.len(), b)));
        v
    };
    let one = |f: &String| -> Result<Vec<String>> {
        let d = format!("{gdir}/{f}");
        let graph = status[f] == "ok" && std::path::Path::new(&format!("{d}/spliced.gfa")).exists();
        std::fs::create_dir_all(&d)?;
        let mut row = vec![f.to_string(), if graph { "graph".into() } else { format!("linear: {}", status[f]) }];
        row.extend(write_family(
            &d,
            f,
            &byfam.get(f).cloned().unwrap_or_default(),
            &cols,
            &r.get(f).cloned().unwrap_or_default(),
            graph,
            pf.get(f),
            &xc,
            guided.as_ref(),
        )?);
        row.push(sd.get(f).cloned().unwrap_or_else(|| ".".into()));
        Ok(row)
    };
    let out = super::each(&fams, jobs(), one)?;
    let mut w = std::fs::File::create(format!("{gdir}/aggregate.tsv"))?;
    w.write_all(b"family\tstatus\tcopies\ttranscript_paths\thaplotype_paths\tPSV\tALLELE\tMIXED\treads\treads_on_haplotype\tcopies_missing_fired\tplaced\tplaced_on_graph\tsd_context\n")?;
    for r in &out {
        w.write_all((r.join("\t") + "\n").as_bytes())?;
    }
    let g = out.iter().filter(|r| r[1] == "graph").count();
    let on_graph_reads: usize = out.iter().filter(|r| r[1] == "graph").map(|r| r[8].parse::<usize>().unwrap_or(0)).sum();
    let all_reads: usize = out.iter().map(|r| r[8].parse::<usize>().unwrap_or(0)).sum();
    println!(
        "{g} of {} families on a graph ({} linear); reads {on_graph_reads} on graphs, {} linear -> {gdir}/aggregate.tsv",
        out.len(),
        out.len() - g,
        all_reads - on_graph_reads
    );
    Ok(())
}

// ---------- small iterator helpers ----------

trait SortedExt: Iterator {
    fn sorted(self) -> std::vec::IntoIter<Self::Item>
    where
        Self: Sized,
        Self::Item: Ord,
    {
        let mut v: Vec<Self::Item> = self.collect();
        v.sort();
        v.into_iter()
    }
}
impl<I: Iterator> SortedExt for I {}

trait JoinExt: Iterator {
    fn join(self, sep: &str) -> String
    where
        Self: Sized,
        Self::Item: std::fmt::Display,
    {
        self.map(|x| x.to_string()).collect::<Vec<_>>().join(sep)
    }
}
impl<I: Iterator> JoinExt for I {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn span_parses() {
        assert_eq!(span("c1:201-300"), Some(("c1".into(), 200, 300)));
        assert_eq!(span("c1:1-100"), Some(("c1".into(), 0, 100)));
        assert_eq!(span("gA"), None);
        assert_eq!(span("c1:x-100"), None);
        assert_eq!(span(":1-100"), None);
    }

    #[test]
    fn walk_and_flanks() {
        assert_eq!(walk_to_path(">1>2<3"), "1+,2+,3-");
        assert_eq!(walk_to_path(">1"), "1+");
    }

    #[test]
    fn psv_position_fixture() {
        // F.0 leaves by node 9; F.1 runs 1 -> 2 -> 3; F.2 the other way
        let g = gfa("S\t1\tAC\nS\t2\tG\nS\t4\tT\nS\t3\tTT\nS\t9\tCCC\nP\tF.0\t1+,9+\nP\tF.1\t9+,1+,2+,3+\nP\tF.2\t3-,4-,1-\n").unwrap();
        let occ = steps(&g, &["F.0", "F.1", "F.2"]);
        assert_eq!(psv_position(&occ, &["F.0", "F.2"], ("1", '+'), ("3", '+')).unwrap(), ("F.2", 2));
        assert_eq!(psv_position(&occ, &["F.0", "F.1"], ("1", '+'), ("3", '+')).unwrap(), ("F.1", 5));
        assert!(psv_position(&occ, &["F.0"], ("1", '+'), ("3", '+')).is_err());
    }

    #[test]
    fn psv_anchor_fixture() {
        // two substitutions side by side, read between the anchors 1 and 5 on both copies
        let g = gfa("S\t1\tACGT\nS\t2\tA\nS\t3\tC\nS\t4\tG\nS\t6\tT\nS\t5\tTTGA\nP\ta\t1+,2+,3+,5+\nP\tb\t5-,6-,4-,1-\n").unwrap();
        let want: BTreeMap<(&str, usize), usize> = [("a", 4), ("a", 5), ("b", 4), ("b", 5)].map(|k| (k, 2)).into();
        assert_eq!(psv_anchor(&g, &["a", "b"], None, 20), want);
        assert!(psv_anchor(&g, &["a", "b"], Some(&HashSet::new()), 20).is_empty());
    }
}
