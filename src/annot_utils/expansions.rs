//! `rustle expansions` (stage `expansions`): full and partial genomic copies of named genes, from the genome alone (DNA mode;
//! no reads). Row 2506; segments + one-third guard rows 2514 / 2515, arrays row 2512.
//!
//! The copy search of Ren 2026 (pangenome SD genes, workflow rule extract_sequence + best_mapping filter), Guitart 2024
//! (TBC1D3), Ma 2026 (NPEPPS-TBC1D3) and Dishuck 2025 (NPIP): the genomic body of a gene is aligned to a genome with minimap2
//! asm20 and every good hit is a copy. Added here: hits are merged into copies, and each copy says which of the gene's exons it
//! carries, so a partial expansion (a copy holding only some exons) is told from a full one.
//! -> PREFIX.expansions.tsv (one row per copy), PREFIX.expansions.summary.tsv (one row per gene), PREFIX.expansions.paf
use anyhow::{bail, Context, Result};
use indexmap::IndexMap;
use std::collections::{BTreeSet, HashMap};
use std::io::Write;
use std::path::Path;
use std::process::Command;

const MIN_ID: f64 = 0.90; // Ren 2026 (0.10 of the gene) + SD minimum 1 kbp
const MIN_LEN: f64 = 1000.0;
const MIN_FRAC: f64 = 0.10;
const GAP: i64 = 5000;
const QOV: f64 = 0.5;
const FULL: f64 = 0.90;
const EXON_ON: f64 = 0.5;
const SEG_W: usize = 1000; // rows 2514 / 2515: segment window
const GUARD: f64 = 1.0 / 3.0; // share of exon bases a segment copy must carry
const ARRAY_UNITS: usize = 3;
const MM2: [&str; 9] = ["-x", "asm20", "-c", "--secondary=yes", "-N", "10000", "--eqx", "-r", "500"];

#[derive(clap::Args)]
pub struct Args {
    #[arg(long)]
    fasta: String,
    /// the genome --annot describes, when --fasta is another assembly or haplotype (Guitart 2024); no copy is `self` then
    #[arg(long)]
    ref_fasta: Option<String>,
    #[arg(long)]
    annot: String,
    #[arg(long)]
    genes: String,
    #[arg(long)]
    out: String,
    #[arg(long, default_value = "4")]
    threads: String,
    /// minimap2 -p (0.001 = Ma 2026; 0.3 = Ren 2026)
    #[arg(long, default_value = "0.001")]
    secondary_ratio: String,
    /// >= 3 tandem copies of one gene = one array entry with a unit count (row 2512)
    #[arg(long)]
    arrays: bool,
    /// before row 2515: drop records under the identity floor whole
    #[arg(long)]
    no_segments: bool,
    #[arg(long, default_value_t = MIN_ID)]
    min_identity: f64,
}

type Iv = Vec<(i64, i64)>;

/// Python's str.isspace
fn ws(c: char) -> bool {
    c.is_whitespace() || ('\x1c'..='\x1f').contains(&c)
}

fn int(s: &str) -> Result<i64> {
    s.trim_matches(ws).parse().with_context(|| format!("not an integer: {s:?}"))
}

/// key, value pairs in file order; `get` takes the last (a dict's overwrite)
fn attrs(s: &str) -> Vec<(&str, &str)> {
    if s.split(';').next().unwrap_or("").contains('=') {
        return s.trim_matches(ws).trim_matches(';').split(';').filter_map(|kv| kv.split_once('=')).collect();
    }
    // the script's regex (\S+) "([^"]*)": a run of non-blanks, one space, a quoted value
    let (mut out, mut i) = (Vec::new(), 0);
    while i < s.len() {
        let c = s[i..].chars().next().unwrap();
        if ws(c) {
            i += c.len_utf8();
            continue;
        }
        let j = s[i..].find(ws).map_or(s.len(), |k| i + k);
        if s[j..].starts_with(" \"") {
            if let Some(k) = s[j + 2..].find('"') {
                out.push((&s[i..j], &s[j + 2..j + 2 + k]));
                i = j + 3 + k;
                continue;
            }
        }
        i = j;
    }
    out
}

fn get<'a>(a: &[(&'a str, &'a str)], k: &str) -> Option<&'a str> {
    a.iter().rev().find(|x| x.0 == k).map(|x| x.1)
}

#[derive(Clone, Debug)]
pub(crate) struct Gene {
    pub contig: String,
    pub s: i64,
    pub e: i64,
    pub strand: String,
    pub name: Option<String>,
}

/// genes: id -> record (start 0-based); exons: gene id -> [(s0, e)]. GFF3 or GTF.
pub(crate) fn read_annot(path: &str) -> Result<(IndexMap<Option<String>, Gene>, HashMap<String, Iv>)> {
    let text = std::fs::read_to_string(path).with_context(|| format!("read {path}"))?;
    fn or<'a>(a: Option<&'a str>, b: Option<&'a str>) -> Option<&'a str> {
        a.filter(|x| !x.is_empty()).or(b.filter(|x| !x.is_empty())) // Python's `or`
    }
    let (mut genes, mut tx2gene, mut exons) = (IndexMap::new(), HashMap::new(), HashMap::<String, Iv>::new());
    let mut rows = Vec::new();
    for ln in text.lines() {
        if ln.starts_with('#') {
            continue;
        }
        let c: Vec<&str> = ln.split('\t').collect();
        if c.len() < 9 {
            continue;
        }
        let a = attrs(c[8]);
        if c[2] == "gene" || c[2] == "pseudogene" {
            let gid = or(get(&a, "ID"), get(&a, "gene_id"));
            let name = or(or(or(get(&a, "gene_name"), get(&a, "Name")), get(&a, "gene")), gid);
            genes.insert(
                gid.map(str::to_string),
                Gene { contig: c[0].to_string(), s: int(c[3])? - 1, e: int(c[4])?, strand: c[6].to_string(), name: name.map(str::to_string) },
            );
        } else if c[2] == "exon" {
            rows.push((c[3], c[4], get(&a, "gene_id"), get(&a, "Parent")));
        } else if let (Some(p), Some(id)) = (get(&a, "Parent"), get(&a, "ID")) {
            tx2gene.insert(id, p); // GFF3 transcript level (mRNA, transcript, ...)
        }
    }
    for (s, e, gene_id, parent) in rows {
        let g = gene_id.unwrap_or_else(|| {
            let p = parent.unwrap_or("").split(',').next().unwrap();
            tx2gene.get(p).copied().unwrap_or(p)
        });
        if genes.contains_key(&Some(g.to_string())) {
            exons.entry(g.to_string()).or_default().push((int(s)? - 1, int(e)?));
        }
    }
    Ok((genes, exons))
}

use rustle::merge_ivs as merge;

pub(crate) fn overlap(iv: &[(i64, i64)], s: i64, e: i64) -> i64 {
    iv.iter().map(|&(a, b)| 0.max(e.min(b) - s.max(a))).sum()
}

fn span(iv: &[(i64, i64)]) -> i64 {
    iv.iter().map(|&(a, b)| b - a).sum()
}

use rustle::cigar_ops as cigar;

/// Query positions (0-based, forward strand) covered by = / X operations of an --eqx CIGAR.
fn aligned_query_bases(qs: i64, qe: i64, strand: &str, cg: &str) -> Iv {
    let plus = strand == "+";
    let (mut out, mut q) = (Vec::new(), if plus { qs } else { qe });
    for (n, op) in cigar(cg, b"=XIDMNS") {
        if b"=XM".contains(&op) {
            out.push(if plus { (q, q + n) } else { (q - n, q) });
        }
        if b"=XIMS".contains(&op) {
            q = if plus { q + n } else { q - n };
        }
    }
    merge(out)
}

#[derive(Clone, Debug, Default, PartialEq)]
struct Hit {
    q: String,
    qs: i64,
    qe: i64,
    st: String,
    t: String,
    ts: i64,
    te: i64,
    ident: f64,
    cg: String,
    qcov: Iv,
    seg: bool,
}

fn parse_paf<'a>(lines: impl Iterator<Item = &'a str>) -> Result<Vec<Hit>> {
    let mut hits = Vec::new();
    for ln in lines {
        let c: Vec<&str> = ln.split('\t').collect();
        if c.len() < 9 {
            bail!("PAF line with {} columns", c.len());
        }
        let mut cg = "";
        for t in &c[12.min(c.len())..] {
            let p: Vec<&str> = t.splitn(3, ':').collect();
            if p.len() < 3 {
                bail!("PAF tag {t:?}");
            }
            if p[0] == "cg" {
                cg = p[2];
            }
        }
        let ops = cigar(cg, b"=XID");
        let den: i64 = ops.iter().map(|x| x.0).sum();
        let eq: i64 = ops.iter().filter(|x| x.1 == b'=').map(|x| x.0).sum();
        let (qs, qe) = (int(c[2])?, int(c[3])?);
        hits.push(Hit {
            q: c[0].to_string(),
            qs,
            qe,
            st: c[4].to_string(),
            t: c[5].to_string(),
            ts: int(c[7])?,
            te: int(c[8])?,
            ident: if den != 0 { eq as f64 / den as f64 } else { 0.0 },
            cg: cg.to_string(),
            qcov: aligned_query_bases(qs, qe, c[4], cg),
            seg: false,
        });
    }
    Ok(hits)
}

/// Alignment columns of a hit: match flag, query and target base of each column (-1 where the column has none).
fn columns(h: &Hit) -> (Vec<bool>, Vec<i64>, Vec<i64>) {
    let (mut m, mut q, mut t) = (Vec::new(), Vec::new(), Vec::new());
    let (mut qo, mut to) = (0, 0);
    for (n, op) in cigar(&h.cg, b"=XID") {
        for _ in 0..n {
            m.push(op == b'=');
            if op != b'D' {
                q.push(if h.st == "+" { h.qs + qo } else { h.qe - 1 - qo });
                qo += 1;
            } else {
                q.push(-1);
            }
            if op != b'I' {
                t.push(h.ts + to);
                to += 1;
            } else {
                t.push(-1);
            }
        }
    }
    (m, q, t)
}

/// Positions -> merged [a, b) intervals.
fn runs(mut q: Vec<i64>) -> Iv {
    q.sort_unstable();
    let mut out: Iv = Vec::new();
    for x in q {
        match out.last_mut() {
            Some(l) if x == l.1 => l.1 += 1,
            _ => out.push((x, x + 1)),
        }
    }
    out
}

/// Rows 2514 / 2515: a hit under min_id split into its stretches where every SEG_W-column window reaches min_id.
fn segments(h: Hit, min_id: f64) -> Vec<Hit> {
    if h.ident >= min_id {
        return vec![h];
    }
    let (m, q, t) = columns(&h);
    let n = m.len();
    if n < SEG_W {
        return vec![];
    }
    let mut cs = vec![0i64; n + 1];
    for i in 0..n {
        cs[i + 1] = cs[i] + m[i] as i64;
    }
    let mut cov = vec![false; n];
    let mut end = 0; // columns before `end` are already decided
    for i in 0..=n - SEG_W {
        if (cs[i + SEG_W] - cs[i]) as f64 >= min_id * SEG_W as f64 {
            cov[end.max(i)..i + SEG_W].iter_mut().for_each(|x| *x = true);
            end = i + SEG_W;
        }
    }
    let (mut out, mut i) = (Vec::new(), 0);
    while i < n {
        if !cov[i] {
            i += 1;
            continue;
        }
        let j = (i..n).find(|&k| !cov[k]).unwrap_or(n);
        let sum = cs[j] - cs[i];
        let al: Vec<usize> = (i..j).filter(|&k| q[k] >= 0 && t[k] >= 0).collect();
        if !((sum as f64) < min_id * (j - i) as f64 || al.is_empty()) {
            out.push(Hit {
                q: h.q.clone(),
                st: h.st.clone(),
                t: h.t.clone(),
                ts: al.iter().map(|&k| t[k]).min().unwrap(),
                te: al.iter().map(|&k| t[k]).max().unwrap() + 1,
                ident: sum as f64 / (j - i) as f64,
                qcov: runs(al.iter().map(|&k| q[k]).collect()),
                seg: true,
                ..Default::default()
            });
        }
        i = j;
    }
    out
}

/// a copy; `seg` = one of its hits is a segment (the script's c['hs'])
#[derive(Clone, Debug, Default)]
struct GCopy {
    t: String,
    st: String,
    ts: i64,
    te: i64,
    qcov: Iv,
    ident: f64,
    n: i64,
    seg: bool,
}

/// Kept hits of one query merged into copies (same contig + strand, gap <= GAP, no repeat of the same part).
fn copies_of(hits: Vec<Hit>, glen: i64, min_id: f64) -> Vec<GCopy> {
    let floor = MIN_LEN.max(MIN_FRAC * glen as f64);
    let mut keep: Vec<Hit> = hits.into_iter().filter(|h| h.ident >= min_id && span(&h.qcov) as f64 >= floor).collect();
    keep.sort_by(|a, b| (&a.t, &a.st, a.ts).cmp(&(&b.t, &b.st, b.ts)));
    let mut copies: Vec<GCopy> = Vec::new();
    for h in keep {
        let hl = span(&h.qcov);
        match copies.last_mut() {
            Some(c)
                if c.t == h.t
                    && c.st == h.st
                    && h.ts - c.te <= GAP
                    && (h.qcov.iter().map(|&(a, b)| overlap(&c.qcov, a, b)).sum::<i64>() as f64) < QOV * hl.min(span(&c.qcov)) as f64 =>
            {
                c.te = c.te.max(h.te);
                c.qcov = merge([&c.qcov[..], &h.qcov[..]].concat());
                c.ident = c.ident.min(h.ident);
                c.n += 1;
                c.seg |= h.seg;
            }
            _ => copies.push(GCopy { t: h.t, st: h.st, ts: h.ts, te: h.te, qcov: h.qcov, ident: h.ident, n: 1, seg: h.seg }),
        }
    }
    copies
}

/// exons_q: the gene's exons in query coordinates, numbered 1.. in transcript order. -> class, cover, exons present
fn classify(copy: &GCopy, gene: &Gene, exons_q: &[(i64, i64)], glen: i64) -> (&'static str, f64, Vec<usize>) {
    let present: Vec<usize> =
        (1..=exons_q.len()).filter(|&i| overlap(&copy.qcov, exons_q[i - 1].0, exons_q[i - 1].1) as f64 >= EXON_ON * (exons_q[i - 1].1 - exons_q[i - 1].0) as f64).collect();
    let cover = span(&copy.qcov) as f64 / glen as f64;
    let k = if copy.t == gene.contig && copy.ts < gene.e && copy.te > gene.s {
        "self"
    } else {
        class(cover, &present)
    };
    (k, cover, present)
}

fn class(cover: f64, present: &[usize]) -> &'static str {
    if present.is_empty() {
        "no_exon"
    } else if cover >= FULL {
        "full"
    } else {
        "partial"
    }
}

/// classified copy: copy, class, cover, exons present, units
type Cl = (GCopy, &'static str, f64, Vec<usize>, usize);

/// Row 2512: >= min_units copies of one query in tandem (same contig, each next copy starts within max(GAP, previous
/// copy length) of the previous end) become ONE array entry with a unit count; no_exon copies stay and join no array.
fn collapse_arrays(cl: Vec<Cl>, min_units: usize) -> Vec<Cl> {
    fn flush(run: &mut Vec<Cl>, out: &mut Vec<Cl>, min_units: usize) {
        if run.len() >= min_units {
            let c = GCopy {
                t: run[0].0.t.clone(),
                st: run[0].0.st.clone(),
                ts: run.iter().map(|x| x.0.ts).min().unwrap(),
                te: run.iter().map(|x| x.0.te).max().unwrap(),
                ident: run.iter().map(|x| x.0.ident).fold(f64::INFINITY, f64::min),
                n: run.iter().map(|x| x.0.n).sum(),
                ..Default::default()
            };
            let k = if run.iter().any(|x| x.1 == "self") { "self" } else { "array" };
            let present: BTreeSet<usize> = run.iter().flat_map(|x| x.3.iter().copied()).collect();
            out.push((c, k, run.iter().map(|x| x.2).fold(f64::NEG_INFINITY, f64::max), present.into_iter().collect(), run.len()));
            run.clear();
        } else {
            out.append(run);
        }
    }
    let (mut ex, no): (Vec<Cl>, Vec<Cl>) = cl.into_iter().partition(|x| x.1 != "no_exon");
    ex.sort_by(|a, b| (&a.0.t, a.0.ts).cmp(&(&b.0.t, b.0.ts)));
    let (mut out, mut run): (Vec<Cl>, Vec<Cl>) = (Vec::new(), Vec::new());
    for x in ex {
        let joins = run.last().is_some_and(|p| p.0.t == x.0.t && x.0.ts - p.0.te <= GAP.max(p.0.te - p.0.ts));
        if !joins {
            flush(&mut run, &mut out, min_units);
        }
        run.push(x);
    }
    flush(&mut run, &mut out, min_units);
    out.extend(no);
    out
}

fn ranges(nums: &[usize]) -> String {
    let (mut out, mut i) = (Vec::new(), 0);
    while i < nums.len() {
        let mut j = i;
        while j + 1 < nums.len() && nums[j + 1] == nums[j] + 1 {
            j += 1;
        }
        out.push(if i == j { nums[i].to_string() } else { format!("{}-{}", nums[i], nums[j]) });
        i = j + 1;
    }
    if out.is_empty() { "-".to_string() } else { out.join(",") }
}

fn capture(cmd: &mut Command) -> Result<Vec<u8>> {
    let o = cmd.output().with_context(|| format!("run {cmd:?}"))?; // stderr kept back as the script does, shown on failure
    if !o.status.success() {
        bail!("{cmd:?} failed ({}): {}", o.status, String::from_utf8_lossy(&o.stderr));
    }
    Ok(o.stdout)
}

/// the query FASTA (samtools faidx per gene, minus strand reverse-complemented) aligned to the genome; the PAF
fn align(a: &Args, q: &IndexMap<String, (Gene, Iv)>, tmp: &Path) -> Result<Vec<u8>> {
    let fa = tmp.join("q.fa");
    let mut f = std::io::BufWriter::new(std::fs::File::create(&fa)?);
    for (qid, (g, _)) in q {
        let mut cmd = Command::new("samtools");
        cmd.args(["faidx", a.ref_fasta.as_ref().unwrap_or(&a.fasta), &format!("{}:{}-{}", g.contig, g.s + 1, g.e)]);
        if g.strand == "-" {
            cmd.arg("-i");
        }
        let seq = String::from_utf8(capture(&mut cmd)?)?;
        writeln!(f, ">{qid}\n{}", seq.split('\n').skip(1).map(|l| l.trim_end_matches('\r')).collect::<String>())?;
    }
    f.flush()?;
    capture(Command::new("minimap2").args(MM2).args(["-p", &a.secondary_ratio, "-t", &a.threads, &a.fasta]).arg(&fa))
}

pub fn run(a: Args) -> Result<()> {
    for f in [Some(&a.fasta), a.ref_fasta.as_ref()].into_iter().flatten() {
        if !Path::new(&format!("{f}.fai")).exists() {
            bail!("[expansions] {f}.fai missing: run samtools faidx {f}");
        }
    }
    let own = a.ref_fasta.as_ref().is_none_or(|r| *r == a.fasta); // names and places of the annotation hold in --fasta
    let (genes, exons) = read_annot(&a.annot)?;
    let mut q: IndexMap<String, (Gene, Iv)> = IndexMap::new(); // query id -> (gene record, exons in query coordinates)
    for name in a.genes.split(',').map(|g| g.trim_matches(ws)).filter(|g| !g.is_empty()) {
        let mut found = false;
        for (gid, g) in genes.iter().filter(|x| x.1.name.as_deref() == Some(name)) {
            found = true;
            let own = gid.as_ref().and_then(|x| exons.get(x)).cloned().unwrap_or_default();
            let mut ex: Iv = merge(own).into_iter().map(|(s, e)| if g.strand != "-" { (s - g.s, e - g.s) } else { (g.e - e, g.e - s) }).collect();
            ex.sort();
            q.insert(format!("{name}|{}:{}-{}", g.contig, g.s + 1, g.e), (g.clone(), ex));
        }
        if !found {
            eprintln!("[expansions] WARNING: no gene named {name} in {}", a.annot);
        }
    }
    if q.is_empty() {
        bail!("[expansions] none of the genes is in the annotation");
    }
    let dir = Path::new(&a.out).parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(Path::new("."));
    let tmp = dir.join(format!("tmp_expansions_{}", std::process::id()));
    std::fs::create_dir(&tmp).with_context(|| format!("create {}", tmp.display()))?;
    let paf = align(&a, &q, &tmp);
    let _ = std::fs::remove_dir_all(&tmp);
    let paf = String::from_utf8(paf?)?;
    std::fs::write(format!("{}.expansions.paf", a.out), &paf)?; // kept: the decision step can be rerun without minimap2
    let mut by_q: HashMap<String, Vec<Hit>> = HashMap::new();
    for h in parse_paf(paf.lines())? {
        // rows 2514 / 2515: sub-floor records contribute their >= floor stretches
        let hs = if a.no_segments { vec![h] } else { segments(h, a.min_identity) };
        for x in hs {
            by_q.entry(x.q.clone()).or_default().push(x);
        }
    }
    let mut gl: HashMap<&str, Vec<&Gene>> = HashMap::new();
    for g in genes.values().filter(|_| own) {
        gl.entry(&g.contig).or_default().push(g);
    }
    let (mut rows, mut summ) = (Vec::new(), Vec::new());
    for (qid, (g, ex)) in &q {
        let glen = g.e - g.s;
        let name = g.name.as_deref().unwrap();
        let exon_bp = |pres: &[usize]| pres.iter().map(|&i| ex[i - 1].1 - ex[i - 1].0).sum::<i64>() as f64;
        let mut cl: Vec<Cl> = Vec::new();
        for c in copies_of(by_q.remove(qid).unwrap_or_default(), glen, a.min_identity) {
            let (mut k, cover, present) = classify(&c, g, ex, glen);
            if k == "self" && !own {
                k = class(cover, &present);
            }
            // row 2515: Ren 2026's one third
            if !((k == "full" || k == "partial") && c.seg && exon_bp(&present) / (span(ex) as f64) < GUARD) {
                cl.push((c, k, cover, present, 1));
            }
        }
        if a.arrays {
            cl = collapse_arrays(cl, ARRAY_UNITS);
        }
        let mut n: HashMap<&str, usize> = HashMap::new();
        for (c, k, cover, present, units) in cl {
            let mut over = BTreeSet::new();
            for o in gl.get(c.t.as_str()).into_iter().flatten().filter(|o| o.s < c.te && o.e > c.ts) {
                over.insert(o.name.as_deref().context("a gene record without ID, gene_id and name overlaps a copy (the script fails here too)")?);
            }
            *n.entry(k).or_default() += 1;
            if matches!(k, "full" | "partial" | "array") && over.is_empty() {
                *n.entry("unannotated").or_default() += 1;
            }
            let over = if over.is_empty() { "unannotated".to_string() } else { over.into_iter().collect::<Vec<_>>().join(",") };
            let line = format!(
                "{name}\t{qid}\t{}\t{}\t{}\t{}\t{k}\t{cover:.3}\t{:.4}\t{}/{}\t{}\t{}\t{over}\t{units}\n",
                c.t, c.ts, c.te, c.st, c.ident, present.len(), ex.len(), ranges(&present), c.n
            );
            rows.push((name.to_string(), qid.clone(), c.t, c.ts, line));
        }
        let n = |k: &str| n.get(k).copied().unwrap_or(0);
        summ.push(format!("{name}\t{qid}\t{glen}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n", ex.len(), n("self"), n("full"), n("partial"), n("unannotated"), n("no_exon"), n("array")));
    }
    rows.sort_by(|x, y| (&x.0, &x.1, &x.2, x.3).cmp(&(&y.0, &y.1, &y.2, y.3))); // (gene, query, contig, start), stable
    let mut f = std::io::BufWriter::new(std::fs::File::create(format!("{}.expansions.tsv", a.out))?);
    f.write_all(b"gene\tquery\tcontig\tstart\tend\tstrand\tclass\tquery_cover\tmin_identity\texons_present\texons\thits\tannotated_genes\tunits\n")?;
    for r in &rows {
        f.write_all(r.4.as_bytes())?;
    }
    f.flush()?;
    let mut f = std::fs::File::create(format!("{}.expansions.summary.tsv", a.out))?;
    f.write_all(b"gene\tquery\tgene_bp\texons\tself\tfull_copies\tpartial_copies\tunannotated_copies\tno_exon_fragments\tarrays\n")?;
    f.write_all(summ.concat().as_bytes())?;
    eprintln!("[expansions] {} queries, {} copies -> {}.expansions.tsv", q.len(), rows.len(), a.out);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// the script's selftest(), line by line
    #[test]
    fn selftest() {
        assert_eq!(merge(vec![(5, 9), (1, 3), (2, 6)]), [(1, 9)]);
        assert_eq!(aligned_query_bases(10, 30, "+", "5=1X2I3D12="), [(10, 16), (18, 30)]);
        assert_eq!(aligned_query_bases(10, 30, "-", "5=2I13="), [(10, 23), (25, 30)]);
        let h = &parse_paf(["q\t100\t0\t50\t+\tt\t1000\t10\t60\t48\t50\t0\tcg:Z:48=2X"].into_iter()).unwrap()[0];
        assert!((h.ident - 0.96).abs() < 1e-9 && h.qcov == [(0, 50)]);
        let mk = |ts: i64, qs: i64, qe: i64| Hit { t: "c".into(), st: "+".into(), ts, te: ts + qe - qs, qcov: vec![(qs, qe)], ident: 0.95, ..Default::default() };
        // two pieces of one copy (gap 2 kb, different parts) merge; a repeat of the same part 3 kb on is a new copy
        let cs = copies_of(vec![mk(0, 0, 4000), mk(6000, 4000, 9000), mk(12000, 0, 4000)], 10000, MIN_ID);
        assert!(cs.len() == 2 && cs[0].qcov == [(0, 9000)], "{cs:?}");
        let gene = Gene { contig: "g".into(), s: 50000, e: 60000, strand: "+".into(), name: Some("G".into()) };
        let ex = [(0, 500), (5000, 5500), (9500, 10000)];
        assert!(classify(&cs[0], &gene, &ex, 10000).0 == "full" && classify(&cs[1], &gene, &ex, 10000).2 == [1]);
        let c = |t: &str, ts, te, qcov| GCopy { t: t.into(), ts, te, qcov, ..Default::default() };
        assert_eq!(classify(&c("g", 49000, 61000, vec![(0, 10000)]), &gene, &ex, 10000).0, "self");
        assert_eq!(classify(&c("c", 0, 900, vec![(1000, 4000)]), &gene, &ex, 10000).0, "no_exon");
        assert_eq!(ranges(&[1, 2, 3, 5, 7, 8]), "1-3,5,7-8");
        assert_eq!(ranges(&[]), "-");
        // rows 2514 / 2515: a 0.80 hit = two 0.92 stretches around a diverged middle; a hit above the floor is kept whole
        let hit = |st: &str, qe: i64, ident: f64, cg: &str| Hit { q: "q".into(), st: st.into(), qe, t: "c".into(), te: qe, ident, cg: cg.into(), ..Default::default() };
        let h = Hit { ts: 100, te: 3100, ..hit("+", 3000, 0.8, "1200=600X1200=") };
        let sg: Vec<_> = segments(h, 0.90).into_iter().map(|x| (x.ts, x.te, x.qcov, x.seg)).collect();
        assert_eq!(sg, [(100, 1400, vec![(0, 1300)], true), (1800, 3100, vec![(1700, 3000)], true)]);
        let hr = hit("-", 1000, 1.0, "1000=");
        assert!(segments(hr.clone(), 0.9) == [hr.clone()] && segments(hit("+", 500, 0.5, "250=250X"), 0.9).is_empty());
        let (_, qq, tt) = columns(&hr);
        assert!(qq[0] == 999 && tt[0] == 0);
        let two = vec![
            Hit { q: "q".into(), st: "+".into(), t: "c".into(), ts: 0, te: 2000, ident: 0.95, qcov: vec![(0, 2000)], ..Default::default() },
            Hit { q: "q".into(), st: "+".into(), t: "c".into(), ts: 2500, te: 4500, ident: 0.92, qcov: vec![(2500, 4500)], seg: true, ..Default::default() },
        ];
        let cs = copies_of(two, 10000, 0.9); // the guard must see a segment merged in second
        assert!(cs.len() == 1 && cs[0].n == 2 && cs[0].seg);
        let u = |ts: i64| -> Cl { (GCopy { t: "c".into(), st: "+".into(), ts, te: ts + 3000, ident: 0.95, n: 1, ..Default::default() }, "full", 1.0, vec![1], 1) };
        let ar: Vec<_> = collapse_arrays(vec![u(0), u(4000), u(8000), u(30000), u(100000), u(103500)], ARRAY_UNITS).into_iter().map(|x| (x.1, x.4, x.0.ts, x.0.te)).collect();
        assert_eq!(ar, [("array", 3, 0, 11000), ("full", 1, 30000, 33000), ("full", 1, 100000, 103000), ("full", 1, 103500, 106500)]);
    }

    /// the script's attrs(): GFF3 pairs, GTF by its regex, the last value of a repeated key
    #[test]
    fn attrs_forms() {
        let a = attrs("ID=gene-A;Name=A;Dbxref=GeneID:1,HGNC:HGNC:5;");
        assert_eq!((get(&a, "ID"), get(&a, "Name"), get(&a, "Dbxref"), get(&a, "x")), (Some("gene-A"), Some("A"), Some("GeneID:1,HGNC:HGNC:5"), None));
        let a = attrs("gene_id \"g1\"; gene_name \"A B\"; level 2; tag \"x\"; tag \"y\";");
        assert_eq!((get(&a, "gene_id"), get(&a, "gene_name"), get(&a, "tag"), get(&a, "level")), (Some("g1"), Some("A B"), Some("y"), None));
    }
}
