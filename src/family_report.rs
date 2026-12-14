//! `annot_utils family-report GTF FAM.copies.tsv OUT_PREFIX [--eq T] [--sequences T] [--psv T] [--read-class T] [--copy-label T]`
//! = tools/copies_family_report.py (register 1903; the script went 2026-12-14), the family report at the end of stage `copies`.
//! What the assembly reports for each gene family of `families`: its copies (loci), the copies with a spliced transcript,
//! transcripts, distinct intron chains (isoforms) and reads -> OUT_PREFIX.families.tsv (one row per family) and
//! OUT_PREFIX.copies.tsv (one row per copy). No read is assigned to a copy.
//!   --eq          PREFIX.eq.loci.tsv / PREFIX.multicopy.eq.loci.tsv: reads placed on one copy alone, tie groups, and the range of
//!                 copies the reads can show expressed (copies with >= 2 placed reads .. copies with any read)
//!   --sequences   PREFIX.copies.sequences.tsv (register 1926): tied_sequences = the distinct sequences the reads show among
//!                 copies they are exactly tied between, counted at the copy they were read at. Sequences, not copies.
//!   --psv         PREFIX.copies.psv.tsv (row 2206): psv_label per copy, psv_supported per family
//!   --read-class  PREFIX.copies.read_class.loci.tsv (rows 2090 / 2091): reads_shared, reads_contested, in_array (another copy
//!                 of the family within 2 Mb on the contig), reads_on_placed when the table has it (register 2154)
//!   --copy-label  PREFIX.fam.copy_label.tsv (user 2026-12-06): copy_label per copy, copies_alike per family
//! A copy named GENE.pK (an extra representative of a locus, stage families' `famreps`) is a group of the transcripts of
//! GENE: each transcript is counted at the piece whose representative exons it shares the most bases with. Per-locus
//! tables (tie groups, sequences, labels) are reported at the first piece (.p1) only.
//! The tables are read as Python's csv module reads them and numbers are written as Python's `:g` writes them.
use super::piece_parent;
use anyhow::{anyhow, bail, Context, Result};
use indexmap::IndexMap;
use rustle::{int, quoted};
use std::collections::{BTreeSet, HashMap, HashSet};

type Iv = (i64, i64);
type Tx = (Vec<Iv>, f64, Option<String>); // sorted exons (1-based, closed), reads, reference gene name
const ARRAY: i64 = 2_000_000; // copies of a family on one contig within this distance = a tandem array (register 2066)

/// A text file with Python's line ends (text mode turns `\r\n` and a lone `\r` into `\n`).
fn read(path: &str) -> Result<String> {
    let t = std::fs::read_to_string(path).with_context(|| format!("read {path}"))?;
    Ok(if t.contains('\r') { t.replace("\r\n", "\n").replace('\r', "\n") } else { t })
}

fn put(path: &str, text: &str) -> Result<()> {
    let tmp = format!("{path}.tmp");
    std::fs::write(&tmp, text).with_context(|| format!("write {tmp}"))?;
    std::fs::rename(&tmp, path).with_context(|| format!("rename {tmp} to {path}"))
}

/// Python's `{:g}`: six significant digits, trailing zeros dropped, exponent form outside 1e-4 .. 1e6.
pub fn g(x: f64) -> String {
    if x.is_nan() || x.is_infinite() {
        return if x.is_nan() { "nan" } else if x > 0.0 { "inf" } else { "-inf" }.to_string();
    }
    if x == 0.0 {
        return if x.is_sign_negative() { "-0" } else { "0" }.to_string();
    }
    let e = format!("{x:.5e}");
    let (m, exp) = e.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let strip = |s: &str| if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').to_string() } else { s.to_string() };
    if (-4..6).contains(&exp) {
        strip(&format!("{x:.*}", (5 - exp) as usize))
    } else {
        format!("{}e{}{:02}", strip(m), if exp < 0 { '-' } else { '+' }, exp.abs())
    }
}

/// csv.reader(delimiter='\t') in its default dialect: a field that STARTS with `"` runs to the closing quote (`""` is one
/// quote; tabs and line ends inside it are text), any other `"` is text; a line without a field gives no row.
pub fn csv_rows(text: &str) -> Vec<Vec<String>> {
    #[derive(PartialEq)]
    enum S {
        Start,
        Plain,
        Quoted,
        QuoteInQuoted,
    }
    let (mut rows, mut row, mut f, mut s) = (Vec::new(), Vec::new(), String::new(), S::Start);
    for c in text.chars().chain(std::iter::once('\n')) {
        match (&s, c) {
            (S::Quoted, '"') => s = S::QuoteInQuoted,
            (S::Quoted, _) => f.push(c),
            (S::Start, '"') => s = S::Quoted,
            (S::QuoteInQuoted, '"') => {
                f.push('"');
                s = S::Quoted;
            }
            (_, '\t') => {
                row.push(std::mem::take(&mut f));
                s = S::Start;
            }
            (_, '\n') => {
                if s != S::Start || !row.is_empty() {
                    row.push(std::mem::take(&mut f));
                    rows.push(std::mem::take(&mut row));
                }
                s = S::Start;
            }
            _ => {
                f.push(c);
                s = S::Plain;
            }
        }
    }
    if s == S::Quoted {
        f.pop(); // a quote left open at the end of the file: the field is what was read, without the line end added above
        row.push(f);
        rows.push(row);
    }
    rows
}

/// csv.DictReader: the first row names the columns (of two alike the later one), a short row lacks the last ones.
pub struct Table {
    path: String,
    h: HashMap<String, usize>,
    pub rows: Vec<Vec<String>>,
}
impl Table {
    pub fn parse(text: &str, path: &str) -> Table {
        let mut rows = csv_rows(text);
        let h = if rows.is_empty() { Vec::new() } else { rows.remove(0) };
        Table { path: path.to_string(), h: h.into_iter().enumerate().map(|(i, c)| (c, i)).collect(), rows }
    }
    fn read(path: &str) -> Result<Table> {
        Ok(Table::parse(&read(path)?, path))
    }
    fn has(&self, c: &str) -> bool {
        self.h.contains_key(c)
    }
    fn opt<'a>(&self, r: &'a [String], c: &str) -> Option<&'a str> {
        r.get(*self.h.get(c)?).map(String::as_str)
    }
    fn get<'a>(&self, r: &'a [String], c: &str) -> Result<&'a str> {
        self.opt(r, c).ok_or_else(|| anyhow!("{}: no column {c}, or a row is too short to have it", self.path))
    }
    /// {key column: value column}, the last row of a key
    fn map(&self, k: &str, v: &str) -> Result<HashMap<String, String>> {
        self.rows.iter().map(|r| Ok((self.get(r, k)?.to_string(), self.get(r, v)?.to_string()))).collect()
    }
}

#[derive(Default)]
pub struct Gene {
    tx: usize,
    spliced: usize,
    chains: HashSet<Vec<Iv>>,
    reads: f64,
    name: Option<String>,
}

fn add_tx(d: &mut Gene, (e, r, n): &Tx) {
    d.tx += 1;
    d.reads += r;
    if n.is_some() {
        d.name.clone_from(n);
    }
    if e.len() > 1 {
        d.spliced += 1;
        d.chains.insert(e.windows(2).map(|w| (w[0].1, w[1].0)).collect());
    }
}

/// The genes of a GTF and, per gene, its transcripts in file order (for the pieces of a locus). A transcript counts when
/// it has an exon line; reads and ref_gene_name come from its transcript line.
pub fn load_gtf(text: &str) -> Result<(HashMap<String, Gene>, HashMap<String, Vec<Tx>>)> {
    let mut ex: IndexMap<&str, Vec<Iv>> = IndexMap::new();
    let mut meta: HashMap<&str, (&str, f64, Option<&str>)> = HashMap::new();
    for l in text.split('\n') {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || !matches!(f[2], "exon" | "transcript") {
            continue;
        }
        let (Some(t), Some(gene)) = (quoted(f[8], "transcript_id \""), quoted(f[8], "gene_id \"")) else { continue };
        let m = meta.entry(t).or_insert((gene, 0.0, None));
        if f[2] == "exon" {
            ex.entry(t).or_default().push((int(f[3])?, int(f[4])?));
        } else {
            if let Some(r) = quoted(&format!(" {}", f[8]), " reads \"") {
                m.1 = r.trim().parse().with_context(|| format!("reads {r:?} of {t} is no number"))?;
            }
            if let Some(n) = quoted(f[8], "ref_gene_name \"") {
                m.2 = Some(n);
            }
        }
    }
    let (mut genes, mut txs): (HashMap<String, Gene>, HashMap<String, Vec<Tx>>) = Default::default();
    for (t, mut e) in ex {
        let (gene, r, n) = meta[t];
        e.sort_unstable();
        let tx = (e, r, n.filter(|n| *n != ".").map(String::from));
        add_tx(genes.entry(gene.to_string()).or_default(), &tx);
        txs.entry(gene.to_string()).or_default().push(tx);
    }
    Ok((genes, txs))
}

/// `genes` gets an entry for every copy GENE.pK: the transcripts of GENE that share the most exon bases with that piece
/// (on a tie the piece first by name).
pub fn pieces(genes: &mut HashMap<String, Gene>, txs: &HashMap<String, Vec<Tx>>, copies: &Table) -> Result<()> {
    let mut by: IndexMap<&str, IndexMap<&str, Vec<Iv>>> = IndexMap::new();
    for r in &copies.rows {
        let id = copies.get(r, "gene_id")?;
        let ((parent, true), Some(x)) = (piece_parent(id), copies.opt(r, "exons").filter(|x| !x.is_empty())) else { continue };
        if genes.contains_key(id) {
            continue;
        }
        let mut ex = Vec::new();
        for p in x.split(',') {
            let Some((a, b)) = p.split_once('-').filter(|(_, b)| !b.contains('-')) else { bail!("{}: exons {x:?} of {id} are not START-END,...", copies.path) };
            ex.push((int(a)? + 1, int(b)?)); // the table is 0-based half-open
        }
        by.entry(parent).or_default().insert(id, ex);
    }
    let shared = |a: &[Iv], b: &[Iv]| a.iter().map(|&(s, e)| b.iter().map(|&(s2, e2)| (e.min(e2) - s.max(s2) + 1).max(0)).sum::<i64>()).sum::<i64>();
    for (parent, ps) in &by {
        let mut names: Vec<&str> = ps.keys().copied().collect();
        names.sort_unstable();
        for tx in txs.get(*parent).into_iter().flatten() {
            let mut best = ("", 0);
            for k in &names {
                let s = shared(&tx.0, &ps[k]);
                if s > best.1 {
                    best = (*k, s);
                }
            }
            if best.1 > 0 {
                add_tx(genes.entry(best.0.to_string()).or_default(), tx);
            }
        }
    }
    Ok(())
}

/// The optional tables. `eq`: the table and the row of each locus; `rc`: per locus (reads_shared, reads_contested[,
/// reads_on_placed]) and whether the third is there.
#[derive(Default)]
pub struct Extra {
    eq: Option<(Table, HashMap<String, usize>)>,
    sq: Option<HashMap<String, i64>>,
    psv: Option<HashMap<String, String>>,
    rc: Option<(HashMap<String, Vec<i64>>, bool)>,
}

/// A per-locus table's entry of a copy: its own, or (for a first piece GENE.p1) the locus's.
fn at<'a, V>(m: &'a HashMap<String, V>, id: &str, first: Option<&str>) -> Option<&'a V> {
    m.get(id).or_else(|| m.get(first?))
}

/// -> family rows, copy rows (families by size, then id; copies in table order, a (family, gene) pair once)
pub fn report(genes: &HashMap<String, Gene>, copies: &Table, x: &Extra) -> Result<(Vec<Vec<String>>, Vec<Vec<String>>)> {
    let mut fam: IndexMap<&str, Vec<&Vec<String>>> = IndexMap::new();
    let mut seen = HashSet::new();
    for r in &copies.rows {
        let k = (copies.get(r, "family_id")?, copies.get(r, "gene_id")?);
        if seen.insert(k) {
            fam.entry(k.0).or_default().push(r);
        }
    }
    let mut order: Vec<&str> = fam.keys().copied().collect();
    order.sort_by(|a, b| fam[b].len().cmp(&fam[a].len()).then(a.cmp(b)));
    // the locus span where the table has it; the plain column must be there either way (as the script asks for it)
    let pos = |r: &'_ [String], locus: &str, plain: &str| -> Result<String> {
        let p = copies.get(r, plain)?;
        Ok(if copies.has(locus) { copies.get(r, locus)? } else { p }.to_string())
    };
    let (none, pl) = (Gene::default(), x.rc.as_ref().is_some_and(|rc| rc.1) as usize);
    let (mut fams, mut cops) = (Vec::new(), Vec::new());
    for f in order {
        let rows = &fam[f];
        let mut inarr: HashSet<&str> = HashSet::new();
        if x.rc.is_some() {
            let sp = rows.iter().map(|r| Ok((copies.get(r, "chrom")?, int(&pos(r, "locus_start", "start")?)?, int(&pos(r, "locus_end", "end")?)?))).collect::<Result<Vec<_>>>()?;
            for (i, a) in sp.iter().enumerate() {
                if sp.iter().enumerate().any(|(j, o)| j != i && o.0 == a.0 && o.1 - a.2 <= ARRAY && a.1 - o.2 <= ARRAY) {
                    inarr.insert(copies.get(rows[i], "gene_id")?);
                }
            }
        }
        let (mut tx, mut sp, mut iso, mut reads, mut placed, mut lo, mut hi) = (0, 0, 0, 0.0, 0, 0, 0);
        let (mut nsq, mut npsv, mut nrc) = (0, 0, vec![0i64; 2 + pl]);
        let (mut chroms, mut names, mut groups) = (HashSet::new(), BTreeSet::new(), HashSet::new());
        for r in rows {
            let id = copies.get(r, "gene_id")?;
            let (gene, first) = (genes.get(id).unwrap_or(&none), id.strip_suffix(".p1"));
            let name = gene.name.as_deref().unwrap_or(".");
            tx += gene.tx;
            sp += (gene.spliced > 0) as usize;
            iso += gene.chains.len();
            reads += gene.reads;
            chroms.insert(copies.get(r, "chrom")?);
            if name != "." {
                names.insert(name);
            }
            let mut row = vec![f.to_string(), id.to_string(), copies.get(r, "chrom")?.to_string(), pos(r, "locus_start", "start")?, pos(r, "locus_end", "end")?];
            row.extend([copies.get(r, "strand")?.to_string(), name.to_string(), gene.tx.to_string(), gene.chains.len().to_string(), g(gene.reads)]);
            if let Some((t, m)) = &x.eq {
                let e = at(m, id, first).map(|&i| &t.rows[i]);
                let (p, mx) = match e {
                    Some(e) => (int(t.get(e, "placed")?)?, int(t.get(e, "max")?)?),
                    None => (0, 0),
                };
                placed += p;
                lo += (p >= 2) as usize;
                hi += (mx > 0) as usize;
                let (em, group) = match e {
                    Some(e) => (t.get(e, "em")?, t.get(e, "group")?),
                    None => ("0.0", "."),
                };
                if group != "." {
                    groups.insert(group);
                }
                row.extend([p.to_string(), mx.to_string(), em.to_string(), group.to_string()]);
            }
            if let Some(sq) = &x.sq {
                let k = at(sq, id, first).copied().unwrap_or(0);
                row.push(k.to_string());
                nsq += k;
            }
            if let Some(psv) = &x.psv {
                let label = |k: &str| psv.get(k).filter(|v| !v.is_empty());
                let k = label(id).or_else(|| label(first?)).map_or(".", String::as_str);
                row.push(k.to_string());
                npsv += (k == "supported") as usize;
            }
            if let Some((rc, _)) = &x.rc {
                let zero = vec![0; 2 + pl];
                let v = at(rc, id, first).unwrap_or(&zero);
                let mut cells = vec![v[0], v[1], inarr.contains(id) as i64];
                cells.extend(&v[2..]);
                row.extend(cells.iter().map(i64::to_string));
                nrc.iter_mut().zip(v).for_each(|(a, b)| *a += b);
            }
            cops.push(row);
        }
        let names = names.into_iter().collect::<Vec<_>>().join(",");
        let mut row = vec![f.to_string(), rows.len().to_string(), sp.to_string(), tx.to_string(), iso.to_string(), g(reads), chroms.len().to_string(), if names.is_empty() { ".".to_string() } else { names }];
        if x.eq.is_some() {
            row.extend([placed.to_string(), groups.len().to_string(), if hi > 0 { lo.max(1) } else { 0 }.to_string(), hi.to_string()]);
        }
        if x.sq.is_some() {
            row.push(nsq.to_string());
        }
        if x.psv.is_some() {
            row.push(npsv.to_string());
        }
        if x.rc.is_some() {
            row.extend([nrc[0].to_string(), nrc[1].to_string(), inarr.len().to_string()]);
            row.extend(nrc[2..].iter().map(i64::to_string));
        }
        fams.push(row);
    }
    Ok((fams, cops))
}

/// Sequences per locus they were read at (column read_at), one line each.
pub fn read_sequences(text: &str) -> Result<HashMap<String, i64>> {
    let mut lines = text.split_inclusive('\n');
    let i = lines.next().unwrap_or("").trim_end_matches('\n').split('\t').position(|c| c == "read_at").context("the sequences table has no column read_at")?;
    let mut sq = HashMap::new();
    for l in lines {
        *sq.entry(l.splitn(i + 2, '\t').nth(i).context("the sequences table has a line without read_at")?.to_string()).or_insert(0) += 1;
    }
    Ok(sq)
}

#[derive(clap::Args)]
pub struct Tables {
    /// PREFIX.eq.loci.tsv or PREFIX.multicopy.eq.loci.tsv
    #[arg(long)]
    eq: Option<String>,
    /// PREFIX.copies.sequences.tsv
    #[arg(long)]
    sequences: Option<String>,
    /// PREFIX.copies.psv.tsv
    #[arg(long)]
    psv: Option<String>,
    /// PREFIX.copies.read_class.loci.tsv
    #[arg(long)]
    read_class: Option<String>,
    /// PREFIX.fam.copy_label.tsv
    #[arg(long)]
    copy_label: Option<String>,
}

pub fn run(gtf: &str, cop: &str, out: &str, o: &Tables) -> Result<()> {
    let mut x = Extra::default();
    if let Some(p) = &o.sequences {
        x.sq = Some(read_sequences(&read(p)?).with_context(|| p.clone())?);
    }
    if let Some(p) = &o.eq {
        let t = Table::read(p)?;
        let m = t.rows.iter().enumerate().map(|(i, r)| Ok((t.get(r, "locus")?.to_string(), i))).collect::<Result<_>>()?;
        x.eq = Some((t, m));
    }
    let (mut genes, txs) = load_gtf(&read(gtf)?)?;
    let copies = Table::read(cop)?;
    pieces(&mut genes, &txs, &copies)?;
    if let Some(p) = &o.psv {
        x.psv = Some(Table::read(p)?.map("locus", "psv_label")?);
    }
    if let Some(p) = &o.read_class {
        let t = Table::read(p)?;
        let cols: &[&str] = if t.has("reads_on_placed") { &["reads_shared", "reads_contested", "reads_on_placed"] } else { &["reads_shared", "reads_contested"] };
        let m: HashMap<String, Vec<i64>> = t.rows.iter().map(|r| Ok((t.get(r, "locus")?.to_string(), cols.iter().map(|c| int(t.get(r, c)?)).collect::<Result<_>>()?))).collect::<Result<_>>()?;
        x.rc = Some((m, cols.len() == 3 && !t.rows.is_empty()));
    }
    let (mut fams, mut cops) = report(&genes, &copies, &x)?;
    let mut fh = "family_id\tcopies\tcopies_spliced\ttranscripts\tisoforms\treads\tchroms\tnames".to_string();
    let mut ch = "family_id\tgene_id\tchrom\tstart\tend\tstrand\tname\ttranscripts\tisoforms\treads".to_string();
    let placed = if x.rc.as_ref().is_some_and(|rc| rc.1) { "\treads_on_placed" } else { "" };
    for (on, f, c) in [
        (x.eq.is_some(), "\treads_placed\ttie_groups\tmin_expressed\tmax_expressed", "\treads_placed\treads_max\treads_em\ttie_group"),
        (x.sq.is_some(), "\ttied_sequences", "\ttied_sequences"),
        (x.psv.is_some(), "\tpsv_supported", "\tpsv_label"),
        (x.rc.is_some(), "\treads_shared\treads_contested\tcopies_in_arrays", "\treads_shared\treads_contested\tin_array"),
        (true, placed, placed),
    ] {
        if on {
            fh += f;
            ch += c;
        }
    }
    // the family numbers of the last line, before a label column is added
    let n = |r: &[String], i: usize| r[i].parse::<usize>().unwrap();
    let multi: Vec<[usize; 3]> = fams.iter().filter(|r| n(r, 1) >= 2).map(|r| [n(r, 1), n(r, 2), n(r, 4)]).collect();
    if let Some(p) = &o.copy_label {
        // the copy label of stage families, last column; per family the members labelled a copy of any kind
        let cl = Table::read(p)?.map("gene_id", "copy_label")?;
        let mut alike: HashMap<String, usize> = HashMap::new();
        for r in cops.iter_mut() {
            r.push(cl.get(&r[1]).map_or(".", String::as_str).to_string());
            *alike.entry(r[0].clone()).or_default() += r[r.len() - 1].starts_with("copy") as usize;
        }
        fams.iter_mut().for_each(|r| r.push(alike.get(&r[0]).copied().unwrap_or(0).to_string()));
        fh += "\tcopies_alike";
        ch += "\tcopy_label";
    }
    for (p, h, rows) in [(format!("{out}.families.tsv"), fh, &fams), (format!("{out}.copies.tsv"), ch, &cops)] {
        put(&p, &rows.iter().fold(h + "\n", |t, r| t + &r.join("\t") + "\n"))?;
    }
    let sum = |i: usize| multi.iter().map(|r| r[i]).sum::<usize>();
    println!("copies: {} families ({} with >= 2 copies: {} copies, {} with a spliced transcript, {} isoforms)", fams.len(), multi.len(), sum(0), sum(1), sum(2));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const GTF: &str = "c\tx\ttranscript\t1\t300\t.\t+\t.\tgene_id \"A\"; transcript_id \"a1\"; reads \"5\"; ref_gene_name \"N1\";\n\
        c\tx\texon\t1\t100\t.\t+\t.\tgene_id \"A\"; transcript_id \"a1\";\nc\tx\texon\t201\t300\t.\t+\t.\tgene_id \"A\"; transcript_id \"a1\";\n\
        c\tx\ttranscript\t1\t300\t.\t+\t.\tgene_id \"A\"; transcript_id \"a2\"; reads \"2\";\n\
        c\tx\texon\t11\t100\t.\t+\t.\tgene_id \"A\"; transcript_id \"a2\";\nc\tx\texon\t201\t290\t.\t+\t.\tgene_id \"A\"; transcript_id \"a2\";\n\
        c\tx\ttranscript\t1001\t1300\t.\t+\t.\tgene_id \"B\"; transcript_id \"b1\"; reads \"3\";\nc\tx\texon\t1001\t1300\t.\t+\t.\tgene_id \"B\"; transcript_id \"b1\";\n";

    fn copies(rows: &[&str]) -> Table {
        Table::parse(&format!("family_id\tgene_id\tchrom\tstart\tend\tstrand\texons\n{}\n", rows.join("\n")), "copies")
    }
    fn tail(r: &[String], from: usize) -> Vec<&str> {
        r[from..].iter().map(String::as_str).collect()
    }
    fn map<V: Clone>(kv: &[(&str, V)]) -> HashMap<String, V> {
        kv.iter().map(|(k, v)| (k.to_string(), v.clone())).collect()
    }

    /// Python's `'%g' % x` for the cases the report can meet, and the rounding the formats rest on (ties to even)
    #[test]
    fn g_is_pythons() {
        for (x, s) in [(0.0, "0"), (7.0, "7"), (10.0, "10"), (0.5, "0.5"), (16644.7, "16644.7"), (123456.0, "123456"), (1234567.0, "1.23457e+06"), (999999.5, "1e+06"), (100000.25, "100000"),
            (0.0001, "0.0001"), (0.00001, "1e-05"), (1e22, "1e+22"), (1.5e-7, "1.5e-07"), (2.5, "2.5"), (1234.5678, "1234.57"), (-3.0, "-3"), (1e100, "1e+100"), (0.1 + 0.2, "0.3"), (2e5 + 0.5, "200000")] {
            assert_eq!(g(x), s, "{x}");
        }
    }

    #[test]
    fn csv_rows_follow_pythons_reader() {
        assert_eq!(csv_rows("a\tb\n\n1\t\n\"x\ty\"\"z\nw\"q\tu\"v\n\"\"\nlast"), vec![vec!["a", "b"], vec!["1", ""], vec!["x\ty\"z\nwq", "u\"v"], vec![""], vec!["last"]]);
        assert_eq!(csv_rows("a\n\"open\tend"), vec![vec!["a"], vec!["open\tend"]]);
        assert!(csv_rows("").is_empty());
    }

    /// the script's selftest, case by case
    #[test]
    fn report_counts_as_the_script() {
        let (genes, _) = load_gtf(GTF).unwrap();
        let a = &genes["A"];
        assert!(a.tx == 2 && a.chains.len() == 1 && a.reads == 7.0 && a.name.as_deref() == Some("N1") && genes["B"].spliced == 0);
        let cp = copies(&["F0\tA\tc\t1\t9\t+\t", "F0\tB\tc\t1\t9\t+\t", "F0\tA\tc\t1\t9\t+\t", "F0\tZ\tc\t1\t9\t+\t"]);
        let (f, c) = report(&genes, &cp, &Extra::default()).unwrap();
        assert_eq!(f, vec![vec!["F0", "3", "1", "3", "1", "10", "1", "N1"]]);
        assert!(c.len() == 3 && tail(&c[2], 7) == ["0", "0", "0"]);

        let eq = Table::parse("locus\tplaced\tmax\tem\tgroup\nA\t5\t9\t6.5\tG1\nB\t0\t4\t2.5\tG1\n", "eq");
        let x = Extra { eq: Some((eq, map(&[("A", 0), ("B", 1)]))), ..Default::default() };
        let (f, c) = report(&genes, &cp, &x).unwrap();
        assert_eq!((tail(&f[0], 8), tail(&c[0], 10), tail(&c[2], 10)), (vec!["5", "1", "1", "2"], vec!["5", "9", "6.5", "G1"], vec!["0", "0", "0.0", "."]));

        let (f, c) = report(&genes, &cp, &Extra { sq: Some(map(&[("A", 3)])), ..Default::default() }).unwrap();
        assert_eq!((f[0].last().unwrap().as_str(), c[0].last().unwrap().as_str(), c[1].last().unwrap().as_str()), ("3", "3", "0"));

        // A and B within 2 Mb = an array; Z is not
        let cq = copies(&["F0\tA\tc\t0\t300\t+\t", "F0\tB\tc\t1000\t1300\t+\t", "F0\tZ\tc\t9000000\t9000100\t+\t"]);
        let (f, c) = report(&genes, &cq, &Extra { rc: Some((map(&[("A", vec![4, 1])]), false)), ..Default::default() }).unwrap();
        assert_eq!(tail(&f[0], 8), ["4", "1", "2"]);
        assert_eq!(c.iter().map(|r| tail(r, 10)).collect::<Vec<_>>(), [["4", "1", "1"], ["0", "0", "1"], ["0", "0", "0"]]);
        // with reads_on_placed (read_class --placed): one more column, summed per family
        let (f, c) = report(&genes, &cq, &Extra { rc: Some((map(&[("A", vec![4, 1, 6])]), true)), ..Default::default() }).unwrap();
        assert_eq!((tail(&f[0], 8), tail(&c[0], 10), tail(&c[2], 10)), (vec!["4", "1", "2", "6"], vec!["4", "1", "1", "6"], vec!["0", "0", "0", "0"]));

        let (f, c) = report(&genes, &cp, &Extra { psv: Some(map(&[("A", "supported".to_string()), ("B", "unconfirmed".to_string())])), ..Default::default() }).unwrap();
        assert_eq!((f[0].last().unwrap().as_str(), c.iter().map(|r| r.last().unwrap().as_str()).collect::<Vec<_>>()), ("1", vec!["supported", "unconfirmed", "."]));
    }

    #[test]
    fn read_sequences_counts_lines_per_locus() {
        let t = format!("group\tloci\tread_at\tcandidate\treads\talleles\tp\tambiguous_reads\tread_names\tisoform\nG\tA,B\tA\t1\t9\treference\tNA\t0\t{}\t1\nG\tA,B\tA\t2\t3\t5SA\t0.001\t0\tx,y,z\t1\n", "r".repeat(300000));
        assert_eq!(read_sequences(&t).unwrap(), map(&[("A", 2)]));
        assert!(read_sequences("a\tb\n").is_err());
    }

    /// a locus cut into two pieces: A.p1 holds a1 / a2 (exons 1-100, 201-300), A.p2 would hold a transcript at 5001-5100
    #[test]
    fn pieces_take_the_transcripts_of_their_locus() {
        let (mut genes, txs) = load_gtf(GTF).unwrap();
        let cp = copies(&["F0\tA.p1\tc\t0\t300\t+\t0-100,200-300", "F0\tA.p2\tc\t5000\t5100\t+\t5000-5100"]);
        pieces(&mut genes, &txs, &cp).unwrap();
        let (f, c) = report(&genes, &cp, &Extra { sq: Some(map(&[("A", 3)])), ..Default::default() }).unwrap();
        assert_eq!((tail(&c[0], 7), tail(&c[1], 7), f[0][3].as_str()), (vec!["2", "1", "7", "3"], vec!["0", "0", "0", "0"], "2"));
    }

    /// the whole command on files: headers, the label column, the last line's numbers come from the rows
    #[test]
    fn run_writes_both_tables() {
        let d = std::env::temp_dir().join(format!("family_report_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let p = |n: &str| d.join(n).display().to_string();
        std::fs::write(p("x.gtf"), GTF).unwrap();
        std::fs::write(p("c.tsv"), "family_id\tgene_id\tchrom\tstart\tend\tstrand\nF0\tA\tc\t0\t300\t+\nF0\tB\tc\t1000\t1300\t+\nF1\tZ\tc\t5\t9\t-\n").unwrap();
        std::fs::write(p("l.tsv"), "gene_id\tcopy_label\nA\tcopy_locus\nB\tmember\n").unwrap();
        std::fs::write(p("r.tsv"), "locus\treads_shared\treads_contested\nA\t4\t1\n").unwrap();
        let o = Tables { eq: None, sequences: None, psv: None, read_class: Some(p("r.tsv")), copy_label: Some(p("l.tsv")) };
        run(&p("x.gtf"), &p("c.tsv"), &p("o"), &o).unwrap();
        assert_eq!(std::fs::read_to_string(p("o.families.tsv")).unwrap(), "family_id\tcopies\tcopies_spliced\ttranscripts\tisoforms\treads\tchroms\tnames\treads_shared\treads_contested\tcopies_in_arrays\tcopies_alike\nF0\t2\t1\t3\t1\t10\t1\tN1\t4\t1\t2\t1\nF1\t1\t0\t0\t0\t0\t1\t.\t0\t0\t0\t0\n");
        assert_eq!(std::fs::read_to_string(p("o.copies.tsv")).unwrap(), "family_id\tgene_id\tchrom\tstart\tend\tstrand\tname\ttranscripts\tisoforms\treads\treads_shared\treads_contested\tin_array\tcopy_label\nF0\tA\tc\t0\t300\t+\tN1\t2\t1\t7\t4\t1\t1\tcopy_locus\nF0\tB\tc\t1000\t1300\t+\t.\t1\t0\t3\t0\t0\t1\tmember\nF1\tZ\tc\t5\t9\t-\t.\t0\t0\t0\t0\t0\t0\t.\n");
        std::fs::remove_dir_all(&d).unwrap();
    }
}
