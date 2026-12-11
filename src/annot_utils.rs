//! Rust versions of Python tools, output byte for byte the scripts' (the scripts stay as the readable reference):
//!   annot_utils gtf-names ANNOT.gff3|gtf[.gz] IN.gtf OUT.gtf                 = tools/gtf_names.py
//!   annot_utils merged-names O2.gtf ANNOTATION OUT.locus_names.tsv           = tools/merged_counts.py names
//!   annot_utils merged-table O2.gtf TIES.tsv.gz READ_CLASS.tsv.gz OUT.tsv [ANNOTATION]   = tools/merged_counts.py table
//!   annot_utils merged-join OUT.tsv NAME=TABLE.tsv [NAME=TABLE.tsv ...]      = tools/merged_counts.py join
//!   annot_utils copy-label PREFIX OUT.tsv [--cover 0.8] [--identity 0.90] [--threads 4]   = tools/copy_label.py (minimap2 on PATH)
//!   annot_utils locus-reps IN.families.gtf OUT.gtf [--disjoint]                           = tools/locus_reps.py
//!   annot_utils sd-core COPIES.tsv SEDEF.bed OUT.tsv                                      = bench/denovo_eval/sdcore.py (the table; `score` stays in the script)
//!   annot_utils exclude-bed IN.gtf ELEMENTS.bed OUT.gtf [FRAC]                            = tools/gtf_exclude_bed.py
//!   annot_utils annotated-families COPIES.tsv GENES.gff3|ELEMENTS.bed [--majority-in] > ids.txt   = tools/annotated_families.py
//! What each command means is documented in the scripts. Python dicts keep insertion order and several results
//! depend on it (first transcript of a chain, first gene on a tie), hence the IndexMaps.
//! shortcut: a lone carriage return inside a line is not a line break here (Python's text mode makes it one); upgrade if a
//! classic-Mac file ever shows up.

use anyhow::{bail, Context, Result};
use clap::{Parser, Subcommand};
use indexmap::{IndexMap, IndexSet};
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader, BufWriter, Write};

#[derive(Parser)]
#[command(name = "annot_utils", about = "Names from an annotation and merged-gene counts (Rust versions of tools/gtf_names.py and tools/merged_counts.py)")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// tools/gtf_names.py: name the transcripts of an assembled GTF after an annotation.
    GtfNames { annot: String, src: String, dst: String },
    /// tools/merged_counts.py names: locus -> annotated gene name.
    MergedNames { gtf: String, annot: String, out: String },
    /// tools/merged_counts.py table: counts per gene and per merged gene.
    MergedTable { gtf: String, ties: String, classes: String, out: String, annot: Option<String> },
    /// tools/merged_counts.py join: one column of reads per sample over the named rows.
    MergedJoin {
        out: String,
        #[arg(required = true)]
        specs: Vec<String>,
    },
    /// tools/locus_reps.py: more than one representative per de novo locus (GENE.p1 .. GENE.pk).
    LocusReps {
        gtf_in: String,
        gtf_out: String,
        /// Row 1575: drop what touches two groups, so that the groups' exon unions are disjoint.
        #[arg(long)]
        disjoint: bool,
    },
    /// bench/denovo_eval/sdcore.py: pairs of copies of one family that one SEDEF pair holds and lays exon on exon.
    SdCore { copies: String, sedef: String, out: String },
    /// tools/copy_label.py: which members of a multi-copy family are copies.
    CopyLabel {
        prefix: String,
        out: String,
        #[arg(long, default_value_t = 0.8)]
        cover: f64,
        #[arg(long, default_value_t = 0.90)]
        identity: f64,
        #[arg(long, default_value_t = 4)]
        threads: usize,
    },
    /// tools/gtf_exclude_bed.py: drop every gene whose exon bases lie mostly inside the elements of a BED.
    ExcludeBed {
        gtf: String,
        bed: String,
        out: String,
        #[arg(default_value_t = 0.5)]
        frac: f64,
    },
    /// tools/annotated_families.py: families with no copy on a gene of a GFF3, or mostly inside the elements of a BED.
    AnnotatedFamilies {
        copies: String,
        annot: String,
        #[arg(long)]
        majority_in: bool,
    },
}

fn main() -> Result<()> {
    match Cli::parse().cmd {
        Cmd::GtfNames { annot, src, dst } => gtf_names(&annot, &src, &dst),
        Cmd::MergedNames { gtf, annot, out } => {
            let names = locus_names(&gtf, &annot)?;
            let tmp = format!("{out}.tmp");
            let mut w = BufWriter::new(std::fs::File::create(&tmp).with_context(|| format!("create {tmp}"))?);
            for (k, v) in &names {
                writeln!(w, "{k}\t{v}")?;
            }
            w.flush()?;
            drop(w);
            Ok(std::fs::rename(&tmp, &out)?)
        }
        Cmd::MergedTable { gtf, ties, classes, out, annot } => merged_table(&gtf, &ties, &classes, &out, annot.as_deref().filter(|a| !a.is_empty())),
        Cmd::MergedJoin { out, specs } => merged_join(&out, &specs),
        Cmd::LocusReps { gtf_in, gtf_out, disjoint } => locus_reps(&gtf_in, &gtf_out, disjoint),
        Cmd::SdCore { copies, sedef, out } => sd_core(&copies, &sedef, &out),
        Cmd::CopyLabel { prefix, out, cover, identity, threads } => copy_label(&prefix, &out, cover, identity, threads),
        Cmd::ExcludeBed { gtf, bed, out, frac } => exclude_bed(&gtf, &bed, &out, frac),
        Cmd::AnnotatedFamilies { copies, annot, majority_in } => annotated_families(&copies, &annot, majority_in),
    }
}

type Iv = (i64, i64);

fn reader(path: &str, gz: bool) -> Result<Box<dyn BufRead>> {
    let f = std::fs::File::open(path).with_context(|| format!("open {path}"))?;
    Ok(if gz { Box::new(BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(f))) } else { Box::new(BufReader::with_capacity(1 << 20, f)) })
}

/// Every line without its line end; `nl` tells whether it had one (only the last line can lack it).
fn each_line(path: &str, gz: bool, mut f: impl FnMut(&str, bool) -> Result<()>) -> Result<()> {
    let mut r = reader(path, gz)?;
    let mut buf = String::new();
    loop {
        buf.clear();
        if r.read_line(&mut buf).with_context(|| format!("read {path}"))? == 0 {
            return Ok(());
        }
        let nl = buf.ends_with('\n');
        let mut l = if nl { &buf[..buf.len() - 1] } else { &buf[..] };
        if nl && l.ends_with('\r') {
            l = &l[..l.len() - 1];
        }
        f(l, nl)?;
    }
}

fn int(s: &str) -> Result<i64> {
    s.trim().parse().with_context(|| format!("not a whole number: {s:?}"))
}

/// The value of the last `key` (a dict keeps the last one).
fn get<'a>(a: &[(&'a str, &'a str)], key: &str) -> Option<&'a str> {
    a.iter().rev().find(|(k, _)| *k == key).map(|(_, v)| *v)
}

/// gtf_names.attrs: (is_gtf, pairs in file order).
fn attrs(s: &str) -> (bool, Vec<(&str, &str)>) {
    let t = s.trim_start();
    let word = t.chars().take_while(|c| c.is_alphanumeric() || *c == '_').map(char::len_utf8).sum::<usize>();
    if word > 0 && t[word..].starts_with(" \"") {
        let p: Vec<&str> = s.split('"').collect();
        if p.len() % 2 == 1 {
            let mut out = Vec::with_capacity(p.len() / 2);
            let ok = (0..p.len() - 1).step_by(2).all(|i| match p[i].split_whitespace().last() {
                Some(k) => {
                    out.push((k, p[i + 1]));
                    true
                }
                None => false,
            });
            if ok {
                return (true, out);
            }
        }
        // what the split cannot read: every `KEY "VALUE"` (the script's regular expression (\S+) "([^"]*)")
        let (b, mut out, mut i) = (s.as_bytes(), Vec::new(), 0);
        while i < s.len() {
            let c = s[i..].chars().next().unwrap();
            if c.is_whitespace() {
                i += c.len_utf8();
                continue;
            }
            let j = i + s[i..].find(char::is_whitespace).unwrap_or(s.len() - i);
            match (b.get(j), b.get(j + 1), s.get(j + 2..).and_then(|r| r.find('"'))) {
                (Some(b' '), Some(b'"'), Some(k)) => {
                    out.push((&s[i..j], &s[j + 2..j + 2 + k]));
                    i = j + 2 + k + 1;
                }
                _ => i = j,
            }
        }
        return (true, out);
    }
    (false, s.trim().split(';').filter_map(|x| x.split_once('=')).collect())
}

fn chain(ex: &[Iv]) -> Vec<Iv> {
    let mut e = ex.to_vec();
    e.sort_unstable();
    e.windows(2).map(|w| (w[0].1, w[1].0)).collect()
}

type ChainKey = (String, String, Vec<Iv>);
struct Annot {
    chains: HashMap<ChainKey, (String, String)>,            // (chrom, strand, chain) -> (gene key, transcript id), first transcript wins
    genes: HashMap<String, (String, String)>,               // gene key -> (id, name)
    gex: HashMap<(String, String), (Vec<(i64, i64, String)>, Vec<i64>, i64)>, // (chrom, strand) -> sorted exons with their gene, their starts, the longest exon
}

fn load_annot(path: &str) -> Result<Annot> {
    let mut gname: HashMap<String, String> = HashMap::new();
    let mut parent: HashMap<String, String> = HashMap::new();
    let mut tex: IndexMap<String, (Vec<Iv>, String, String)> = IndexMap::new();
    fn or(a: Option<&str>) -> Option<&str> {
        a.filter(|x| !x.is_empty())
    }
    each_line(path, path.ends_with(".gz"), |l, _| {
        if l.starts_with('#') {
            return Ok(());
        }
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 {
            return Ok(());
        }
        let mut exon = |t: &str| -> Result<()> {
            let e = tex.entry(t.to_string()).or_insert_with(|| (Vec::new(), String::new(), String::new()));
            e.0.push((int(f[3])?, int(f[4])?));
            if e.1 != f[0] {
                e.1 = f[0].to_string();
            }
            if e.2 != f[6] {
                e.2 = f[6].to_string();
            }
            Ok(())
        };
        let (is_gtf, a) = attrs(f[8]);
        if is_gtf {
            let g = get(&a, "gene_id").unwrap_or("");
            if !gname.contains_key(g) {
                gname.insert(g.to_string(), or(get(&a, "gene_name")).or(or(get(&a, "gene"))).unwrap_or(g).to_string());
            }
            if let Some(n) = or(get(&a, "gene_name")) {
                if gname[g] != n {
                    gname.insert(g.to_string(), n.to_string());
                }
            }
            if f[2] == "exon" {
                let t = get(&a, "transcript_id").unwrap_or(g);
                if parent.get(t).map(String::as_str) != Some(g) {
                    parent.insert(t.to_string(), g.to_string());
                }
                exon(t)?;
            }
        } else if f[2] == "exon" {
            for t in get(&a, "Parent").unwrap_or("").split(',') {
                exon(t)?;
            }
        } else if let Some(id) = get(&a, "ID") {
            match get(&a, "Parent") {
                Some(p) => parent.insert(id.to_string(), p.to_string()),
                None => gname.insert(id.to_string(), or(get(&a, "gene_name")).or(or(get(&a, "Name"))).or(or(get(&a, "gene"))).unwrap_or(id).to_string()),
            };
        }
        Ok(())
    })?;
    let mut chains = HashMap::new();
    let mut gex: HashMap<(String, String), Vec<(i64, i64, String)>> = HashMap::new();
    for (t, (ex, c, st)) in &tex {
        // up to the gene: RefSeq pseudogene exons hang off the gene itself, a miRNA's off a primary_transcript
        let (mut g, mut seen) = (t.as_str(), HashSet::from([t.as_str()]));
        loop {
            let nx = parent.get(g).map(String::as_str).unwrap_or(g);
            if seen.contains(nx) {
                break; // also a Parent cycle in a malformed file
            }
            g = nx;
            seen.insert(g);
        }
        if !gname.contains_key(g) {
            gname.insert(g.to_string(), g.to_string());
        }
        if ex.len() > 1 {
            chains.entry((c.clone(), st.clone(), chain(ex))).or_insert_with(|| (g.to_string(), t.clone()));
        }
        gex.entry((c.clone(), st.clone())).or_default().extend(ex.iter().map(|&(s, e)| (s, e, g.to_string())));
    }
    let gex = gex
        .into_iter()
        .map(|(k, mut v)| {
            v.sort_unstable();
            v.dedup();
            let (starts, longest) = (v.iter().map(|x| x.0).collect(), v.iter().map(|x| x.1 - x.0).max().unwrap());
            (k, (v, starts, longest))
        })
        .collect();
    let genes = gname
        .into_iter()
        .map(|(g, n)| {
            let id = g.strip_prefix("gene-").or(g.strip_prefix("gene:")).unwrap_or(&g).to_string();
            (g, (id, n))
        })
        .collect();
    Ok(Annot { chains, genes, gex })
}

/// Exon bases shared with each gene, added to `out` (keys in the order first met, as a Counter keeps them).
fn overlap_genes<'a>(ex: &[Iv], (ivs, starts, longest): &'a (Vec<(i64, i64, String)>, Vec<i64>, i64), out: &mut IndexMap<&'a str, i64>) {
    for &(s, e) in ex {
        let mut i = starts.partition_point(|x| *x < s - longest);
        while i < ivs.len() && ivs[i].0 <= e {
            let o = e.min(ivs[i].1) - s.max(ivs[i].0) + 1;
            if o > 0 {
                *out.entry(ivs[i].2.as_str()).or_insert(0) += o;
            }
            i += 1;
        }
    }
}

/// Python's `(st,) if st in "+-" else ("+", "-")`: `in` on a string is a substring test.
fn strands(st: &str) -> Vec<&str> {
    if matches!(st, "" | "+" | "-" | "+-") { vec![st] } else { vec!["+", "-"] }
}

/// The first non-empty VALUE of `KEY "VALUE"` (re.search(r'KEY "([^"]+)"')); `key` ends with the opening quote.
fn quoted<'a>(s: &'a str, key: &str) -> Option<&'a str> {
    let mut from = 0;
    while let Some(p) = s[from..].find(key) {
        let v = from + p + key.len();
        match s[v..].find('"') {
            Some(n) if n > 0 => return Some(&s[v..v + n]),
            Some(_) => from += p + 1,
            None => return None,
        }
    }
    None
}

fn gtf_names(annot: &str, src: &str, dst: &str) -> Result<()> {
    const TID: &str = "transcript_id \"";
    let an = load_annot(annot)?;
    let mut lines: Vec<(String, bool)> = Vec::new();
    each_line(src, src.ends_with(".gz"), |l, nl| {
        lines.push((l.to_string(), nl));
        Ok(())
    })?;
    let mut tx: IndexMap<&str, (Vec<Iv>, String, String)> = IndexMap::new();
    for (l, _) in &lines {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            if let Some(t) = quoted(f[8], TID) {
                let e = tx.entry(t).or_insert_with(|| (Vec::new(), String::new(), String::new()));
                e.0.push((int(f[3])?, int(f[4])?));
                (e.1, e.2) = (f[0].to_string(), f[6].to_string());
            }
        }
    }
    let (mut tag, mut n): (HashMap<&str, String>, [usize; 3]) = (HashMap::new(), [0; 3]); // exact, overlap, unnamed
    for (t, (ex, c, st)) in &tx {
        let ch = chain(ex);
        let mut hit = None;
        let mut ov: IndexMap<&str, i64> = IndexMap::new();
        for s in strands(st) {
            if hit.is_none() && ex.len() > 1 {
                hit = an.chains.get(&(c.clone(), s.to_string(), ch.clone()));
            }
            if let Some(g) = an.gex.get(&(c.clone(), s.to_string())) {
                overlap_genes(ex, g, &mut ov);
            }
        }
        let (g, rt) = match hit {
            Some((g, rt)) => (g.as_str(), Some(rt.as_str()).filter(|x| !x.is_empty())),
            None if !ov.is_empty() => {
                let mut best: Option<(&str, i64)> = None; // most shared bases, then the name; the first one on a full tie
                for (&k, &v) in &ov {
                    if best.map_or(true, |(b, bv)| (-v, &an.genes[k].1) < (-bv, &an.genes[b].1)) {
                        best = Some((k, v));
                    }
                }
                (best.unwrap().0, None)
            }
            None => {
                n[2] += 1;
                continue;
            }
        };
        let what = if rt.is_some() { "exact" } else { "overlap" };
        n[if rt.is_some() { 0 } else { 1 }] += 1;
        let (id, name) = &an.genes[g];
        let mut a = format!(" ref_gene_name \"{name}\"; ref_gene_id \"{id}\";");
        if let Some(rt) = rt {
            let rt = ["rna-", "rna:", "transcript-", "transcript:"].iter().find_map(|p| rt.strip_prefix(p)).unwrap_or(rt);
            a += &format!(" ref_transcript_id \"{rt}\";");
        }
        a += &format!(" ref_match \"{what}\";");
        let mut names: Vec<&str> = ov.keys().map(|k| an.genes[*k].1.as_str()).chain([name.as_str()]).collect();
        names.sort_unstable();
        names.dedup();
        if names.len() > 1 {
            a += &format!(" ref_genes \"{}\";", names.join(","));
        }
        tag.insert(t, a);
    }
    let mut out = BufWriter::new(std::fs::File::create(dst).with_context(|| format!("create {dst}"))?);
    for (l, nl) in &lines {
        let t = l.split('\t').nth(8).and_then(|a| quoted(a, TID)).and_then(|t| tag.get(t));
        out.write_all(l.as_bytes())?;
        if let Some(t) = t {
            out.write_all(t.as_bytes())?;
        }
        if *nl || t.is_some() {
            out.write_all(b"\n")?;
        }
    }
    out.flush()?;
    println!("{} transcripts: {} exact intron chain, {} named by exon overlap, {} outside the annotation", tx.len(), n[0], n[1], n[2]);
    Ok(())
}

const GID: &str = "gene_id \"";

/// eq_classes.merge_exons: the union of sorted exons, abutting ones joined.
fn merge_exons(sorted: &[Iv]) -> Vec<Iv> {
    let mut out: Vec<Iv> = Vec::new();
    for &(a, b) in sorted {
        match out.last_mut() {
            Some(l) if a <= l.1 + 1 => l.1 = l.1.max(b),
            _ => out.push((a, b)),
        }
    }
    out
}

/// merged_counts.locus_names: locus -> gene name, for the loci with an annotated gene on their strand.
fn locus_names(gtf: &str, annot: &str) -> Result<IndexMap<String, String>> {
    let an = load_annot(annot)?;
    let mut ex: IndexMap<(String, String, String), IndexSet<Iv>> = IndexMap::new(); // the locus's exons once each
    each_line(gtf, gtf.ends_with(".gz"), |l, _| {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            let g = quoted(f[8], GID).with_context(|| format!("no gene_id on an exon line of {gtf}: {l}"))?;
            ex.entry((g.to_string(), f[0].to_string(), f[6].to_string())).or_default().insert((int(f[3])?, int(f[4])?));
        }
        Ok(())
    })?;
    let mut ov: IndexMap<&str, IndexMap<&str, i64>> = IndexMap::new();
    for ((g, c, s), e) in &ex {
        let mut e: Vec<Iv> = e.iter().copied().collect();
        e.sort_unstable();
        let e = merge_exons(&e);
        for st in strands(s) {
            if let Some(x) = an.gex.get(&(c.clone(), st.to_string())) {
                overlap_genes(&e, x, ov.entry(g.as_str()).or_default());
            }
        }
    }
    let mut out = IndexMap::new();
    for (l, c) in ov {
        let mut keys: Vec<&str> = c.keys().copied().collect();
        keys.sort_unstable();
        let mut best: Option<&str> = None; // most bases; the smallest key on a tie (max over the sorted keys keeps the first)
        for k in keys {
            if best.map_or(true, |b| c[k] > c[b]) {
                best = Some(k);
            }
        }
        if let Some(b) = best {
            out.insert(l.to_string(), an.genes[b].1.clone());
        }
    }
    Ok(out)
}

fn merged_table(gtf: &str, ties: &str, classes: &str, out: &str, annot: Option<&str>) -> Result<()> {
    let mut name: HashMap<String, String> = HashMap::new();
    match annot {
        Some(a) if a.ends_with(".locus_names.tsv") => each_line(a, false, |l, _| {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() != 2 {
                bail!("{a}: a line without exactly two columns: {l}");
            }
            name.insert(f[0].to_string(), f[1].to_string());
            Ok(())
        })?,
        Some(a) => name.extend(locus_names(gtf, a)?),
        None => {}
    }
    let mut loci: HashSet<String> = HashSet::new();
    each_line(gtf, gtf.ends_with(".gz"), |l, _| {
        if l.contains("\ttranscript\t") {
            loci.insert(quoted(l, GID).with_context(|| format!("no gene_id on a transcript line of {gtf}: {l}"))?.to_string());
        }
        Ok(())
    })?;
    let mut rows: HashMap<String, (i64, i64, HashSet<String>)> = HashMap::new(); // feature -> reads, contested reads, loci
    let mut add = |ls: &[&str], n: i64, contested: bool| {
        let mut g: Vec<&str> = ls.iter().map(|x| name.get(*x).map(String::as_str).unwrap_or(x)).collect();
        g.sort_unstable();
        g.dedup();
        let row = rows.entry(g.join("--")).or_default();
        row.0 += n;
        row.1 += contested as i64;
        for x in ls {
            if !row.2.contains(*x) {
                row.2.insert(x.to_string());
            }
        }
    };
    let placed = format!("{ties}.placed.tsv");
    each_line(&placed, false, |l, _| {
        let f: Vec<&str> = l.split('\t').collect();
        if f[0] != "locus" && f[0] != "outside" {
            let n = int(f.get(1).with_context(|| format!("{placed}: one column: {l}"))?)?; // `outside` = reads on no locus: no gene to count for
            if n != 0 {
                add(&[f[0]], n, false);
            }
        }
        Ok(())
    })?;
    let real = |x: &'_ str| -> Vec<String> { x.split(',').filter(|y| !matches!(*y, "." | "outside" | "")).map(str::to_string).collect() };
    let mut seen: HashSet<String> = HashSet::new();
    each_line(classes, true, |l, _| {
        let f: Vec<&str> = l.split('\t').collect();
        if f[0] == "read" {
            return Ok(());
        }
        if f.len() < 5 {
            bail!("{classes}: fewer than five columns: {l}");
        }
        seen.insert(f[0].to_string());
        let mut ls = real(f[2]);
        ls.extend(real(f[3]));
        if !ls.is_empty() {
            add(&ls.iter().map(String::as_str).collect::<Vec<_>>(), 1, !real(f[4]).is_empty());
        }
        Ok(())
    })?;
    // reads of the tie table without a class count at the locus of their primary (column `primary`, table v4);
    // a table without the column: the old rule (one locus = counted there, several = not counted)
    let mut at: IndexMap<String, HashSet<String>> = IndexMap::new();
    let (mut prim, mut v4): (HashMap<String, String>, bool) = (HashMap::new(), false);
    each_line(ties, true, |l, _| {
        if l.starts_with("read\t") {
            v4 = l.split('\t').any(|c| c == "primary");
        } else if !l.starts_with('#') {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() < 2 || (v4 && f.len() < 5) {
                bail!("{ties}: too few columns: {l}");
            }
            if seen.contains(f[0]) {
                return Ok(());
            }
            if v4 && f[4] == "1" {
                prim.insert(f[0].to_string(), f[1].to_string());
            }
            if f[1] != "outside" {
                at.entry(f[0].to_string()).or_default().insert(f[1].to_string());
            }
        }
        Ok(())
    })?;
    let mut lost = 0;
    for (r, v) in &at {
        if v4 {
            match prim.get(r) {
                Some(p) if p != "outside" => add(&[p.as_str()], 1, false),
                _ => {}
            }
        } else if v.len() == 1 {
            add(&[v.iter().next().unwrap().as_str()], 1, false);
        } else {
            lost += 1;
        }
    }
    if !rows.values().all(|v| v.2.iter().all(|x| loci.contains(x))) {
        eprintln!("merged_counts: {ties} names loci that {gtf} lacks: give the GTF the tie table was made from");
        std::process::exit(1);
    }
    let named = |v: &(i64, i64, HashSet<String>)| v.2.iter().all(|x| name.contains_key(x));
    let mut keys: Vec<&String> = rows.keys().collect();
    keys.sort_unstable_by(|a, b| (-rows[*a].0, a).cmp(&(-rows[*b].0, b)));
    let tmp = format!("{out}.tmp");
    let mut w = BufWriter::new(std::fs::File::create(&tmp).with_context(|| format!("create {tmp}"))?);
    w.write_all(b"feature\tgenes\treads\treads_contested\tloci\tnamed\n")?;
    for k in keys {
        let v = &rows[k];
        let mut ls: Vec<&str> = v.2.iter().map(String::as_str).collect();
        ls.sort_unstable();
        writeln!(w, "{k}\t{}\t{}\t{}\t{}\t{}", k.matches("--").count() + 1, v.0, v.1, ls.join(","), if named(v) { "yes" } else { "no" })?;
    }
    w.flush()?;
    drop(w);
    std::fs::rename(&tmp, out)?;
    let merged: Vec<&String> = rows.keys().filter(|k| k.contains("--")).collect();
    println!(
        "merged_counts: {} genes and {} merged genes; {} of {} reads on merged genes; {} contested reads counted at their primary; {} rows named{}{} -> {out}",
        rows.len() - merged.len(),
        merged.len(),
        merged.iter().map(|k| rows[*k].0).sum::<i64>(),
        rows.values().map(|v| v.0).sum::<i64>(),
        rows.values().map(|v| v.1).sum::<i64>(),
        rows.values().filter(|v| named(v)).count(),
        if annot.is_some() { "" } else { " (no annotation: rows are this run's only)" },
        if lost > 0 { format!("; {lost} reads at several loci without a class not counted") } else { String::new() },
    );
    Ok(())
}

fn merged_join(out: &str, specs: &[String]) -> Result<()> {
    let mut t: IndexMap<&str, HashMap<String, i64>> = IndexMap::new();
    for s in specs {
        let (n, p) = s.split_once('=').with_context(|| format!("NAME=TABLE.tsv expected, got {s}"))?;
        let mut m = HashMap::new();
        each_line(p, false, |l, _| {
            let f: Vec<&str> = l.split('\t').collect();
            if f[0] != "feature" {
                if f.len() < 6 {
                    bail!("{p}: fewer than six columns: {l}");
                }
                if f[5] == "yes" {
                    m.insert(f[0].to_string(), int(f[2])?);
                }
            }
            Ok(())
        })?;
        t.insert(n, m);
    }
    let mut feats: Vec<&String> = t.values().flat_map(|m| m.keys()).collect();
    feats.sort_unstable();
    feats.dedup();
    let mut w = BufWriter::new(std::fs::File::create(out).with_context(|| format!("create {out}"))?);
    writeln!(w, "feature\t{}", t.keys().copied().collect::<Vec<_>>().join("\t"))?;
    for k in &feats {
        writeln!(w, "{k}\t{}", t.values().map(|m| m.get(*k).copied().unwrap_or(0).to_string()).collect::<Vec<_>>().join("\t"))?;
    }
    w.flush()?;
    println!("merged_counts join: {} named rows ({} merged) over {} samples -> {out}", feats.len(), feats.iter().filter(|k| k.contains("--")).count(), t.len());
    Ok(())
}

type Tx = IndexMap<String, (Vec<Iv>, f64)>; // transcript -> (exons (start0, end), reads)

fn shared(a: &[Iv], b: &[Iv]) -> i64 {
    a.iter().map(|&(s, e)| b.iter().map(|&(s2, e2)| (e.min(e2) - s.max(s2)).max(0)).sum::<i64>()).sum()
}

/// locus_reps.reps: the transcript with the most reads (then the longer span, then the id), then every transcript with
/// >= 2 reads that shares no exonic base with one already chosen, in the same order.
fn reps<'a>(tx: &'a Tx) -> Result<Vec<&'a str>> {
    const MIN_READS: f64 = 2.0;
    let mut order = Vec::new();
    for (t, (ex, reads)) in tx {
        if ex.is_empty() {
            bail!("transcript {t} has no exon line");
        }
        order.push((-reads, -(ex.iter().map(|x| x.1).max().unwrap() - ex.iter().map(|x| x.0).min().unwrap()), t.as_str()));
    }
    order.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let mut chosen = vec![order[0].2];
    for &(_, _, t) in &order[1..] {
        if tx[t].1 >= MIN_READS && chosen.iter().all(|c| shared(&tx[t].0, &tx[*c].0) == 0) {
            chosen.push(t);
        }
    }
    Ok(chosen)
}

/// locus_reps.groups: every transcript joins the representative it shares the most exonic bases with (none or a tie:
/// the earliest); with `disjoint`, what touches two groups is dropped until the groups' exon unions are disjoint.
fn rep_groups<'a>(tx: &'a Tx, disjoint: bool) -> Result<(Vec<Vec<&'a str>>, Vec<&'a str>)> {
    let r = reps(tx)?;
    let (mut out, mut dropped): (Vec<Vec<&str>>, Vec<&str>) = (vec![Vec::new(); r.len()], Vec::new());
    let mut ids: Vec<&str> = tx.keys().map(String::as_str).collect();
    ids.sort_unstable();
    for t in ids {
        let sh: Vec<i64> = r.iter().map(|c| shared(&tx[t].0, &tx[*c].0)).collect();
        if disjoint && sh.iter().filter(|x| **x > 0).count() >= 2 {
            dropped.push(t);
            continue;
        }
        let best = (0..r.len()).rev().max_by_key(|k| sh[*k]).unwrap(); // the most shared bases, the earliest on a tie
        out[best].push(t);
    }
    while disjoint {
        let un: Vec<Vec<Iv>> = out
            .iter()
            .map(|g| {
                let mut e: Vec<Iv> = g.iter().flat_map(|t| tx[*t].0.iter().copied()).collect();
                e.sort_unstable();
                let mut m: Vec<Iv> = Vec::new();
                for (s, e) in e {
                    match m.last_mut() {
                        Some(l) if s <= l.1 => l.1 = l.1.max(e),
                        _ => m.push((s, e)),
                    }
                }
                m
            })
            .collect();
        let bad: Vec<&str> = out.iter().enumerate().flat_map(|(k, g)| g.iter().map(move |t| (k, *t))).filter(|(k, t)| !r.contains(t) && (0..un.len()).any(|j| j != *k && shared(&tx[*t].0, &un[j]) != 0)).map(|x| x.1).collect();
        if bad.is_empty() {
            break;
        }
        out.iter_mut().for_each(|g| g.retain(|t| !bad.contains(t)));
        dropped.extend(bad);
    }
    Ok((out, dropped))
}

fn locus_reps(gtf_in: &str, gtf_out: &str, disjoint: bool) -> Result<()> {
    let mut loci: IndexMap<String, Tx> = IndexMap::new();
    let mut lines: HashMap<(String, String), Vec<(String, bool)>> = HashMap::new();
    each_line(gtf_in, false, |l, nl| {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 {
            return Ok(());
        }
        let after = |key: &str| -> Result<&str> {
            let v = &f[8][f[8].find(key).with_context(|| format!("{gtf_in}: no {key} on: {l}"))? + key.len()..];
            Ok(&v[..v.find('"').with_context(|| format!("{gtf_in}: an open quote on: {l}"))?])
        };
        let (gid, tid) = (after("gene_id \"")?, after("transcript_id \"")?);
        lines.entry((gid.to_string(), tid.to_string())).or_default().push((l.to_string(), nl));
        let t = loci.entry(gid.to_string()).or_default().entry(tid.to_string()).or_insert_with(|| (Vec::new(), 0.0));
        if f[2] == "transcript" {
            // \breads "VALUE": `reads` at the start of a word
            let b = f[8].as_bytes();
            let at = f[8].match_indices("reads \"").find(|(i, _)| *i == 0 || !(b[i - 1].is_ascii_alphanumeric() || b[i - 1] == b'_' || b[i - 1] >= 128)).map(|x| x.0 + 7);
            t.1 = match at.and_then(|i| f[8][i..].find('"').filter(|n| *n > 0).map(|n| &f[8][i..i + n])) {
                Some(v) => v.trim().parse().with_context(|| format!("{gtf_in}: reads is not a number: {v}"))?,
                None => 0.0,
            };
        } else if f[2] == "exon" {
            t.0.push((int(f[3])? - 1, int(f[4])?));
        }
        Ok(())
    })?;
    let (mut n_multi, mut n_groups) = (0, 0);
    let mut w = BufWriter::new(std::fs::File::create(gtf_out).with_context(|| format!("create {gtf_out}"))?);
    let put = |w: &mut BufWriter<std::fs::File>, l: &str, nl: bool| -> Result<()> {
        w.write_all(l.as_bytes())?;
        Ok(if nl {
            w.write_all(b"\n")?
        })
    };
    for (gid, tx) in &loci {
        let gs = if tx.len() >= 2 {
            rep_groups(tx, disjoint)?.0
        } else {
            vec![tx.keys().map(String::as_str).collect()]
        };
        if gs.len() > 1 {
            n_multi += 1;
            n_groups += gs.len();
        }
        for (k, g) in gs.iter().enumerate() {
            let (from, to) = (format!("gene_id \"{gid}\""), format!("gene_id \"{gid}.p{}\"", k + 1));
            for t in g {
                for (l, nl) in &lines[&(gid.clone(), t.to_string())] {
                    if gs.len() == 1 { put(&mut w, l, *nl)? } else { put(&mut w, &l.replace(&from, &to), *nl)? }
                }
            }
        }
    }
    w.flush()?;
    eprintln!("[locus_reps] loci {}, {n_multi} with >= 2 representatives -> {n_groups} groups", loci.len());
    Ok(())
}

/// Bases of the blocks inside [s, e).
fn ov(bl: &[Iv], s: i64, e: i64) -> i64 {
    bl.iter().map(|&(x, y)| (y.min(e) - x.max(s)).max(0)).sum()
}

/// The span rule of --sd-damp: >= half the exon bases and >= half the span inside [s, e).
fn holds(bl: &[Iv], s: i64, e: i64) -> bool {
    let (tot, lo, hi) = (bl.iter().map(|x| x.1 - x.0).sum::<i64>(), bl[0].0, bl[bl.len() - 1].1);
    2 * ov(bl, s, e) >= tot && 2 * (hi.min(e) - lo.max(s)).max(0) >= hi - lo
}

/// (number, operation) for every NUMBER + one of M I D = X in the text.
fn cigar_ops(c: &str) -> Vec<(i64, u8)> {
    let (b, mut out, mut i) = (c.as_bytes(), Vec::new(), 0);
    while i < b.len() {
        let j = i + b[i..].iter().take_while(|x| x.is_ascii_digit()).count();
        if j > i && j < b.len() && b"MID=X".contains(&b[j]) {
            out.push((c[i..j].parse().unwrap_or(i64::MAX), b[j]));
        }
        i = j.max(i) + 1;
    }
    out
}

/// sdfit.aligned_blocks: (a_start, a_end, b_start) per aligned run; b_start = the forward coordinate of the b base facing
/// a_start (walks down if minus). None when the CIGAR does not span the stated intervals.
fn aligned_blocks(s1: i64, e1: i64, s2: i64, e2: i64, minus: bool, cigar: &str, prefer: u8) -> Option<Vec<(i64, i64, i64)>> {
    let ops = cigar_ops(cigar);
    let sum = |k: &[u8]| ops.iter().filter(|o| k.contains(&o.1)).map(|o| o.0).sum::<i64>();
    let (m, i, d) = (sum(b"M=X"), sum(b"I"), sum(b"D"));
    let fits: Vec<u8> = [(b'D', d, i), (b'I', i, d)].iter().filter(|(_, x, y)| m + x == e1 - s1 && m + y == e2 - s2).map(|x| x.0).collect();
    let a_gap = if fits.contains(&prefer) { prefer } else { *fits.first()? }; // both fit when the totals are equal: the file's convention decides
    let (mut out, mut a, mut b) = (Vec::new(), s1, 0);
    for (n, o) in ops {
        if b"M=X".contains(&o) {
            out.push((a, a + n, if minus { e2 - 1 - b } else { s2 + b }));
            a += n;
            b += n;
        } else if o == a_gap {
            a += n;
        } else {
            b += n;
        }
    }
    Some(out)
}

/// sdcore.project: the intervals on the other copy that the exon blocks align to.
fn project(blocks: &[(i64, i64, i64)], minus: bool, ex: &[Iv]) -> Vec<Iv> {
    let mut out = Vec::new();
    for &(x, y) in ex {
        let mut i = blocks.partition_point(|b| b.0 <= x).saturating_sub(1);
        while i < blocks.len() && blocks[i].0 < y {
            let (a0, a1, b0) = blocks[i];
            let (lo, hi) = (x.max(a0), y.min(a1));
            if lo < hi {
                out.push(if minus { (b0 - (hi - 1 - a0), b0 - (lo - a0) + 1) } else { (b0 + lo - a0, b0 + hi - a0) });
            }
            i += 1;
        }
    }
    out
}

type CopyKey = (String, String); // family, copy_idx
struct SdRow {
    held: bool,
    corr: f64,
    identity: f64,
    core: bool,
}

/// sdcore.label: best over SEDEF pairs for same-family copy pairs -> (rows, unusable CIGARs).
fn sd_label<'a>(copies: &'a HashMap<CopyKey, (String, String, Vec<Iv>)>, sedef: impl Iterator<Item = String>) -> Result<(HashMap<(&'a CopyKey, &'a CopyKey), SdRow>, usize)> {
    const CORR_MIN: f64 = 0.5;
    let mut by: HashMap<&str, Vec<(i64, i64, &CopyKey)>> = HashMap::new();
    for (k, (_, c, ex)) in copies {
        by.entry(c).or_default().push((ex[0].0, ex[ex.len() - 1].1, k));
    }
    by.values_mut().for_each(|v| v.sort_unstable());
    let longest: HashMap<&str, i64> = by.iter().map(|(c, v)| (*c, v.iter().map(|x| x.1 - x.0).max().unwrap())).collect();
    let inside = |c: &str, s: i64, e: i64| -> Vec<&CopyKey> {
        let Some(v) = by.get(c) else { return Vec::new() };
        v[v.partition_point(|x| x.0 < s - longest[c])..].iter().take_while(|x| x.0 < e).filter(|x| x.1 > s && ov(&copies[x.2].2, s, e) > 0).map(|x| x.2).collect()
    };
    let (mut res, mut bad): (HashMap<(&CopyKey, &CopyKey), SdRow>, usize) = (HashMap::new(), 0);
    let (mut cols, mut prefer): (Option<(usize, usize)>, Option<u8>) = (None, None);
    for l in sedef {
        let f: Vec<&str> = l.split('\t').collect();
        if l.starts_with('#') || f.len() < 33 || f[1].is_empty() || !f[1].chars().all(|c| c.is_numeric()) {
            continue;
        }
        let (cig, idc) = match cols {
            Some(c) => c,
            None => {
                // per file, from its first row: the CIGAR is column 33 (CHM13, gorilla) or 34 (HG002 build); fracMatch column 21 or 22
                let Some(cig) = [32, 33].into_iter().find(|i| *i < f.len() && whole_cigar(f[*i])) else {
                    eprintln!("sdcore: this SEDEF BED has no CIGAR column (33 or 34); the UCSC track does not carry one, use a native SEDEF final.bed");
                    std::process::exit(1);
                };
                *cols.insert((cig, if f[20].contains('.') { 20 } else { 21 }))
            }
        };
        if f.len() <= cig.max(idc) {
            bail!("a SEDEF row shorter than the first one: {l}");
        }
        let (c1, s1, e1, c2, s2, e2, minus) = (f[0], int(f[1])?, int(f[2])?, f[3], int(f[4])?, int(f[5])?, f[8] != f[9]);
        let (ka, kb) = (inside(c1, s1, e1), inside(c2, s2, e2));
        let mut blocks: Option<Vec<(i64, i64, i64)>> = None;
        for &a in &ka {
            let mut proj: Option<Vec<Iv>> = None;
            for &b in kb.iter().filter(|b| b.0 == a.0 && **b != a) {
                if blocks.is_none() {
                    if prefer.is_none() {
                        // the file's insert / delete convention, from the first row where the two totals differ
                        let ops = cigar_ops(f[cig]);
                        let sum = |k: &[u8]| ops.iter().filter(|o| k.contains(&o.1)).map(|o| o.0).sum::<i64>();
                        if sum(b"I") != sum(b"D") {
                            prefer = Some(if sum(b"M=X") + sum(b"D") == e1 - s1 { b'D' } else { b'I' });
                        }
                    }
                    let bl = aligned_blocks(s1, e1, s2, e2, minus, f[cig], prefer.unwrap_or(b'D')).unwrap_or_default();
                    bad += bl.is_empty() as usize;
                    blocks = Some(bl);
                }
                let (ea, eb) = (&copies[a].2, &copies[b].2);
                let pr = proj.get_or_insert_with(|| project(blocks.as_ref().unwrap(), minus, ea));
                let len = |e: &[Iv]| e.iter().map(|x| x.1 - x.0).sum::<i64>();
                if len(ea).min(len(eb)) == 0 {
                    bail!("a copy without exon bases: {a:?} or {b:?}");
                }
                let corr = pr.iter().map(|&(p, q)| ov(eb, p, q)).sum::<i64>() as f64 / len(ea).min(len(eb)) as f64;
                let held = holds(ea, s1, e1) && holds(eb, s2, e2);
                let r = res.entry(if a < b { (a, b) } else { (b, a) }).or_insert(SdRow { held: false, corr: 0.0, identity: 0.0, core: false });
                r.held |= held;
                r.corr = r.corr.max(corr);
                if held && corr >= CORR_MIN {
                    r.core = true;
                    r.identity = r.identity.max(f[idc].trim().parse().with_context(|| format!("identity column is not a number: {}", f[idc]))?);
                }
            }
        }
    }
    Ok((res, bad))
}

/// The whole text is NUMBER + operation, once or more (the script's (\d+[MID=X])+$ from the start).
fn whole_cigar(c: &str) -> bool {
    let b = c.as_bytes();
    let mut i = 0;
    while i < b.len() {
        let j = i + b[i..].iter().take_while(|x| x.is_ascii_digit()).count();
        if j == i || j == b.len() || !b"MID=X".contains(&b[j]) {
            return false;
        }
        i = j + 1;
    }
    !b.is_empty()
}

fn sd_core(copies_path: &str, sedef: &str, out: &str) -> Result<()> {
    let text = std::fs::read_to_string(copies_path).with_context(|| format!("read {copies_path}"))?;
    let mut lines = text.split('\n');
    let head: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let col = |n: &str| head.iter().position(|c| *c == n).with_context(|| format!("{copies_path} has no column {n}"));
    let (exons, family, idx, tid, chrom) = (col("exons")?, col("family_id")?, col("copy_idx")?, col("tid")?, col("chrom")?);
    let mut copies: HashMap<CopyKey, (String, String, Vec<Iv>)> = HashMap::new();
    for l in lines.filter(|l| !l.is_empty()) {
        let p: Vec<&str> = l.split('\t').collect();
        if p.len() <= [exons, family, idx, tid, chrom].into_iter().max().unwrap() {
            bail!("{copies_path}: a short row: {l}");
        }
        let mut ex = Vec::new();
        for b in p[exons].split(',').filter(|b| !b.is_empty()) {
            let (s, e) = b.split_once('-').with_context(|| format!("{copies_path}: not START-END: {b}"))?;
            ex.push((int(s)?, int(e)?));
        }
        ex.sort_unstable();
        let mut m: Vec<Iv> = Vec::new();
        for (s, e) in ex {
            match m.last_mut() {
                Some(l) if s <= l.1 => l.1 = l.1.max(e),
                _ => m.push((s, e)),
            }
        }
        if !m.is_empty() {
            copies.insert((p[family].to_string(), p[idx].to_string()), (p[tid].to_string(), p[chrom].to_string(), m));
        }
    }
    let mut rows = Vec::new();
    each_line(sedef, false, |l, _| {
        rows.push(l.to_string());
        Ok(())
    })?;
    let (res, bad) = sd_label(&copies, rows.into_iter())?;
    let mut keys: Vec<&(&CopyKey, &CopyKey)> = res.keys().collect();
    keys.sort_unstable();
    let mut w = BufWriter::new(std::fs::File::create(out).with_context(|| format!("create {out}"))?);
    w.write_all(b"family_id\tcopy_a\tcopy_b\ttid_a\ttid_b\tsd_span_held\tsd_exon_corr\tsd_core\tsd_core_identity\n")?;
    for k in keys {
        let (r, (a, b)) = (&res[k], k);
        writeln!(w, "{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{}", a.0, a.1, b.1, copies[*a].0, copies[*b].0, r.held as u8, r.corr, r.core as u8, if r.core { pyfloat(r.identity) } else { "NA".to_string() })?;
    }
    w.flush()?;
    println!(
        "sd_core pairs {} in {} families, of {} family copy pairs sharing a SEDEF pair (unusable CIGARs {bad})",
        res.values().filter(|r| r.core).count(),
        res.iter().filter(|(_, r)| r.core).map(|(k, _)| &k.0 .0).collect::<HashSet<_>>().len(),
        res.len()
    );
    Ok(())
}

type Pairs = HashMap<(String, String), (f64, f64)>;

/// copy_label.pairs: PAF lines -> {(a, b) sorted: (coverage of the shorter sequence, identity)} over every record of the pair.
fn paf_pairs<'a>(lines: impl Iterator<Item = &'a str>, key: impl Fn(&'a str) -> Option<&'a str>) -> Result<Pairs> {
    let mut recs: HashMap<(&str, &str), Vec<(Iv, i64, i64)>> = HashMap::new();
    let mut len: HashMap<&str, i64> = HashMap::new();
    for l in lines {
        let f: Vec<&str> = l.splitn(12, '\t').collect(); // the 11 fixed columns; the CIGAR is not split
        if f.len() < 11 {
            bail!("a PAF line with fewer than 11 columns: {l}");
        }
        let (Some(a), Some(b)) = (key(f[0]), key(f[5])) else { continue };
        if a == b {
            continue;
        }
        let n = |i: usize| int(f[i]);
        len.insert(a, n(1)?);
        len.insert(b, n(6)?);
        let span = if n(1)? <= n(6)? { (n(2)?, n(3)?) } else { (n(7)?, n(8)?) };
        recs.entry(if a <= b { (a, b) } else { (b, a) }).or_default().push((span, n(9)?, n(10)?));
    }
    let mut out = Pairs::new();
    for (k, r) in recs {
        let mut iv: Vec<Iv> = r.iter().map(|x| x.0).collect();
        iv.sort_unstable();
        let (mut c, mut end) = (0, -1);
        for (s, e) in iv {
            if e > end {
                c += e - s.max(end);
                end = e;
            }
        }
        let (m, a) = (r.iter().map(|x| x.1).sum::<i64>(), r.iter().map(|x| x.2).sum::<i64>());
        out.insert((k.0.to_string(), k.1.to_string()), ((c as f64 / len[k.0].min(len[k.1]) as f64).min(1.0), m as f64 / a.max(1) as f64));
    }
    Ok(out)
}

/// A locus's extra representatives are GENE.pK: the name without that ending.
fn locus_base(g: &str) -> &str {
    match g.rfind(".p") {
        Some(i) if g.len() > i + 2 && g[i + 2..].bytes().all(|c| c.is_ascii_digit()) => &g[..i],
        _ => g,
    }
}

type Label = (&'static str, String, (f64, f64), (f64, f64));
/// copy_label.label: members (gene, family) -> {gene: (label, partner, locus (cover, identity), transcript (cover, identity))}
fn copy_labels(members: &IndexMap<String, String>, g: &Pairs, t: &Pairs, cover: f64, identity: f64) -> HashMap<String, Label> {
    let mut fam: HashMap<&str, Vec<&str>> = HashMap::new();
    members.iter().for_each(|(m, f)| fam.entry(f).or_default().push(m));
    let like = |v: (f64, f64)| v.0 >= cover && v.1 >= identity;
    let mut out = HashMap::new();
    for m in fam.values() {
        for &x in m {
            let best = |d: &Pairs| {
                let mut b: Option<((f64, f64), &str)> = None; // alike first, then cover x identity, then the name
                for &o in m.iter().filter(|o| locus_base(o) != locus_base(x)) {
                    let v = d.get(&if x <= o { (x.to_string(), o.to_string()) } else { (o.to_string(), x.to_string()) }).copied().unwrap_or((0.0, 0.0));
                    if b.map_or(true, |(bv, bo)| (like(v), v.0 * v.1, o) > (like(bv), bv.0 * bv.1, bo)) {
                        b = Some((v, o));
                    }
                }
                b.unwrap_or(((0.0, 0.0), "."))
            };
            let (bg, bt) = (best(g), best(t));
            let (lg, lt) = (like(bg.0), like(bt.0));
            let label = if lg { if lt { "copy" } else { "copy_locus" } } else if lt { "copy_transcript" } else { "member" };
            out.insert(x.to_string(), (label, (if lg { bg.1 } else if lt { bt.1 } else { "." }).to_string(), bg.0, bt.0));
        }
    }
    out
}

/// Python's str() of a float, for the values a bar takes (0.8, 0.9, 1.0).
fn pyfloat(x: f64) -> String {
    if x.fract() == 0.0 && x.abs() < 1e16 { format!("{x:.1}") } else { format!("{x}") }
}

fn copy_label(p: &str, out: &str, cover: f64, identity: f64, threads: usize) -> Result<()> {
    let table = std::fs::read_to_string(format!("{p}.fam.copies.tsv")).with_context(|| format!("read {p}.fam.copies.tsv"))?;
    let mut rows = table.split('\n').filter(|l| !l.is_empty() || false).map(|l| l.split('\t').collect::<Vec<&str>>());
    let head = rows.next().context("an empty copy table")?;
    let col = |n: &str| head.iter().position(|c| *c == n).with_context(|| format!("{p}.fam.copies.tsv has no column {n}"));
    let (gene, family, chrom, start, end, idx) = (col("gene_id")?, col("family_id")?, col("chrom")?, col("locus_start")?, col("locus_end")?, col("copy_idx")?);
    let rows: Vec<Vec<&str>> = rows.collect();
    let width = [gene, family, chrom, start, end, idx].into_iter().max().unwrap();
    if let Some(r) = rows.iter().find(|r| r.len() <= width) {
        bail!("{p}.fam.copies.tsv: a short row: {}", r.join("\t"));
    }
    let (mut members, mut span, mut tx): (IndexMap<String, String>, HashMap<String, &str>, HashMap<String, &str>) = (IndexMap::new(), HashMap::new(), HashMap::new());
    for r in &rows {
        members.insert(r[gene].to_string(), r[family].to_string());
        for s in [int(r[start])?, int(r[start])? + 1] {
            span.entry(format!("{}:{s}-{}", r[chrom], r[end])).or_insert(r[gene]);
        }
        tx.insert(format!("{}|{}", r[family], r[idx]), r[gene]);
    }
    // minimap2 runs while the loci PAF (100 MB and more) is read
    let fa = format!("{p}.fam.copies.fa");
    let mm = std::process::Command::new("minimap2")
        .args(["-x", "asm20", "-c", "-X", "--eqx", "-t", &threads.to_string(), &fa, &fa])
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .context("start minimap2")?;
    let mm = std::thread::spawn(move || mm.wait_with_output());
    let gated = format!("{p}.fam.loci.gated.paf");
    let loci_paf = if std::path::Path::new(&gated).exists() { std::fs::read_to_string(&gated).with_context(|| format!("read {gated}"))? } else { String::new() };
    let g = paf_pairs(loci_paf.lines(), |n| span.get(n).copied());
    let mm = mm.join().expect("the minimap2 thread").context("wait for minimap2")?;
    let g = g?;
    if !mm.status.success() {
        let e = String::from_utf8_lossy(&mm.stderr);
        eprintln!("copy_label: minimap2 failed: {}", &e[e.len().saturating_sub(300)..]);
        std::process::exit(1);
    }
    let tx_paf = String::from_utf8(mm.stdout).context("minimap2 output is not UTF-8")?;
    let t = paf_pairs(tx_paf.lines(), |n| {
        let mut it = n.splitn(3, '|');
        let (a, b) = (it.next()?, it.next());
        tx.get(&match b { Some(b) => format!("{a}|{b}"), None => a.to_string() }).copied()
    })?;
    let labels = copy_labels(&members, &g, &t, cover, identity);
    let tmp = format!("{out}.tmp");
    let mut w = BufWriter::new(std::fs::File::create(&tmp).with_context(|| format!("create {tmp}"))?);
    w.write_all(b"gene_id\tfamily_id\tcopy_label\tpartner\tlocus_cover\tlocus_identity\ttranscript_cover\ttranscript_identity\n")?;
    for r in &rows {
        let (l, o, a, b) = &labels[r[gene]];
        writeln!(w, "{}\t{}\t{l}\t{o}\t{:.3}\t{:.4}\t{:.3}\t{:.4}", r[gene], members[r[gene]], a.0, a.1, b.0, b.1)?;
    }
    w.flush()?;
    drop(w);
    std::fs::rename(&tmp, out)?;
    let n = |k: &str| labels.values().filter(|v| v.0 == k).count();
    println!(
        "copy_label: {} members of {} families: copy {}, copy_locus {}, copy_transcript {}, member {} (a partner covering >= {} of the shorter at identity >= {}){} -> {out}",
        labels.len(),
        members.values().collect::<HashSet<_>>().len(),
        n("copy"),
        n("copy_locus"),
        n("copy_transcript"),
        n("member"),
        pyfloat(cover),
        pyfloat(identity),
        if g.is_empty() { "; no locus alignments found, transcript evidence only" } else { "" },
    );
    Ok(())
}

fn digits(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit())
}

/// gtf_exclude_bed.load_bed: chrom -> (starts, ends) of the merged elements, 1-based closed; abutting elements are one.
fn merged_bed(path: &str) -> Result<HashMap<String, (Vec<i64>, Vec<i64>)>> {
    let mut raw: HashMap<String, Vec<Iv>> = HashMap::new();
    each_line(path, false, |l, _| {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() >= 3 && digits(f[1]) && digits(f[2].trim()) {
            raw.entry(f[0].to_string()).or_default().push((int(f[1])? + 1, int(f[2])?));
        }
        Ok(())
    })?;
    Ok(raw
        .into_iter()
        .map(|(c, mut v)| {
            v.sort_unstable();
            let m = merge_exons(&v);
            (c, (m.iter().map(|x| x.0).collect(), m.iter().map(|x| x.1).collect()))
        })
        .collect())
}

/// Bases of [s, e] inside the merged elements.
fn bed_bases(bed: &HashMap<String, (Vec<i64>, Vec<i64>)>, chrom: &str, s: i64, e: i64) -> i64 {
    let Some((starts, ends)) = bed.get(chrom) else { return 0 };
    let (mut i, mut n) = (starts.partition_point(|x| *x <= s).saturating_sub(1), 0);
    while i < starts.len() && starts[i] <= e {
        n += (e.min(ends[i]) - s.max(starts[i]) + 1).max(0);
        i += 1;
    }
    n
}

fn exclude_bed(gtf: &str, bedpath: &str, out: &str, frac: f64) -> Result<()> {
    let bed = merged_bed(bedpath)?;
    let mut bases: HashMap<String, (i64, i64)> = HashMap::new(); // gene -> exon bases, of them inside the elements
    each_line(gtf, false, |l, _| {
        let f: Vec<&str> = l.splitn(10, '\t').collect();
        if f.len() < 9 || f[2] != "exon" {
            return Ok(());
        }
        let g = quoted(f[8], "gene_id \"").with_context(|| format!("{gtf}: an exon line without gene_id: {l}"))?;
        let (s, e) = (int(f[3])?, int(f[4])?);
        let b = bases.entry(g.to_string()).or_default();
        b.0 += e - s + 1;
        b.1 += bed_bases(&bed, f[0], s, e);
        Ok(())
    })?;
    let mut drop: Vec<&str> = bases.iter().filter(|(_, (tot, ins))| *ins as f64 >= frac * *tot as f64).map(|(g, _)| g.as_str()).collect();
    drop.sort_unstable();
    let set: HashSet<&str> = drop.iter().copied().collect();
    let mut w = BufWriter::new(std::fs::File::create(out).with_context(|| format!("write {out}"))?);
    each_line(gtf, false, |l, nl| {
        if !quoted(l, "gene_id \"").is_some_and(|g| set.contains(g)) {
            write!(w, "{l}{}", if nl { "\n" } else { "" })?;
        }
        Ok(())
    })?;
    w.flush()?;
    std::fs::write(format!("{out}.excluded.txt"), drop.iter().map(|g| format!("{g}\n")).collect::<String>())?;
    eprintln!("{} of {} genes dropped (>= {} of exon bases in {bedpath})", drop.len(), bases.len(), pyfloat(frac));
    Ok(())
}

fn annotated_families(copies: &str, annot: &str, majority: bool) -> Result<()> {
    let mut genes: HashMap<String, Vec<Iv>> = HashMap::new();
    each_line(annot, false, |l, _| {
        if l.starts_with('#') || l.starts_with("track") {
            return Ok(());
        }
        let f: Vec<&str> = l.split('\t').collect();
        // a BED is told by its columns (2-3 integers, not a GFF3 type in column 3), not by the file suffix
        if f.len() >= 3 && digits(f[1]) && digits(f[2]) {
            genes.entry(f[0].to_string()).or_default().push((int(f[1])? + 1, int(f[2])?));
        } else if f.len() >= 5 && f[2] == "gene" {
            genes.entry(f[0].to_string()).or_default().push((int(f[3])?, int(f[4])?));
        }
        Ok(())
    })?;
    // per contig: sorted starts and the furthest end so far
    let index: HashMap<&str, (Vec<i64>, Vec<i64>)> = genes
        .iter_mut()
        .map(|(c, v)| {
            v.sort_unstable();
            let mut cur = 0;
            (c.as_str(), (v.iter().map(|x| x.0).collect(), v.iter().map(|x| { cur = cur.max(x.1); cur }).collect()))
        })
        .collect();
    let hit = |c: &str, a: i64, b: i64| index.get(c).is_some_and(|(starts, maxend)| { let i = starts.partition_point(|x| *x <= b); i > 0 && maxend[i - 1] >= a });
    let mut fams: IndexMap<String, (u64, u64)> = IndexMap::new(); // family -> copies, of them with a hit
    let mut chroms: HashSet<String> = HashSet::new();
    let (mut first, mut width, mut col) = (true, 0, [0usize; 4]);
    each_line(copies, false, |l, _| {
        let f: Vec<&str> = l.split('\t').collect();
        if first {
            first = false;
            width = f.len();
            for (i, n) in ["family_id", "chrom", "start", "end"].iter().enumerate() {
                col[i] = f.iter().rposition(|x| x == n).with_context(|| format!("{copies} has no column {n}"))?;
            }
            return Ok(());
        }
        if f.len() < width {
            return Ok(());
        }
        chroms.insert(f[col[1]].to_string());
        // copies.tsv is 0-based half-open: its first base is start + 1 in the 1-based closed intervals above
        let h = hit(f[col[1]], int(f[col[2]])? + 1, int(f[col[3]])?);
        let e = fams.entry(f[col[0]].to_string()).or_default();
        e.0 += 1;
        e.1 += h as u64;
        Ok(())
    })?;
    let first3 = |mut v: Vec<&str>| { v.sort_unstable(); format!("[{}]", v.iter().take(3).map(|x| format!("'{x}'")).collect::<Vec<_>>().join(", ")) };
    // a different contig naming, or an annotation of another genome, would list EVERY family as unannotated
    if !chroms.is_empty() && !chroms.iter().any(|c| genes.contains_key(c)) {
        eprintln!("[annotated_families] ERROR: no copy contig ({}) is in {annot} ({}): wrong genome or naming", first3(chroms.iter().map(|x| x.as_str()).collect()), first3(genes.keys().map(|x| x.as_str()).collect()));
        std::process::exit(2);
    }
    let annotated = fams.values().filter(|x| x.1 > 0).count();
    if !fams.is_empty() && annotated == 0 {
        eprintln!("[annotated_families] WARNING: none of {} families overlaps an element of {annot}", fams.len());
    }
    let stdout = std::io::stdout();
    let (mut w, mut listed) = (BufWriter::new(stdout.lock()), 0);
    for (fid, (all, with)) in &fams {
        if if majority { 2 * with > *all } else { *with == 0 } {
            listed += 1;
            writeln!(w, "{fid}")?;
        }
    }
    w.flush()?;
    eprintln!("[annotated_families] {} families, {annotated} with a hit, {listed} listed ({})", fams.len(), if majority { "majority-in" } else { "no hit" });
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    fn gz(p: &str, s: &str) {
        let mut w = flate2::write::GzEncoder::new(fs::File::create(p).unwrap(), flate2::Compression::default());
        w.write_all(s.as_bytes()).unwrap();
        w.finish().unwrap();
    }

    fn rows(p: &str) -> HashMap<String, Vec<String>> {
        fs::read_to_string(p).unwrap().lines().map(|l| l.split('\t').map(str::to_string).collect::<Vec<_>>()).map(|f| (f[0].clone(), f[1..].to_vec())).collect()
    }

    /// The cases of `tools/merged_counts.py --selftest`.
    #[test]
    fn merged_counts_follow_the_script() {
        let d = tempfile::tempdir().unwrap();
        let p = |x: &str| d.path().join(x).to_str().unwrap().to_string();
        let (g, t, c, a, o) = (p("g.gtf"), p("t.tsv.gz"), p("c.tsv.gz"), p("a.gtf"), p("o.tsv"));
        let ex = |s: i64, e: i64, gid: &str, kind: &str, tx: &str| format!("c\tx\t{kind}\t{s}\t{e}\t.\t+\t.\tgene_id \"{gid}\"; transcript_id \"{gid}.{tx}\";\n");
        fs::write(&g, [("L1", 100), ("L2", 1000), ("L3", 2000), ("L4", 3000)].iter().flat_map(|&(i, s)| ["transcript", "exon"].map(|k| ex(s, s + 99, i, k, "1"))).collect::<String>()).unwrap();
        let an = |v: &[(&str, i64, i64)]| v.iter().map(|(n, s, e)| format!("c\ta\texon\t{s}\t{e}\t.\t+\t.\tgene_id \"{n}\"; gene_name \"{n}\"; transcript_id \"{n}.t\";\n")).collect::<String>();
        fs::write(&a, an(&[("A", 100, 199), ("B", 1000, 1099), ("B", 2000, 2099)])).unwrap();
        let pairs = [("r1", "L1"), ("r1", "L2"), ("r2", "L1"), ("r2", "L2"), ("r3", "L2"), ("r3", "L3"), ("r4", "L4"), ("r4", "outside"), ("r5", "outside")];
        gz(&t, &format!("#x\nread\tlocus\tgap\tbest_ms\n{}", pairs.iter().map(|(r, l)| format!("{r}\t{l}\t0\t9\n")).collect::<String>()));
        gz(&c, "read\tclass\tprimary_locus\tidentical_loci\tdifferent_loci\nr1\tshared\tL1\tL2\t.\nr2\tcontested\tL1\t.\tL2\nr3\tshared\tL2\tL3\t.\n");
        fs::write(format!("{t}.placed.tsv"), "locus\treads_placed_alone\nL1\t5\nL3\t2\nL4\t1\noutside\t7\n").unwrap();
        merged_table(&g, &t, &c, &o, Some(&a)).unwrap();
        let r = rows(&o);
        assert_eq!(r["A"], ["1", "6", "1", "L1", "yes"]); // the contested read stays with its primary
        assert_eq!(r["A--B"], ["2", "1", "0", "L1,L2", "yes"]);
        assert_eq!(r["B"], ["1", "3", "0", "L2,L3", "yes"]); // two loci of one gene
        assert_eq!(r["L4"], ["1", "2", "0", "L4", "no"]); // unnamed locus
        merged_table(&g, &t, &c, &p("o2"), None).unwrap();
        let s = fs::read_to_string(p("o2")).unwrap();
        assert!(s.contains("L1--L2\t2\t1\t0") && !s.contains("\tyes\n"));
        merged_join(&p("j"), &[format!("x={o}"), format!("y={o}")]).unwrap();
        assert_eq!(fs::read_to_string(p("j")).unwrap(), "feature\tx\ty\nA\t6\t6\nA--B\t1\t1\nB\t3\t3\n");
        // a table with the column `primary`: rX's primary is on no locus (counted nowhere), rY's primary is on L1
        gz(&t, "#x\nread\tlocus\tgap\tbest_ms\tprimary\nrX\toutside\t0\t9\t1\nrX\tL4\t7\t9\t0\nrY\tL1\t15\t9\t1\nrY\tL4\t0\t9\t0\n");
        gz(&c, "read\tclass\tprimary_locus\tidentical_loci\tdifferent_loci\n");
        merged_table(&g, &t, &c, &p("o3"), None).unwrap();
        let r = rows(&p("o3"));
        assert_eq!((r["L1"][1].as_str(), r["L4"][1].as_str()), ("6", "1"));
        // a locus is named by its exon union: a 100-base exon in three transcripts (A) does not outweigh one 250-base exon (B)
        fs::write(&g, format!("c\tx\ttranscript\t100\t1249\t.\t+\t.\tgene_id \"L\";\n{}{}", (0..3).map(|i| ex(100, 199, "L", "exon", &i.to_string())).collect::<String>(), ex(1000, 1249, "L", "exon", "1"))).unwrap();
        fs::write(&a, an(&[("A", 100, 199), ("B", 1000, 1249)])).unwrap();
        assert_eq!(locus_names(&g, &a).unwrap(), IndexMap::from([("L".to_string(), "B".to_string())]));
    }

    /// The cases of `tools/locus_reps.py --selftest`: host gene H with a nested gene N in its intron and a readthrough R.
    #[test]
    fn locus_representatives_follow_the_script() {
        let mk = |v: &[(&str, &[Iv], f64)]| v.iter().map(|(t, e, r)| (t.to_string(), (e.to_vec(), *r))).collect::<Tx>();
        let mut tx = mk(&[("H1", &[(0, 100), (900, 1000)], 9.0), ("H2", &[(0, 100), (850, 1000)], 3.0), ("N1", &[(400, 500)], 4.0), ("R", &[(0, 100), (400, 500), (900, 1000)], 20.0), ("N0", &[(420, 480)], 1.0)]);
        assert_eq!(reps(&tx).unwrap(), ["R"]); // the readthrough overlaps both: one representative
        tx.shift_remove("R");
        assert_eq!(reps(&tx).unwrap(), ["H1", "N1"]); // the nested gene gets its own; 1-read N0 is never one
        assert_eq!(rep_groups(&tx, false).unwrap().0, [vec!["H1", "H2"], vec!["N0", "N1"]]);
        tx.insert("R2".to_string(), (vec![(50, 100), (400, 450)], 1.0));
        assert_eq!(rep_groups(&tx, false).unwrap().0[0], ["H1", "H2", "R2"]); // R2 joins H's group
        assert_eq!(rep_groups(&tx, true).unwrap(), (vec![vec!["H1", "H2"], vec!["N0", "N1"]], vec!["R2"]));
    }

    /// The cases of `bench/denovo_eval/sdcore.py --selftest`.
    #[test]
    fn sd_core_follows_the_script() {
        let k = |f: &str, i: &str| (f.to_string(), i.to_string());
        let cop: HashMap<CopyKey, (String, String, Vec<Iv>)> = [
            (k("F", "0"), ("a".to_string(), "c1".to_string(), vec![(100, 200), (300, 400)])),
            (k("F", "1"), ("b".to_string(), "c2".to_string(), vec![(1100, 1200), (1300, 1400)])),
            (k("F", "2"), ("c".to_string(), "c2".to_string(), vec![(1500, 1600)])),
            (k("G", "0"), ("d".to_string(), "c2".to_string(), vec![(1100, 1200)])),
        ]
        .into_iter()
        .collect();
        let row = |s1: i64, e1: i64, s2: i64, e2: i64, cg: &str| {
            let mut f: Vec<String> = ["c1", &s1.to_string(), &e1.to_string(), "c2", &s2.to_string(), &e2.to_string(), "S", "1", "+", "+"].iter().map(|x| x.to_string()).collect();
            f.extend(vec!["x".to_string(); 10]);
            f.push("0.99".to_string());
            f.extend(vec!["x".to_string(); 11]);
            f.extend([cg.to_string(), "0.9".to_string()]);
            f.join("\t")
        };
        let (f0, f1, f2, g0) = (k("F", "0"), k("F", "1"), k("F", "2"), k("G", "0"));
        let (res, bad) = sd_label(&cop, [row(0, 700, 1000, 1700, "700M")].into_iter()).unwrap();
        let r = &res[&(&f0, &f1)];
        assert!(bad == 0 && r.held && r.corr == 1.0 && r.identity == 0.99 && r.core); // counterpart: held and exon-matched
        let r = &res[&(&f0, &f2)];
        assert!(r.corr == 0.0 && r.identity == 0.0 && !r.core && !res.contains_key(&(&f0, &g0))); // same SD, other position; other family
        let (res, _) = sd_label(&cop, [row(0, 700, 1040, 1740, "700M")].into_iter()).unwrap(); // shifted 40 bp: 60 of 100 exon bases match
        assert_eq!(res[&(&f0, &f1)].corr, 0.6);
        assert!(whole_cigar("12M3I4=") && !whole_cigar("12M3") && !whole_cigar("0.99") && !whole_cigar(""));
        assert_eq!(aligned_blocks(0, 10, 100, 108, true, "4M2D4M", b'D'), Some(vec![(0, 4, 107), (6, 10, 103)]));
    }

    /// The cases of `tools/copy_label.py --selftest`.
    #[test]
    fn copy_labels_follow_the_script() {
        let paf = |q: &str, ql: i64, qs: i64, qe: i64, t: &str, tl: i64, ts: i64, te: i64, m: i64, a: i64| format!("{q}\t{ql}\t{qs}\t{qe}\t+\t{t}\t{tl}\t{ts}\t{te}\t{m}\t{a}\t60");
        let lines = [paf("A", 1000, 0, 500, "B", 2000, 0, 500, 495, 500), paf("A", 1000, 400, 1000, "B", 2000, 900, 1500, 590, 600), paf("C", 300, 0, 100, "A", 1000, 0, 100, 99, 100)];
        let g = paf_pairs(lines.iter().map(String::as_str), Some).unwrap();
        let k = |a: &str, b: &str| (a.to_string(), b.to_string());
        assert_eq!(g[&k("A", "B")], (1.0, 1085.0 / 1100.0)); // overlapping pieces counted once
        assert!((g[&k("A", "C")].0 - 100.0 / 300.0).abs() < 1e-9); // the shorter is the base
        let mem: IndexMap<String, String> = ["A", "B", "C", "D", "E.p1", "E.p2"].iter().map(|x| (x.to_string(), "f".to_string())).collect();
        let t: Pairs = [(k("A", "B"), (0.9, 0.95)), (k("C", "D"), (0.95, 0.99)), (k("E.p1", "E.p2"), (1.0, 1.0))].into_iter().collect();
        let l = copy_labels(&mem, &g, &t, 0.8, 0.90);
        assert!(l["A"].0 == "copy" && l["A"].1 == "B" && l["B"].0 == "copy" && l["C"].0 == "copy_transcript" && l["C"].1 == "D" && l["E.p1"].0 == "member"); // pieces of one locus are not partners
        assert!(copy_labels(&mem, &g, &Pairs::new(), 0.8, 0.90)["A"].0 == "copy_locus" && copy_labels(&mem, &g, &t, 0.8, 0.99)["A"].0 == "member");
        assert_eq!((locus_base("G.p12"), locus_base("G.p"), locus_base("G.px"), pyfloat(0.9), pyfloat(1.0)), ("G", "G.p", "G.px", "0.9".to_string(), "1.0".to_string()));
    }

    #[test]
    fn attributes_as_the_script_reads_them() {
        let (gtf, a) = attrs("gene_id \"A\"; level 2; tag \"x\"; tag \"y\";");
        assert!(gtf && get(&a, "gene_id") == Some("A") && get(&a, "tag") == Some("y") && get(&a, "level").is_none());
        let (gtf, a) = attrs("gene_id \"A\"\"B\"; odd \"q"); // an empty key and an open quote: the regular expression's reading
        assert!(gtf && a == [("gene_id", "A")], "{a:?}");
        let (gtf, a) = attrs("ID=rna-X;Parent=gene-G,gene-H;Name=n=1");
        assert!(!gtf && get(&a, "Parent") == Some("gene-G,gene-H") && get(&a, "Name") == Some("n=1"));
        assert_eq!(quoted("transcript_id \"\"; transcript_id \"t1\";", "transcript_id \""), Some("t1"));
        assert_eq!(strands("."), ["+", "-"]);
        assert_eq!(strands("+"), ["+"]);
    }

    #[test]
    fn names_from_a_gff_and_a_gtf() {
        let d = tempfile::tempdir().unwrap();
        let p = |x: &str| d.path().join(x).to_str().unwrap().to_string();
        fs::write(p("a.gff"), "##gff\nc\tr\tgene\t100\t900\t.\t+\t.\tID=gene-G1;Name=G1\nc\tr\tmRNA\t100\t900\t.\t+\t.\tID=rna-T1;Parent=gene-G1\n\
c\tr\texon\t100\t200\t.\t+\t.\tID=e1;Parent=rna-T1\nc\tr\texon\t300\t400\t.\t+\t.\tID=e2;Parent=rna-T1\nc\tr\tgene\t350\t900\t.\t+\t.\tID=gene-G2;Name=G2\nc\tr\texon\t350\t900\t.\t+\t.\tID=e3;Parent=gene-G2\n").unwrap();
        let ex = |t: &str, s: i64, e: i64, st: &str| format!("c\tx\texon\t{s}\t{e}\t.\t{st}\t.\tgene_id \"g\"; transcript_id \"{t}\";\n");
        fs::write(p("in.gtf"), format!("# head\nc\tx\ttranscript\t100\t400\t.\t+\t.\tgene_id \"g\"; transcript_id \"m1\";\n{}{}{}{}{}", ex("m1", 100, 200, "+"), ex("m1", 300, 400, "+"), ex("m2", 380, 500, "."), ex("m3", 100, 150, "-"), ex("m4", 5000, 5100, "+").trim_end())).unwrap();
        gtf_names(&p("a.gff"), &p("in.gtf"), &p("out.gtf")).unwrap();
        let o = fs::read_to_string(p("out.gtf")).unwrap();
        let l: Vec<&str> = o.split('\n').collect();
        assert_eq!(l[0], "# head");
        assert!(l[1].ends_with("transcript_id \"m1\"; ref_gene_name \"G1\"; ref_gene_id \"G1\"; ref_transcript_id \"T1\"; ref_match \"exact\"; ref_genes \"G1,G2\";"), "{}", l[1]);
        assert!(l[4].ends_with("ref_gene_name \"G2\"; ref_gene_id \"G2\"; ref_match \"overlap\"; ref_genes \"G1,G2\";"), "{}", l[4]); // '.' strand: both strands, G2 shares more
        assert!(l[5].ends_with("transcript_id \"m3\";") && l[6].ends_with("transcript_id \"m4\";") && l.len() == 7, "{l:?}"); // other strand; outside; no line end added
    }

    #[test]
    fn exclude_bed_and_annotated_families_follow_the_scripts() {
        // the case of tools/gtf_exclude_bed.py --selftest
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str| d.path().join(n).to_str().unwrap().to_string();
        fs::write(p("b.bed"), "c\t10\t20\nc\t15\t30\nc\t100\t110\n").unwrap();
        let bed = merged_bed(&p("b.bed")).unwrap();
        assert_eq!(bed["c"], (vec![11, 101], vec![30, 110]));
        assert_eq!((bed_bases(&bed, "c", 1, 15), bed_bases(&bed, "c", 25, 105), bed_bases(&bed, "x", 1, 9)), (5, 11, 0));
        let ex = |a: i64, b: i64, g: &str| format!("c\tr\texon\t{a}\t{b}\t.\t+\t.\tgene_id \"{g}\"; transcript_id \"t\";\n");
        fs::write(p("g.gtf"), format!("#h\n{}{}{}{}", ex(11, 20, "in"), ex(1, 20, "half"), ex(1, 19, "out"), ex(40, 50, "out"))).unwrap();
        exclude_bed(&p("g.gtf"), &p("b.bed"), &p("o.gtf"), 0.5).unwrap();
        assert_eq!(fs::read_to_string(p("o.gtf")).unwrap(), format!("#h\n{}{}", ex(1, 19, "out"), ex(40, 50, "out")));
        assert_eq!(fs::read_to_string(p("o.gtf.excluded.txt")).unwrap(), "half\nin\n");
    }
}
