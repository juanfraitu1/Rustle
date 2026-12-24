//! `graph stage PREFIX.fam GENOME.fa ASSEMBLY.gtf OUT_DIR` (registers 2249, 2569): per family of a `families` output one graph of
//! its copies' loci with the transcripts of ASSEMBLY.gtf inside them (build.rs), then g2g and g2s (compare.rs);
//! OUT_DIR/FAMILY/g2s.genome.gtf = the carried chains in genome coordinates; OUT_DIR/summary.tsv, one line per family.
//! Environment, all opt-in:
//!   RUSTLE_GRAPHCMP_VCF=PREFIX.hap.vcf   each copy's two haplotypes ride on the graph as paths HAP1#COPY / HAP2#COPY. The tables stay
//!     byte-identical; junctions.tsv keeps every call, its node ids move where a haplotype base splits a node.
//!   RUSTLE_GRAPHCMP_PLACED=PREFIX.placed   each sequence of stage `placed` is a path PLACED#PLACED_i, tied by a minimap2 --eqx
//!     alignment to the copy holding >= half of the locus it was cut from.
//!   RUSTLE_GRAPH_SITES=1 (with the VCF)   FAMILY/sites.tsv: every site PSV / ALLELE / MIXED; with RUSTLE_GRAPHCMP_PANEL=DIR
//!     (products of `graph panel sites` on this genome) FAMILY/family.panel_sites.tsv: per haplotype site the panel sequences on the
//!     copy's own base, on the sample's base and on a control base. The graph is not touched.
//!   RUSTLE_GRAPH_JOBS, RUSTLE_GRAPH_TIMEOUT   families side by side; the time limit of one tool call.
use super::build::{add_haplotypes, build, frame, locus, put_locus, read_phased, Assembly, Loci, Place, Store};
use super::compare::{self, cigar, Graph, Iv, Mode};
use super::{complement, each, gfa, jobs, need, sh, sites, Site, SiteKind};
use anyhow::{bail, Context, Result};
use indexmap::IndexMap;
use rustle::genome::IndexedFasta;
use rustle::{int, quoted, read_text};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

#[derive(clap::Args)]
pub struct Args {
    /// PREFIX.fam of a `families` run (reads PREFIX.fam.copies.tsv)
    fam: String,
    genome: String,
    gtf: String,
    out_dir: String,
    /// Loci without transcripts to add, e.g. copies found in the genome: family, name, contig, start, end, strand (1-based)
    #[arg(long)]
    extra: Option<String>,
    /// PREFIX.fam.unspliced.tsv: its members join their parent's graph exon by exon (retro.tsv), not by their DNA alignment
    #[arg(long)]
    retro: Option<String>,
    #[arg(long, value_delimiter = ',')]
    only: Vec<String>,
    /// Larger families are listed as skipped (the pair alignments grow with the square)
    #[arg(long, default_value_t = 200)]
    max_copies: usize,
    #[command(flatten)]
    mode: Mode,
}

type Families = IndexMap<String, IndexMap<String, Place>>; // family -> copy name -> its locus

/// Rows of a table with a header line; a missing column is empty.
fn table(p: &str) -> Result<Vec<HashMap<String, String>>> {
    let text = read_text(p)?;
    let mut l = text.lines();
    let head: Vec<&str> = l.next().unwrap_or("").split('\t').collect();
    Ok(l.filter(|l| !l.is_empty()).map(|l| head.iter().map(|h| h.to_string()).zip(l.split('\t').map(String::from)).collect()).collect())
}

/// A copy's locus in a row of PREFIX.fam.copies.tsv: (family, FAMILY.i, place).
pub fn copy_row(r: &HashMap<String, String>) -> Result<(&str, String, Place)> {
    let v = |k: &str| r.get(k).map(|s| s.as_str()).filter(|s| !s.is_empty());
    let need = |k: &str| v(k).with_context(|| format!("the copies table has no {k}"));
    let either = |a: &str, b: &str| v(a).map_or_else(|| need(b), Ok);
    let place = Place { contig: need("chrom")?.into(), strand: need("strand")?.into(), start: int(either("locus_start", "start")?)? - 1, end: int(either("locus_end", "end")?)? };
    let f = need("family_id")?;
    Ok((f, format!("{f}.{}", need("copy_idx")?), place))
}

pub fn run(a: Args) -> Result<()> {
    need(&["minimap2", "seqwish", "vg"]).context("graph stage")?;
    let env = |k: &str| std::env::var(k).ok().filter(|v| !v.is_empty());
    let copies = table(&format!("{}.copies.tsv", a.fam))?;
    let mut fams = Families::new();
    for r in &copies {
        let (f, n, p) = copy_row(r)?;
        fams.entry(f.into()).or_default().insert(n, p);
    }
    if let Some(p) = &a.extra {
        for l in read_text(p)?.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() < 6 {
                bail!("{p}: six columns expected: {l}");
            }
            if let Some(m) = fams.get_mut(f[0]) {
                m.insert(f[1].into(), Place { contig: f[2].into(), strand: f[5].into(), start: int(f[3])? - 1, end: int(f[4])? });
            }
        }
    }
    let kids = a.retro.as_ref().map(|r| add_unspliced(&mut fams, &copies, r, &a.gtf)).transpose()?.unwrap_or_default();
    let (fa, asm) = (IndexedFasta::open(&a.genome).with_context(|| format!("open {}", a.genome))?, Assembly::read(&a.gtf)?);
    std::fs::create_dir_all(&a.out_dir).with_context(|| format!("create {}", a.out_dir))?;
    let vcf = env("RUSTLE_GRAPHCMP_VCF").map(|p| read_phased(&p)).transpose()?;
    let placed = env("RUSTLE_GRAPHCMP_PLACED").map(|p| placed_by_copy(&p, &fams)).transpose()?.unwrap_or_default();
    let panel = env("RUSTLE_GRAPHCMP_PANEL").map(|d| Panel::load(&d)).transpose()?;
    let classes = vcf.is_some() && rustle::env_on("RUSTLE_GRAPH_SITES");

    let one = |f: &String| -> Result<Vec<String>> {
        let d = format!("{}/{f}", a.out_dir);
        let (mut loci, mut at, mut store) = (Loci::new(), IndexMap::new(), Store::default());
        for (n, p) in &fams[f] {
            let p = frame(&fa, &p.contig, &p.strand, p.start, p.end)?;
            loci.insert(n.clone(), locus(&fa, &p, asm.inside(&p))?);
            at.insert(n.as_str(), p);
        }
        if let Some(v) = &vcf {
            for (n, l) in &loci {
                add_haplotypes(&mut store, n, &l.seq, &at[n.as_str()], v, '#', true)?;
            }
        }
        for (n, l) in &loci {
            for (name, q) in placed.get(n).into_iter().flatten() {
                if let Some(tie) = placed_tie(&d, name, q, n, &l.seq)? {
                    store.seqs.insert(name.clone(), q.clone());
                    store.ties.push(tie);
                }
            }
        }
        // what fails here (a tool, its time limit) costs the family its graph, not the run
        let built = (|| -> Result<Graph> {
            let mut links = String::new();
            for (parent, members) in kids.get(f).into_iter().flatten() {
                links += &retro_links(&d, &loci, parent, members)?;
            }
            let g = build(&d, &loci, &links, &store)?.graph;
            if let Some(k) = kids.get(f) {
                let rows = k.iter().map(|(parent, members)| retro_followed(&d, parent, members)).collect::<Result<Vec<_>>>()?.concat();
                compare::write(&format!("{d}/retro.tsv"), "member\tparent\tjunctions_followed\tjunctions_of_that_transcript\tbest_transcripts\tn_best", &rows)?;
            }
            if classes {
                let text = read_text(&format!("{d}/graph.gfa"))?; // `vg rna -r` keeps only copies + transcripts: haplotypes live here
                let x = gfa(&text)?;
                let rows = sites(&x, &loci.keys().map(|k| k.as_str()).collect(), &format!("{d}/sites.tsv"))?;
                if let Some(p) = &panel {
                    p.write_sites(&d, &x, &rows, &at)?;
                }
            }
            Ok(g)
        })();
        let g = match built {
            Ok(g) if a.mode == Mode::default() => g,
            Ok(_) => Graph::open(&d, a.mode)?,
            Err(e) => return Ok(vec![f.clone(), loci.len().to_string(), format!("failed: {}", e.to_string().chars().take(80).collect::<String>())]),
        };
        let gg = compare::g2g(&g);
        compare::write(&format!("{d}/g2g.tsv"), compare::G2G, &gg)?;
        let (gs, models, _) = compare::g2s(&g, None, false)?;
        compare::write(&format!("{d}/g2s.tsv"), compare::G2S, &gs)?;
        let mut s = String::new();
        for (t, n, src, can, ex) in &models {
            let p = &at[t.as_str()];
            for (x, y) in p.to_genome(ex) {
                s += &format!("{}\tgraph_compare\texon\t{}\t{y}\t.\t{}\t.\ttranscript_id \"{n}\"; family \"{f}\"; carried_from \"{src}\"; canonical \"{}\";\n", p.contig, x + 1, p.strand, *can as u8);
            }
        }
        std::fs::write(format!("{d}/g2s.genome.gtf"), s)?;
        let mut best: IndexMap<&str, &Vec<String>> = IndexMap::new(); // copy -> its row with the nearest copy
        for r in &gg {
            let b = best.entry(&r[0]).or_insert(r);
            let share = |r: &[String]| r[2].parse::<f64>().unwrap_or(0.0);
            if (share(r), &r[1]) > (share(b), &b[1]) {
                *b = r;
            }
        }
        let num = |s: &str| int(s).unwrap_or(0);
        let silent: Vec<i64> = gs.iter().filter(|r| r[1] == "0").map(|r| num(&r[5])).collect();
        let sums = [g.spliced.len() as i64, best.values().map(|r| num(&r[4])).sum(), best.values().map(|r| num(&r[5])).sum(), silent.len() as i64, silent.iter().filter(|n| **n > 0).count() as i64, silent.iter().sum()];
        Ok([f.clone(), g.copies.len().to_string(), "ok".into()].into_iter().chain(sums.map(|n| n.to_string())).collect())
    };
    let mut todo: Vec<&String> = fams.iter().filter(|(f, m)| (a.only.is_empty() || a.only.contains(f)) && m.len() >= 2).map(|x| x.0).collect();
    todo.sort_by_key(|f| (f.chars().count(), *f));
    let mut run: Vec<String> = todo.iter().filter(|f| fams[**f].len() <= a.max_copies).map(|f| f.to_string()).collect();
    run.sort_by_key(|f| std::cmp::Reverse(fams[f].len())); // largest first: they are the tail
    let got: HashMap<&String, Vec<String>> = run.iter().zip(each(&run, jobs(), one)?).collect();
    let rows: Vec<Vec<String>> = todo.iter().map(|f| got.get(*f).cloned().unwrap_or_else(|| vec![f.to_string(), fams[*f].len().to_string(), "skipped: above --max-copies".into()])).collect();
    let summary = format!("{}/summary.tsv", a.out_dir);
    compare::write(&summary, "family\tcopies\tstatus\tspliced\tjunctions_carried_to_nearest\tnearest_uses\tsilent\tsilent_with_carried\tjunctions_carried_to_silent", &rows)?;
    let ok: Vec<&Vec<String>> = rows.iter().filter(|r| r[2] == "ok").collect();
    let sum = |i: usize| ok.iter().map(|r| int(&r[i]).unwrap_or(0)).sum::<i64>();
    let (carried, used) = (sum(4), sum(5));
    let share = if carried > 0 { format!(" ({:.3})", used as f64 / carried as f64) } else { String::new() };
    println!(
        "{} family graphs ({} skipped or failed); nearest spliced copy uses {used} of {carried} carried junctions{share}; {} of {} silent copies receive junctions -> {summary}",
        ok.len(), rows.len() - ok.len(), sum(7), sum(6)
    );
    Ok(())
}

// ---------- --retro: unspliced members tied to their parent exon by exon ----------

type Kids = HashMap<String, BTreeMap<String, Vec<String>>>; // family -> parent -> its unspliced members

/// The unspliced members of PREFIX.fam.unspliced.tsv added to their parent's family (a parent without a family founds UM_GENE).
fn add_unspliced(fams: &mut Families, copies: &[HashMap<String, String>], retro: &str, gtf: &str) -> Result<Kids> {
    let mut name_of: BTreeMap<String, (String, String)> = BTreeMap::new();
    for r in copies {
        let (f, n, _) = copy_row(r)?;
        name_of.insert(r["gene_id"].clone(), (f.into(), n));
    }
    // a locus split into GENE.pK pieces keeps no row of its own: its first piece names its family
    for (g, v) in name_of.clone() {
        if let Some((whole, k)) = g.rsplit_once(".p") {
            if !k.is_empty() && k.bytes().all(|b| b.is_ascii_digit()) {
                name_of.entry(whole.into()).or_insert(v);
            }
        }
    }
    let mut span: HashMap<String, Place> = HashMap::new();
    for l in read_text(gtf)?.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            let g = quoted(f[8], "gene_id \"").with_context(|| format!("{gtf}: an exon without gene_id: {l}"))?;
            let (s, e) = (int(f[3])? - 1, int(f[4])?);
            let p = span.entry(g.into()).or_insert_with(|| Place { contig: f[0].into(), strand: f[6].into(), start: s, end: e });
            (p.start, p.end) = (p.start.min(s), p.end.max(e));
        }
    }
    let mut kids = Kids::new();
    for r in table(retro)? {
        let (u, s) = (&r["unspliced_locus"], &r["spliced_locus"]);
        let (Some(pu), Some(ps)) = (span.get(u), span.get(s)) else { continue };
        let (f, parent) = name_of.get(s).cloned().unwrap_or_else(|| (format!("UM_{s}"), s.clone()));
        let member = name_of.get(u).filter(|x| x.0 == f).map_or(u, |x| &x.1).clone();
        let m = fams.entry(f.clone()).or_default();
        m.entry(parent.clone()).or_insert_with(|| ps.clone());
        m.entry(member.clone()).or_insert_with(|| pu.clone());
        kids.entry(f).or_default().entry(parent).or_default().push(member);
    }
    Ok(kids)
}

/// PAF lines for seqwish: each unspliced member against the JOINED EXONS of the parent transcript it spans most junctions of
/// (minimap2 asm20), written exon by exon in the parent locus's coordinates, so the member's path follows the parent's
/// junctions; its DNA alignment would run past each exon's end into the intron.
fn retro_links(dir: &str, loci: &Loci, parent: &str, members: &[String]) -> Result<String> {
    let seq = &loci[parent].seq;
    let tx: IndexMap<&str, &Vec<Iv>> = loci[parent].tx.iter().filter(|(_, ex)| ex.len() > 1).map(|(t, ex)| (t.as_str(), ex)).collect();
    if tx.is_empty() {
        return Ok(String::new());
    }
    std::fs::create_dir_all(dir)?;
    let target = format!("{dir}/retro.t.fa");
    std::fs::write(&target, tx.iter().map(|(t, ex)| format!(">{t}\n{}\n", ex.iter().map(|(a, b)| &seq[*a as usize..*b as usize]).collect::<String>())).collect::<String>())?;
    let q: String = members.iter().map(|m| format!(">{m}\n{}\n", loci[m].seq)).collect();
    let paf = sh(&["minimap2", "-c", "-x", "asm20", "-N", "50", &target, "-"], None, Some(&q));
    let _ = std::fs::remove_file(&target);
    let paf = paf?;
    let mut best: IndexMap<&str, ((usize, i64), Vec<&str>)> = IndexMap::new();
    for l in paf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let (ts, te) = (int(f[7])?, int(f[8])?);
        let ends = tx[f[5]].iter().scan(0, |x, (a, b)| { *x += b - a; Some(*x) }).take(tx[f[5]].len() - 1);
        let key = (ends.filter(|j| ts <= j - 15 && te >= j + 15).count(), int(f[9])?);
        if best.get(f[0]).is_none_or(|b| key > b.0) {
            best.insert(f[0], (key, f));
        }
    }
    let mut out = String::new();
    for (m, (_, f)) in &best {
        let (qs, qe, mut t, mut q) = (int(f[2])?, int(f[3])?, int(f[7])?, 0); // q = offset in the aligned query, in alignment order
        let mut x = 0;
        let bounds: Vec<(i64, i64, i64)> = tx[f[5]].iter().map(|(a, b)| { x += b - a; (x - (b - a), x, *a) }).collect();
        let mut pieces: BTreeMap<usize, Vec<(u8, i64, i64, i64)>> = BTreeMap::new(); // exon -> [(op, n, offset in the joined exons, q offset)]
        for (mut n, op) in cigar(f)? {
            while n > 0 {
                let i = bounds.iter().position(|b| b.0 <= t && t < b.1).unwrap_or(bounds.len() - 1);
                let step = if op == b'I' { n } else { n.min(bounds[i].1 - t) };
                if step <= 0 {
                    bail!("an alignment of {m} runs past the end of {}", f[5]);
                }
                pieces.entry(i).or_default().push((op, step, t, q));
                n -= step;
                t += if op == b'I' { 0 } else { step };
                q += if op == b'D' { 0 } else { step };
            }
        }
        for (i, ops) in &pieces {
            let base = |x: &(u8, i64, i64, i64)| !matches!(x.0, b'I' | b'D');
            let (Some(first), Some(last)) = (ops.iter().position(base), ops.iter().rposition(base)) else { continue };
            let ops = &ops[first..=last];
            let nm: i64 = ops.iter().filter(|x| matches!(x.0, b'M' | b'=')).map(|x| x.1).sum();
            if nm < 20 {
                continue;
            }
            let z = ops[ops.len() - 1];
            let (t0, t1, q0, q1) = (ops[0].2, z.2 + z.1, ops[0].3, z.3 + z.1);
            let (a, b) = if f[4] == "-" { (qe - q1, qe - q0) } else { (qs + q0, qs + q1) };
            let lt = bounds[*i].2 + t0 - bounds[*i].0;
            let cg: String = ops.iter().map(|x| format!("{}{}", x.1, x.0 as char)).collect();
            out += &format!("{m}\t{}\t{a}\t{b}\t{}\t{parent}\t{}\t{lt}\t{}\t{nm}\t{}\t60\tcg:Z:{cg}\n", int(f[1])?, f[4], seq.len(), lt + t1 - t0, ops.iter().map(|x| x.1).sum::<i64>());
        }
    }
    Ok(out)
}

/// Per member: how many junction edges of a parent transcript (edges its own locus path lacks) the member's path has.
fn retro_followed(dir: &str, parent: &str, members: &[String]) -> Result<Vec<Vec<String>>> {
    let text = read_text(&format!("{dir}/spliced.gfa"))?;
    let g = gfa(&text)?;
    let edges = |n: &str| -> Result<HashSet<_>> { Ok(g.paths.get(n).with_context(|| format!("no path {n} in {dir}/spliced.gfa"))?.windows(2).map(|w| (w[0], w[1])).collect()) };
    let own = edges(parent)?;
    let mut tx = BTreeMap::new();
    for (n, _) in &g.paths {
        if let Some(t) = n.strip_prefix(parent).and_then(|x| x.strip_prefix('|')) {
            tx.insert(t, &edges(n)? - &own);
        }
    }
    members
        .iter()
        .map(|m| {
            let mut e = edges(m)?;
            e.extend(edges(m)?.into_iter().map(|(a, b)| (super::flip(b), super::flip(a))));
            let n: Vec<(&str, usize, usize)> = tx.iter().filter(|(_, j)| !j.is_empty()).map(|(t, j)| (*t, j.intersection(&e).count(), j.len())).collect();
            let top = n.iter().map(|x| x.1).max().unwrap_or(0);
            let best: Vec<_> = n.iter().filter(|x| top > 0 && x.1 == top).collect();
            let names = best.iter().take(5).map(|x| x.0).collect::<Vec<_>>().join(",");
            Ok(vec![m.clone(), parent.into(), top.to_string(), best.iter().map(|x| x.2).max().unwrap_or(0).to_string(), if names.is_empty() { ".".into() } else { names }, best.len().to_string()])
        })
        .collect()
}

// ---------- the sequences of stage `placed` ----------

/// copy -> [(PLACED#PLACED_i, sequence)]: a sequence's copy is the one holding >= half of the locus it was cut from.
fn placed_by_copy(prefix: &str, fams: &Families) -> Result<HashMap<String, Vec<(String, String)>>> {
    let mut span = HashMap::new();
    let bed = read_text(&format!("{prefix}.d/contigs.bed"))?;
    for l in bed.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 3 {
            span.insert(f[3].trim(), (f[0], int(f[1])?, int(f[2])?));
        }
    }
    let seq = compare::fasta(&format!("{prefix}.fa"))?;
    let mut out: HashMap<String, Vec<(String, String)>> = HashMap::new();
    for l in read_text(&format!("{prefix}.d/contigs.tsv"))?.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let (Some(s), Some((c, a, b))) = (seq.get(f[0]).filter(|_| f[0] != "contig"), f.get(2).and_then(|x| span.get(x))) else { continue };
        if let Some(n) = copy_at(fams, c, *a, *b) {
            out.entry(n.into()).or_default().push((format!("PLACED#{}", f[0]), s.to_ascii_uppercase()));
        }
    }
    Ok(out)
}

/// The copy holding >= half of c:a-b; of nested copies the one that fits it best (overlap / union).
fn copy_at<'a>(fams: &'a Families, c: &str, a: i64, b: i64) -> Option<&'a str> {
    let mut best = (0.0, "");
    for (n, p) in fams.values().flatten().filter(|(_, p)| p.contig == c) {
        let o = b.min(p.end) - a.max(p.start);
        let fit = (o as f64 / (b.max(p.end) - a.min(p.start)) as f64, n.as_str());
        if o > 0 && 2 * o >= b - a && fit > best {
            best = fit;
        }
    }
    Some(best.1).filter(|n| !n.is_empty())
}

/// The best alignment of sequence `q` on copy `n`, base for base, as a line of the store.
fn placed_tie(dir: &str, name: &str, q: &str, n: &str, target: &str) -> Result<Option<String>> {
    let t = put_locus(dir, n, target)?;
    let paf = sh(&["minimap2", "-c", "--eqx", "-x", "asm20", "--secondary=no", &t, "-"], None, Some(&format!(">{name}\n{q}\n")))?;
    let mut best: Option<(i64, &str)> = None;
    for l in paf.lines() {
        let m = int(l.split('\t').nth(9).unwrap_or(""))?;
        if best.is_none_or(|b| m > b.0) {
            best = Some((m, l));
        }
    }
    Ok(best.map(|b| b.1.to_string()))
}

// ---------- a haplotype panel's counts at the sample's sites ----------

struct Panel {
    alt: HashMap<(String, i64, String), i64>,      // (contig, position, base) -> panel sequences with the base
    cover: HashMap<String, Vec<(i64, i64, i64)>>, // contig -> sorted (start0, end, sequences on the copy's own base)
}

impl Panel {
    /// The *.sites.vcf and *.cover.bed of a folder; where reference copies overlap, the larger count.
    fn load(dir: &str) -> Result<Panel> {
        let mut p = Panel { alt: HashMap::new(), cover: HashMap::new() };
        for e in std::fs::read_dir(dir).with_context(|| format!("read {dir}"))? {
            let path = e?.path();
            let path = path.to_str().context("a file name of the panel folder is not UTF-8")?;
            if path.ends_with(".sites.vcf") {
                for l in read_text(path)?.lines().filter(|l| !l.starts_with('#')) {
                    let f: Vec<&str> = l.split('\t').collect();
                    let n = f.get(7).and_then(|x| x.split("AC=").nth(1)).and_then(|x| x.split(';').next()).with_context(|| format!("{path}: no AC: {l}"))?;
                    let v = p.alt.entry((f[0].into(), int(f[1])?, f[4].into())).or_insert(0);
                    *v = (*v).max(int(n)?);
                }
            } else if path.ends_with(".cover.bed") {
                for l in read_text(path)?.lines() {
                    let f: Vec<&str> = l.split('\t').collect();
                    if f.len() < 4 {
                        bail!("{path}: four columns expected: {l}");
                    }
                    p.cover.entry(f[0].into()).or_default().push((int(f[1])?, int(f[2])?, int(f[3])?));
                }
            }
        }
        p.cover.values_mut().for_each(|v| v.sort_unstable());
        Ok(p)
    }

    /// Panel sequences on the reference copy's own base at a 1-based position.
    fn own(&self, contig: &str, pos: i64) -> i64 {
        let v = self.cover.get(contig).map_or(&[][..], |v| v);
        let near = v[..v.partition_point(|x| *x <= (pos, 0, 0))].iter().rev().take_while(|x| x.0 > pos - 100_000);
        near.filter(|x| x.0 < pos && pos <= x.1).map(|x| x.2).max().unwrap_or(0) // overlapping reference copies: the larger count
    }

    /// family.panel_sites.tsv: per ALLELE / MIXED site its genome position, the sample's base, and the panel sequences on the
    /// copy's own base, on the sample's base and on a control base (the first of ACGT that is neither); bases on the genome's
    /// forward strand.
    fn write_sites(&self, dir: &str, g: &super::Gfa, rows: &[Site], at: &IndexMap<&str, Place>) -> Result<()> {
        let mut spelled: HashMap<String, Vec<u8>> = HashMap::new();
        let mut out = Vec::new();
        for (kind, copy, i) in rows.iter().filter_map(|r| match r.at {
            super::Place::Base(c, i, _) => Some((r.kind, c, i)),
            _ => None,
        }) {
            debug_assert!(kind != SiteKind::Psv);
            let mut base = |path: String| -> Option<u8> {
                let w = g.paths.get(path.as_str())?;
                spelled.entry(path).or_insert_with(|| g.spell(w)).get(i).copied()
            };
            let p = &at[copy];
            let plus = p.strand == "+";
            let fw = |b: u8| if plus { b } else { complement(b) };
            let pos = if plus { p.start + i as i64 + 1 } else { p.end - i as i64 };
            let own = fw(base(copy.into()).context("a site outside its copy")?);
            let sample: BTreeSet<u8> = ["HAP1", "HAP2"].iter().filter_map(|h| base(format!("{h}#{copy}"))).map(fw).filter(|b| *b != own).collect();
            for b in sample {
                let control = *b"ACGT".iter().find(|x| **x != own && **x != b).unwrap();
                let alt = |b: u8| self.alt.get(&(p.contig.clone(), pos, (b as char).to_string())).copied().unwrap_or(0);
                out.push([kind.name(), copy, &i.to_string(), &p.contig, &pos.to_string(), &(own as char).to_string(), &(b as char).to_string(), &self.own(&p.contig, pos).to_string(), &alt(b).to_string(), &alt(control).to_string()].map(String::from).to_vec());
            }
        }
        compare::write(&format!("{dir}/family.panel_sites.tsv"), "class\tcopy\toffset\tcontig\tpos\tcopy_base\tsample_base\tpanel_on_copy_base\tpanel_on_sample_base\tpanel_on_control_base", &out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn place(contig: &str, strand: &str, start: i64, end: i64) -> Place {
        Place { contig: contig.into(), strand: strand.into(), start, end }
    }
    fn random(n: usize, mut r: u64) -> String {
        (0..n).map(|_| { r = r.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ['A', 'C', 'G', 'T'][(r >> 40) as usize % 4] }).collect()
    }

    /// A placed sequence goes to the copy that fits the locus it was cut from, and is tied to it base for base.
    #[test]
    fn a_placed_sequence_rides_on_the_copy_of_its_locus() {
        let d = tempfile::tempdir().unwrap();
        let p = |x: &str| format!("{}/{x}", d.path().display());
        let r = random(3000, 3);
        let mut q = r[200..2800].to_string();
        q.replace_range(600..601, if &q[600..601] != "C" { "C" } else { "G" });
        std::fs::create_dir(p("pl.d")).unwrap();
        std::fs::write(p("pl.d/contigs.bed"), "c\t100\t400\tL1\nz\t0\t10\tL2\n").unwrap();
        std::fs::write(p("pl.d/contigs.tsv"), "contig\tgroup\tlocus\tread\tlength\nPLACED_0\tL1\tL1\t.\t2600\nPLACED_1\tL2\tL2\t.\t5\n").unwrap();
        std::fs::write(p("pl.fa"), format!(">PLACED_0\n{q}\n>PLACED_1\nACGTA\n")).unwrap();
        let fams = Families::from([
            ("F".to_string(), IndexMap::from([("F.0".to_string(), place("c", "+", 0, 3000)), ("F.1".to_string(), place("c", "+", 390, 3000))])),
            ("G".to_string(), IndexMap::from([("G.0".to_string(), place("c", "+", 50, 450))])),
        ]);
        let got = placed_by_copy(&p("pl"), &fams).unwrap(); // nested: G.0 fits 100-400 best
        assert!(got.len() == 1 && got["G.0"] == [("PLACED#PLACED_0".to_string(), q.clone())]);
        if need(&["minimap2"]).is_ok() {
            let tie = placed_tie(&p("f"), "PLACED#PLACED_0", &q, "F.0", &r).unwrap().unwrap();
            let f: Vec<&str> = tie.split('\t').collect();
            assert!(f[0] == "PLACED#PLACED_0" && f[5] == "F.0" && f[7] == "200" && f[f.len() - 1] == "cg:Z:600=1X1999=", "{tie}");
        }
    }

    #[test]
    fn panel_counts_are_read_at_the_genome_position() {
        let d = tempfile::tempdir().unwrap();
        let dir = d.path().to_str().unwrap();
        std::fs::write(format!("{dir}/x.sites.vcf"), "#CHROM\nc\t103\t.\tC\tT\t.\t.\tAC=5;AN=8;COPY=r\n").unwrap();
        std::fs::write(format!("{dir}/x.cover.bed"), "c\t100\t102\t8\tr\nc\t102\t103\t3\tr\nc\t103\t105\t8\tr\n").unwrap();
        let g = gfa("S\t1\tAC\nS\t2\tG\nS\t3\tTT\nS\t4\tA\nP\tF.0\t1+,2+,3+\t*\nP\tHAP1#F.0\t1+,4+,3+\t*\n").unwrap();
        let rows = sites(&g, &HashSet::from(["F.0"]), &format!("{dir}/s.tsv")).unwrap();
        Panel::load(dir).unwrap().write_sites(dir, &g, &rows, &IndexMap::from([("F.0", place("c", "-", 100, 105))])).unwrap();
        assert_eq!(read_text(&format!("{dir}/family.panel_sites.tsv")).unwrap().lines().nth(1), Some("ALLELE\tF.0\t2\tc\t103\tC\tT\t3\t5\t0"));
    }

    /// A gene split in pieces names its family; a parent without a family founds one; a member keeps its own copy name.
    #[test]
    fn unspliced_members_join_their_parents_family() {
        let d = tempfile::tempdir().unwrap();
        let p = |x: &str| format!("{}/{x}", d.path().display());
        std::fs::write(p("copies.tsv"), "family_id\tcopy_idx\tgene_id\tchrom\tstrand\tstart\tend\nF\t0\tG1.p1\tc\t+\t1\t50\nF\t1\tU1\tc\t+\t901\t950\n").unwrap();
        let ex = |g: &str, a: i64, b: i64| format!("c\tx\texon\t{a}\t{b}\t.\t+\t.\tgene_id \"{g}\"; transcript_id \"{g}.1\";\n");
        std::fs::write(p("a.gtf"), ex("G1", 1, 10) + &ex("G1", 41, 100) + &ex("U1", 901, 950) + &ex("U2", 501, 550) + &ex("G2", 701, 750)).unwrap();
        std::fs::write(p("u.tsv"), "unspliced_locus\tspliced_locus\nU1\tG1\nU2\tG1\nU2\tG2\nU3\tG1\n").unwrap();
        let copies = table(&p("copies.tsv")).unwrap();
        let mut fams = Families::new();
        for r in &copies {
            let (f, n, at) = copy_row(r).unwrap();
            fams.entry(f.into()).or_default().insert(n, at);
        }
        let kids = add_unspliced(&mut fams, &copies, &p("u.tsv"), &p("a.gtf")).unwrap();
        assert_eq!(kids["F"], BTreeMap::from([("F.0".to_string(), vec!["F.1".to_string(), "U2".to_string()])]));
        assert_eq!(kids["UM_G2"], BTreeMap::from([("G2".to_string(), vec!["U2".to_string()])]));
        assert!(fams["F"].len() == 3 && fams["F"]["U2"] == place("c", "+", 500, 550) && fams["UM_G2"]["G2"] == place("c", "+", 700, 750));
    }

    /// The member's alignment to the joined exons is cut at the exon ends and written in the parent locus's coordinates.
    #[test]
    fn a_retrocopy_is_linked_exon_by_exon() {
        if need(&["minimap2"]).is_err() {
            return;
        }
        let (e1, i1, e2) = (random(400, 5), random(700, 6), random(500, 9));
        let cdna = format!("{e1}{e2}");
        let turned = String::from_utf8(super::super::revcomp(cdna.as_bytes())).unwrap();
        let loci = Loci::from([
            ("P".to_string(), super::super::build::Locus { seq: format!("{e1}{i1}{e2}"), tx: IndexMap::from([("t".to_string(), vec![(0, 400), (1100, 1600)])]) }),
            ("M".to_string(), super::super::build::Locus { seq: format!("TTTT{cdna}"), tx: IndexMap::new() }),
            ("R".to_string(), super::super::build::Locus { seq: turned, tx: IndexMap::new() }),
        ]);
        let d = tempfile::tempdir().unwrap();
        let got = retro_links(d.path().to_str().unwrap(), &loci, "P", &["M".into(), "R".into()]).unwrap();
        assert_eq!(got, "M\t904\t4\t404\t+\tP\t1600\t0\t400\t400\t400\t60\tcg:Z:400M\nM\t904\t404\t904\t+\tP\t1600\t1100\t1600\t500\t500\t60\tcg:Z:500M\n\
                         R\t900\t500\t900\t-\tP\t1600\t0\t400\t400\t400\t60\tcg:Z:400M\nR\t900\t0\t500\t-\tP\t1600\t1100\t1600\t500\t500\t60\tcg:Z:500M\n");
        assert_eq!(retro_links(d.path().to_str().unwrap(), &loci, "M", &["R".into()]).unwrap(), "");
    }
}
