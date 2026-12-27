//! `rustle protein-families PREFIX OUT [THREADS]` (stage `proteins`): the protein family rule of Yoo 2025 / Makova 2024 on the
//! products of `rustle transcript-proteins` (PREFIX.gtf / .faa / .tsv), set against the RNA families of the same run.
//!
//! Unit = transcripts whose coding regions share bases on the same strand (single linkage): one gene, however many gene_ids the
//! assembly gave it. A unit with a transcript in a locus of an RNA family (the clusters table) is that locus. Its protein = the
//! longest among its transcripts. Edge = a pair of proteins with >= 50 % agreeing positions whose alignment covers >= 35 % of the
//! longer protein; protein family = connected component, or an MCL cluster. Reported twice: proteins of every frame source, and
//! without `open_frame`.
//! Settings (environment, set by the driver or the user):
//!   PF_ALIGN=sw        every pair aligned by exact Smith-Waterman (protein_sw.rs), a pair counts from PF_SW_SCORE (112 = the raw
//!                      score that an e-value of 1e-5 means for 400 residues against 6 million); unset = blastp (e <= 1e-5, on PATH;
//!                      shortcut: one HSP per pair, not chained HSPs)
//!   PF_MEASURE=similar with sw: a position agrees when its BLOSUM62 score is above zero, not only when identical
//!   PF_CLUSTER=mcl     MCL at inflation 2.0 (row 2236) in place of components
//!   PF_MASK_BED=BED    a coding sequence with half of its bases inside these intervals gets no unit (row 2231)
//!   PF_UNIT_OWN=0      the unit naming before row 2237
//! Writes OUT.units.tsv, OUT.faa, OUT.sw.tsv or OUT.blastp.tsv, OUT.masked.tsv, OUT.all.tsv, OUT.no_open.tsv.
use super::protein_sw::{encode, Floor, Stats};
use super::transcript_proteins::{faa, tool};
use anyhow::{ensure, Context, Result};
use rustle::types::IndexMap;
use rayon::prelude::*;
use rustle::{create, int, merge_ivs, quoted, read_text, uf_find, uf_union};
use rustle::types::{HashMap, HashSet};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;

const IDENT: f64 = 50.0;
const COVER: f64 = 0.35; // of the longer protein (row 2166: Yoo's rule)
const MASKED: f64 = 0.5;
const INFLATION: f64 = 2.0;

fn linked(pid: f64, n: i64, ql: i64, sl: i64) -> bool {
    pid >= IDENT && n as f64 >= COVER * ql.max(sl) as f64
}

/// Every pair of proteins that scores `lo` or more: name, name, percent of agreeing positions, alignment length, the two
/// lengths; both directions, in the order of the proteins.
fn sw_table(prot: &[(&str, &str)], lo: i32, similar: bool, table: &str) -> Result<()> {
    let seqs: Vec<Vec<u8>> = prot.iter().map(|(_, s)| encode(s.replace(['.', '*'], "X").as_bytes())).collect();
    // the score is symmetric: the longer protein is the query, which the striped kernel is faster with
    let mut order: Vec<usize> = (0..seqs.len()).collect();
    order.sort_by_key(|&i| std::cmp::Reverse(seqs[i].len()));
    let hits = |k: usize| {
        let (i, mut f) = (order[k], Floor::new(&seqs[order[k]], lo));
        order[k + 1..].iter().filter(|&&j| f.reached(&seqs[j])).map(|&j| (i.min(j), i.max(j))).collect::<Vec<_>>()
    };
    let mut pairs: Vec<(usize, usize)> = (0..order.len()).into_par_iter().with_max_len(4).flat_map_iter(hits).collect();
    pairs.par_sort_unstable();
    // equal scores are not symmetric: the statistics take the earlier protein as the query
    let rows = |of: &&[(usize, usize)]| -> Result<String> {
        let ((q, qs), stats, mut out) = (prot[of[0].0], Stats::new(&seqs[of[0].0], similar), String::new());
        for &(_, j) in of.iter() {
            let (n, len) = stats.align(&seqs[j]).with_context(|| format!("no alignment of {q} and {}", prot[j].0))?;
            let x = format!("{:.2}\t{len}", (100 * n) as f64 / len as f64);
            let ((s, ss), ql) = (prot[j], qs.len());
            out += &format!("{q}\t{s}\t{x}\t{ql}\t{0}\n{s}\t{q}\t{x}\t{0}\t{ql}\n", ss.len());
        }
        Ok(out)
    };
    let groups: Vec<&[(usize, usize)]> = pairs.chunk_by(|a, b| a.0 == b.0).collect();
    let text: Vec<String> = groups.par_iter().with_max_len(1).map(rows).collect::<Result<_>>()?;
    let tmp = format!("{table}.tmp");
    let mut w = create(&tmp)?;
    text.iter().try_for_each(|t| w.write_all(t.as_bytes()))?;
    w.flush()?;
    Ok(std::fs::rename(&tmp, table)?)
}

fn blastp(out: &str, threads: usize) -> Result<()> {
    let (fa, db, tmp) = (format!("{out}.faa"), format!("{out}_db"), format!("{out}.blastp.tmp"));
    tool("makeblastdb", &["-in", &fa, "-dbtype", "prot", "-out", &db])?;
    tool("blastp", &["-query", &fa, "-db", &db, "-evalue", "1e-5", "-num_threads", &threads.to_string(), "-outfmt", "6 qseqid sseqid pident length qlen slen", "-out", &tmp])?;
    std::fs::rename(&tmp, format!("{out}.blastp.tsv"))?;
    let db = std::path::Path::new(&db);
    let (dir, base) = (db.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(".".as_ref()), format!("{}.", db.file_name().unwrap().to_string_lossy()));
    for f in std::fs::read_dir(dir)? {
        let f = f?;
        if f.file_name().to_string_lossy().starts_with(&base) {
            std::fs::remove_file(f.path())?; // the BLAST database is read once
        }
    }
    Ok(())
}

type Pieces<'a> = HashMap<&'a str, Vec<(i64, i64)>>;

/// Unit name of each transcript of one stretch of overlapping coding pieces: the stretch's commonest stage locus `top`. A
/// transcript whose coding pieces lie outside that locus does not take its name (row 2237): a neighbouring gene chained in by a
/// read-through transcript otherwise gives the locus its protein (CYP3A7 named as a zinc finger).
fn label<'a>(ts: &[&'a str], top: Option<&str>, stage: &HashMap<&str, String>, cds: &Pieces, own_only: bool) -> Result<Vec<(&'a str, String)>> {
    let gene = |ts: &[&str]| format!("gene|{}", ts.iter().min().unwrap());
    let Some(top) = top else { return Ok(ts.iter().map(|t| (*t, gene(ts))).collect()) };
    let (s, e) = top.rsplit_once(':').and_then(|x| x.1.split_once('-')).with_context(|| format!("no START-END in the locus {top}"))?;
    let (s, e) = (int(s)?, int(e)?);
    let outside = |t: &str| own_only && !cds[t].iter().any(|&(a, b)| a <= e && b >= s);
    let own = |t: &str| stage.get(t).map_or(top, String::as_str);
    // shortcut: all outside transcripts without a stage locus share one unit, split by place if two genes show up there
    let far: Vec<&str> = ts.iter().copied().filter(|t| outside(t) && own(t) == top).collect();
    Ok(ts.iter().map(|&t| (t, if !outside(t) { top.to_string() } else if own(t) != top { own(t).to_string() } else { gene(&far) })).collect())
}

/// The first key with the largest count.
fn commonest<'a>(keys: impl Iterator<Item = &'a str>) -> Option<(&'a str, usize)> {
    let mut n: IndexMap<&str, usize> = IndexMap::default();
    keys.for_each(|k| *n.entry(k).or_default() += 1);
    n.into_iter().reduce(|o, x| if x.1 > o.1 { x } else { o })
}

pub fn run(prefix: &str, out: &str, threads: usize) -> Result<()> {
    let set = |k: &str| std::env::var(k).unwrap_or_default();
    const KNOWN: [&str; 6] = ["PF_ALIGN", "PF_MEASURE", "PF_CLUSTER", "PF_SW_SCORE", "PF_UNIT_OWN", "PF_MASK_BED"];
    if let Some((k, _)) = std::env::vars().find(|(k, _)| k.starts_with("PF_") && !KNOWN.contains(&k.as_str())) {
        anyhow::bail!("{k}: this command has no such setting (it has {})", KNOWN.join(", ")); // an experiment of the old script, not to be dropped in silence
    }
    let pool = rustle::pool(threads)?;
    let (table, gtf, prot) = (read_text(&format!("{prefix}.tsv"))?, read_text(&format!("{prefix}.gtf"))?, read_text(&format!("{prefix}.faa"))?);

    // the stage's loci: transcript -> FAMILY|LOCUS, and each family's loci
    let mut rna: IndexMap<&str, BTreeSet<String>> = IndexMap::default();
    let mut stage: HashMap<&str, String> = HashMap::default();
    for l in table.lines().skip(1) {
        let x: Vec<&str> = l.split('\t').collect();
        ensure!(x.len() > 2, "{prefix}.tsv: short row {l:?}");
        let u = format!("{}|{}", x[1], x[2]);
        rna.entry(x[1]).or_default().insert(u.clone());
        stage.insert(x[0], u);
    }
    let mut source: HashMap<&str, &str> = HashMap::default();
    let mut cds: IndexMap<(&str, &str), Vec<(i64, i64, &str)>> = IndexMap::default();
    for l in gtf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let id = |k| quoted(f[8], k).with_context(|| format!("no {k}: {l}"));
        match f[2] {
            "transcript" => drop(source.insert(id("transcript_id \"")?, id("frame_source \"")?)),
            "CDS" => cds.entry((f[0], f[6])).or_default().push((int(f[3])?, int(f[4])?, id("transcript_id \"")?)),
            _ => {}
        }
    }
    let source_of = |t: &str| source.get(t).copied().with_context(|| format!("{prefix}.gtf: no transcript line of {t}"));

    // sweep: coding pieces that overlap join their transcripts; a transcript alone in its stretch is a unit too (row 2199)
    let (mut at, mut parent): (IndexMap<&str, usize>, Vec<usize>) = (IndexMap::default(), vec![]);
    let mut pieces: Pieces = HashMap::default();
    for v in cds.values_mut() {
        v.sort_unstable();
        let (mut end, mut cur) = (-1, 0);
        for &(a, b, t) in v.iter() {
            let new = parent.len();
            let i = *at.entry(t).or_insert(new);
            if i == new {
                parent.push(new);
            }
            if a <= end {
                uf_union(&mut parent, i, cur);
            } else {
                cur = i;
            }
            end = if a <= end { end.max(b) } else { b };
            pieces.entry(t).or_default().push((a, b));
        }
    }
    let mut stretch: IndexMap<usize, Vec<&str>> = IndexMap::default();
    for (&t, &i) in &at {
        stretch.entry(uf_find(&mut parent, i)).or_default().push(t);
    }
    let own_only = set("PF_UNIT_OWN") != "0";
    let mut unit: IndexMap<&str, String> = IndexMap::default();
    for ts in stretch.values() {
        let top = commonest(ts.iter().filter_map(|t| stage.get(t).map(String::as_str)));
        unit.extend(label(ts, top.map(|x| x.0), &stage, &pieces, own_only)?);
    }
    std::fs::write(format!("{out}.units.tsv"), unit.iter().map(|(t, u)| format!("{t}\t{u}\n")).collect::<String>())?;

    let mut masked: HashSet<&str> = HashSet::default();
    if let Some(bed) = Some(set("PF_MASK_BED")).filter(|b| !b.is_empty()) {
        let share = masked_share(&read_text(&bed)?, &cds)?;
        masked = share.iter().filter(|(_, (low, all))| *low as f64 >= MASKED * *all as f64).map(|(t, _)| *t).collect();
        std::fs::write(format!("{out}.masked.tsv"), share.iter().map(|(t, (low, all))| format!("{t}\t{:.3}\n", *low as f64 / (*all).max(1) as f64)).collect::<String>())?;
        println!("coding sequences with >= {MASKED} of their bases in transposable elements, left out: {} of {}", masked.len(), share.len());
    }

    // unit -> its transcript with the longest protein (the first of equals): of every source, and without the open frames
    let seq = faa(&prot, &['.', '*']);
    let mut best: [IndexMap<&str, &str>; 2] = Default::default();
    for (&t, s) in seq.iter().filter(|(t, s)| !s.is_empty() && !masked.contains(*t)) {
        let Some(u) = unit.get(t) else { continue };
        for b in &mut best[..if source_of(t)? == "open_frame" { 1 } else { 2 }] {
            let o = b.entry(u).or_insert(t);
            if s.len() > seq[*o].len() {
                *o = t;
            }
        }
    }
    let names: Vec<&str> = best.iter().flat_map(|b| b.values().copied()).collect::<BTreeSet<_>>().into_iter().collect();
    std::fs::write(format!("{out}.faa"), names.iter().map(|t| format!(">{t}\n{}\n", seq[t])).collect::<String>())?;
    let hits = if set("PF_ALIGN") == "sw" {
        let lo = Some(set("PF_SW_SCORE")).filter(|x| !x.is_empty()).map_or(Ok(112), |x| x.parse::<i32>().ok().filter(|v| *v > 0).with_context(|| format!("PF_SW_SCORE={x} is not a score")))?;
        let prot: Vec<(&str, &str)> = names.iter().map(|t| (*t, seq[t].as_str())).collect();
        let hits = format!("{out}.sw.tsv");
        pool.install(|| sw_table(&prot, lo, set("PF_MEASURE") == "similar", &hits))?;
        hits
    } else {
        blastp(out, threads)?;
        format!("{out}.blastp.tsv")
    };
    // linked pairs of proteins and their weight: the largest agreement x cover of a hit from the first linked one on
    let mut weight: IndexMap<(&str, &str), f64> = IndexMap::default();
    let text = read_text(&hits)?;
    for l in text.lines() {
        let x: Vec<&str> = l.split('\t').collect();
        ensure!(x.len() == 6, "{hits}: {l:?}");
        let (pid, n, ql, sl) = (x[2].trim().parse::<f64>()?, int(x[3])?, int(x[4])?, int(x[5])?);
        let link = x[0] != x[1] && linked(pid, n, ql, sl);
        if let Some(w) = if link { Some(weight.entry((x[0], x[1])).or_insert(0.0)) } else { weight.get_mut(&(x[0], x[1])) } {
            *w = w.max(pid / 100.0 * n as f64 / ql.max(sl) as f64);
        }
    }
    for (tag, rep) in ["all", "no_open"].into_iter().zip(&best) {
        report(out, tag, rep, &weight, &rna, set("PF_CLUSTER") == "mcl", |t| Ok((seq[t].len(), source_of(t)?)))?;
    }
    Ok(())
}

/// transcript -> (coding bases inside the intervals, coding bases)
fn masked_share<'a>(bed: &str, cds: &IndexMap<(&str, &str), Vec<(i64, i64, &'a str)>>) -> Result<BTreeMap<&'a str, (i64, i64)>> {
    let mut iv: HashMap<&str, Vec<(i64, i64)>> = HashMap::default();
    for l in bed.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() > 2, "PF_MASK_BED: short row {l:?}");
        iv.entry(f[0]).or_default().push((int(f[1])?, int(f[2])?));
    }
    let iv: HashMap<&str, Vec<(i64, i64)>> = iv.into_iter().map(|(c, v)| (c, merge_ivs(v))).collect(); // merged, so a base counts once
    let mut share = BTreeMap::new();
    for ((c, _), v) in cds {
        let iv = iv.get(c).map_or(&[][..], Vec::as_slice);
        for &(a, b, t) in v {
            let from = iv.partition_point(|x| x.1 < a);
            let low: i64 = iv[from..].iter().take_while(|x| x.0 < b).map(|x| (b.min(x.1) - x.0.max(a - 1)).max(0)).sum();
            let s: &mut (i64, i64) = share.entry(t).or_default();
            *s = (s.0 + low, s.1 + b - a + 1);
        }
    }
    Ok(share)
}

/// The protein families of one set of units (`rep`: unit -> transcript), set against the RNA families: counts to stdout, OUT.TAG.tsv.
fn report<'a>(out: &str, tag: &str, rep: &IndexMap<&'a str, &'a str>, weight: &IndexMap<(&str, &str), f64>, rna: &IndexMap<&str, BTreeSet<String>>, mcl: bool, about: impl Fn(&str) -> Result<(usize, &'a str)>) -> Result<()> {
    let of: HashMap<&str, usize> = rep.values().enumerate().map(|(i, t)| (*t, i)).collect(); // transcript -> index of its unit
    let units: Vec<&str> = rep.keys().copied().collect();
    let mut parent: Vec<usize> = (0..units.len()).collect();
    let links = weight.iter().filter_map(|((q, s), w)| Some((*of.get(q)?, *of.get(s)?, *w)));
    if mcl {
        let mut edges: IndexMap<(&str, &str), f64> = IndexMap::default();
        for (a, b, w) in links.filter(|x| x.0 != x.1) {
            let (a, b) = (units[a], units[b]);
            let e = edges.entry((a.min(b), a.max(b))).or_insert(0.0);
            *e = w.max(*e);
        }
        let edges: Vec<(&str, &str, f64)> = edges.into_iter().map(|((a, b), w)| (a, b, w)).collect();
        for c in super::mcl_port::clusters(&edges, INFLATION, 1e-9, 100) {
            let c: Vec<usize> = c.iter().map(|u| rep.get_index_of(u.as_str()).unwrap()).collect();
            c.iter().for_each(|&u| parent[u] = c[0]);
        }
    } else {
        links.for_each(|(a, b, _)| uf_union(&mut parent, a, b));
    }
    let mut comp: IndexMap<usize, Vec<&str>> = IndexMap::default();
    for (i, u) in units.iter().enumerate() {
        comp.entry(uf_find(&mut parent, i)).or_default().push(u);
    }
    let (mut c, mut extra) = (IndexMap::<&str, usize>::default(), IndexMap::<&str, usize>::default());
    for loci in rna.values() {
        let p: Vec<usize> = loci.iter().filter_map(|u| rep.get_index_of(u.as_str())).collect();
        if loci.len() < 2 || p.len() < 2 {
            *c.entry(if loci.len() < 2 { "RNA family with one transcribed locus" } else { "fewer than two loci with a protein: cannot be compared" }).or_default() += 1;
            continue;
        }
        let mut roots: HashMap<usize, usize> = HashMap::default();
        p.iter().for_each(|&u| *roots.entry(uf_find(&mut parent, u)).or_default() += 1);
        let n = *roots.values().max().unwrap();
        *c.entry(if n == p.len() { "all its protein loci in one protein family" } else if n > 1 { "some of its protein loci linked, not all" } else { "no two of its protein loci linked" }).or_default() += 1;
        *c.entry("pairs of loci, both with a protein").or_default() += p.len() * (p.len() - 1) / 2;
        *c.entry("of them in one protein family").or_default() += roots.values().map(|v| v * (v - 1) / 2).sum::<usize>();
    }
    for us in comp.values().filter(|us| us.len() > 1) {
        let mut fs: HashSet<&str> = us.iter().map(|u| u.split('|').next().unwrap()).collect();
        let genes = fs.remove("gene");
        *extra.entry("protein families (two or more units)").or_default() += 1;
        *extra.entry(match (fs.len(), genes) {
            (0, _) => "  only genes outside any RNA family",
            (1, false) => "  inside one RNA family",
            (1, true) => "  one RNA family plus genes outside any",
            _ => "  joining two or more RNA families",
        }).or_default() += 1;
    }
    println!("== proteins: {tag}; units with a protein {}, RNA families {}", rep.len(), rna.len());
    c.iter().chain(&extra).for_each(|(k, v)| println!("  {v:7}  {k}"));
    // a family is named by its first unit (row 2392)
    let name: HashMap<&str, &str> = comp.values().flat_map(|us| { let first = *us.iter().min().unwrap(); us.iter().map(move |u| (*u, first)) }).collect();
    let mut w = create(&format!("{out}.{tag}.tsv"))?;
    writeln!(w, "unit\tprotein_family\ttranscript\tprotein_aa\tframe_source")?;
    for (u, t) in rep.iter().collect::<BTreeMap<_, _>>() {
        let (aa, source) = about(t)?;
        writeln!(w, "{u}\t{}\t{t}\t{aa}\t{source}", name[u])?;
    }
    Ok(w.flush()?)
}

#[cfg(test)]
mod tests {
    use super::*;

    const A: &str = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHIGQVQAGVWPAAVRESVPSLL";
    fn b() -> String {
        A[..150].to_string() + &A[150..].replace('L', "I").replace('E', "D")
    }

    #[test]
    fn link_rule() {
        assert!(linked(55.0, 40, 100, 110) && linked(50.0, 35, 100, 100));
        assert!(!linked(49.99, 40, 100, 110) && !linked(55.0, 30, 100, 110));
    }

    #[test]
    fn unit_names() {
        let ts = ["in", "far", "other"];
        let cds: Pieces = HashMap::from_iter([("in", vec![(100, 200)]), ("far", vec![(900, 950)]), ("other", vec![(900, 950)])]);
        let stage = HashMap::from_iter([("in", "F|c:50-300".to_string()), ("other", "G|c:800-990".to_string())]);
        let names = |top, own_only| label(&ts, top, &stage, &cds, own_only).unwrap().into_iter().map(|x| x.1).collect::<Vec<_>>();
        assert_eq!(names(Some("F|c:50-300"), true), ["F|c:50-300", "gene|far", "G|c:800-990"]);
        assert_eq!(names(Some("F|c:50-300"), false), ["F|c:50-300"; 3]);
        assert_eq!(names(None, true), ["gene|far"; 3]);
        assert_eq!(commonest(["x", "y", "y", "x", "z"].into_iter()), Some(("x", 2)), "the first of equals");
    }

    #[test]
    fn table_of_exact_alignments() {
        let (d, b, c) = (tempfile::tempdir().unwrap(), b(), "GSGSGSPPPPWWWWHHHHCCCC".repeat(12));
        let path = d.path().join("x.sw.tsv").to_str().unwrap().to_string();
        let rows = |similar| {
            sw_table(&[("a", A), ("b", &b), ("c", &c)], 112, similar, &path).unwrap();
            std::fs::read_to_string(&path).unwrap()
        };
        // the numbers of parasail 2.6.2 on these sequences (sw_stats_striped_sat)
        assert_eq!(rows(false), "a\tb\t88.18\t330\t330\t330\nb\ta\t88.18\t330\t330\t330\n");
        assert_eq!(rows(true), "a\tb\t100.00\t330\t330\t330\nb\ta\t100.00\t330\t330\t330\n", "L>I and E>D are conservative");
    }

    #[test]
    fn units_families_and_masked_frames() {
        let (d, b) = (tempfile::tempdir().unwrap(), b());
        let p = |x: &str| d.path().join(x).to_str().unwrap().to_string();
        let g = |t: &str, s: i64| format!("c\tx\ttranscript\t{s}\t{0}\t.\t+\t.\ttranscript_id \"{t}\"; frame_source \"open_frame\";\nc\tx\tCDS\t{s}\t{0}\t.\t+\t.\ttranscript_id \"{t}\";\n", s + 999);
        std::fs::write(p("p.gtf"), g("t1", 1) + &g("t2", 5000) + &g("t3", 5100)).unwrap();
        std::fs::write(p("p.tsv"), "transcript\tfamily\tlocus\n").unwrap();
        std::fs::write(p("p.faa"), format!(">t1\n{A}\n>t2\n{b}\n>t3\n{}\n", &b[..200])).unwrap();
        // the only test that sets these variables; nothing else reads them
        std::env::set_var("PF_ALIGN", "sw");
        run(&p("p"), &p("o"), 2).unwrap();
        let read = |x: &str| std::fs::read_to_string(p(x)).unwrap();
        assert_eq!(read("o.units.tsv"), "t1\tgene|t1\nt2\tgene|t2\nt3\tgene|t2\n", "a gene with one coding transcript keeps its unit");
        assert_eq!(read("o.all.tsv"), "unit\tprotein_family\ttranscript\tprotein_aa\tframe_source\ngene|t1\tgene|t1\tt1\t330\topen_frame\ngene|t2\tgene|t1\tt2\t330\topen_frame\n");
        assert_eq!(read("o.no_open.tsv").lines().count(), 1);
        let all = read("o.all.tsv");
        std::env::set_var("PF_CLUSTER", "mcl");
        run(&p("p"), &p("o"), 2).unwrap();
        assert_ne!(read("o.all.tsv"), all, "MCL parts two units with a link of 0.88");
        std::env::set_var("PF_MEASURE", "similar");
        run(&p("p"), &p("o"), 2).unwrap();
        assert_eq!(read("o.all.tsv"), all, "and keeps a link of 1.00");
        std::fs::write(p("te.bed"), "c\t0\t600\tLINE\nc\t500\t1000\tLINE\n").unwrap();
        std::env::set_var("PF_MASK_BED", p("te.bed"));
        run(&p("p"), &p("o"), 2).unwrap();
        assert_eq!(read("o.masked.tsv"), "t1\t1.000\nt2\t0.000\nt3\t0.000\n");
        assert_eq!(read("o.all.tsv").lines().skip(1).map(|l| l.split('\t').nth(2).unwrap()).collect::<Vec<_>>(), ["t2"]);
        std::env::set_var("PF_IDENT", "30");
        assert!(run(&p("p"), &p("o"), 2).unwrap_err().to_string().contains("PF_IDENT"));
        ["PF_ALIGN", "PF_CLUSTER", "PF_MEASURE", "PF_MASK_BED", "PF_IDENT"].iter().for_each(|k| std::env::remove_var(k));
    }
}
