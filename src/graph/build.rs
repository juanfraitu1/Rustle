//! One variation graph of a set of loci with their transcripts as paths. minimap2 aligns each pair of loci (asm20, primary chains
//! only, so a repeat in an intron does not tie two places together), seqwish joins the aligned identical bases, `vg rna` adds
//! every transcript as a path. The graph is the loci's shared coordinate system; no read is aligned to it.
//! DIR/{TAG.fa, loci.fa, loci.paf, tx.gtf, graph.gfa, tx.info.tsv, spliced.gfa, junctions.tsv, junctions.node.tsv}.
//! junctions.tsv: per junction and copy `used` (a transcript has it), `site` (carried to the copy, no transcript has it) or
//! `absent`, junctions by position (compare.rs); junctions.node.tsv: the same by pairs of nodes, which merge or lose an intron
//! where a copy folds (register 2260). Haplotypes and other extra sequences ride on graph.gfa as paths tied to a copy base for
//! base (`Store`); loci.fa and loci.paf do not have them.
use super::compare::{junction_table, Graph, Iv, Mode};
use super::{complement, cpus, gfa, revcomp, sh, Step};
use anyhow::{bail, Context, Result};
use indexmap::{IndexMap, IndexSet};
use rayon::prelude::*;
use rustle::genome::IndexedFasta;
use rustle::{int, quoted, read_text};
use std::collections::{HashMap, HashSet};
use std::sync::OnceLock;

/// Bases added on each side of a locus's exons.
pub const PAD: i64 = 2000;

/// A stretch of a genome, 0-based half-open, and the strand its sequence is read on.
#[derive(Clone, Debug, PartialEq)]
pub struct Place {
    pub contig: String,
    pub strand: String,
    pub start: i64,
    pub end: i64,
}

impl Place {
    /// Exons on the locus -> exons on the genome.
    pub fn to_genome(&self, ex: &[Iv]) -> Vec<Iv> {
        if self.strand == "+" {
            return ex.iter().map(|(s, e)| (self.start + s, self.start + e)).collect();
        }
        let mut v: Vec<Iv> = ex.iter().map(|(s, e)| (self.end - e, self.end - s)).collect();
        v.sort_unstable();
        v
    }
}

/// A locus on its strand and its transcripts, exons in its own coordinates.
#[derive(Clone, Debug, PartialEq)]
pub struct Locus {
    pub seq: String,
    pub tx: IndexMap<String, Vec<Iv>>,
}
pub type Loci = IndexMap<String, Locus>;

/// Paths {name: sequence} that ride on the graph, and the exact PAF lines that tie them to a locus.
#[derive(Default)]
pub struct Store {
    pub seqs: IndexMap<String, String>,
    pub ties: Vec<String>,
}

/// (contig, strand) -> {transcript: exons on the genome}, in file order.
pub struct Assembly(HashMap<(String, String), IndexMap<String, Vec<Iv>>>);

impl Assembly {
    pub fn read(gtf: &str) -> Result<Assembly> {
        let mut a: HashMap<(String, String), IndexMap<String, Vec<Iv>>> = HashMap::new();
        for l in read_text(gtf)?.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() > 8 && f[2] == "exon" {
                let t = quoted(f[8], "transcript_id \"").with_context(|| format!("{gtf}: an exon without transcript_id: {l}"))?;
                a.entry((f[0].into(), f[6].into())).or_default().entry(t.into()).or_default().push((int(f[3])? - 1, int(f[4])?));
            }
        }
        Ok(Assembly(a))
    }
    /// The transcripts that lie whole inside `p`, on its strand.
    pub fn inside(&self, p: &Place) -> IndexMap<String, Vec<Iv>> {
        // shortcut: looks at every transcript of the contig per locus; index them by position for a genome-wide run
        let all = self.0.get(&(p.contig.clone(), p.strand.clone()));
        all.into_iter().flatten().filter(|(_, ex)| ex.iter().all(|e| e.0 >= p.start && e.1 <= p.end)).map(|(t, ex)| (t.clone(), ex.clone())).collect()
    }
}

/// The place of exons spanning start..end, PAD added.
pub fn frame(fa: &IndexedFasta, contig: &str, strand: &str, start: i64, end: i64) -> Result<Place> {
    let size = fa.contig_length(contig).with_context(|| format!("contig {contig} is not in the genome's .fai"))? as i64;
    Ok(Place { contig: contig.into(), strand: strand.into(), start: (start - PAD).max(0), end: (end + PAD).min(size) })
}

/// The locus at `p` with transcripts `tx` (exons on the genome).
pub fn locus(fa: &IndexedFasta, p: &Place, tx: IndexMap<String, Vec<Iv>>) -> Result<Locus> {
    let mut s = fa.fetch(&p.contig, p.start, p.end).with_context(|| format!("contig {} is not in the genome", p.contig))?;
    s.make_ascii_uppercase();
    let plus = p.strand == "+";
    let local = |ex: Vec<Iv>| {
        let mut v: Vec<Iv> = ex.into_iter().map(|(s, e)| if plus { (s - p.start, e - p.start) } else { (p.end - e, p.end - s) }).collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    Ok(Locus { seq: String::from_utf8(if plus { s } else { revcomp(&s) })?, tx: tx.into_iter().map(|(t, ex)| (t, local(ex))).collect() })
}

// ---------- haplotypes ----------

type Het = (i64, u8, u8, [String; 2]); // position (0-based), REF, ALT, the two haplotypes' alleles
/// contig -> its phased substitutions, sorted
pub type Phased = HashMap<String, Vec<Het>>;

pub fn read_phased(vcf: &str) -> Result<Phased> {
    let mut by: Phased = HashMap::new();
    for l in read_text(vcf)?.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 10 {
            bail!("{vcf}: fewer than ten columns: {l}");
        }
        let gt = f[9].split(':').next().unwrap();
        if let ([r], [a], Some((x, y))) = (f[3].as_bytes(), f[4].as_bytes(), gt.split_once('|')) {
            by.entry(f[0].into()).or_default().push((int(f[1])? - 1, *r, *a, [x.into(), y.into()]));
        }
    }
    by.values_mut().for_each(|v| v.sort());
    Ok(by)
}

/// The two haplotypes of the locus `name` at `p` as paths HAP1{sep}NAME / HAP2{sep}NAME added to `store`; nothing when the locus
/// holds no phased site. `all`: also a haplotype equal to the copy. -> heterozygous sites
/// shortcut: alleles of different phase sets (PS) are joined as if phased together; a site's own alleles are right, linkage
/// across phase sets is not. Split the paths by PS if a module ever reads that linkage.
pub fn add_haplotypes(store: &mut Store, name: &str, seq: &str, p: &Place, v: &Phased, sep: char, all: bool) -> Result<usize> {
    let v = v.get(&p.contig).map_or(&[][..], |v| v);
    let hits = &v[v.partition_point(|x| x.0 < p.start)..v.partition_point(|x| x.0 < p.end)];
    if hits.is_empty() {
        return Ok(0);
    }
    let (n, turned) = (seq.len(), p.strand == "-");
    let base = |b: u8| if turned { complement(b) } else { b };
    for h in 0..2 {
        let (mut q, mut diff) = (seq.as_bytes().to_vec(), Vec::new());
        for (pos, r, a, gt) in hits {
            let i = (if turned { p.end - 1 - pos } else { pos - p.start }) as usize;
            if q[i] != base(*r) {
                bail!("the VCF's REF {} at {}:{} is not the genome's base", *r as char, p.contig, pos + 1);
            }
            if gt[h] == "1" {
                q[i] = base(*a);
                diff.push(i);
            }
        }
        if diff.is_empty() && !all {
            continue;
        }
        diff.sort_unstable();
        let (hap, mut cg, mut t) = (format!("HAP{}{sep}{name}", h + 1), String::new(), 0);
        for x in &diff {
            if *x > t {
                cg += &format!("{}=", x - t);
            }
            cg += "1X";
            t = x + 1;
        }
        if t < n {
            cg += &format!("{}=", n - t);
        }
        store.ties.push(format!("{hap}\t{n}\t0\t{n}\t+\t{name}\t{n}\t0\t{n}\t{}\t{n}\t60\tcg:Z:{cg}", n - diff.len()));
        store.seqs.insert(hap, String::from_utf8(q)?);
    }
    Ok(hits.iter().filter(|x| x.3[0] != x.3[1]).count())
}

// ---------- the graph ----------

/// The minimap2 calls of all families share one pool: half of the CPUs, each call with four threads of which it uses about one.
fn aligners() -> &'static rayon::ThreadPool {
    static P: OnceLock<rayon::ThreadPool> = OnceLock::new();
    P.get_or_init(|| rustle::pool(cpus() / 2).expect("thread pool"))
}

fn put(path: &str, text: impl AsRef<[u8]>) -> Result<()> {
    std::fs::write(path, text).with_context(|| format!("write {path}"))
}

/// DIR/TAG.fa, the file a sequence is aligned against
pub fn put_locus(dir: &str, tag: &str, seq: &str) -> Result<String> {
    let p = format!("{dir}/{tag}.fa");
    std::fs::create_dir_all(dir).with_context(|| format!("create {dir}"))?;
    put(&p, format!(">{tag}\n{seq}\n"))?;
    Ok(p)
}

pub struct Built {
    pub graph: Graph, // junctions by position
    pub bases: usize,
}

/// `links`: more PAF lines for seqwish; a pair of loci they join loses its DNA alignment.
pub fn build(dir: &str, loci: &Loci, links: &str, store: &Store) -> Result<Built> {
    let p = |x: &str| format!("{dir}/{x}");
    for (t, l) in loci {
        put_locus(dir, t, &l.seq)?;
    }
    let fasta = |v: &mut dyn Iterator<Item = (&String, &String)>| v.map(|(n, s)| format!(">{n}\n{s}\n")).collect::<String>();
    let all = fasta(&mut loci.iter().map(|(t, l)| (t, &l.seq)));
    put(&p("loci.fa"), &all)?;
    let mut gtf = String::new();
    for (tag, l) in loci {
        for (t, ex) in &l.tx {
            for (s, e) in ex {
                gtf += &format!("{tag}\tpan\texon\t{}\t{e}\t.\t+\t.\tgene_id \"g\"; transcript_id \"{tag}|{t}\";\n", s + 1);
            }
        }
    }
    put(&p("tx.gtf"), gtf)?;
    // one call per target with the later loci as its queries: with all loci in one run every hit beside the self hit is a secondary
    let tags: Vec<&String> = loci.keys().collect();
    let parts: Vec<String> = aligners().install(|| {
        (0..tags.len().saturating_sub(1))
            .into_par_iter()
            .map(|i| sh(&["minimap2", "-c", "-x", "asm20", "--secondary=no", "-t", "4", &p(&format!("{}.fa", tags[i])), "-"], None, Some(&fasta(&mut loci.iter().skip(i + 1).map(|(t, l)| (t, &l.seq))))))
            .collect::<Result<_>>()
    })?;
    let mut paf = parts.concat();
    if !links.is_empty() {
        let pair = |l: &str| { let f: Vec<&str> = l.split('\t').collect(); if f[0] < f[5] { (f[0].to_string(), f[5].to_string()) } else { (f[5].to_string(), f[0].to_string()) } };
        let joined: HashSet<(String, String)> = links.lines().map(pair).collect();
        paf = paf.lines().filter(|l| !joined.contains(&pair(l))).map(|l| format!("{l}\n")).collect::<String>() + links;
    }
    put(&p("loci.paf"), &paf)?;
    let (mut fa, mut al) = ("loci.fa", "loci.paf");
    if !store.seqs.is_empty() {
        (fa, al) = ("store.fa", "store.paf");
        put(&p(fa), all + &fasta(&mut store.seqs.iter()))?;
        put(&p(al), paf + &store.ties.iter().map(|l| format!("{l}\n")).collect::<String>())?;
    }
    sh(&["seqwish", "-s", &p(fa), "-p", &p(al), "-g", &p("graph.gfa")], None, None)?;
    sh(&["vg", "convert", "-g", &p("graph.gfa"), "-p"], Some(&p("graph.pg")), None)?;
    sh(&["vg", "rna", "-n", &p("tx.gtf"), "-r", "-c", "no", "-i", &p("tx.info.tsv"), &p("graph.pg")], Some(&p("spliced.pg")), None)?;
    sh(&["vg", "convert", "-f", &p("spliced.pg")], Some(&p("spliced.gfa")), None)?;
    let (text, info) = (read_text(&p("spliced.gfa"))?, read_text(&p("tx.info.tsv"))?);
    let g = gfa(&text)?;
    put(&p("junctions.node.tsv"), node_junctions(&g, loci, &info)?)?;
    let graph = Graph::new(dir, &g, Mode::default())?;
    junction_table(&graph, &p("junctions.tsv"))?;
    Ok(Built { graph, bases: g.seq.values().map(|s| s.len()).sum() })
}

/// junctions.node.tsv: a junction = an edge a transcript path uses that its own locus path does not
fn node_junctions(g: &super::Gfa, loci: &Loci, info: &str) -> Result<String> {
    let owner: HashMap<&str, &str> = info.lines().skip(1).map(|l| l.split('\t').collect::<Vec<_>>()).filter(|f| f.len() > 3).map(|f| (f[0], f[3])).collect();
    let edges = |w: &[Step]| w.windows(2).map(|x| format!("{}{}\t{}{}", x[0].0, x[0].1, x[1].0, x[1].1)).collect::<IndexSet<String>>();
    let mut own: HashMap<&str, (IndexSet<String>, HashSet<&str>)> = HashMap::new();
    for t in loci.keys() {
        let w = g.paths.get(t.as_str()).with_context(|| format!("no path {t} in spliced.gfa"))?;
        own.insert(t, (edges(w), w.iter().map(|x| x.0).collect()));
    }
    let mut j: IndexMap<String, HashSet<&str>> = IndexMap::new(); // junction edge -> loci whose transcripts use it
    for (name, w) in g.paths.iter().filter(|(n, _)| !loci.contains_key(**n)) {
        let Some(o) = owner.get(name) else { continue }; // a store path: no transcript
        for e in edges(w).difference(&own.get(o).with_context(|| format!("path {name}: no locus {o}"))?.0) {
            j.entry(e.clone()).or_default().insert(o);
        }
    }
    let ends = |e: &str| { let (x, y) = e.split_once('\t').unwrap(); [&x[..x.len() - 1], &y[..y.len() - 1]].map(str::to_string) };
    let mut rows = j.iter().map(|(e, u)| { let [x, y] = ends(e); Ok(((int(&x)?, int(&y)?, e), u, x, y)) }).collect::<Result<Vec<_>>>()?;
    rows.sort_by(|a, b| a.0.cmp(&b.0));
    let mut s = format!("from\tto\tspecies_using\t{}\n", loci.keys().cloned().collect::<Vec<_>>().join("\t"));
    for ((_, _, e), u, x, y) in rows {
        s += &format!("{e}\t{}", u.len());
        for t in loci.keys() {
            let has = &own[t.as_str()].1;
            s += if u.contains(t.as_str()) { "\tused" } else if has.contains(x.as_str()) && has.contains(y.as_str()) { "\tsite" } else { "\tabsent" };
        }
        s.push('\n');
    }
    Ok(s)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn place(strand: &str, start: i64, end: i64) -> Place {
        Place { contig: "c".into(), strand: strand.into(), start, end }
    }

    #[test]
    fn coordinates_turn_with_the_strand() {
        assert_eq!(place("+", 100, 200).to_genome(&[(0, 10), (24, 34)]), [(100, 110), (124, 134)]);
        assert_eq!(place("-", 100, 200).to_genome(&[(0, 10), (24, 34)]), [(166, 176), (190, 200)]);
    }

    /// The assembly's transcripts whole inside the place, turned to the gene's strand; one that reaches out or lies on the other
    /// strand is not there.
    #[test]
    fn a_locus_holds_the_transcripts_inside_it() {
        let d = tempfile::tempdir().unwrap();
        let p = |x: &str| format!("{}/{x}", d.path().display());
        let s: String = (0..9000).map(|i| ['A', 'c', 'G', 'T', 'T'][(i * i / 7) % 5]).collect();
        put(&p("g.fa"), format!(">c\n{s}\n")).unwrap();
        put(&p("g.fa.fai"), "c\t9000\t3\t9000\t9001\n").unwrap();
        let ex = |st: &str, a: i64, b: i64, t: &str| format!("c\tx\texon\t{}\t{b}\t.\t{st}\t.\ttranscript_id \"{t}\";\n", a + 1);
        put(&p("a.gtf"), ex("-", 3100, 3200, "in") + &ex("-", 3900, 4000, "in") + &ex("-", 3100, 3200, "out") + &ex("-", 8000, 8100, "out") + &ex("+", 3100, 3200, "plus")).unwrap();
        let fa = IndexedFasta::open(&p("g.fa")).unwrap();
        let at = frame(&fa, "c", "-", 3000, 4000).unwrap();
        assert_eq!(at, place("-", 1000, 6000));
        assert_eq!(frame(&fa, "c", "+", 100, 8999).unwrap(), place("+", 0, 9000));
        let l = locus(&fa, &at, Assembly::read(&p("a.gtf")).unwrap().inside(&at)).unwrap();
        assert_eq!(l.tx, IndexMap::from([("in".to_string(), vec![(2000, 2100), (2800, 2900)])]));
        assert_eq!(l.seq.as_bytes(), revcomp(s[1000..6000].to_uppercase().as_bytes()));
        assert!(frame(&fa, "z", "+", 1, 2).is_err());
    }

    #[test]
    fn haplotypes_are_tied_to_their_copy() {
        let d = tempfile::tempdir().unwrap();
        let vcf = format!("{}/h.vcf", d.path().display());
        put(&vcf, "#CHROM\nc\t104\t.\tT\tG\t.\tPASS\t.\tGT:PS\t0|1:1\nc\t106\t.\tCA\tC\t.\tPASS\t.\tGT\t0|1\nc\t107\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\nc\t999\t.\tG\tA\t.\tPASS\t.\tGT\t0|1\n").unwrap();
        let v = read_phased(&vcf).unwrap();
        let (seq, turned) = ("ACGTACGTAC", "GTACGTACGT"); // c:100-110
        let mut s = Store::default();
        assert_eq!(add_haplotypes(&mut s, "F.0", seq, &place("+", 100, 110), &v, '#', true).unwrap(), 1);
        assert_eq!(s.seqs, IndexMap::from([("HAP1#F.0".to_string(), seq.to_string()), ("HAP2#F.0".to_string(), "ACGGACGTAC".to_string())]));
        assert_eq!(s.ties, ["HAP1#F.0\t10\t0\t10\t+\tF.0\t10\t0\t10\t10\t10\t60\tcg:Z:10=", "HAP2#F.0\t10\t0\t10\t+\tF.0\t10\t0\t10\t9\t10\t60\tcg:Z:3=1X6="]);
        let mut s = Store::default();
        assert_eq!(add_haplotypes(&mut s, "F.1", turned, &place("-", 100, 110), &v, ':', false).unwrap(), 1);
        assert_eq!(s.seqs, IndexMap::from([("HAP2:F.1".to_string(), "GTACGTCCGT".to_string())])); // haplotype 1 is the copy itself
        assert_eq!(add_haplotypes(&mut s, "F.2", seq, &place("+", 200, 210), &v, '#', true).unwrap(), 0);
        assert!(add_haplotypes(&mut s, "F.3", "AAAAAAAAAA", &place("+", 100, 110), &v, '#', true).is_err()); // REF is not the genome's base
    }

    /// Two copies 2-3 % apart with three transcripts: the graph merges them, and the skip junction is a site on B. Needs the
    /// tools of the pixi environment `graph`.
    #[test]
    fn two_copies_share_their_junctions() {
        if super::super::need(&["minimap2", "seqwish", "vg"]).is_err() {
            return;
        }
        let mut r = 7u64;
        let mut next = |n: u64| { r = r.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (r >> 33) % n };
        let mut seq = |n: usize| (0..n).map(|_| b"ACGT"[next(4) as usize]).collect::<Vec<u8>>();
        let (e1, i1, e2, i2, e3) = (seq(300), seq(700), seq(250), seq(900), seq(400));
        let mutated = |s: &[u8]| s.iter().enumerate().map(|(i, b)| if i % 45 == 20 { complement(*b) } else { *b }).collect::<Vec<u8>>();
        let text = |v: Vec<Vec<u8>>| String::from_utf8(v.concat()).unwrap();
        let a = text(vec![e1.clone(), i1.clone(), e2.clone(), i2.clone(), e3.clone()]);
        let b = text(vec![mutated(&e1), mutated(&i1)[..500].to_vec(), mutated(&e2), mutated(&i2)[..800].to_vec(), mutated(&e3)]);
        let tx = |v: &[(&str, &[Iv])]| v.iter().map(|(t, ex)| (t.to_string(), ex.to_vec())).collect::<IndexMap<_, _>>();
        let full = [(0, 300), (1000, 1250), (2150, 2550)];
        let loci = Loci::from([
            ("spA".to_string(), Locus { seq: a.clone(), tx: tx(&[("full", &full), ("skip", &[full[0], full[2]])]) }),
            ("spB".to_string(), Locus { seq: b, tx: tx(&[("full", &[(0, 300), (800, 1050), (1850, 2250)])]) }),
        ]);
        let d = tempfile::tempdir().unwrap();
        let dir = d.path().to_str().unwrap();
        let g = build(dir, &loci, "", &Store::default()).unwrap();
        assert!(g.bases * 10 < 12 * a.len() && g.graph.junc["spA"].len() == 3 && g.graph.junc["spB"].len() == 2);
        for f in ["junctions.tsv", "junctions.node.tsv"] {
            let t = read_text(&format!("{dir}/{f}")).unwrap();
            let mut calls: Vec<String> = t.lines().skip(1).map(|l| l.split('\t').skip(3).collect::<Vec<_>>().join(" ")).collect();
            calls.sort();
            assert_eq!(calls, ["used site", "used used", "used used"], "{f}");
        }
    }
}
