//! `xlift graphs` and `xlift famgraphs`: variation graphs that span an assembly's own genome and the genome it was lifted to
//! (after `xlift lift`; minimap2, seqwish, vg on PATH). No read is aligned.
//! graphs: per gene the locus in A and the place it was lifted to in B, A's transcripts and B's assembled transcripts as paths.
//!   OUT.graphs/GENE/{g2g.tsv, g2s.tsv, g2s.gtf (A's chains carried onto B, in B's genome coordinates)}, OUT.graphs/summary.tsv,
//!   OUT.graphs.junctions.tsv = per junction of A where the graph carries it in B and whether the lift put it at the same place.
//! famgraphs: per family of PREFIX.fam.copies.tsv its copies (paths FAMILY.i), the places its genes lifted to (paths
//!   TGT:contig:start-end, or TAG:... per row of --species) with every isoform as a path, and with PREFIX.hap.vcf each copy's two
//!   haplotypes (HAP1:COPY / HAP2:COPY). OUT.famgraphs/FAMILY/{g2g.tsv, isoforms.tsv (each isoform x each place: junctions
//!   carried, chain kept), carried.tsv (each PSV / ALLELE / MIXED site x each place: the base the place spells), places.tsv},
//!   OUT.famgraphs/famgraphs.paths.tsv (the input of `graph tree`), OUT.famgraphs.tsv.
use rustle::guide::chain as introns;
use super::{genes_of, pm, read_gtf, write, Tsv, Tx};
use crate::graph::build::{add_haplotypes, build, frame, locus, read_phased, Assembly, Loci, Place, Store, PAD};
use crate::graph::compare::{self, Graph, Iv};
use crate::graph::{each, gfa, need, site_colors, Gfa, SiteKind, Step};
use anyhow::{Context, Result};
use indexmap::IndexMap;
use rustle::genome::IndexedFasta;
use rustle::{int, read_text};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

#[derive(clap::Args)]
pub struct GraphsArgs {
    a_gtf: String,
    a_fa: String,
    b_fa: String,
    /// The OUT of `xlift lift`
    out: String,
    /// B's own assembly; without it the B locus is a bare path (graph to genome)
    b_gtf: Option<String>,
    #[arg(long, value_delimiter = ',')]
    only: Vec<String>,
    /// The first N lifted multi-exon genes by md5 of the gene id (0 = all)
    #[arg(long, default_value_t = 300)]
    max: usize,
    #[arg(long, default_value_t = 8)]
    threads: usize,
}

#[derive(clap::Args)]
pub struct FamArgs {
    /// Reads PREFIX.fam.copies.tsv and, when it exists, PREFIX.hap.vcf
    prefix: String,
    a_fa: String,
    target_fa: String,
    a_gtf: String,
    /// The OUT of `xlift lift` (with --copies also its OUT.copies.gtf)
    out: String,
    target_gtf: Option<String>,
    /// Several targets in one graph, a line each: tag, genome.fa, the OUT of its lift [, assembly.gtf]; replaces the target
    #[arg(long)]
    species: Option<String>,
    /// The source's name in famgraphs.paths.tsv (default: the last part of PREFIX)
    #[arg(long)]
    source_tag: Option<String>,
    #[arg(long, value_delimiter = ',')]
    only: Vec<String>,
    /// Families with more copies and places are skipped (the pair tables grow with the square)
    #[arg(long, default_value_t = 100)]
    max_copies: usize,
    #[arg(long, default_value_t = 8)]
    threads: usize,
}

fn open(p: &str) -> Result<IndexedFasta> {
    IndexedFasta::open(p).with_context(|| format!("open {p} (needs a current .fai: rustle fasta-index)"))
}

/// A folder name: re.sub(r'[^\w.-]', '_', name)
fn safe(name: &str) -> String {
    name.chars().map(|c| if c.is_alphanumeric() || "_.-".contains(c) { c } else { '_' }).collect()
}

/// An error as a note in a table: its first `n` characters on one line.
fn note(e: &anyhow::Error) -> String {
    e.to_string().chars().take(120).collect::<String>().replace('\n', " ")
}

fn hull<'a>(ex: impl Iterator<Item = &'a Iv> + Clone) -> (i64, i64) {
    (ex.clone().map(|e| e.0).min().unwrap_or(0), ex.map(|e| e.1).max().unwrap_or(0))
}

// ---------- graphs ----------

struct Gene {
    junctions: Vec<(String, String, i64, i64, Vec<String>, bool, bool)>, // A's place; places in B; every site canonical; B uses it
    counts: [usize; 3], // chains, carried, B has it
    share: String,
}

pub fn graphs(a: GraphsArgs) -> Result<()> {
    need(&["minimap2", "seqwish", "vg"]).context("xlift graphs")?;
    let (t, l) = (read_gtf(&a.a_gtf)?, read_gtf(&format!("{}.lifted.gtf", a.out))?);
    let gs = genes_of(&t);
    let asm = a.b_gtf.as_ref().map(|p| Assembly::read(p)).transpose()?;
    let (fa, fb) = (open(&a.a_fa)?, open(&a.b_fa)?);
    let mut ok: Vec<&String> = gs.iter().filter(|(_, ts)| pm(&t[&ts[0]].strand) && ts.iter().any(|x| l.contains_key(x) && t[x].ex.len() > 1)).map(|x| x.0).collect();
    if a.only.is_empty() {
        ok.sort_by_cached_key(|g| rustle::md5(g.as_bytes()));
        ok.truncate(if a.max == 0 { usize::MAX } else { a.max });
    } else {
        ok.retain(|g| a.only.contains(g));
    }
    let root = format!("{}.graphs", a.out);
    std::fs::create_dir_all(&root).with_context(|| format!("create {root}"))?;
    let one = |g: &&String| -> Result<std::result::Result<Gene, String>> {
        let (d, ts) = (format!("{root}/{}", safe(g)), &gs[*g]);
        let place = |fasta: &IndexedFasta, m: &IndexMap<String, Tx>| -> Result<Place> {
            let x = ts.iter().find_map(|i| m.get(i)).unwrap();
            let (s, e) = hull(ts.iter().filter_map(|i| m.get(i)).flat_map(|x| &x.ex));
            frame(fasta, &x.c, &x.strand, s, e)
        };
        if ts.iter().filter_map(|i| l.get(i)).map(|x| (&x.c, &x.strand)).collect::<HashSet<_>>().len() != 1 {
            return Ok(Err("lifted transcripts on two contigs or strands".into()));
        }
        let (pa, pb) = (place(&fa, &t)?, place(&fb, &l)?);
        let la = locus(&fa, &pa, ts.iter().map(|i| (i.clone(), t[i].ex.clone())).collect())?;
        let lb = locus(&fb, &pb, asm.as_ref().map(|x| x.inside(&pb)).unwrap_or_default())?;
        let x = match build(&d, &Loci::from([("A".into(), la), ("B".into(), lb)]), "", &Store::default()) {
            Ok(b) => b.graph,
            Err(e) => return Ok(Err(note(&e))),
        };
        compare::write(&format!("{d}/g2g.tsv"), compare::G2G, &compare::g2g(&x))?;
        let (rows, models, _) = compare::g2s(&x, None, false)?;
        compare::write(&format!("{d}/g2s.tsv"), compare::G2S, &rows)?;
        let mut s = String::new();
        for (_, n, _, can, ex) in models.iter().filter(|m| m.0 == "B") {
            for (p, q) in pb.to_genome(ex) {
                s += &format!("{}\txlift\texon\t{}\t{q}\t.\t{}\t.\tgene_id \"{g}\"; transcript_id \"{g}|{n}\"; canonical \"{}\";\n", pb.contig, p + 1, pb.strand, *can as u8);
            }
        }
        std::fs::write(format!("{d}/g2s.gtf"), s)?;
        let mut junctions = Vec::new();
        for e in x.sorted(x.junc["A"].iter().copied()) {
            let Some(ia) = x.carry(&e, "A") else { continue };
            let (ia, cb) = (pa.to_genome(&[ia])[0], x.carry_all(&e, "B"));
            let at = pb.to_genome(&cb).iter().map(|(s, t)| format!("{}:{}:{s}:{t}", pb.contig, pb.strand)).collect();
            junctions.push((pa.contig.clone(), pa.strand.clone(), ia.0, ia.1, at, !cb.is_empty() && cb.iter().all(|i| x.canonical("B", *i)), x.junc["B"].contains(&e)));
        }
        let kept: Vec<_> = x.chains["A"].iter().filter(|c| x.carry_chain(c, "B").is_some()).collect();
        Ok(Ok(Gene { junctions, counts: [x.chains["A"].len(), kept.len(), kept.iter().filter(|c| x.chains["B"].contains(**c)).count()], share: format!("{:.4}", x.share("A", "B")) }))
    };
    let r = each(&ok, a.threads / 4, one)?;
    let li = Tsv::read(&format!("{}.lift.introns.tsv", a.out))?;
    let mut lifted: HashMap<(String, String, i64, i64), BTreeSet<String>> = HashMap::new(); // A intron -> where the lift put it
    for row in &li.rows {
        let v = |k: &str| li.get(row, k);
        lifted.entry((v("a_contig")?.into(), v("a_strand")?.into(), int(v("a_start")?)?, int(v("a_end")?)?)).or_default().insert(format!("{}:{}:{}:{}", v("b_contig")?, v("b_strand")?, v("b_start")?, v("b_end")?));
    }
    let (mut jr, mut sm, mut n, mut tot) = (Vec::new(), Vec::new(), [0; 4], [0; 6]);
    let none = BTreeSet::new();
    for (g, x) in ok.iter().zip(&r) {
        let x = match x {
            Ok(x) => x,
            Err(e) => {
                sm.push(format!("{g}\t\t\t\t\t\t\t\t{e}"));
                continue;
            }
        };
        for (c, st, s, e, at, site, uses) in &x.junctions {
            let lp = lifted.get(&(c.clone(), st.clone(), *s, *e)).unwrap_or(&none);
            let gp = if at.len() == 1 { Some(&at[0]) } else { None };
            let agrees = gp.filter(|_| !lp.is_empty()).map(|p| lp.contains(p));
            for (i, hit) in [agrees.is_some(), agrees == Some(true), gp.is_some() && lp.is_empty(), gp.is_none() && !lp.is_empty()].into_iter().enumerate() {
                n[i] += hit as usize;
            }
            jr.push(format!("{g}\t{c}\t{st}\t{s}\t{e}\t{}\t{}\t{}\t{}\t{}\t{}", at.len(), at.join(";"), *site as u8, *uses as u8, lp.iter().cloned().collect::<Vec<_>>().join(";"), agrees.map_or(String::new(), |a| (a as u8).to_string())));
        }
        let [ch, cc, has] = x.counts;
        let c = [x.junctions.len(), x.junctions.iter().filter(|j| !j.4.is_empty()).count(), x.junctions.iter().filter(|j| j.6).count(), ch, cc, has];
        c.iter().zip(&mut tot).for_each(|(c, t)| *t += c);
        sm.push(format!("{g}\t{}\t{}\t", c.map(|x| x.to_string()).join("\t"), x.share));
    }
    write(&format!("{}.graphs.junctions.tsv", a.out), "gene\ta_contig\ta_strand\ta_start\ta_end\tb_places\tb_introns\tsite_b\tb_uses\tlift_introns\tlift_agrees", &jr)?;
    write(&format!("{root}/summary.tsv"), "gene\ta_junctions\tcarried\tb_uses\ta_chains\tchains_carried\tb_has_chain\tshared_bases\tnote", &sm)?;
    println!(
        "xlift graphs: {} of {} gene graphs built; junctions of A {}, carried to B {}, B uses {}; chains of A {}, carried {}, B has {}; lift and graph put a junction at the same place {} of {} (graph only {}, lift only {}) -> {root}/, {}.graphs.junctions.tsv",
        r.iter().filter(|x| x.is_ok()).count(), r.len(), tot[0], tot[1], tot[2], tot[3], tot[4], tot[5], n[1], n[0], n[2], n[3], a.out
    );
    Ok(())
}

// ---------- famgraphs ----------

/// A gene of the family, also under a name the lift split off (GENE.2).
fn of_family(gene: &str, genes: &HashSet<&str>) -> bool {
    genes.contains(gene) || gene.rsplit_once('.').is_some_and(|(g, n)| genes.contains(g) && !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()))
}

struct Target {
    tag: String,
    fa: IndexedFasta,
    lifted: IndexMap<String, Tx>, // the first placements, then the extra ones of --copies
    own: Option<Assembly>,
}

impl Target {
    fn open(tag: &str, fa: &str, lift: &str, gtf: Option<&str>) -> Result<Target> {
        let mut lifted = read_gtf(&format!("{lift}.lifted.gtf"))?;
        let extra = format!("{lift}.copies.gtf");
        if std::path::Path::new(&extra).exists() {
            lifted.extend(read_gtf(&extra)?);
        }
        Ok(Target { tag: tag.into(), fa: open(fa)?, lifted, own: gtf.map(Assembly::read).transpose()? })
    }

    /// The family's lifted transcripts, one place per lifted locus: spans less than PAD apart on one strand are one.
    fn places(&self, genes: &HashSet<&str>) -> Result<Vec<(Place, IndexMap<String, Vec<Iv>>)>> {
        let mut by: BTreeMap<(&str, &str), Vec<(i64, i64, &String)>> = BTreeMap::new();
        for (t, x) in self.lifted.iter().filter(|(_, x)| of_family(&x.gene, genes) || genes.contains(x.gene.split('@').next().unwrap())) {
            by.entry((&x.c, &x.strand)).or_default().push((x.ex[0].0, x.ex[x.ex.len() - 1].1, t));
        }
        let mut out = Vec::new();
        for ((c, st), mut v) in by {
            v.sort_unstable();
            let mut end = -1;
            let mut clusters: Vec<Vec<&String>> = Vec::new();
            for (s, e, t) in v {
                if clusters.is_empty() || s > end + PAD {
                    clusters.push(Vec::new());
                }
                clusters.last_mut().unwrap().push(t);
                end = end.max(e);
            }
            for ts in clusters {
                let tx: IndexMap<String, Vec<Iv>> = ts.into_iter().map(|t| (t.clone(), self.lifted[t].ex.clone())).collect();
                let (s, e) = hull(tx.values().flatten());
                out.push((frame(&self.fa, c, st, s, e)?, tx));
            }
        }
        Ok(out)
    }
}

/// A site of the copies and the base every place spells there.
struct Carried {
    kind: SiteKind,
    at: String,
    alleles: String,
    spelled: Vec<String>, // per place, empty = none
}

/// PSV: a bubble over copies and places where two or more copies take different alleles. ALLELE / MIXED: a base where a copy's
/// haplotype path is on another node than the copy (MIXED: the copy's node is a PSV allele, or another path has the other node).
fn carried_sites(g: &Gfa, copies: &[String], places: &[String]) -> Vec<Carried> {
    let one = |b: Vec<u8>| String::from_utf8_lossy(&b).into_owned();
    let walks = copies.iter().chain(places).filter_map(|n| g.paths.get_key_value(n.as_str())).map(|(n, w)| (*n, w.as_slice()));
    let mut col: Vec<_> = site_colors(&g.seq, walks).into_iter().collect();
    col.sort_by_key(|x| x.0);
    let (mut rows, mut psv) = (Vec::new(), HashSet::new());
    for ((a, b), pb) in &col {
        let allele = |n: &String| -> Option<Step> { pb.get(n.as_str()).filter(|c| c.len() == 1).map(|c| c[0]) };
        let nodes: BTreeSet<&str> = copies.iter().filter_map(allele).map(|x| x.0).collect();
        if nodes.len() < 2 {
            continue; // the copies agree: a difference of the target only
        }
        rows.push(Carried {
            kind: SiteKind::Psv,
            at: format!("{}{}..{}{}", a.0, a.1, b.0, b.1),
            alleles: nodes.iter().map(|n| format!("{n}:{}", g.seq[*n])).collect::<Vec<_>>().join(","),
            spelled: places.iter().map(|t| allele(t).map_or(String::new(), |x| one(g.base(x)))).collect(),
        });
        psv.extend(nodes);
    }
    let mut on: HashMap<&str, HashSet<&str>> = HashMap::new();
    for (p, w) in &g.paths {
        for x in w {
            on.entry(x.0).or_default().insert(p);
        }
    }
    let target: Vec<HashSet<Step>> = places.iter().map(|t| g.paths[t.as_str()].iter().copied().collect()).collect();
    for c in copies {
        let w = &g.paths[c.as_str()];
        let (o, rs) = (g.node_at(w), g.spell(w));
        let turned: HashMap<&str, _> = w.iter().copied().collect(); // node -> its direction on the copy
        for (h, hw) in g.paths.iter().filter(|(p, _)| p.starts_with("HAP") && p.split_once(':').is_some_and(|x| x.1 == c)) {
            let (ho, hs) = (g.node_at(hw), g.spell(hw));
            let hturned: HashMap<&str, _> = hw.iter().copied().collect();
            for i in 0..o.len().min(ho.len()) {
                if o[i] == ho[i] || rs[i] == hs[i] {
                    continue;
                }
                let mixed = psv.contains(o[i]) || on[ho[i]].iter().any(|p| p != h && *p != c.as_str());
                rows.push(Carried {
                    kind: if mixed { SiteKind::Mixed } else { SiteKind::Allele },
                    at: format!("{c}:{i}"),
                    alleles: format!("ref:{},alt:{}", rs[i] as char, hs[i] as char),
                    // a place on the copy's node spells its base, one on the haplotype's node the other; on neither: none (until
                    // 2026-12-24 the place's base at the copy's offset, though a place starts PAD bases before its gene)
                    spelled: target
                        .iter()
                        .map(|s| match (s.contains(&(o[i], turned[o[i]])), s.contains(&(ho[i], hturned[ho[i]]))) {
                            (true, _) => (rs[i] as char).to_string(),
                            (_, true) => (hs[i] as char).to_string(),
                            _ => String::new(),
                        })
                        .collect(),
                });
            }
        }
    }
    rows
}

/// g2g rows of every haplotype path against every copy and place, both ways: the share of graph bases as `Graph::share`; the
/// junction and chain columns are 0 (an exact tie carries nothing of its own).
fn haplotype_shares(g: &Gfa, loci: &[String]) -> Vec<Vec<String>> {
    let bases = |p: &str| -> (HashSet<&str>, usize) { let w = &g.paths[p]; (w.iter().map(|x| x.0).collect(), w.iter().map(|x| g.seq[x.0].len()).sum()) };
    let sums: Vec<_> = loci.iter().map(|t| bases(t)).collect();
    let haps: BTreeSet<&str> = g.paths.keys().copied().filter(|p| p.starts_with("HAP1:") || p.starts_with("HAP2:")).collect();
    let mut rows = Vec::new();
    for h in haps {
        let (nh, th) = bases(h);
        for (t, (nt, tt)) in loci.iter().zip(&sums) {
            let share = format!("{:.4}", nh.intersection(nt).map(|n| g.seq[*n].len()).sum::<usize>() as f64 / th.min(*tt) as f64);
            for (a, b) in [(h, t.as_str()), (t.as_str(), h)] {
                rows.push([a, b, share.as_str(), "0", "0", "0", "0", "0", "0"].map(String::from).to_vec());
            }
        }
    }
    rows
}

struct Family {
    /// copies, places, graph bases, isoform rows, chains kept, PSV, ALLELE, MIXED, heterozygous sites
    counts: [usize; 9],
    paths: Vec<String>,
}

pub fn famgraphs(a: FamArgs) -> Result<()> {
    need(&["minimap2", "seqwish", "vg"]).context("xlift famgraphs")?;
    let t = read_gtf(&a.a_gtf)?;
    let source = a.source_tag.clone().unwrap_or_else(|| a.prefix.trim_end_matches('/').rsplit('/').next().filter(|x| !x.is_empty()).unwrap_or("SRC").into());
    let mut targets = Vec::new();
    match &a.species {
        Some(p) => {
            for l in read_text(p)?.lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')) {
                let f: Vec<&str> = l.split('\t').collect();
                let (tag, fa, lift) = (f[0], f.get(1), f.get(2));
                let (Some(fa), Some(lift)) = (fa, lift) else { anyhow::bail!("{p}: tag, genome and lift expected: {l}") };
                targets.push(Target::open(tag, fa, lift, f.get(3).copied().filter(|x| !x.is_empty()))?);
            }
        }
        None => targets.push(Target::open("TGT", &a.target_fa, &a.out, a.target_gtf.as_deref())?),
    }
    let vcf = format!("{}.hap.vcf", a.prefix);
    let phased = if std::path::Path::new(&vcf).exists() { read_phased(&vcf)? } else { Default::default() };
    let fa = open(&a.a_fa)?;
    let table = Tsv::read(&format!("{}.fam.copies.tsv", a.prefix))?;
    let mut fams: BTreeMap<String, Vec<(String, String, Place)>> = BTreeMap::new(); // family -> (copy, gene, place)
    for r in &table.rows {
        let v = |k: &str| table.get(r, k);
        let either = |x: &str, y: &str| v(x).ok().filter(|s| !s.is_empty()).map_or_else(|| v(y), Ok);
        let p = Place { contig: v("chrom")?.into(), strand: v("strand")?.into(), start: int(either("locus_start", "start")?)? - 1, end: int(either("locus_end", "end")?)? };
        let f = v("family_id")?;
        fams.entry(f.into()).or_default().push((format!("{f}.{}", v("copy_idx")?), v("gene_id")?.into(), p));
    }
    fams.retain(|f, _| a.only.is_empty() || a.only.contains(f));
    let fams: Vec<(String, Vec<(String, String, Place)>)> = fams.into_iter().collect();
    let root = format!("{}.famgraphs", a.out);
    std::fs::create_dir_all(&root).with_context(|| format!("create {root}"))?;

    let one = |(fam, rows): &(String, Vec<(String, String, Place)>)| -> Result<std::result::Result<Family, String>> {
        let (dir, genes) = (safe(fam), rows.iter().map(|r| r.1.as_str()).collect::<HashSet<_>>());
        let d = format!("{root}/{dir}");
        let (mut loci, mut store, mut het) = (Loci::new(), Store::default(), 0);
        for (n, _, p) in rows {
            let inside = |x: &Tx| of_family(&x.gene, &genes) && x.c == p.contig && x.strand == p.strand && x.ex[0].0 >= p.start && x.ex[x.ex.len() - 1].1 <= p.end;
            let l = locus(&fa, p, t.iter().filter(|(_, x)| inside(x)).map(|(i, x)| (i.clone(), x.ex.clone())).collect())?;
            het += add_haplotypes(&mut store, n, &l.seq, p, &phased, ':', false)?;
            loci.insert(n.clone(), l);
        }
        let mut places: Vec<(String, &str, Place, usize)> = Vec::new(); // path, target, place, lifted transcripts
        for x in &targets {
            for (p, tx) in x.places(&genes)? {
                let (name, n) = (format!("{}:{}:{}-{}", x.tag, p.contig, p.start, p.end), tx.len());
                loci.insert(name.clone(), locus(&x.fa, &p, x.own.as_ref().map_or(tx, |o| o.inside(&p)))?);
                places.push((name, &x.tag, p, n));
            }
        }
        if places.is_empty() {
            return Ok(Err("no lifted place (the family did not lift to any target)".into()));
        }
        if rows.len() + places.len() > a.max_copies {
            return Ok(Err(format!("above --max-copies {} ({} copies, {} target places)", a.max_copies, rows.len(), places.len())));
        }
        let built = match build(&d, &loci, "", &store) {
            Ok(b) => b,
            Err(e) => return Ok(Err(note(&e))),
        };
        let x: &Graph = &built.graph;
        let text = read_text(&format!("{d}/graph.gfa"))?;
        let g = gfa(&text)?;
        let (copies, tgts): (Vec<String>, Vec<String>) = (rows.iter().map(|r| r.0.clone()).collect(), places.iter().map(|p| p.0.clone()).collect());
        let mut gg = compare::g2g(x);
        gg.extend(haplotype_shares(&g, &[copies.clone(), tgts.clone()].concat()));
        compare::write(&format!("{d}/g2g.tsv"), compare::G2G, &gg)?;

        let sites = carried_sites(&g, &copies, &tgts);
        let dot = |s: &String| if s.is_empty() { ".".to_string() } else { s.clone() };
        let lines: Vec<String> = sites.iter().map(|s| format!("{}\t{}\t{}\t{}", s.kind.name(), s.at, s.alleles, s.spelled.iter().map(dot).collect::<Vec<_>>().join("\t"))).collect();
        write(&format!("{d}/carried.tsv"), &format!("class\twhere\talleles\t{}", tgts.join("\t")), &lines)?;

        let (mut iso, mut kept) = (Vec::new(), 0);
        for c in &copies {
            for (id, ex) in &loci[c].tx {
                let ch = introns(ex).into_iter().filter(|i| i.1 > i.0).map(|i| x.junction(c, i)).collect::<Result<Vec<_>>>()?;
                for t in &tgts {
                    let whole = x.carry_chain(&ch, t).is_some(); // true without a junction
                    kept += whole as usize;
                    let (n, uses) = (ch.iter().filter(|e| !x.carry_all(e, t).is_empty()).count(), ch.iter().filter(|e| x.junc[t].contains(e)).count());
                    iso.push(format!("{id}\t{c}\t{t}\t{}\t{n}\t{uses}\t{}", ch.len(), if ch.is_empty() { "" } else if whole { "1" } else { "0" }));
                }
            }
        }
        write(&format!("{d}/isoforms.tsv"), "transcript\tcopy\ttarget\tjunctions\tcarried\tused\tchain_kept", &iso)?;

        // each place's alignment to a copy with the most matching bases (until 2026-12-24 its first line, to another place too)
        let mut best: HashMap<&str, (i64, f64, &str)> = HashMap::new();
        let paf = read_text(&format!("{d}/loci.paf"))?;
        let is_place: HashSet<&str> = tgts.iter().map(|t| t.as_str()).collect();
        for l in paf.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            let (q, c) = match (is_place.contains(f[0]), is_place.contains(f[5])) {
                (true, false) => (f[0], f[5]),
                (false, true) => (f[5], f[0]),
                _ => continue,
            };
            let (n, id) = (int(f[9])?, int(f[9])? as f64 / int(f[10])?.max(1) as f64);
            if best.get(q).is_none_or(|b| (n, id) > (b.0, b.1)) {
                best.insert(q, (n, id, c));
            }
        }
        let lines: Vec<String> = places
            .iter()
            .map(|(q, _, p, n)| {
                let (c, id) = best.get(q.as_str()).map_or((".", ".".to_string()), |b| (b.2, format!("{:.4}", b.1)));
                format!("{q}\t{}\t{}\t{}\t{}\t{n}\t{c}\t{id}", p.contig, p.start + 1, p.end, p.strand)
            })
            .collect();
        write(&format!("{d}/places.tsv"), "place\tcontig\tstart\tend\tstrand\tlifted_tx\tbest_copy\tidentity", &lines)?;

        let row = |n: &str, species: &str, kind: &str| format!("{n}\t{species}\t{fam}\t{kind}\t{dir}\n");
        let mut paths: Vec<String> = copies.iter().map(|n| row(n, &source, "copy")).collect();
        paths.extend(places.iter().map(|p| row(&p.0, p.1, "place")));
        paths.extend(store.seqs.keys().collect::<BTreeSet<_>>().into_iter().map(|n| row(n, &source, "hap")));
        let class = |k: SiteKind| sites.iter().filter(|s| s.kind == k).count();
        Ok(Ok(Family { counts: [loci.len() - tgts.len(), tgts.len(), built.bases, iso.len(), kept, class(SiteKind::Psv), class(SiteKind::Allele), class(SiteKind::Mixed), het], paths }))
    };
    let r = each(&fams, a.threads / 4, one)?;
    let (mut sm, mut paths, mut tot) = (Vec::new(), String::from("path\tspecies\tfamily\tkind\tdir\n"), [0; 9]);
    for ((fam, _), x) in fams.iter().zip(&r) {
        match x {
            Err(e) => sm.push(format!("{fam}\t\t\tskipped\t\t\t\t\t\t\t\t{e}")),
            Ok(x) => {
                x.paths.iter().for_each(|p| paths += p);
                x.counts.iter().zip(&mut tot).for_each(|(c, t)| *t += c);
                let c = x.counts.map(|n| n.to_string());
                sm.push(format!("{fam}\t{}\t{}\tgraph\t{}\t", c[0], c[1], c[2..].join("\t")));
            }
        }
    }
    std::fs::write(format!("{root}/famgraphs.paths.tsv"), paths)?;
    write(&format!("{}.famgraphs.tsv", a.out), "family\tcopies\ttarget_places\tstatus\tgraph_bp\tisoforms\tisoform_chains_kept\tPSV\tALLELE\tMIXED\thap_het_sites\tnote", &sm)?;
    println!(
        "xlift famgraphs: {} of {} families on a cross-genome transcriptome graph; {} copies, {} target places; isoform chains kept {} of {}; PSV {}, ALLELE {}, MIXED {}; haplotype het sites {} -> {root}/, {}.famgraphs.tsv",
        r.iter().filter(|x| x.is_ok()).count(), r.len(), tot[0], tot[1], tot[4], tot[3], tot[5], tot[6], tot[7], tot[8], a.out
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_gene_the_lift_split_stays_in_its_family() {
        let g = HashSet::from(["g", "h.1"]);
        assert_eq!(["g", "g.2", "h.1", "h.1.3", "h", "g.x", "gg"].map(|x| of_family(x, &g)), [true, true, true, true, false, false, false]);
        assert_eq!(safe("F 1:a/b.c-d_e"), "F_1_a_b.c-d_e");
    }

    #[test]
    fn places_say_which_allele_they_spell() {
        let g = gfa("S\t1\tACGT\nS\t2\tA\nS\t3\tTT\nS\t4\tC\nS\t6\tAT\nP\tc1\t1+,2+,3+\nP\tc2\t1+,4+,3+\nP\tTGT:k\t1+,2+,3+\nP\tHAP1:c1\t1+,2+,6+\n").unwrap();
        let s = carried_sites(&g, &["c1".into(), "c2".into()], &["TGT:k".into()]);
        let rows: Vec<String> = s.iter().map(|x| format!("{} {} {} {}", x.kind.name(), x.at, x.alleles, x.spelled.join(" "))).collect();
        assert_eq!(rows, ["PSV 1+..3+ 2:A,4:C A", "ALLELE c1:5 ref:T,alt:A T"]);
        // places that start before the copy: on the haplotype's node, on the copy's, on neither
        let g = gfa("S\t0\tGGGGGGG\nS\t1\tACGT\nS\t2\tA\nS\t3\tTT\nS\t6\tAT\nP\tc1\t1+,2+,3+\nP\tTGT:h\t0+,1+,2+,6+\nP\tTGT:c\t0+,1+,2+,3+\nP\tTGT:n\t0+,1+\nP\tHAP1:c1\t1+,2+,6+\n").unwrap();
        let s = carried_sites(&g, &["c1".into()], &["TGT:h".into(), "TGT:c".into(), "TGT:n".into()]);
        assert_eq!(s[0].spelled, ["A", "T", ""]);
    }

    #[test]
    fn haplotype_shares_are_shared_bases_over_the_shorter_path() {
        let g = gfa("S\t1\tACGT\nS\t2\tA\nS\t6\tAT\nP\tc1\t1+,2+\nP\tc2\t1+,6+\nP\tHAP1:c1\t1+,6+\n").unwrap();
        let r: Vec<String> = haplotype_shares(&g, &["c1".into(), "c2".into()]).iter().map(|r| r[..3].join(" ")).collect();
        assert_eq!(r, ["HAP1:c1 c1 0.8000", "c1 HAP1:c1 0.8000", "HAP1:c1 c2 1.0000", "c2 HAP1:c1 1.0000"]);
    }
}
