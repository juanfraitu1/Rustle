//! `rustle copies-bench STEP`: the copies benchmark on reads of known origin (register 1903; driver stage `copies_bench`,
//! tools/run_tools.sh runs the assemblers).
//!
//! `plant`: reads at the copies of known gene families, the copy of origin of every read recorded.
//!   Copies: the protein-coding members of the named families below on the annotation (CHM13 CAT/Liftoff; DENOVO_CAT_TSV = its
//!   gene table), or with --from-run (any genome, no annotation) the copies of every family of >= 2 loci in the run's own copy
//!   table, and as their isoforms the run's own transcripts at those loci. The genome needs its .fai.
//!   Per copy up to --isoforms transcripts with distinct intron chains (most exons first, then longest); a copy's reads go
//!   2 : 1 to its first and second isoform.
//!   --private RATE (register 1924; default 0 = the sample is the reference): every copy gets its own variants at RATE per
//!   exonic base (80% substitutions, 10% one-base deletions, 10% one-base insertions), by genome position so its isoforms share
//!   them; the reads come from that sequence. Writes sample.fa (the sample's transcripts) and private.tsv.
//!   --het RATE (register 1927; needs --private > 0): every copy gets a second allele = its private variants plus heterozygous
//!   ones at RATE; each read is drawn from one of the two alleles at random (read index ends in .h2 for the second). Writes
//!   sample.h2.fa and het.tsv.
//!   Scenarios (per family, drawn with --seed): E every copy --reads reads; D one copy 10 x --reads, the others --reads / 3;
//!   S half of the copies (rounded down) silent, the others --reads (families of >= 2 copies).
//!   Reads: the transcript's sequence on its strand; a share --full complete, the others cut at the 5' end at a uniform point
//!   leaving >= 500 bases; then 0..--ragged bases are taken off each end, so reads of one transcript do not all share their two
//!   coordinates (with --ragged 0, the setting of rows 1903-1911, they are coordinate duplicates, which Rustle counts once
//!   toward its 2-read floor: row 1916); substitutions, insertions, deletions per base. No read is a readthrough or a chimera.
//!   Writes DIR/loci.gtf (planted transcripts; gene_id = copy; attributes family, name), plan.tsv (family, copy, name,
//!   transcript, exons, length, reads per scenario), SC.fq, SC.truth.tsv (read, copy, transcript). The random numbers are
//!   CPython's, so a seed gives the reads the script (tools/plant.py until 2026-12-24) gave.
//!
//! `score`: a transcript belongs to the planted copy it shares the most exon bases with (same strand, or either strand when it
//!   has none; >= 50 bases); otherwise it is `elsewhere`. Per tool:
//!   copies      expressed copies with a transcript (recall = / expressed copies); copies with a transcript that are silent
//!               (planted 0 reads) are false copies: precision = expressed copies called / copies called
//!   isoforms    planted isoforms (>= 1 read) whose intron chain a transcript of that copy reproduces exactly (a one-exon
//!               isoform: a one-exon transcript covering >= 80% of it and inside it by >= 80%); recall and, over the tool's
//!               transcripts on planted copies, precision
//!   joined      distinct transcripts with >= 50 exon bases on two or more copies
//!   elsewhere   transcripts on no planted copy
//!
//! `units` (register 1906): DIR/units.tsv: copies whose planted isoforms are identical in sequence share a unit; DIR/copies.fa:
//!   the first isoform of each copy, on its strand; DIR/dist.tsv (family, copy_a, copy_b, edits): minimap2 asm20 of the copies
//!   of a family against each other, edits = NM + bases of either sequence outside the alignment, best alignment per pair, a
//!   pair with no alignment is absent; DIR/families.tsv: per family copies, units, the smallest and the median pairwise edits,
//!   chromosomes, span, strands.
//! `units-score`: a unit is expressed when any member has planted reads. Per tool: unit recall and precision; silent copies with
//!   a transcript and expressed copies without one, by the edits to the nearest expressed (for silent) / other expressed (for
//!   missed) copy of the family: 0, 1-5, 6-20, > 20 (no aligned partner counts as > 20).
//! `tied-share` (rows 1873, 1874, 1877): reads placed alone on the true locus / another locus / no locus, the tied reads
//!   (minimap2 ms, exact band, as `eq-classes`), and on those the mean share two sharing rules give the true locus: the EM of
//!   `eq-classes` and EQUAL (1 / class size). UNPOOL=1 gives every class its own no-locus member instead
//!   of one genome-wide `outside` (row 1877). Writes OUT, OUT.loci.tsv (per locus: true and predicted counts), OUT.groups.tsv.
use super::eq_classes::{load_meta, summarise};
use super::{contigs_of, each_record, em_weighted, load_loci, load_ties, locus_of, parse, rc, scan, windows, Iv, Part, OUTSIDE};
use crate::graph::tree::Mt;
use rustle::py_sum;
use anyhow::{bail, ensure, Context, Result};
use indexmap::{IndexMap, IndexSet};
use rayon::prelude::*;
use rustle::{create, genome::IndexedFasta, int, introns_of, merge_ivs, open_text, quoted, read_text};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::{BufRead, Write};

#[derive(clap::Subcommand)]
pub enum Step {
    /// plant reads: ANNOT.gff3.gz GENOME.fa DIR, or --from-run RUN.gtf RUN.fam.copies.tsv GENOME.fa DIR
    Plant(Plant),
    /// copy and isoform recall / precision of assemblies of the planted reads
    Score {
        dir: String,
        scenario: String,
        #[arg(required = true, value_name = "LABEL=GTF")]
        tools: Vec<String>,
        /// one more row per family
        #[arg(long)]
        families: bool,
        #[arg(long)]
        out: Option<String>,
    },
    /// units of identical copies and the divergence between copies (minimap2 on PATH)
    Units {
        dir: String,
        genome: String,
        #[arg(default_value = "8")]
        threads: String,
    },
    /// recall / precision by unit, wrong and missed copies by divergence
    UnitsScore {
        dir: String,
        scenario: String,
        #[arg(required = true, value_name = "LABEL=GTF")]
        tools: Vec<String>,
        /// comma list: only these families
        #[arg(long)]
        families: Option<String>,
        #[arg(long)]
        out: Option<String>,
    },
    /// where reads of known origin are placed, and the share the tied ones give their true locus
    TiedShare {
        gtf: String,
        bam: String,
        as_table: String,
        /// read <tab> locus of origin (a read PARENT|k falls back on PARENT)
        truth: String,
        out: String,
        #[arg(default_value_t = 32)]
        threads: usize,
    },
}

#[derive(clap::Args)]
pub struct Plant {
    #[arg(long, num_args = 2, value_names = ["GTF", "COPIES"])]
    from_run: Option<Vec<String>>,
    /// [ANNOT.gff3.gz] GENOME.fa DIR
    #[arg(required = true, num_args = 2..=3)]
    paths: Vec<String>,
    #[arg(long, default_value = "E,D,S")]
    scenarios: String,
    #[arg(long, default_value_t = 60)]
    reads: u64,
    #[arg(long, default_value_t = 2)]
    isoforms: usize,
    #[arg(long, default_value_t = 1903)]
    seed: i64,
    #[arg(long, default_value_t = 0.001)]
    sub: f64,
    #[arg(long, default_value_t = 0.002)]
    ins: f64,
    #[arg(long, default_value_t = 0.002)]
    dele: f64,
    #[arg(long, default_value_t = 0.7)]
    full: f64,
    #[arg(long, default_value_t = 20)]
    ragged: usize,
    #[arg(long, default_value_t = 0.0)]
    private: f64,
    #[arg(long, default_value_t = 0.0)]
    het: f64,
}

impl Plant {
    /// the read error model alone, at its defaults, for `mutate`
    pub(super) fn errors() -> Plant {
        use clap::{Args, FromArgMatches};
        let m = Plant::augment_args(clap::Command::new("plant")).get_matches_from(["plant", "", ""]);
        Plant::from_arg_matches(&m).expect("defaults")
    }
}

pub fn run(step: Step) -> Result<()> {
    match step {
        Step::Plant(a) => plant(&a),
        Step::Score { dir, scenario, tools, families, out } => score_tools(&dir, &scenario, &tools, families, out.as_deref()),
        Step::Units { dir, genome, threads } => units(&dir, &genome, &threads),
        Step::UnitsScore { dir, scenario, tools, families, out } => units_score(&dir, &scenario, &tools, families.as_deref(), out.as_deref()),
        Step::TiedShare { gtf, bam, as_table, truth, out, threads } => tied_share(&gtf, &bam, &as_table, &truth, &out, threads),
    }
}

// ---------- plant ----------

/// The named multi-copy families (seven autosomal or X ones, then the nine Y-ampliconic ones of IsoCon), in table order.
pub(crate) const FAMILIES: [&str; 16] = ["NPIP", "TBC1D3", "GOLGA8", "GOLGA6L", "CT47A", "XAGE", "SPATA31", "BPY2", "CDY", "DAZ", "HSFY", "PRY", "RBMY", "TSPY", "VCY", "XKRY"];

/// The one of [`FAMILIES`] a gene symbol belongs to.
pub(crate) fn named_family(name: &str) -> Option<&'static str> {
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    let letter = |s: &str, last: u8| matches!(s.as_bytes(), [b] if (b'A'..=last).contains(b));
    let starts = |p: &'static str| name.starts_with(p).then_some(p);
    if name.starts_with("NPIPA") || name.starts_with("NPIPB") {
        return Some("NPIP");
    }
    if let Some(f) = ["GOLGA8", "GOLGA6L", "CT47A", "XAGE", "SPATA31"].into_iter().find_map(starts) {
        return Some(f);
    }
    let f = ["TBC1D3", "BPY2", "CDY", "DAZ", "HSFY", "PRY", "RBMY", "TSPY", "VCY", "XKRY"].into_iter().find_map(starts)?;
    let r = &name[f.len()..];
    let ok = match f {
        "TBC1D3" => r.is_empty() || letter(r, b'L') || r.strip_prefix('P').is_some_and(digits),
        "BPY2" => matches!(r, "" | "B" | "C"),
        "CDY" => r.strip_prefix(['1', '2']).is_some_and(|x| matches!(x, "" | "A" | "B")),
        "DAZ" => matches!(r, "1" | "2" | "3" | "4"),
        "HSFY" => matches!(r, "1" | "2"),
        "RBMY" => r.strip_prefix('1').is_some_and(|x| x.is_char_boundary(1) && x.len() <= 2 && letter(&x[..1], b'J') && (x.len() == 1 || digits(&x[1..]))),
        "TSPY" => digits(r),
        "VCY" => matches!(r, "" | "1B"),
        _ => matches!(r, "" | "2"), // PRY, XKRY
    };
    ok.then_some(f)
}

type Models = BTreeMap<String, BTreeMap<String, Vec<Iv>>>; // copy -> transcript -> sorted exons, 1-based closed

/// up to k transcripts with distinct intron chains, most exons then longest
fn pick_isoforms(txs: &BTreeMap<String, Vec<Iv>>, k: usize) -> Vec<String> {
    let mut order: Vec<(&String, &Vec<Iv>)> = txs.iter().collect();
    order.sort_by_key(|(_, e)| (std::cmp::Reverse(e.len()), -e.iter().map(|x| x.1 - x.0 + 1).sum::<i64>()));
    let mut seen: HashSet<(Vec<Iv>, Option<Iv>)> = HashSet::new();
    order.retain(|(_, e)| seen.insert((introns_of(e).collect(), (e.len() == 1).then(|| e[0]))));
    order.into_iter().take(k).map(|x| x.0.clone()).collect()
}

/// {family: copies} -> {copy: reads} of scenarios E, D, S
fn plan_counts(fam: &BTreeMap<String, Vec<String>>, reads: u64, rng: &mut Mt) -> [(&'static str, BTreeMap<String, u64>); 3] {
    let [mut e, mut d, mut s]: [BTreeMap<String, u64>; 3] = Default::default();
    for gs in fam.values() {
        let deep = rng.randbelow(gs.len() as u64) as usize;
        for (i, g) in gs.iter().enumerate() {
            e.insert(g.clone(), reads);
            d.insert(g.clone(), if i == deep { 10 * reads } else { (reads / 3).max(1) });
        }
        if gs.len() >= 2 {
            let silent = rng.sample(gs.len(), gs.len() / 2);
            s.extend(gs.iter().enumerate().map(|(i, g)| (g.clone(), if silent.contains(&i) { 0 } else { reads })));
        }
    }
    [("E", e), ("D", d), ("S", s)]
}

/// n reads over k isoforms, 2 : 1 for two
fn split(n: u64, k: usize) -> Vec<u64> {
    if k == 1 {
        return vec![n];
    }
    let a = (2 * n + 1) / 3; // round(n * 2 / 3), never a tie
    let mut v = vec![0; k];
    (v[0], v[1]) = (a, n - a);
    v
}

/// random.randint(0, n)
fn upto(rng: &mut Mt, n: usize) -> usize {
    rng.randbelow(n as u64 + 1) as usize
}

/// random.choice of ACGT without `not`
fn base(rng: &mut Mt, not: u8) -> u8 {
    let o: Vec<u8> = b"ACGT".iter().copied().filter(|b| *b != not).collect();
    o[rng.randbelow(o.len() as u64) as usize]
}

pub(super) fn mutate(mut s: &[u8], rng: &mut Mt, a: &Plant) -> Vec<u8> {
    if rng.res53() >= a.full && s.len() > 500 {
        s = &s[upto(rng, s.len() - 500)..];
    }
    if a.ragged > 0 && s.len() > 4 * a.ragged + 100 {
        let (x, y) = (upto(rng, a.ragged), upto(rng, a.ragged));
        s = &s[x..s.len() - y];
    }
    let mut o = Vec::with_capacity(s.len() + 16);
    for &b in s {
        let x = rng.res53();
        if x < a.sub {
            o.push(base(rng, b));
        } else if x < a.sub + a.ins {
            o.extend([b, base(rng, 0)]);
        } else if x >= a.sub + a.ins + a.dele {
            o.push(b);
        }
    }
    o
}

/// A variant of one base: S = another base, D = none, I = one more after it.
#[derive(Clone, Copy)]
struct Variant(u8, u8);

impl Variant {
    fn draw(rng: &mut Mt, rate: f64, b: u8, free: bool) -> Option<Variant> {
        let u = rng.res53();
        if u >= rate || !free {
            None
        } else if u < rate * 0.8 {
            Some(Variant(b'S', base(rng, b)))
        } else if u < rate * 0.9 {
            Some(Variant(b'D', 0))
        } else {
            Some(Variant(b'I', base(rng, 0)))
        }
    }
    /// what stands in place of base `b` of the reference; `now` = without the variant
    fn apply(v: Option<Variant>, b: u8, now: Vec<u8>) -> Vec<u8> {
        match v {
            None => now,
            Some(Variant(b'S', x)) => vec![x],
            Some(Variant(b'D', _)) => vec![],
            Some(Variant(_, x)) => vec![b, x],
        }
    }
}

type Variants = BTreeMap<String, BTreeMap<i64, Option<Variant>>>; // copy -> genome position

struct Source {
    family: HashMap<String, String>,          // copy -> family
    name: HashMap<String, String>,            // copy -> name (absent: the copy itself)
    tx: Models,
    loc: HashMap<String, (String, String)>, // transcript -> contig, strand
}

fn from_run(gtf: &str, copies: &str) -> Result<Source> {
    let text = read_text(copies)?;
    let mut rows = text.lines().map(|l| l.split('\t').collect::<Vec<_>>());
    let head = rows.next().with_context(|| format!("{copies} is empty"))?;
    let col = |n: &str| head.iter().position(|h| *h == n).with_context(|| format!("{copies} has no column {n}"));
    let (g, f) = (col("gene_id")?, col("family_id")?);
    let mut fam: IndexMap<&str, IndexSet<&str>> = IndexMap::new();
    for r in rows {
        ensure!(r.len() > g.max(f), "{copies}: a short line: {}", r.join("\t"));
        fam.entry(r[f]).or_default().insert(r[g]);
    }
    let family: HashMap<String, String> = fam.iter().filter(|x| x.1.len() >= 2).flat_map(|(f, gs)| gs.iter().map(|g| (g.to_string(), f.to_string()))).collect();
    let (mut tx, mut loc) = (Models::new(), HashMap::new());
    for l in read_text(gtf)?.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || f[2] != "exon" {
            continue;
        }
        if let (Some(g), Some(t)) = (quoted(f[8], "gene_id \""), quoted(f[8], "transcript_id \"")) {
            if family.contains_key(g) {
                tx.entry(g.into()).or_default().entry(t.into()).or_default().push((int(f[3])?, int(f[4])?));
                loc.insert(t.to_string(), (f[0].to_string(), if f[6] == "-" { "-" } else { "+" }.to_string()));
            }
        }
    }
    Ok(Source { family, name: HashMap::new(), tx, loc })
}

fn from_annotation(gff: &str) -> Result<Source> {
    let table = std::env::var("DENOVO_CAT_TSV").context("set DENOVO_CAT_TSV (the gene table of the CHM13 annotation)")?;
    ensure!(std::env::var("DENOVO_SPLIT_REFSEQ").map_or(true, |v| v.is_empty()), "plant does not know DENOVO_SPLIT_REFSEQ (split genes have no transcripts in the annotation)");
    let (mut family, mut name) = (HashMap::new(), HashMap::new());
    for l in open_text(&table)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() > 2, "{table}: fewer than three columns: {l}");
        if let (Some(k), "protein_coding") = (named_family(f[1]), f[2]) {
            family.insert(f[0].to_string(), k.to_string());
            name.insert(f[0].to_string(), f[1].to_string());
        }
    }
    let (mut tx, mut loc, mut gene_of) = (Models::new(), HashMap::new(), HashMap::<String, String>::new());
    for l in open_text(gff)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || !matches!(f[2], "transcript" | "exon") {
            continue;
        }
        let at = |k: &str| f[8].split(';').filter_map(|x| x.split_once('=')).filter(|x| x.0 == k).next_back().map(|x| x.1);
        let Some(up) = at("Parent") else { continue };
        if f[2] == "exon" {
            if let Some(g) = gene_of.get(up) {
                tx.entry(g.clone()).or_default().entry(up.into()).or_default().push((int(f[3])?, int(f[4])?));
            }
        } else if family.contains_key(up) {
            let id = at("ID").with_context(|| format!("{gff}: a transcript without ID: {l}"))?;
            gene_of.insert(id.into(), up.into());
            loc.insert(id.to_string(), (f[0].to_string(), f[6].to_string()));
        }
    }
    Ok(Source { family, name, tx, loc })
}

fn open_genome(fa: &str) -> Result<IndexedFasta> {
    IndexedFasta::open(fa).with_context(|| format!("open {fa} and {fa}.fai (rustle fasta-index {fa})"))
}

/// the bases under 1-based closed exons, upper case, genome strand
fn spliced(fa: &IndexedFasta, contig: &str, ex: &[Iv]) -> Result<Vec<u8>> {
    let mut s = Vec::new();
    for &(a, b) in ex {
        s.extend(fa.fetch(contig, a - 1, b).with_context(|| format!("no sequence for {contig}:{a}-{b}"))?);
    }
    s.make_ascii_uppercase();
    Ok(s)
}

fn plant(a: &Plant) -> Result<()> {
    ensure!(a.het <= 0.0 || a.private > 0.0, "--het needs --private > 0 (the second allele is built on the private variants)");
    let (mut src, [genome, out]) = match (&a.from_run, &a.paths[..]) {
        (Some(r), [g, o]) => (from_run(&r[0], &r[1])?, [g, o]),
        (None, [annot, g, o]) => (from_annotation(annot)?, [g, o]),
        _ => bail!("plant takes ANNOT.gff3.gz GENOME.fa DIR, or --from-run GTF COPIES GENOME.fa DIR"),
    };
    let fa = open_genome(genome)?;
    std::fs::create_dir_all(out).with_context(|| format!("create {out}"))?;
    let file = |n: &str| create(&format!("{out}/{n}"));
    // the reads, the private variants and the second alleles each draw from a stream of their own
    let (mut rng, mut prng, mut hrng) = (Mt::seed_int(a.seed), Mt::seed_int(a.seed * 7919 + 1), Mt::seed_int(a.seed * 104729 + 3));
    let (mut private, mut het): (Variants, Variants) = Default::default();
    let (mut seqs, mut seqs2): (BTreeMap<String, Vec<u8>>, BTreeMap<String, Vec<u8>>) = Default::default();
    let mut iso: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let name = |g: &str| src.name.get(g).cloned().unwrap_or_else(|| g.to_string());
    let mut w = file("loci.gtf")?;
    for (g, txs) in src.tx.iter_mut() {
        txs.values_mut().for_each(|e| e.sort_unstable());
        let picked = pick_isoforms(txs, a.isoforms);
        for t in &picked {
            let (ex, (c, st)) = (&txs[t], &src.loc[t]);
            let on_strand = |s: Vec<u8>| if st == "-" { rc(&s) } else { s };
            let mut s = spliced(&fa, c, ex)?;
            if a.private > 0.0 {
                let pos: Vec<i64> = ex.iter().flat_map(|&(x, y)| x..=y).collect();
                ensure!(pos.len() == s.len(), "transcript {t} runs over the end of {c}");
                let pv = private.entry(g.clone()).or_default();
                let one: Vec<Vec<u8>> = pos.iter().zip(&s).map(|(p, &b)| Variant::apply(*pv.entry(*p).or_insert_with(|| Variant::draw(&mut prng, a.private, b, true)), b, vec![b])).collect();
                if a.het > 0.0 {
                    let hv = het.entry(g.clone()).or_default();
                    let two = pos.iter().zip(&s).zip(&one).flat_map(|((p, &b), now)| Variant::apply(*hv.entry(*p).or_insert_with(|| Variant::draw(&mut hrng, a.het, b, pv[p].is_none())), b, now.clone()));
                    seqs2.insert(t.clone(), on_strand(two.collect()));
                }
                s = one.concat();
            }
            seqs.insert(t.clone(), on_strand(s));
            let at = format!("gene_id \"{g}\"; transcript_id \"{t}\"; family \"{}\"; ref_gene_name \"{}\";", src.family[g], name(g));
            writeln!(w, "{c}\tplant\ttranscript\t{}\t{}\t.\t{st}\t.\t{at}", ex[0].0, ex[ex.len() - 1].1)?;
            for (x, y) in ex {
                writeln!(w, "{c}\tplant\texon\t{x}\t{y}\t.\t{st}\t.\t{at}")?;
            }
        }
        iso.insert(g.clone(), picked);
    }
    w.flush()?;
    for (on, fasta, table, s, v) in [(a.private, "sample.fa", "private.tsv", &seqs, &private), (a.het, "sample.h2.fa", "het.tsv", &seqs2, &het)] {
        if on <= 0.0 {
            continue;
        }
        let (mut f, mut t) = (file(fasta)?, file(table)?);
        for (id, s) in s {
            writeln!(f, ">{id}\n{}", std::str::from_utf8(s)?)?;
        }
        writeln!(t, "copy\tposition\tvariant")?;
        for (g, p, v) in v.iter().flat_map(|(g, ps)| ps.iter().filter_map(move |(p, v)| v.map(|v| (g, p, v)))) {
            writeln!(t, "{g}\t{p}\t{}", if v.0 == b'D' { "D".to_string() } else { format!("{}{}", v.0 as char, v.1 as char) })?;
        }
        f.flush()?;
        t.flush()?;
    }
    let mut fam: BTreeMap<String, Vec<String>> = BTreeMap::new();
    iso.keys().for_each(|g| fam.entry(src.family[g].clone()).or_default().push(g.clone()));
    let plan = plan_counts(&fam, a.reads, &mut rng);
    let mut per: Vec<(&str, BTreeMap<&String, Vec<u64>>)> = Vec::new(); // scenario -> copy -> reads of its isoforms
    for sc in a.scenarios.split(',') {
        let p = plan.iter().find(|p| p.0 == sc).with_context(|| format!("no scenario {sc:?} (E, D, S)"))?;
        per.push((sc, p.1.iter().map(|(g, n)| (g, split(*n, iso[g].len()))).collect()));
    }
    let mut w = file("plan.tsv")?;
    writeln!(w, "family\tcopy\tname\ttranscript\texons\tlength\t{}", a.scenarios.replace(',', "\t"))?;
    let mut order: Vec<&String> = iso.keys().collect();
    order.sort_by_cached_key(|g| (&src.family[*g], name(g)));
    for g in order {
        for (i, t) in iso[g].iter().enumerate() {
            write!(w, "{}\t{g}\t{}\t{t}\t{}\t{}", src.family[g], name(g), src.tx[g][t].len(), seqs[t].len())?;
            for (_, p) in &per {
                write!(w, "\t{}", p.get(g).map_or("NA".to_string(), |n| n[i].to_string()))?;
            }
            writeln!(w)?;
        }
    }
    w.flush()?;
    for (sc, p) in &per {
        let (mut q, mut truth, mut n) = (file(&format!("{sc}.fq"))?, file(&format!("{sc}.truth.tsv"))?, 0);
        for (g, counts) in p {
            for (t, k) in iso[*g].iter().zip(counts) {
                for i in 0..*k {
                    let second = seqs2.get(t).filter(|_| hrng.res53() < 0.5);
                    let s = mutate(second.unwrap_or(&seqs[t]), &mut rng, a);
                    let read = format!("{sc}|{g}|{t}|{i}{}", if second.is_some() { ".h2" } else { "" });
                    writeln!(q, "@{read}\n{}\n+\n{}", std::str::from_utf8(&s)?, "I".repeat(s.len()))?;
                    writeln!(truth, "{read}\t{g}\t{t}")?;
                    n += 1;
                }
            }
        }
        q.flush()?;
        truth.flush()?;
        println!("{sc} copies {} silent {} reads {n}", p.len(), p.values().filter(|c| c.iter().sum::<u64>() == 0).count());
    }
    Ok(())
}

// ---------- score ----------

struct Tx {
    chrom: String,
    strand: String,
    ex: Vec<Iv>, // half-open
    gene: String,
}

fn load_gtf(path: &str) -> Result<IndexMap<String, Tx>> {
    let mut tx: IndexMap<String, Tx> = IndexMap::new();
    for l in open_text(path)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || f[2] != "exon" {
            continue;
        }
        let e = (int(f[3])? - 1, int(f[4])?);
        let Some(t) = quoted(f[8], "transcript_id \"").filter(|_| e.0 < e.1) else { continue };
        let x = tx.entry(t.to_string()).or_insert_with(|| Tx { chrom: String::new(), strand: String::new(), ex: Vec::new(), gene: String::new() });
        x.ex.push(e);
        (x.chrom, x.strand, x.gene) = (f[0].into(), f[6].into(), quoted(f[8], "gene_id \"").unwrap_or(".").into());
    }
    tx.values_mut().for_each(|t| t.ex.sort_unstable());
    Ok(tx)
}

struct Copy {
    id: String,
    family: String,
    chrom: String,
    strand: String,
    ex: Vec<Iv>, // union of its planted transcripts
    reads: i64,
    iso: Vec<Vec<Iv>>, // the planted isoforms with a read
}

/// the copies of a scenario: loci.gtf and the scenario's column of plan.tsv
fn load_plan(dir: &str, sc: &str) -> Result<Vec<Copy>> {
    let text = read_text(&format!("{dir}/plan.tsv"))?;
    let mut rows = text.lines().map(|l| l.split('\t').collect::<Vec<_>>());
    let at = rows.next().and_then(|h| h.iter().position(|x| *x == sc)).with_context(|| format!("{dir}/plan.tsv has no scenario {sc}"))?;
    let (mut planted, mut family) = (HashMap::new(), HashMap::new());
    for r in rows {
        ensure!(r.len() > at, "{dir}/plan.tsv: a short line: {}", r.join("\t"));
        family.insert(r[1], r[0]);
        if r[at] != "NA" {
            planted.insert(r[3], int(r[at])?);
        }
    }
    let truth = load_gtf(&format!("{dir}/loci.gtf"))?;
    let keep: HashSet<&str> = planted.keys().map(|t| truth.get(*t).map(|x| x.gene.as_str()).with_context(|| format!("{t} of plan.tsv is not in loci.gtf"))).collect::<Result<_>>()?;
    let mut out: IndexMap<&str, Copy> = IndexMap::new();
    for (t, x) in truth.iter().filter(|x| keep.contains(x.1.gene.as_str())) {
        let g = x.gene.as_str();
        let c = out.entry(g).or_insert_with(|| Copy { id: g.into(), family: family.get(g).copied().unwrap_or("").into(), chrom: String::new(), strand: String::new(), ex: Vec::new(), reads: 0, iso: Vec::new() });
        let n = planted.get(t.as_str()).copied().unwrap_or(0);
        (c.chrom, c.strand, c.reads) = (x.chrom.clone(), x.strand.clone(), c.reads + n);
        c.ex.extend(&x.ex);
        if n > 0 {
            c.iso.push(x.ex.clone());
        }
    }
    out.values_mut().for_each(|c| c.ex = merge_ivs(std::mem::take(&mut c.ex)));
    Ok(out.into_values().collect())
}

#[derive(Default, Clone)]
struct Counts {
    expressed: i64,
    expressed_called: i64,
    silent: i64,
    silent_called: i64,
    isoforms: i64,
    isoforms_found: i64,
    on_copies: i64,
    exact: i64,
    joined: i64,
    elsewhere: i64,
}

/// -> the counts over all copies, per family, and which copies have a transcript
fn score(copies: &[Copy], tool: &IndexMap<String, Tx>) -> (Counts, BTreeMap<String, Counts>, Vec<bool>) {
    let (mut all, mut per): (Counts, BTreeMap<String, Counts>) = Default::default();
    let mut by: HashMap<&str, Vec<usize>> = HashMap::new();
    copies.iter().enumerate().for_each(|(i, c)| by.entry(&c.chrom).or_default().push(i));
    let mut called = vec![false; copies.len()];
    let mut got: HashSet<(usize, usize)> = HashSet::new();
    let mut add = |all: &mut Counts, i: usize, f: &dyn Fn(&mut Counts)| {
        f(all);
        f(per.entry(copies[i].family.clone()).or_default());
    };
    for t in tool.values() {
        let mut hits: Vec<(i64, &str, usize)> = Vec::new();
        for &i in by.get(t.chrom.as_str()).into_iter().flatten() {
            let c = &copies[i];
            // a strand of `` or `+-` never equals the copy's (Python's substring test)
            if matches!(t.strand.as_str(), "+" | "-" | "" | "+-") && t.strand != c.strand {
                continue;
            }
            let n = rustle::shared_bases(&t.ex, &c.ex);
            if n >= 50 {
                hits.push((n, &c.id, i));
            }
        }
        let Some(&(_, _, i)) = hits.iter().max() else {
            all.elsewhere += 1;
            continue;
        };
        called[i] = true;
        let chain: Vec<Iv> = introns_of(&t.ex).collect();
        let mut exact = false;
        for (k, p) in copies[i].iso.iter().enumerate() {
            let same = if p.len() > 1 {
                introns_of(p).eq(chain.iter().copied())
            } else {
                let o = rustle::shared_bases(&t.ex, p) as f64;
                t.ex.len() == 1 && o >= 0.8 * (p[0].1 - p[0].0) as f64 && o >= 0.8 * (t.ex[0].1 - t.ex[0].0) as f64
            };
            if same {
                exact = true;
                got.insert((i, k));
            }
        }
        let joined = hits.len() > 1;
        add(&mut all, i, &|c| {
            c.on_copies += 1;
            c.joined += joined as i64;
            c.exact += exact as i64;
        });
    }
    for (i, x) in copies.iter().enumerate() {
        let found = (0..x.iso.len()).filter(|k| got.contains(&(i, *k))).count() as i64;
        let on = called[i] as i64;
        add(&mut all, i, &|c| {
            let (n, k) = if x.reads > 0 { (&mut c.expressed, &mut c.expressed_called) } else { (&mut c.silent, &mut c.silent_called) };
            *n += 1;
            *k += on;
            c.isoforms += x.iso.len() as i64;
            c.isoforms_found += found;
        });
    }
    (all, per, called)
}

fn ratio(a: i64, b: i64) -> String {
    if b > 0 { format!("{:.3}", a as f64 / b as f64) } else { "NA".into() }
}

fn row(sc: &str, tool: &str, family: &str, c: &Counts) -> String {
    format!(
        "{sc}\t{tool}\t{family}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
        c.expressed,
        c.expressed_called,
        ratio(c.expressed_called, c.expressed),
        c.silent,
        c.silent_called,
        ratio(c.expressed_called, c.expressed_called + c.silent_called),
        c.isoforms,
        c.isoforms_found,
        ratio(c.isoforms_found, c.isoforms),
        c.on_copies,
        c.exact,
        ratio(c.exact, c.on_copies),
        c.joined,
        c.elsewhere
    )
}

const COLS: &str = "scenario\ttool\tfamily\texpressed\tcopies_found\tcopy_recall\tsilent\tfalse_copies\tcopy_precision\tisoforms\tisoforms_found\tisoform_recall\ttx_on_copies\ttx_exact\tisoform_precision\tjoined\telsewhere\n";

/// LABEL=GTF -> (label, its transcripts; None = no such file)
fn tool_gtf(x: &str) -> Result<(&str, Option<IndexMap<String, Tx>>)> {
    let (lab, path) = x.split_once('=').with_context(|| format!("not LABEL=GTF: {x}"))?;
    Ok((lab, if std::path::Path::new(path).exists() { Some(load_gtf(path)?) } else { None }))
}

/// the table on stdout and, when named, in a file
fn emit(text: &str, out: Option<&str>) -> Result<()> {
    print!("{text}");
    out.map_or(Ok(()), |p| std::fs::write(p, text).with_context(|| format!("write {p}")))
}

fn score_tools(dir: &str, sc: &str, tools: &[String], families: bool, out: Option<&str>) -> Result<()> {
    let copies = load_plan(dir, sc)?;
    let mut text = COLS.to_string();
    for x in tools {
        let (lab, tool) = tool_gtf(x)?;
        let Some(tool) = tool else {
            text += &format!("{sc}\t{lab}\tMISSING{}\n", "\t".repeat(14));
            continue;
        };
        let (all, per, _) = score(&copies, &tool);
        text += &row(sc, lab, "ALL", &all);
        if families {
            per.iter().for_each(|(f, c)| text += &row(sc, lab, f, c));
        }
    }
    emit(&text, out)
}

// ---------- units of identical copies ----------

fn units(dir: &str, genome: &str, threads: &str) -> Result<()> {
    struct U {
        fam: String,
        name: String,
        tx: Vec<String>,
    }
    let fa = open_genome(genome)?;
    let mut tx: HashMap<String, (String, String, Vec<Iv>)> = HashMap::new(); // contig, strand, exons 1-based closed
    for (t, x) in load_gtf(&format!("{dir}/loci.gtf"))? {
        tx.insert(t, (x.chrom, x.strand, x.ex.into_iter().map(|(a, b)| (a + 1, b)).collect()));
    }
    let mut copy: IndexMap<String, U> = IndexMap::new();
    for l in read_text(&format!("{dir}/plan.tsv"))?.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() > 3 && tx.contains_key(f[3]), "{dir}/plan.tsv: a transcript that is not in loci.gtf: {l}");
        copy.entry(f[1].into()).or_insert_with(|| U { fam: f[0].into(), name: f[2].into(), tx: Vec::new() }).tx.push(f[3].into());
    }
    let mut seq: HashMap<&str, Vec<u8>> = HashMap::new();
    for t in copy.values().flat_map(|c| &c.tx) {
        let (c, st, ex) = &tx[t];
        let s = spliced(&fa, c, ex)?;
        seq.insert(t, if st == "-" { rc(&s) } else { s });
    }
    let same: IndexMap<&str, Vec<&Vec<u8>>> = copy // the copy's sequences: equal = one unit
        .iter()
        .map(|(g, c)| {
            let mut s: Vec<&Vec<u8>> = c.tx.iter().map(|t| &seq[t.as_str()]).collect();
            s.sort_unstable();
            (g.as_str(), s)
        })
        .collect();
    let mut unit: HashMap<&Vec<&Vec<u8>>, (String, usize)> = HashMap::new(); // name, copies
    for (g, k) in &same {
        let p = format!("{}.u", copy[*g].fam);
        let n = unit.values().filter(|v| v.0.starts_with(&p)).count() + 1;
        unit.entry(k).or_insert((format!("{p}{n}"), 0)).1 += 1;
    }
    let (mut w, mut q) = (create(&format!("{dir}/units.tsv"))?, create(&format!("{dir}/copies.fa"))?);
    writeln!(w, "family\tcopy\tname\tunit\tunit_size\tchrom\tstart\tend\tstrand\tisoforms")?;
    let mut fams: BTreeMap<&str, Vec<(&str, &(String, usize), &str, Iv, &str)>> = BTreeMap::new(); // copy, unit, contig, span, strand
    for (g, c) in &copy {
        let (chrom, st, _) = &tx[&c.tx[0]];
        let ex = || c.tx.iter().flat_map(|t| &tx[t].2);
        let span = (ex().map(|e| e.0).min().unwrap(), ex().map(|e| e.1).max().unwrap());
        let u = &unit[&same[g.as_str()]];
        writeln!(w, "{}\t{g}\t{}\t{}\t{}\t{chrom}\t{}\t{}\t{st}\t{}", c.fam, c.name, u.0, u.1, span.0, span.1, c.tx.len())?;
        writeln!(q, ">{g}\n{}", std::str::from_utf8(&seq[c.tx[0].as_str()])?)?;
        fams.entry(&c.fam).or_default().push((g, u, chrom, span, st));
    }
    w.flush()?;
    q.flush()?;
    let fasta = format!("{dir}/copies.fa");
    let o = std::process::Command::new("minimap2").args(["-c", "--eqx", "-x", "asm20", "-X", "-N", "200", "-p", "0.1", "-t", threads, &fasta, &fasta]).output().context("run minimap2")?;
    ensure!(o.status.success(), "minimap2 failed ({}):\n{}", o.status, String::from_utf8_lossy(&o.stderr)); // must not read as "no copy aligns to another"
    let paf = String::from_utf8(o.stdout)?;
    let mut best: BTreeMap<(&str, &str), i64> = BTreeMap::new();
    for l in paf.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let (a, b) = (f[0], f[5]);
        if a == b || copy[a].fam != copy[b].fam || f[4] != "+" {
            continue;
        }
        let v = |i: usize| int(f[i]);
        let nm = int(f[12..].iter().find_map(|x| x.strip_prefix("NM:i:")).context("a PAF line without NM")?)?;
        let e = nm + (v(1)? - (v(3)? - v(2)?)) + (v(6)? - (v(8)? - v(7)?));
        let e = if same[a] == same[b] { 0 } else { e };
        best.entry((a.min(b), a.max(b))).and_modify(|x| *x = e.min(*x)).or_insert(e);
    }
    let mut w = create(&format!("{dir}/dist.tsv"))?;
    writeln!(w, "family\tcopy_a\tcopy_b\tedits")?;
    for ((a, b), e) in &best {
        writeln!(w, "{}\t{a}\t{b}\t{e}", copy[*a].fam)?;
    }
    w.flush()?;
    let mut text = String::from("family\tcopies\tunits\tlargest_unit\tpairs_aligned\tmin_edits\tmedian_edits\tchroms\tspan_kb\tstrands\tneighbours_within_200kb\n");
    for (f, us) in fams {
        let mut es: Vec<i64> = best.iter().filter(|x| copy[x.0 .0].fam == f).map(|x| *x.1).collect();
        es.sort_unstable();
        // Python's statistics.median: the middle value, or the mean of the two as a float
        let median = match es.len() {
            0 => "NA".into(),
            n if n % 2 == 1 => es[n / 2].to_string(),
            n => format!("{:?}", (es[n / 2 - 1] + es[n / 2]) as f64 / 2.0),
        };
        let mut chroms: IndexMap<&str, usize> = IndexMap::new();
        us.iter().for_each(|u| *chroms.entry(u.2).or_default() += 1);
        let most = chroms.iter().rev().max_by_key(|x| x.1).unwrap().0; // the first of equals
        let mut on: Vec<Iv> = us.iter().filter(|u| u.2 == *most).map(|u| u.3).collect();
        on.sort_unstable();
        text += &format!(
            "{f}\t{}\t{}\t{}\t{}\t{}\t{median}\t{}\t{:.0}\t{}\t{}\n",
            us.len(),
            us.iter().map(|u| &u.1 .0).collect::<HashSet<_>>().len(),
            us.iter().map(|u| u.1 .1).max().unwrap(),
            es.len(),
            es.first().map_or("NA".to_string(), |e| e.to_string()),
            chroms.iter().map(|(c, n)| format!("{c}:{n}")).collect::<Vec<_>>().join(","),
            (on[on.len() - 1].1 - on[0].0) as f64 / 1000.0,
            us.iter().map(|u| u.4).collect::<BTreeSet<_>>().into_iter().collect::<String>(),
            on.windows(2).filter(|w| w[1].0 - w[0].1 <= 200_000).count()
        );
    }
    emit(&text, Some(&format!("{dir}/families.tsv")))
}

fn units_score(dir: &str, sc: &str, tools: &[String], families: Option<&str>, out: Option<&str>) -> Result<()> {
    let table = |n: &str| read_text(&format!("{dir}/{n}"));
    let (units, dist) = (table("units.tsv")?, table("dist.tsv")?);
    let rows = |t: &'_ str| t.lines().skip(1).map(|l| l.split('\t').map(String::from).collect::<Vec<_>>()).collect::<Vec<_>>();
    let unit: HashMap<String, String> = rows(&units).into_iter().map(|r| (r[1].clone(), r[3].clone())).collect();
    let copies = load_plan(dir, sc)?;
    let at: HashMap<&str, usize> = copies.iter().enumerate().map(|(i, c)| (c.id.as_str(), i)).collect();
    let judged: Vec<bool> = copies.iter().map(|c| families.is_none_or(|f| f.split(',').any(|x| x == c.family))).collect();
    let exp: Vec<bool> = (0..copies.len()).map(|i| judged[i] && copies[i].reads > 0).collect();
    let mut near: Vec<Option<i64>> = vec![None; copies.len()]; // edits to the nearest expressed other copy
    for r in rows(&dist) {
        if let (Some(&a), Some(&b)) = (at.get(r[1].as_str()), at.get(r[2].as_str())) {
            let e = int(&r[3])?;
            for (x, y) in [(a, b), (b, a)] {
                if exp[y] {
                    near[x] = Some(near[x].map_or(e, |n| n.min(e)));
                }
            }
        }
    }
    let mut by: HashMap<&str, Vec<usize>> = HashMap::new(); // unit -> its judged copies
    let u = |i: usize| unit.get(&copies[i].id).map(String::as_str).with_context(|| format!("{} is not in units.tsv", copies[i].id));
    for i in (0..copies.len()).filter(|i| judged[*i]) {
        by.entry(u(i)?).or_default().push(i);
    }
    let mut class = vec![0usize; copies.len()];
    for us in by.values() {
        for &i in us {
            let twin = us.iter().any(|&x| x != i && exp[x]);
            class[i] = match near[i] {
                _ if twin => 0,
                Some(0) => 0,
                Some(..=5) => 1,
                Some(..=20) => 2,
                _ => 3,
            };
        }
    }
    let k = ["0", "1-5", "6-20", ">20"];
    let mut text = String::from("scenario\ttool\tunits_expressed\tunits_found\tunit_recall\tunits_silent\tfalse_units\tunit_precision");
    ["silent_called", "silent", "missed", "expressed"].iter().for_each(|p| k.iter().for_each(|c| text += &format!("\t{p}_{c}")));
    text += "\n";
    let holds = |us: &[usize], v: &[bool]| us.iter().any(|i| v[*i]);
    let expressed = by.values().filter(|us| holds(us, &exp)).count() as i64;
    for x in tools {
        let (lab, tool) = tool_gtf(x)?;
        let Some(tool) = tool else {
            text += &format!("{sc}\t{lab}\tMISSING\n");
            continue;
        };
        let called = score(&copies, &tool).2;
        let found = by.values().filter(|us| holds(us, &called)).count() as i64;
        let right = by.values().filter(|us| holds(us, &called) && holds(us, &exp)).count() as i64;
        text += &format!("{sc}\t{lab}\t{expressed}\t{right}\t{}\t{}\t{}\t{}", ratio(right, expressed), by.len() as i64 - expressed, found - right, ratio(right, found));
        let tests: [&dyn Fn(usize) -> bool; 4] = [&|i| !exp[i] && called[i], &|i| !exp[i], &|i| exp[i] && !called[i], &|i| exp[i]];
        for t in tests {
            (0..4).for_each(|c| text += &format!("\t{}", (0..copies.len()).filter(|&i| judged[i] && class[i] == c && t(i)).count()));
        }
        text += "\n";
    }
    emit(&text, out)
}

// ---------- reads of known origin ----------

/// Python's str(round(x, 4))
fn r4(x: f64) -> String {
    format!("{:?}", format!("{x:.4}").parse::<f64>().unwrap())
}

fn tied_share(gtf: &str, bam: &str, tab: &str, truth_path: &str, out: &str, threads: usize) -> Result<()> {
    let (loci, meta, ties) = (load_loci(gtf)?, load_meta(gtf)?, load_ties(tab)?);
    let mut truth: HashMap<String, String> = HashMap::new();
    for l in open_text(truth_path)?.lines() {
        let l = l?;
        let mut f = l.split('\t');
        truth.insert(f.next().unwrap().into(), f.next().with_context(|| format!("{truth_path}: one column: {l}"))?.into());
    }
    let origin = |q: &[u8]| -> &str {
        let q = std::str::from_utf8(q).unwrap_or("");
        truth.get(q).filter(|t| !t.is_empty()).or_else(|| truth.get(q.rsplit_once('|').map_or(q, |x| x.0))).map_or("None", String::as_str)
    };
    let by_junctions = std::env::var("RUSTLE_LOCUS_BY_JUNCTIONS").map_or(true, |v| v != "0");
    let contigs = contigs_of(bam)?;
    let parts: Vec<(Part, HashMap<(String, u32), u64>)> = rustle::pool(threads)?.install(|| {
        windows(bam, &contigs, 20_000_000)
            .par_iter()
            .map(|w| {
                // the reads without a rival: the locus of their primary by exon bases alone
                let mut alone: HashMap<(String, u32), u64> = HashMap::new();
                each_record(bam, w.0, w.1, w.2, |rec, _| {
                    let name: &[u8] = rec.name().map(|n| n.as_ref()).unwrap_or(b"");
                    if rec.flags().is_secondary() || ties.contains_key(name) {
                        return Ok(());
                    }
                    if let Some(r) = parse(rec)? {
                        *alone.entry((origin(name).to_string(), locus_of(&loci, w.0, &r, false))).or_default() += 1;
                    }
                    Ok(())
                })?;
                Ok((scan(bam, *w, &loci, &ties, by_junctions)?, alone))
            })
            .collect::<Result<_>>()
    })?;
    let mut placed: HashMap<String, i64> = HashMap::new();
    let mut sets: IndexMap<&[u8], BTreeSet<&str>> = IndexMap::new(); // read -> the loci of its best records
    let (mut right, mut wrong, mut outside) = (0u64, 0u64, 0u64);
    let mut true_placed: HashMap<&str, u64> = HashMap::new();
    for ((pl, pairs), alone) in &parts {
        pl.iter().filter(|x| *x.0 != OUTSIDE).for_each(|(g, n)| *placed.entry(loci.name(*g).into()).or_default() += *n as i64);
        for (q, g, gap, primary) in pairs {
            if *primary || *gap == 0 {
                sets.entry(q).or_default().insert(loci.name(*g));
            }
        }
        for ((t, g), n) in alone {
            *(if loci.name(*g) == t { &mut right } else if *g == OUTSIDE { &mut outside } else { &mut wrong }) += n;
            *true_placed.entry(t).or_default() += n;
        }
    }
    let unpool = rustle::env_on("UNPOOL");
    let mut classes: IndexMap<Vec<String>, u64> = IndexMap::new();
    let mut tied: Vec<(&str, usize)> = Vec::new(); // true locus, class
    for (q, s) in &sets {
        let t = origin(q);
        if let (1, Some(&g)) = (s.len(), s.first()) {
            if g != "outside" {
                *placed.entry(g.into()).or_default() += 1;
            }
            *(if g == t { &mut right } else if g == "outside" { &mut outside } else { &mut wrong }) += 1;
            *true_placed.entry(t).or_default() += 1;
            continue;
        }
        let inside: Vec<&str> = s.iter().copied().filter(|l| *l != "outside").collect();
        let mut c: Vec<String> = s.iter().map(|l| if unpool && *l == "outside" { format!("outside#{}", inside.join(",")) } else { l.to_string() }).collect();
        c.sort_unstable();
        let e = classes.entry(c);
        tied.push((t, e.index()));
        *e.or_default() += 1;
    }
    let weighted: Vec<(Vec<(&str, f64)>, f64)> = classes.iter().map(|(c, n)| (c.iter().map(|l| (l.as_str(), 1.0)).collect(), *n as f64)).collect();
    let (theta, _, _) = em_weighted(&weighted, &placed, rustle::env_parse("RUSTLE_EM_ROUNDS", 5000usize), 1e-6);
    // the tie groups of `eq-classes`, one `outside` for all
    let mut pooled: IndexMap<Vec<&str>, u64> = IndexMap::new();
    for (c, n) in &classes {
        let mut c: Vec<&str> = c.iter().map(|l| if l.starts_with("outside#") { "outside" } else { l }).collect();
        c.sort_unstable();
        *pooled.entry(c).or_default() += n;
    }
    let rows = summarise(&placed, &pooled.into_iter().collect::<Vec<_>>(), &meta, &HashSet::new())?.0;
    let group: HashMap<&str, &str> = rows.iter().map(|r| (r[0].as_str(), r[10].as_str())).collect();
    let group = |l: &str| group.get(l).copied().unwrap_or(".");
    // per class and member the share the EM gives it
    let share: Vec<Vec<f64>> = classes
        .keys()
        .map(|c| {
            let th: Vec<f64> = c.iter().map(|l| theta[l]).collect();
            let z = py_sum(th.iter().copied());
            th.iter().map(|x| if z > 0.0 { x / z } else { 1.0 / c.len() as f64 }).collect()
        })
        .collect();
    let (mut by_em, mut by_equal, mut reach): (HashMap<&str, f64>, HashMap<&str, f64>, HashMap<&str, i64>) = Default::default();
    for ((c, n), sh) in classes.iter().zip(&share) {
        for (l, x) in c.iter().zip(sh) {
            *by_em.entry(l).or_default() += *n as f64 * x;
            *by_equal.entry(l).or_default() += *n as f64 / c.len() as f64;
            *reach.entry(l).or_default() += *n as i64;
        }
    }
    let mut true_tied: HashMap<&str, u64> = HashMap::new();
    let mut groups: IndexMap<&str, (u64, f64, f64)> = IndexMap::new();
    let (mut em, mut equal, mut absent) = (0.0, 0.0, 0);
    for (t, k) in &tied {
        *true_tied.entry(t).or_default() += 1;
        let c = classes.get_index(*k).unwrap().0;
        let (a, b) = c.iter().position(|l| l == t).map_or((0.0, 0.0), |i| (share[*k][i], 1.0 / c.len() as f64));
        absent += (b == 0.0) as u64;
        em += a;
        equal += b;
        let g = groups.entry(group(t)).or_default();
        *g = (g.0 + 1, g.1 + a, g.2 + b);
    }
    let n = tied.len().max(1) as f64;
    let known: BTreeSet<&str> = true_tied.keys().chain(by_em.keys()).copied().collect();
    let count = |m: &HashMap<&str, u64>, l: &str| m.get(l).copied().unwrap_or(0);
    let value = |m: &HashMap<&str, f64>, l: &str| m.get(l).copied().unwrap_or(0.0);
    let off = |m: &HashMap<&str, f64>| r4(py_sum(known.iter().map(|l| (value(m, l) - count(&true_tied, l) as f64).abs())) / (2.0 * n));
    let big: Vec<(f64, f64)> = groups.iter().filter(|(g, v)| **g != "." && v.0 >= 50).map(|(_, v)| (v.1 / v.0 as f64, v.2 / v.0 as f64)).collect();
    let higher = |f: &dyn Fn(&(u64, f64, f64)) -> bool| groups.iter().filter(|(g, v)| **g != "." && v.0 >= 50 && f(v)).count();
    let mid = |v: Vec<f64>| if v.is_empty() { "NA".into() } else { r4(crate::usage::stats::median(&v)) };
    let text = format!(
        "reads placed alone {} on true locus {right} on another locus {wrong} outside {outside}\n\
         tied reads (test set) {} true locus not in class {absent} classes {}\n\
         PRIMARY mean share on true locus: EM {} EQUAL {}\n\
         misallocation: EM {} EQUAL {}\n\
         tie groups with >= 50 test reads {} EM higher {} EQUAL higher {} median EM {} median EQUAL {}\n",
        right + wrong + outside,
        tied.len(),
        classes.len(),
        r4(em / n),
        r4(equal / n),
        off(&by_em),
        off(&by_equal),
        big.len(),
        higher(&|v| v.1 > v.2 + 1e-9),
        higher(&|v| v.2 > v.1 + 1e-9),
        mid(big.iter().map(|x| x.0).collect()),
        mid(big.iter().map(|x| x.1).collect())
    );
    emit(&text, Some(out))?;
    let mut w = create(&format!("{out}.loci.tsv"))?;
    writeln!(w, "locus\tgroup\ttrue_placed\ttrue_tied\tplaced\tmax\tem_tied\tequal_tied")?;
    for l in known.into_iter().chain(placed.keys().map(String::as_str)).chain(true_placed.keys().copied()).collect::<BTreeSet<_>>() {
        let p = placed.get(l).copied().unwrap_or(0);
        writeln!(w, "{l}\t{}\t{}\t{}\t{p}\t{}\t{:.1}\t{:.1}", group(l), count(&true_placed, l), count(&true_tied, l), p + reach.get(l).copied().unwrap_or(0), value(&by_em, l), value(&by_equal, l))?;
    }
    w.flush()?;
    groups.sort_by(|_, a, _, b| b.0.cmp(&a.0));
    let mut w = create(&format!("{out}.groups.tsv"))?;
    writeln!(w, "group\ttest_reads\tem\tequal")?;
    for (g, (k, a, b)) in &groups {
        writeln!(w, "{g}\t{k}\t{:.4}\t{:.4}", a / *k as f64, b / *k as f64)?;
    }
    Ok(w.flush()?)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn opts(more: &[&str]) -> Plant {
        #[derive(clap::Parser)]
        struct T {
            #[command(flatten)]
            a: Plant,
        }
        <T as clap::Parser>::parse_from([&["x"], more, &["g.fa", "out"]].concat()).a
    }

    #[test]
    fn isoforms_and_counts_planted() {
        let t: BTreeMap<String, Vec<Iv>> = [("a", vec![(1, 10), (21, 30), (41, 50)]), ("b", vec![(1, 10), (21, 30), (41, 60)]), ("c", vec![(1, 10), (41, 50)]), ("d", vec![(5, 50)])].map(|(k, v)| (k.to_string(), v)).into();
        assert_eq!(pick_isoforms(&t, 2), ["b", "c"]); // a and b share a chain; b is longer
        assert_eq!(pick_isoforms(&t, 9), ["b", "c", "d"]);
        let s = |v: &[&str]| v.iter().map(|x| x.to_string()).collect::<Vec<_>>();
        let fam = BTreeMap::from([("F".to_string(), s(&["x", "y", "z"])), ("G".to_string(), s(&["q"]))]);
        let [e, d, sil] = plan_counts(&fam, 60, &mut Mt::seed_int(1)).map(|p| p.1);
        // CPython 3.12: random.Random(1): choice of 3 -> 0, then sample(3, 1), then choice of 1
        assert!(e.values().all(|n| *n == 60) && d["x"] == 600 && d["y"] == 20 && d["z"] == 20 && d["q"] == 600);
        assert_eq!(sil.values().filter(|n| **n == 0).count(), 1);
        assert!(!sil.contains_key("q"));
        assert_eq!((split(60, 2), split(1, 2), split(2, 2), split(7, 1), split(5, 3)), (vec![40, 20], vec![1, 0], vec![1, 1], vec![7], vec![3, 2, 0]));
    }

    #[test]
    fn reads_from_a_transcript() {
        let s = b"ACGT".repeat(300);
        let a = opts(&["--sub", "0", "--ins", "0", "--dele", "0", "--full", "1", "--ragged", "0"]);
        assert_eq!(mutate(&s, &mut Mt::seed_int(2), &a), s);
        let a = opts(&["--sub", "0", "--ins", "0", "--dele", "0", "--full", "0", "--ragged", "0"]);
        assert!((500..=s.len()).contains(&mutate(&s, &mut Mt::seed_int(3), &a).len()));
        let a = opts(&["--sub", "0", "--ins", "0", "--dele", "0", "--full", "1"]);
        let r: HashSet<Vec<u8>> = (0..30).map(|i| mutate(&s, &mut Mt::seed_int(i), &a)).collect();
        assert!(r.len() > 10 && r.iter().all(|x| (s.len() - 40..=s.len()).contains(&x.len())));
    }

    #[test]
    fn a_run_as_source() {
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str, t: &str| {
            std::fs::write(d.path().join(n), t).unwrap();
            d.path().join(n).display().to_string()
        };
        let gtf = p("x.gtf", "c1\tx\texon\t1\t5\t.\t+\t.\tgene_id \"A\"; transcript_id \"a1\";\nc1\tx\texon\t9\t12\t.\t+\t.\tgene_id \"A\"; transcript_id \"a1\";\nc2\tx\texon\t1\t4\t.\t.\t.\tgene_id \"B\"; transcript_id \"b1\";\nc2\tx\texon\t1\t4\t.\t-\t.\tgene_id \"C\"; transcript_id \"c1\";\n");
        let s = from_run(&gtf, &p("x.tsv", "family_id\tgene_id\nF0\tA\nF0\tB\nF0\tA\nF1\tC\n")).unwrap();
        assert_eq!((s.family.len(), s.family["A"].as_str(), s.family["B"].as_str()), (2, "F0", "F0"));
        assert_eq!((s.tx["A"]["a1"].as_slice(), s.loc["b1"].1.as_str(), s.tx.contains_key("C")), (&[(1, 5), (9, 12)][..], "+", false));
    }

    #[test]
    fn named_families_follow_their_patterns() {
        let yes = [("NPIPA1", "NPIP"), ("TBC1D3", "TBC1D3"), ("TBC1D3L", "TBC1D3"), ("TBC1D3P12", "TBC1D3"), ("GOLGA8A", "GOLGA8"), ("CDY2B", "CDY"), ("RBMY1A1", "RBMY"), ("RBMY1J", "RBMY"), ("TSPY10", "TSPY"), ("VCY1B", "VCY"), ("XKRY2", "XKRY"), ("PRY", "PRY"), ("BPY2C", "BPY2")];
        assert!(yes.iter().all(|(n, f)| named_family(n) == Some(f)));
        let no = ["NPIPP1", "TBC1D30", "TBC1D3M", "TBC1D3P", "CDYL", "CDY1C", "DAZL", "DAZ5", "RBMY1K1", "RBMY1A12", "RBMY2", "TSPY", "TSPYL1", "PRYP3", "BPY2D"];
        assert!(no.iter().all(|n| named_family(n).is_none()));
    }

    #[test]
    fn copies_and_isoforms_scored() {
        let tx = |c: &str, st: &str, ex: &[Iv]| Tx { chrom: c.into(), strand: st.into(), ex: ex.to_vec(), gene: ".".into() };
        let copy = |id: &str, f: &str, st: &str, ex: &[Iv], reads| Copy { id: id.into(), family: f.into(), chrom: "c".into(), strand: st.into(), ex: ex.to_vec(), reads, iso: if reads > 0 { vec![ex.to_vec()] } else { vec![] } };
        let copies = [copy("A", "F", "+", &[(0, 100), (200, 300)], 10), copy("B", "F", "+", &[(1000, 1100), (1200, 1300)], 0), copy("M", "G", "-", &[(5000, 5400)], 5)];
        let tool: IndexMap<String, Tx> = [
            ("x", tx("c", "+", &[(10, 100), (200, 290)])),      // exact at A
            ("y", tx("c", "+", &[(1000, 1100), (1200, 1300)])), // at silent B: false copy, not exact
            ("z", tx("c", "+", &[(0, 100), (1200, 1300)])),     // joins A and B
            ("w", tx("c", ".", &[(5010, 5390)])),               // one exon at M, strandless
            ("q", tx("d", "+", &[(0, 500)])),                   // elsewhere
        ].map(|(k, v)| (k.to_string(), v)).into();
        let (a, per, called) = score(&copies, &tool);
        assert_eq!((a.expressed, a.expressed_called, a.silent, a.silent_called), (2, 2, 1, 1));
        assert_eq!((a.isoforms, a.isoforms_found, a.on_copies, a.exact, a.joined, a.elsewhere), (2, 2, 4, 2, 1, 1));
        assert!(per["G"].exact == 1 && per["F"].silent_called == 1 && called == [true; 3]);
        assert_eq!(row("S", "t", "ALL", &a), "S\tt\tALL\t2\t2\t1.000\t1\t1\t0.667\t2\t2\t1.000\t4\t2\t0.500\t1\t1\n");
        assert_eq!(rustle::shared_bases(&[(0, 10), (20, 30)], &[(5, 25)]), 10);
    }

    #[test]
    fn rounded_as_python() {
        assert_eq!([r4(0.95), r4(1.0), r4(0.0), r4(0.12345)], ["0.95", "1.0", "0.0", "0.1235"]);
    }
}
