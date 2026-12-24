//! Rust versions of Python tools, output byte for byte the scripts' (the scripts stay as the readable reference):
//!   annot_utils gtf-names ANNOT.gff3|gtf[.gz] IN.gtf OUT.gtf                 = tools/gtf_names.py
//!   annot_utils merged-names copies.gtf ANNOTATION OUT.locus_names.tsv           = tools/merged_counts.py names
//!   annot_utils merged-table copies.gtf TIES.tsv.gz READ_CLASS.tsv.gz OUT.tsv [ANNOTATION]   = tools/merged_counts.py table
//!   annot_utils merged-join OUT.tsv NAME=TABLE.tsv [NAME=TABLE.tsv ...]      = tools/merged_counts.py join
//!   annot_utils copy-label PREFIX OUT.tsv [--cover 0.8] [--identity 0.995] [--threads 4] [--psv]   = tools/copy_label.py (minimap2 on PATH)
//!   annot_utils locus-reps IN.families.gtf OUT.gtf [--disjoint]                           = tools/locus_reps.py
//!   annot_utils sd-core COPIES.tsv SEDEF.bed OUT.tsv                                      = tools/sdcore.py (the table; `score` stays in the script)
//!   annot_utils exclude-bed IN.gtf ELEMENTS.bed OUT.gtf [FRAC]                            = tools/gtf_exclude_bed.py
//!   annot_utils annotated-families COPIES.tsv GENES.gff3|ELEMENTS.bed [--majority-in] > ids.txt   = tools/annotated_families.py
//!   annot_utils family-tiers COPIES.tsv GATED.paf[,GATED2.paf] THRESHOLD OUT.tsv         = tools/family_tiers.py
//!   annot_utils protein-tier PROT.gtf PROT_FAMILIES.all.tsv STAGE.copies.tsv OUT_PREFIX  = tools/protein_tier.py
//!   annot_utils veto-two-lines STAGE.copies.tsv VETO.copies.tsv TIER.copies.tsv OUT.tsv  = tools/veto_two_lines.py
//!   annot_utils piece-merge PREFIX OUT.tsv | piece-attach A.tsv C_PREFIX CM.tsv OUT.tsv [--keep-all] [--direct] |
//!     reps-table A_PREFIX C_PREFIX CM.tsv ATTACHED.tsv OUT_PREFIX | copy-table-check PREFIX   = tools/piece_merge.py, piece_attach.py, reps_table.py, copy_table_check.py
//!   annot_utils exon-map [--threads N] FAM_PREFIX OUT_PREFIX | exon-map-gfa FAM_PREFIX COLUMNS.tsv OUTDIR   stage `exonmap` (src/exon_map.rs; no script)
//!   annot_utils family-report GTF FAM.copies.tsv OUT_PREFIX [--eq T] [--sequences T] [--psv T] [--read-class T] [--copy-label T]   = tools/copies_family_report.py (src/family_report.rs; the script is gone)
//!   annot_utils relative-links PREFIX.gtf PREFIX.fam.copies.tsv OUT_PREFIX      end of stage `families` (src/relative_links.rs; no script)
//!   annot_utils sd-context PREFIX FASTA SEDEF.bed [REPEATS.bed] [--report T] [--threads N] | sd-context PREFIX --from-table --report T
//!                                                                                  = tools/sd_context.py (src/sd_context.rs), stage `sdcontext`
//!   annot_utils pseudogene-places RUN.gtf GENOME.fa OUT_PREFIX [--threads N] [--top 5] [--bam READS.bam]   = tools/pseudogene_places.py (src/pseudogene_places.rs), stage `pseudogenes`
//!   annot_utils xlift lift A.gtf A.fa B.fa OUT [--threads N] [--index B.mmi] [--copies] | xlift compare OUT B.gtf [--bam B.bam]
//!     [--boundary A.gtf,A.fa,B.fa] [--threads N] | xlift merge OUT PREFIX... [--min K]   (xlift.rs, no script)
//!   annot_utils xlift graphs A.gtf A.fa B.fa OUT [B.gtf] | xlift famgraphs PREFIX A.fa TARGET.fa A.gtf OUT [TARGET.gtf] [--species T]   (xlift_graphs.rs)
//!   annot_utils xlift pan-union OUT.gtf HSA.gtf TAG=LIFT... | xlift pan-table UNION.gtf TAG=COMPARE...   (xlift_pan.rs)
//!   annot_utils expansions --fasta G.fa --annot A.gff3|gtf --genes A,B --out PREFIX [--threads N] [--secondary-ratio P] [--arrays] [--no-segments] [--min-identity X]
//!                                                                                  stage `expansions` (src/annot_utils/expansions.rs)
//!   annot_utils softmask-families | sequence-families | repeat-loci (src/family_lists.rs), family-relations-gtf, sibling-chains, relative-link-rule
//!                                                                                  = the tools/ scripts of those names (register 2570; usage in each module)
//! What each command means is documented in the scripts. Python dicts keep insertion order and several results
//! depend on it (first transcript of a chain, first gene on a tie), hence the IndexMaps.
//! shortcut: a lone carriage return inside a line is not a line break here (Python's text mode makes it one); upgrade if a
//! classic-Mac file ever shows up.

use anyhow::{bail, Context, Result};
use rustle::copy_align::{align_copies, locus_base, tx_gene};
use rustle::{int, quoted};
use clap::{Parser, Subcommand};
use indexmap::{IndexMap, IndexSet};
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader, BufWriter, Write};

#[derive(Parser)]
#[command(name = "annot_utils", about = "Names from an annotation and merged-gene counts (Rust versions of tools/gtf_names.py and tools/merged_counts.py)")]
pub struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
pub enum Cmd {
    /// tools/gtf_names.py: name the transcripts of an assembled GTF after an annotation.
    GtfNames { annot: String, src: String, dst: String },
    /// tools/merged_counts.py names: locus -> annotated gene name.
    MergedNames { gtf: String, annot: String, out: String },
    /// tools/merged_counts.py table: counts per gene and per merged gene.
    MergedTable {
        gtf: String,
        ties: String,
        classes: String,
        out: String,
        annot: Option<String>,
        /// PREFIX.copies.rescue_unsupported.gtf: a tie-table locus found only there is no place (like `outside`)
        #[arg(long)]
        moved: Option<String>,
    },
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
    /// tools/sdcore.py: pairs of copies of one family that one SEDEF pair holds and lays exon on exon.
    SdCore { copies: String, sedef: String, out: String },
    /// Full and partial genomic copies of named genes (PREFIX.expansions.{tsv,summary.tsv,paf})
    Expansions(expansions::Args),
    /// = tools/sd_context.py: the SD context label of each family (PREFIX.fam.sd_context.tsv; with --report, its column)
    SdContext {
        prefix: String,
        fasta: Option<String>,
        sedef: Option<String>,
        repeats: Option<String>,
        #[arg(long)]
        report: Option<String>,
        #[arg(long, default_value_t = 4)]
        threads: usize,
        /// only the column, from the labels of an existing PREFIX.fam.sd_context.tsv
        #[arg(long)]
        from_table: bool,
    },
    /// = tools/pseudogene_places.py: processed-pseudogene places of the assembled genes (minimap2 on PATH; with --bam, samtools)
    PseudogenePlaces {
        gtf: String,
        fasta: String,
        out: String,
        #[arg(long, default_value_t = 8)]
        threads: usize,
        #[arg(long, default_value_t = 5)]
        top: usize,
        #[arg(long)]
        bam: Option<String>,
    },
    /// tools/copy_label.py: which members of a multi-copy family are copies.
    CopyLabel {
        prefix: String,
        out: String,
        #[arg(long, default_value_t = 0.8)]
        cover: f64,
        #[arg(long, default_value_t = 0.995)]
        identity: f64,
        #[arg(long, default_value_t = 4)]
        threads: usize,
        /// three more columns: the closest copy by transcript, and the PSVs and indels between the two (row 2611)
        #[arg(long)]
        psv: bool,
    },
    /// tools/support_tier.py: mark each transcript by whether an uncontested primary alignment carries it.
    SupportTier {
        gtf: String,
        table: String,
        out: String,
        /// PREFIX.provenance.reads.tsv.gz: contested primaries do not count, and the near-tied reads are summarised
        #[arg(long)]
        reads: Option<String>,
        /// the tie table of stage copies (with --reads): a read no transcript carries is looked up at its tied places
        #[arg(long, requires = "reads")]
        ties: Option<String>,
        /// RUSTLE_RESCUE_OWN_READ (rows 2573 / 2582): a `multicopy_rescue` transcript without an uncontested primary of its
        /// own chain goes to this file and into no other product or count
        #[arg(long)]
        rescue_unsupported: Option<String>,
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
    /// tools/unspliced_members.py: unspliced loci as members of the family of the spliced gene they are an intronless
    /// copy of. COPIES `-` = only the sequences and their alignment. The folder OUT.fam.unspliced.d is left in place.
    UnsplicedMembers {
        gtf: String,
        fasta: String,
        copies: String,
        out: String,
        #[arg(default_value_t = 8)]
        threads: usize,
    },
    /// tools/family_tiers.py: the multi-copy tier of each stage family (loci joined at identity >= THRESHOLD).
    FamilyTiers { copies: String, pafs: String, threshold: f64, out: String },
    /// tools/protein_tier.py: family tables of the protein tier (OUT.protein / both / union / veto .copies.tsv).
    ProteinTier { gtf: String, units: String, stage: String, out: String },
    /// tools/veto_two_lines.py: undo a veto for a locus in an identity group with a locus that stays.
    VetoTwoLines { stage: String, veto: String, tier: String, out: String },
    /// tools/piece_merge.py: rejoin the pieces of a gene that the family stage gives no sequence reason to keep apart.
    PieceMerge { prefix: String, out: String },
    /// tools/piece_attach.py: attach the pieces of the second families run to the unchanged families of the first.
    PieceAttach {
        a_copies: String,
        c_prefix: String,
        cm_copies: String,
        out: String,
        #[arg(long)]
        keep_all: bool,
        #[arg(long)]
        direct: bool,
    },
    /// tools/reps_table.py: the complete copy table (tsv, fa, regions) with the attached representatives.
    RepsTable { a_prefix: String, c_prefix: String, cm_copies: String, attached: String, out: String },
    /// tools/copy_table_check.py: exit 1 with the first problems when PREFIX.tsv / PREFIX.fa break the rules of a copy table.
    CopyTableCheck { prefix: String },
    /// Stage `exonmap`: the exon columns of each family (OUT.columns.tsv, OUT.map.tsv, OUT.summary.tsv).
    ExonMap {
        prefix: String,
        out: String,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Stage `exonmap`: one GFA 1.0 + Bandage colour table per family from the columns table.
    ExonMapGfa { prefix: String, columns: String, outdir: String },
    /// The family report of stage `copies` (OUT.families.tsv, OUT.copies.tsv). The port of `tools/copies_family_report.py`.
    FamilyReport {
        gtf: String,
        copies: String,
        out: String,
        #[command(flatten)]
        tables: family_report::Tables,
    },
    /// An assembly moved to another species' genome: lift, compare with its assembly, merge lifts, graphs over both genomes
    Xlift {
        #[command(subcommand)]
        cmd: xlift::Cmd,
    },
    /// End of stage `families`: unspliced relatives joined to the family of their spliced gene (OUT.fam.links.tsv, OUT.fam.linked.tsv).
    RelativeLinks { gtf: String, copies: String, out: String },
    /// tools/softmask_families.py: families whose copies are mostly soft-masked sequence, one id per line (assign's skip list).
    SoftmaskFamilies { copies: String, fasta: String, frac: String },
    /// tools/sequence_families.py: families whose copies are mostly covered by REFERENCE (assign's skip list); --per-copy = the share of every sequence.
    SequenceFamilies {
        copies: String,
        reference: String,
        frac: Option<String>,
        #[arg(long)]
        per_copy: bool,
        /// minimap2 threads (the script reads RUSTLE_SEQFAM_THREADS)
        #[arg(long, default_value = "8")]
        threads: String,
    },
    /// tools/repeat_loci.py: one row per assembly locus with its soft-masked share and the share covered by the rDNA unit (stage `repeatloci`).
    RepeatLoci {
        gtf: String,
        fasta: String,
        labels: String,
        rdna: String,
        out: String,
        #[arg(long, default_value = "8")]
        threads: String,
    },
    /// tools/family_relations_gtf.py: one GTF that keeps the relations of a `families` run (stage `famgtf`).
    FamilyRelationsGtf(family_relations_gtf::Args),
    /// tools/sibling_chains.py: `emit DEFAULT_GTF PROJECT_OUTDIR OUT_GTF` (stage `siblings`) | `REFSEQ_GTF DEFAULT_GTF PROJECT_OUTDIR` (the score table).
    SiblingChains {
        #[arg(required = true)]
        args: Vec<String>,
    },
    /// tools/relative_link_rule.py: locus pairs the family edge rule refused that the row-1676 score calls related (stage `relatives`).
    RelativeLinkRule(relative_link_rule::Args),
    /// Gene-family trees as in Ren 2026: copies, build, root, prune, cut, date, compare, clades, mono, units (stage `trees`).
    RenTrees {
        #[command(subcommand)]
        step: ren_trees::Step,
    },
    /// Transcripts of an assembly that join two annotated genes, and where to cut them (for `copy-assign --bridge-units-list`).
    UnitsFromAnnotation(units_from_annotation::Args),
    /// Pair precision and recall of a family table against Compara paralogues; --tools: copies of the named families per assembler.
    PairScore(pair_score::Args),
}

mod exon_map;
mod relative_links;
mod family_report;
mod sd_context;
mod pseudogene_places;
mod xlift;
pub(crate) mod expansions;
mod family_lists;
mod family_relations_gtf;
mod relative_link_rule;
mod sibling_chains;
mod ren_trees;
mod units_from_annotation;
mod pair_score;

pub fn main(argv: Vec<String>) -> Result<()> {
    match Cli::parse_from(argv).cmd {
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
        Cmd::MergedTable { gtf, ties, classes, out, annot, moved } => merged_table(&gtf, &ties, &classes, &out, annot.as_deref().filter(|a| !a.is_empty()), moved.as_deref()),
        Cmd::MergedJoin { out, specs } => merged_join(&out, &specs),
        Cmd::LocusReps { gtf_in, gtf_out, disjoint } => locus_reps(&gtf_in, &gtf_out, disjoint),
        Cmd::SdCore { copies, sedef, out } => sd_core(&copies, &sedef, &out),
        Cmd::Xlift { cmd } => xlift::run(cmd),
        Cmd::Expansions(a) => expansions::run(a),
        Cmd::SdContext { prefix, fasta, sedef, repeats, report, threads, from_table } => match (from_table, report, fasta, sedef) {
            (true, Some(r), _, _) => sd_context::from_table(&prefix, &r),
            (false, r, Some(fa), Some(sd)) => sd_context::run(&prefix, &fa, &sd, repeats.as_deref(), r.as_deref(), threads),
            _ => bail!("usage: annot_utils sd-context PREFIX FASTA SEDEF.bed [REPEATS.bed] [--report T] [--threads N] | PREFIX --from-table --report T"),
        },
        Cmd::PseudogenePlaces { gtf, fasta, out, threads, top, bam } => pseudogene_places::run(&gtf, &fasta, &out, threads, top, bam.as_deref()),
        Cmd::CopyLabel { prefix, out, cover, identity, threads, psv } => copy_label(&prefix, &out, cover, identity, threads, psv),
        Cmd::ExcludeBed { gtf, bed, out, frac } => exclude_bed(&gtf, &bed, &out, frac),
        Cmd::AnnotatedFamilies { copies, annot, majority_in } => annotated_families(&copies, &annot, majority_in),
        Cmd::SupportTier { gtf, table, out, reads, ties, rescue_unsupported } => support_tier(&gtf, &table, &out, reads.as_deref(), ties.as_deref(), rescue_unsupported.as_deref()).map(|_| ()),
        Cmd::UnsplicedMembers { gtf, fasta, copies, out, threads } => unspliced_members(&gtf, &fasta, &copies, &out, threads),
        Cmd::FamilyTiers { copies, pafs, threshold, out } => family_tiers(&copies, &pafs, threshold, &out),
        Cmd::ProteinTier { gtf, units, stage, out } => protein_tier(&gtf, &units, &stage, &out),
        Cmd::VetoTwoLines { stage, veto, tier, out } => veto_two_lines(&stage, &veto, &tier, &out),
        Cmd::PieceMerge { prefix, out } => piece_merge(&prefix, &out),
        Cmd::PieceAttach { a_copies, c_prefix, cm_copies, out, keep_all, direct } => piece_attach(&a_copies, &c_prefix, &cm_copies, &out, keep_all, direct),
        Cmd::RepsTable { a_prefix, c_prefix, cm_copies, attached, out } => reps_table(&a_prefix, &c_prefix, &cm_copies, &attached, &out),
        Cmd::ExonMap { prefix, out, threads } => exon_map::exon_map(&prefix, &out, threads),
        Cmd::ExonMapGfa { prefix, columns, outdir } => exon_map::exon_map_gfa(&prefix, &columns, &outdir),
        Cmd::FamilyReport { gtf, copies, out, tables } => family_report::run(&gtf, &copies, &out, &tables),
        Cmd::RelativeLinks { gtf, copies, out } => relative_links::relative_links(&gtf, &copies, &out),
        Cmd::CopyTableCheck { prefix } => {
            let bad = copy_table_problems(&prefix)?;
            bad.iter().for_each(|x| eprintln!("[copy_table_check] {x}"));
            if !bad.is_empty() {
                std::process::exit(1);
            }
            Ok(())
        }
        Cmd::SoftmaskFamilies { copies, fasta, frac } => family_lists::softmask_families(&copies, &fasta, &frac),
        Cmd::SequenceFamilies { copies, reference, frac, per_copy, threads } => family_lists::sequence_families(&copies, &reference, frac.as_deref(), per_copy, &threads),
        Cmd::RepeatLoci { gtf, fasta, labels, rdna, out, threads } => family_lists::repeat_loci(&gtf, &fasta, &labels, &rdna, &out, &threads),
        Cmd::FamilyRelationsGtf(a) => family_relations_gtf::run(a),
        Cmd::SiblingChains { args } => sibling_chains::run(&args),
        Cmd::RelativeLinkRule(a) => relative_link_rule::run(a),
        Cmd::RenTrees { step } => ren_trees::run(step),
        Cmd::UnitsFromAnnotation(a) => units_from_annotation::run(&a),
        Cmd::PairScore(a) => pair_score::run(a),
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
    rustle::introns_of(&e).collect()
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

fn merged_table(gtf: &str, ties: &str, classes: &str, out: &str, annot: Option<&str>, moved: Option<&str>) -> Result<()> {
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
    let mut gone: HashSet<String> = HashSet::new();
    if let Some(m) = moved {
        each_line(m, false, |l, _| {
            gone.extend(quoted(l, GID).filter(|g| !loci.contains(*g)).map(str::to_string));
            Ok(())
        })?;
    }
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
            if n != 0 && !gone.contains(f[0]) {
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
            let f1 = if gone.contains(f[1]) { "outside" } else { f[1] };
            if v4 && f[4] == "1" {
                prim.insert(f[0].to_string(), f1.to_string());
            }
            if f1 != "outside" {
                at.entry(f[0].to_string()).or_default().insert(f1.to_string());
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
            .map(|g| rustle::merge_ivs(g.iter().flat_map(|t| tx[*t].0.iter().copied()).collect()))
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

/// sdfit.aligned_blocks: (a_start, a_end, b_start) per aligned run; b_start = the forward coordinate of the b base facing
/// a_start (walks down if minus). None when the CIGAR does not span the stated intervals.
fn aligned_blocks(s1: i64, e1: i64, s2: i64, e2: i64, minus: bool, cigar: &str, prefer: u8) -> Option<Vec<(i64, i64, i64)>> {
    let ops = rustle::cigar_ops(cigar, b"MID=X");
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
                        let ops = rustle::cigar_ops(f[cig], b"MID=X");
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
        let m = rustle::merge_ivs(ex);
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

/// gene -> (PSVs, indels, partner) of its closest copy: the other member of its family with the fewest PSVs among the transcript
/// alignments that cover >= `cover` of the shorter at >= `identity` (row 2611).
fn partner_psvs(paf: &str, members: &IndexMap<String, String>, tx: &HashMap<String, &str>, cover: f64, identity: f64) -> Result<HashMap<String, (i64, i64, String)>> {
    let mut best: HashMap<String, (i64, i64, String)> = HashMap::new();
    for p in rustle::copy_align::pairs(paf, members, tx, cover, identity)? {
        for (x, o) in [(p.a, p.b), (p.b, p.a)] {
            let v = (p.psv, p.indel, o.to_string());
            if best.get(x).map_or(true, |w| v < *w) {
                best.insert(x.to_string(), v);
            }
        }
    }
    Ok(best)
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

/// copy_label's `tandem_gap` (row 2385): bases from a locus to the nearest other member of its family on the contig (0 = they
/// overlap), `.` = none there. Pieces of one locus (`GENE.pK`) are not each other's neighbour. Quadratic per family and contig.
fn tandem_gaps(loci: &[(&str, &str, &str, i64, i64)]) -> HashMap<String, String> {
    let mut by: IndexMap<(&str, &str), Vec<(i64, i64, &str)>> = IndexMap::new();
    for &(g, f, c, s, e) in loci {
        by.entry((f, c)).or_default().push((s, e, g));
    }
    let mut out = HashMap::new();
    for m in by.values() {
        for &(s, e, g) in m {
            let d = m.iter().filter(|o| locus_base(o.2) != locus_base(g)).map(|&(s2, e2, _)| (s.max(s2) - e.min(e2)).max(0)).min();
            out.insert(g.to_string(), d.map_or(".".to_string(), |d| d.to_string()));
        }
    }
    out
}

/// The loci alignments of a families run: the gated PAF when minimap2-gate wrote one, else the stock minimap2 one
/// (`loci_from_gtf` writes one of the two and removes the other).
fn loci_paf(prefix: &str) -> String {
    let gated = format!("{prefix}.fam.loci.gated.paf");
    if std::path::Path::new(&gated).exists() { gated } else { format!("{prefix}.fam.loci.paf") }
}

/// gene -> its record name in the loci PAF: `chrom:start-end` of its `gene` line in PREFIX.fam.loci.gff3 (the span the
/// alignments were made on; the copy table's locus_start / locus_end can be clipped at a neighbour's chain ends). Empty
/// when the file is not there; first line of a name wins.
fn loci_keys(prefix: &str) -> Result<HashMap<String, String>> {
    let p = format!("{prefix}.fam.loci.gff3");
    let mut out = HashMap::new();
    if !std::path::Path::new(&p).exists() {
        return Ok(out);
    }
    for l in std::fs::read_to_string(&p).with_context(|| format!("read {p}"))?.lines() {
        let f: Vec<&str> = l.splitn(9, '\t').collect();
        if f.len() == 9 && f[2] == "gene" {
            if let Some(n) = f[8].split(';').find_map(|a| a.strip_prefix("Name=")) {
                out.entry(n.to_string()).or_insert_with(|| format!("{}:{}-{}", f[0], f[3], f[4]));
            }
        }
    }
    Ok(out)
}

/// loci_keys of a copy table's run and of its famreps run (PREFIX.famreps, whose alignments the strict tables read too);
/// the main run's name wins. PREFIX = the table path without `.fam.copies.tsv`.
fn table_keys(table: &str) -> Result<HashMap<String, String>> {
    let prefix = table.strip_suffix(".fam.copies.tsv").unwrap_or(table);
    let mut k = loci_keys(prefix)?;
    for (g, v) in loci_keys(&format!("{prefix}.famreps"))? {
        k.entry(g).or_insert(v);
    }
    Ok(k)
}

/// copy_label's lookups: gene -> family; the locus names of the gated PAF (`chrom:start-end`, start 0- or 1-based) -> gene;
/// the names of PREFIX.fam.copies.fa (`family|copy_idx`) -> gene.
#[allow(clippy::type_complexity)]
fn copy_keys<'a>(rows: &[Vec<&'a str>], [gene, family, chrom, start, end, idx]: [usize; 6], keys: &HashMap<String, String>) -> Result<(IndexMap<String, String>, HashMap<String, &'a str>, HashMap<String, &'a str>)> {
    let (mut members, mut span, mut tx): (IndexMap<String, String>, HashMap<String, &str>, HashMap<String, &str>) = (IndexMap::new(), HashMap::new(), HashMap::new());
    // the loci GFF's names first (a clipped locus's own span names no record); the table's spans for the rest (GENE.pK pieces)
    for r in rows {
        if let Some(k) = keys.get(r[gene]) {
            span.entry(k.clone()).or_insert(r[gene]);
        }
    }
    for r in rows {
        members.insert(r[gene].to_string(), r[family].to_string());
        for s in [int(r[start])?, int(r[start])? + 1] {
            span.entry(format!("{}:{s}-{}", r[chrom], r[end])).or_insert(r[gene]);
        }
        tx.insert(format!("{}|{}", r[family], r[idx]), r[gene]);
    }
    Ok((members, span, tx))
}
fn copy_label(p: &str, out: &str, cover: f64, identity: f64, threads: usize, psv: bool) -> Result<()> {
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
    let lk = table_keys(&format!("{p}.fam.copies.tsv"))?; // the famreps run's GFF names the GENE.pK pieces
    let (members, span, tx) = copy_keys(&rows, [gene, family, chrom, start, end, idx], &lk)?;
    // minimap2 runs while the loci PAF (100 MB and more) is read
    let fa = format!("{p}.fam.copies.fa");
    let mm = align_copies(&fa, threads)?;
    let mm = std::thread::spawn(move || mm.wait_with_output());
    let lp = loci_paf(p);
    let main_paf = std::fs::read_to_string(&lp).with_context(|| format!("read {lp} (the families run's loci alignments)"))?;
    // the pieces famreps added to the table were aligned in its own run only
    let rp = loci_paf(&format!("{p}.famreps"));
    let reps_paf = if std::path::Path::new(&rp).exists() { std::fs::read_to_string(&rp).with_context(|| format!("read {rp}"))? } else { String::new() };
    let g = paf_pairs(main_paf.lines().chain(reps_paf.lines()), |n| span.get(n).copied());
    let mm = mm.join().expect("the minimap2 thread").context("wait for minimap2")?;
    let g = g?;
    if !mm.status.success() {
        let e = String::from_utf8_lossy(&mm.stderr);
        eprintln!("copy_label: minimap2 failed: {}", &e[e.len().saturating_sub(300)..]);
        std::process::exit(1);
    }
    let tx_paf = String::from_utf8(mm.stdout).context("minimap2 output is not UTF-8")?;
    let t = paf_pairs(tx_paf.lines(), |n| tx_gene(&tx, n))?;
    let near = if psv { Some(partner_psvs(&tx_paf, &members, &tx, cover, identity)?) } else { None };
    let labels = copy_labels(&members, &g, &t, cover, identity);
    let loci = rows.iter().map(|r| Ok((r[gene], r[family], r[chrom], int(r[start])?, int(r[end])?))).collect::<Result<Vec<_>>>()?;
    let gap = tandem_gaps(&loci);
    let tmp = format!("{out}.tmp");
    let mut w = BufWriter::new(std::fs::File::create(&tmp).with_context(|| format!("create {tmp}"))?);
    w.write_all(b"gene_id\tfamily_id\tcopy_label\tpartner\tlocus_cover\tlocus_identity\ttranscript_cover\ttranscript_identity\ttandem_gap")?;
    w.write_all(if psv { b"\tpsv_partner\tpsv\tpsv_indel\n" } else { b"\n" })?;
    for r in &rows {
        let (l, o, a, b) = &labels[r[gene]];
        write!(w, "{}\t{}\t{l}\t{o}\t{:.3}\t{:.4}\t{:.3}\t{:.4}\t{}", r[gene], members[r[gene]], a.0, a.1, b.0, b.1, gap[r[gene]])?;
        match near.as_ref().map(|d| d.get(r[gene])) {
            None => writeln!(w)?,
            Some(None) => writeln!(w, "\t.\t.\t.")?,
            Some(Some((x, i, o))) => writeln!(w, "\t{o}\t{x}\t{i}")?,
        }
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
        match &near {
            _ if g.is_empty() => "; no locus alignments found, transcript evidence only".to_string(),
            Some(d) => {
                let k = |lo, hi| d.values().filter(|v| (lo..=hi).contains(&v.0)).count();
                format!("; PSVs to the closest copy: none {}, one {}, two or more {}", k(0, 0), k(1, 1), k(2, i64::MAX))
            }
            None => String::new(),
        },
    );
    Ok(())
}

/// gtf_exclude_bed.load_bed: chrom -> (starts, ends) of the merged elements, 1-based closed; abutting elements are one.
fn merged_bed(path: &str) -> Result<HashMap<String, (Vec<i64>, Vec<i64>)>> {
    let mut raw: HashMap<String, Vec<Iv>> = HashMap::new();
    each_line(path, false, |l, _| {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() >= 3 && rustle::digits(f[1]) && rustle::digits(f[2].trim()) {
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
        if f.len() >= 3 && rustle::digits(f[1]) && rustle::digits(f[2]) {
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

/// retro_edges.spanned: junctions of the target (offsets in its joined exons) that the alignment [ts, te) covers by 15
/// bases on both sides with no insertion / deletion of 10 or more within 15 bases of them.
fn spanned(ts: i64, te: i64, cigar: &str, junctions: &[i64]) -> usize {
    const PAD: i64 = 15;
    let (mut p, mut bad) = (ts, Vec::new());
    for (n, op) in rustle::cigar_ops(cigar, b"MID=X") {
        if matches!(op, b'I' | b'D') && n >= 10 {
            bad.push((p, p + if op == b'D' { n } else { 0 }));
        }
        if matches!(op, b'M' | b'D' | b'=' | b'X' | b'N') {
            p += n;
        }
    }
    junctions.iter().filter(|&&j| ts <= j - PAD && te >= j + PAD && !bad.iter().any(|(a, b)| a - PAD <= j && j <= b + PAD)).count()
}

/// The number after the first `reads "` that is followed by digits and a quote (the script's unanchored pattern).
fn reads_count(a: &str) -> i64 {
    let mut from = 0;
    while let Some(p) = a[from..].find("reads \"") {
        let v = from + p + 7;
        let n = a[v..].bytes().take_while(u8::is_ascii_digit).count();
        if n > 0 && a[v + n..].starts_with('"') {
            return a[v..v + n].parse().unwrap_or(0);
        }
        from = v;
    }
    0
}

/// unspliced_members.mingle: fam {locus: family of the families stage}, edges {unspliced locus: (junctions, identity,
/// spliced locus)} -> the rows of the unspliced table (without place) and of the mingled table.
#[allow(clippy::type_complexity)]
fn mingle(fam: &HashMap<String, String>, edges: &HashMap<String, (usize, f64, String)>) -> (Vec<[String; 7]>, Vec<[String; 4]>) {
    let mut size: HashMap<&str, usize> = HashMap::new();
    fam.values().for_each(|f| *size.entry(f).or_default() += 1);
    // a locus split into GENE.pK pieces keeps no row of its own (piece_attach): its first piece by name gives its family
    let mut keys: Vec<&String> = fam.keys().collect();
    keys.sort_unstable();
    let mut base: HashMap<&str, &String> = HashMap::new();
    for k in keys {
        base.entry(locus_base(k)).or_insert(&fam[k]);
    }
    let fam_of = |s: &str| fam.get(s).or_else(|| base.get(s).copied());
    let mut us: Vec<&String> = edges.keys().collect();
    us.sort_unstable();
    let (mut urows, mut joined): (Vec<[String; 7]>, Vec<(&String, &String, String)>) = (Vec::new(), Vec::new());
    for u in us {
        let (nj, idt, s) = &edges[u];
        let f = fam_of(s).cloned().unwrap_or_else(|| format!("UM_{s}"));
        let moved = fam.get(u).is_some_and(|fu| size[fu.as_str()] >= 2 && *fu != f);
        urows.push([u.clone(), s.clone(), nj.to_string(), format!("{idt:.3}"), f.clone(), if moved { "moved" } else { "joined" }.to_string(), if moved { fam[u].clone() } else { ".".to_string() }]);
        joined.push((u, s, f));
    }
    let mut genes: Vec<&String> = fam.keys().filter(|g| !edges.contains_key(*g)).collect();
    genes.sort_unstable();
    let mut rows: Vec<[String; 4]> = genes.iter().map(|g| [fam[*g].clone(), g.to_string(), "family_copy".to_string(), fam[*g].clone()]).collect();
    let mut own: Vec<(&String, &String)> = joined.iter().filter(|j| fam_of(j.1).is_none()).map(|j| (j.1, &j.2)).collect();
    own.sort_unstable();
    own.dedup();
    rows.extend(own.iter().map(|(s, f)| [f.to_string(), s.to_string(), "spliced_locus".to_string(), ".".to_string()]));
    rows.extend(joined.iter().map(|(u, _, f)| [f.clone(), u.to_string(), "unspliced_member".to_string(), fam.get(*u).cloned().unwrap_or_else(|| ".".to_string())]));
    (urows, rows)
}

/// The family copy table as the copies report reads it, with the unspliced members (row 2409): a row of the table takes
/// its family of the mingled table; a member the table lacks gets a row of its own, its locus as one exon.
fn copies_with_members(copies: &str, mrows: &[[String; 4]], place: impl Fn(&str) -> Option<(String, String, i64, i64)>) -> Vec<String> {
    let mut rows = copies.lines();
    let head: Vec<&str> = rows.next().unwrap_or("").split('\t').collect();
    let col = |n: &str| head.iter().position(|c| *c == n);
    let (Some(gi), Some(fi)) = (col("gene_id"), col("family_id")) else { return Vec::new() };
    let fam: HashMap<&str, &str> = mrows.iter().map(|r| (r[1].as_str(), r[0].as_str())).collect();
    let mut seen: HashSet<&str> = HashSet::new();
    let mut out: Vec<String> = Vec::new();
    for r in rows {
        let mut f: Vec<&str> = r.split('\t').collect();
        seen.insert(f[gi]);
        if let Some(m) = fam.get(f[gi]) {
            f[fi] = m;
        }
        out.push(f.join("\t") + "\n");
    }
    for m in mrows.iter().filter(|m| !seen.contains(m[1].as_str())) {
        let Some((c, st, a, b)) = place(&m[1]) else { continue };
        let (a, b, span) = (a.to_string(), b.to_string(), format!("{a}-{b}"));
        let v = |n: &str| match n {
            "family_id" => m[0].as_str(),
            "gene_id" | "tid" => m[1].as_str(),
            "chrom" => c.as_str(),
            "strand" => st.as_str(),
            "start" | "locus_start" => a.as_str(),
            "end" | "locus_end" => b.as_str(),
            "exons" => span.as_str(),
            "n_exon" => "1",
            _ => ".",
        };
        out.push(head.iter().map(|n| v(n)).collect::<Vec<_>>().join("\t") + "\n");
    }
    out
}

fn unspliced_members(gtf: &str, fasta: &str, copies: &str, out: &str, threads: usize) -> Result<()> {
    let d = format!("{out}.fam.unspliced.d");
    std::fs::create_dir_all(&d)?;
    let pre = format!("{d}/x");
    let (paf, table) = (format!("{pre}.paf"), format!("{pre}.loci.tsv"));
    let mtime = |p: &str| std::fs::metadata(p).and_then(|m| m.modified());
    // the sequences and their alignment may be there already (the driver starts them beside the families all-vs-all)
    let ahead = std::path::Path::new(&table).exists() && matches!((mtime(&paf), mtime(gtf)), (Ok(a), Ok(b)) if a >= b);
    if !ahead {
        // retro_edges.prep: per locus its unspliced model (all transcripts single-exon: the longest) or its most-reads
        // spliced transcript, as sequence, with the junction offsets
        let (mut tx, mut meta): (IndexMap<String, Vec<Iv>>, HashMap<String, (String, String, String, i64)>) = Default::default();
        each_line(gtf, false, |l, _| {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() < 9 || !matches!(f[2], "transcript" | "exon") {
                return Ok(());
            }
            let t = quoted(f[8], "transcript_id \"").with_context(|| format!("{gtf}: a line without transcript_id: {l}"))?;
            if f[2] == "transcript" {
                let g = quoted(f[8], GID).with_context(|| format!("{gtf}: a transcript line without gene_id: {l}"))?;
                meta.insert(t.to_string(), (g.to_string(), f[0].to_string(), f[6].to_string(), reads_count(f[8])));
            } else {
                tx.entry(t.to_string()).or_default().push((int(f[3])? - 1, int(f[4])?));
            }
            Ok(())
        })?;
        let mut loci: IndexMap<&str, Vec<(&str, Vec<Iv>)>> = IndexMap::new();
        for (t, e) in &mut tx {
            e.sort_unstable();
            let m = meta.get(t).with_context(|| format!("{gtf}: transcript {t} has exon lines and no transcript line"))?;
            loci.entry(m.0.as_str()).or_default().push((t.as_str(), e.clone()));
        }
        let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta}"))?;
        let create = |p: String| -> Result<BufWriter<std::fs::File>> { Ok(BufWriter::new(std::fs::File::create(&p).with_context(|| format!("create {p}"))?)) };
        let (mut u, mut s, mut w) = (create(format!("{pre}.u.fa"))?, create(format!("{pre}.s.fa"))?, create(table.clone())?);
        for (g, ts) in &loci {
            let (_, c, st, _) = &meta[ts[0].0];
            let span = (ts.iter().map(|t| t.1[0].0).min().unwrap(), ts.iter().map(|t| t.1[t.1.len() - 1].1).max().unwrap());
            // the first of equals, as Python's max
            let pick = |keep: &dyn Fn(&(&str, Vec<Iv>)) -> bool, key: &dyn Fn(&(&str, Vec<Iv>)) -> i64| ts.iter().filter(|t| keep(t)).fold(None::<&(&str, Vec<Iv>)>, |b, t| if b.is_none_or(|b| key(t) > key(b)) { Some(t) } else { b }).unwrap();
            let unspliced = ts.iter().all(|t| t.1.len() == 1);
            let e = if unspliced { &pick(&|_| true, &|t| t.1[0].1 - t.1[0].0).1 } else { &pick(&|t| t.1.len() > 1, &|t| meta[t.0].3).1 };
            let to = if unspliced { &mut u } else { &mut s };
            writeln!(to, ">{g}")?;
            for &(a, b) in e {
                to.write_all(&fa.fetch(c, a, b).with_context(|| format!("{fasta} has no contig {c}"))?)?;
            }
            writeln!(to)?;
            let (mut x, mut j) = (0, Vec::new());
            for &(a, b) in &e[..e.len() - 1] {
                x += b - a;
                j.push(x.to_string());
            }
            writeln!(w, "{g}\t{}\t{c}\t{st}\t{}\t{}\t{}\t{}", if unspliced { "U" } else { "S" }, span.0, span.1, j.join(","), e.iter().map(|(a, b)| format!("{a}-{b}")).collect::<Vec<_>>().join(","))?;
        }
        (u.flush()?, s.flush()?, w.flush()?);
        let tmp = format!("{paf}.tmp");
        let ok = std::process::Command::new(rustle::minimap2())
            .args(["-x", "asm20", "-c", "-N", "50", "-t", &threads.to_string(), &format!("{pre}.s.fa"), &format!("{pre}.u.fa")])
            .stdout(std::fs::File::create(&tmp)?)
            .stderr(std::fs::File::create(format!("{pre}.mm.log"))?)
            .status()
            .context("start minimap2")?
            .success();
        if !ok {
            bail!("minimap2 failed (see {pre}.mm.log)");
        }
        std::fs::rename(&tmp, &paf)?;
        std::fs::remove_file(format!("{pre}.s.fa"))?;
        std::fs::remove_file(format!("{pre}.u.fa"))?;
    }
    if copies == "-" {
        println!("unspliced members: sequences aligned");
        return Ok(());
    }
    // locus -> kind, contig, span, junction offsets, strand
    let mut loci: HashMap<String, (String, String, i64, i64, Vec<i64>, String)> = HashMap::new();
    each_line(&table, false, |l, _| {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() != 8 {
            bail!("{table}: not 8 columns: {l}");
        }
        let j = if f[6].is_empty() { Vec::new() } else { f[6].split(',').map(int).collect::<Result<_>>()? };
        loci.insert(f[0].to_string(), (f[1].to_string(), f[2].to_string(), int(f[4])?, int(f[5])?, j, f[3].to_string()));
        Ok(())
    })?;
    // per unspliced locus the spliced one it runs across most junctions of (then identity, then name)
    let mut best: HashMap<String, (usize, f64, String)> = HashMap::new();
    each_line(&paf, false, |l, _| {
        let f: Vec<&str> = l.splitn(13, '\t').collect();
        if f.len() < 12 {
            bail!("{paf}: a short line: {l}");
        }
        let (u, s) = (f[0], f[5]);
        let (ul, sl) = (loci.get(u).with_context(|| format!("{paf}: {u} is not in {table}"))?, loci.get(s).with_context(|| format!("{paf}: {s} is not in {table}"))?);
        if ul.1 == sl.1 && ul.2 < sl.3 && ul.3 > sl.2 {
            return Ok(());
        }
        let tag = |k: &str| l.find(k).map(|p| l[p + k.len()..].split(['\t', ' ', '\n']).next().unwrap()).with_context(|| format!("{paf}: a line without {}: {l}", k.trim()));
        let nm: String = tag("\tNM:i:")?.chars().take_while(char::is_ascii_digit).collect();
        let idt = 1.0 - int(&nm)? as f64 / int(f[10])?.max(1) as f64;
        if idt < 0.80 {
            return Ok(());
        }
        let nj = spanned(int(f[7])?, int(f[8])?, tag("\tcg:Z:")?, &sl.4);
        let old = best.get(u);
        if nj >= 2 && old.is_none_or(|o| (nj, idt, s) > (o.0, o.1, o.2.as_str())) {
            best.insert(u.to_string(), (nj, idt, s.to_string()));
        }
        Ok(())
    })?;
    let text = std::fs::read_to_string(copies).with_context(|| format!("read {copies}"))?;
    let mut rows = text.lines();
    let head: Vec<&str> = rows.next().unwrap_or("").split('\t').collect();
    let col = |n: &str| head.iter().position(|c| *c == n).with_context(|| format!("{copies} has no column {n}"));
    let (gi, fi) = (col("gene_id")?, col("family_id")?);
    let mut fam: HashMap<String, String> = HashMap::new();
    for r in rows {
        let f: Vec<&str> = r.split('\t').collect();
        if f.len() <= gi.max(fi) {
            bail!("{copies}: a short row: {r}");
        }
        fam.insert(f[gi].to_string(), f[fi].to_string());
    }
    let (urows, mrows) = mingle(&fam, &best);
    let write = |path: String, head: &str, body: Vec<String>| rustle::put_file(&path, &format!("{head}\n{}", body.concat()));
    write(format!("{out}.fam.unspliced.tsv"), "unspliced_locus\tchrom\tstart\tend\tspliced_locus\tjunctions\tidentity\tfamily\tstatus\tfrom_family", urows.iter().map(|r| format!("{}\t{}\t{}\t{}\t{}\n", r[0], loci[&r[0]].1, loci[&r[0]].2, loci[&r[0]].3, r[1..].join("\t"))).collect())?;
    write(format!("{out}.fam.mingled.tsv"), "family\tmember\tkind\tfamilies_stage_id", mrows.iter().map(|r| r.join("\t") + "\n").collect())?;
    let place = |g: &str| loci.get(g).map(|l| (l.1.clone(), l.5.clone(), l.2, l.3));
    write(format!("{out}.fam.copies.mingled.tsv"), &head.join("\t"), copies_with_members(&text, &mrows, place))?;
    let spliced: HashSet<&String> = urows.iter().map(|r| &r[1]).collect();
    println!(
        "{} of {} unspliced loci joined to {} spliced loci ({} into a family of their own with the spliced locus, {} moved from another family)",
        urows.len(),
        loci.values().filter(|v| v.0 == "U").count(),
        spliced.len(),
        urows.iter().filter(|r| r[4].starts_with("UM_")).count(),
        urows.iter().filter(|r| r[5] == "moved").count()
    );
    Ok(())
}

/// Python's `re.sub(r' \(\d+ distinct alignments?\)', '', s)`
fn without_count(s: &str) -> String {
    let (mut out, mut rest) = (String::new(), s);
    while let Some(p) = rest.find(" (") {
        let after = &rest[p + 2..];
        let d = after.bytes().take_while(u8::is_ascii_digit).count();
        let tail = &after[d..];
        match tail.strip_prefix(" distinct alignments)").or_else(|| tail.strip_prefix(" distinct alignment)")) {
            Some(t) if d > 0 => (out += &rest[..p], rest = t).1,
            _ => (out += &rest[..p + 2], rest = after).1,
        }
    }
    out + rest
}

/// tools/support_tier.py `run`: same files and summary line. -> (transcripts of tier primary, of tier tied_only)
fn support_tier(gtf: &str, table: &str, out: &str, reads: Option<&str>, ties: Option<&str>, rescue_out: Option<&str>) -> Result<(usize, usize)> {
    const LAYERS: [&str; 3] = ["primary", "tied_support", "tied_only"];
    let col = |h: &[String], k: &str, path: &str| h.iter().position(|x| x == k).with_context(|| format!("{path}: no column {k}"));
    // primary alignments that carry each transcript, from the provenance transcript table
    let mut n_of: HashMap<String, i64> = HashMap::new();
    let mut head: Vec<String> = Vec::new();
    let mut at = [0; 4];
    each_line(table, false, |l, _| {
        let x: Vec<&str> = l.split('\t').collect();
        if head.is_empty() {
            head = x.iter().map(|v| v.to_string()).collect();
            for (i, k) in ["transcript", "exact", "exact_after_replacement", "unspliced"].iter().enumerate() {
                at[i] = col(&head, k, table)?;
            }
        } else {
            let v = |i: usize| x.get(at[i]).copied().with_context(|| format!("{table}: a short line: {l}"));
            n_of.insert(v(0)?.to_string(), int(v(1)?)? + int(v(2)?)? + int(v(3)?)?);
        }
        Ok(())
    })?;
    // the rows of the read table with a rival within 10 ms (under 1% of its rows), read once
    let (mut rh, mut rows): (Vec<String>, Vec<Vec<String>>) = (Vec::new(), Vec::new());
    if let Some(r) = reads {
        let mut v = 0;
        each_line(r, true, |l, _| {
            if rh.is_empty() {
                rh = l.split('\t').map(str::to_string).collect();
                v = col(&rh, "rival_within_10ms", r)?;
            } else if l.contains("\tyes") {
                let x: Vec<&str> = l.split('\t').collect();
                if x.get(v) == Some(&"yes") {
                    rows.push(x.into_iter().map(str::to_string).collect());
                }
            }
            Ok(())
        })?;
    }
    let rcol = |k: &str| col(&rh, k, reads.unwrap_or(""));
    let mut contested: HashMap<&str, i64> = HashMap::new();
    if reads.is_some() {
        let (r, t) = (rcol("relation")?, rcol("transcript")?);
        for x in rows.iter().filter(|x| ["exact", "exact_after_replacement", "unspliced_model", "unspliced"].contains(&x[r].as_str())) {
            x[t].split(',').for_each(|tid| *contested.entry(tid).or_default() += 1);
        }
    }
    // SUPPORT_TIER_SCORE_FILES=0 (the driver sets it): no .primary_tier.gtf / .tied_only.gtf
    let score = std::env::var("SUPPORT_TIER_SCORE_FILES").map_or(true, |v| v != "0");
    let names: Vec<&str> = [".gtf", ".primary.gtf", ".tied.gtf"].into_iter().chain(if score { vec![".primary_tier.gtf", ".tied_only.gtf"] } else { vec![] }).collect();
    let mut fh = names.iter().map(|x| Ok(BufWriter::with_capacity(1 << 20, std::fs::File::create(format!("{out}{x}.tmp")).with_context(|| format!("create {out}{x}.tmp"))?))).collect::<Result<Vec<_>>>()?;
    let text = std::fs::read_to_string(gtf).with_context(|| format!("read {gtf}"))?;
    let mut exons: HashMap<&str, Vec<(i64, i64, &str)>> = HashMap::new(); // contig -> every exon with its gene, to find the loci under a primary
    let mut layer: HashMap<&str, &str> = HashMap::new();
    let mut per: [(usize, HashSet<&str>, std::collections::BTreeMap<&str, usize>); 3] = Default::default(); // transcripts, loci, labels
    let (mut n_primary, mut n_tied) = (0, 0);
    let rescued: HashSet<&str> = if rescue_out.is_some() { text.lines().filter(|l| l.contains("\ttranscript\t") && l.contains("multicopy_rescue")).filter_map(|l| quoted(l, "transcript_id \"")).collect() } else { HashSet::new() };
    let mut moved = String::new();
    for l in text.split_inclusive('\n') {
        let Some(tid) = quoted(l, "transcript_id \"").filter(|_| !l.starts_with('#')) else {
            fh[0].write_all(l.as_bytes())?;
            continue;
        };
        let cp = contested.get(tid).copied().unwrap_or(0);
        let k = (n_of.get(tid).copied().unwrap_or(0) - cp).max(0);
        if k == 0 && rescued.contains(tid) {
            layer.insert(tid, "rescue_unsupported");
            moved += &format!("{}; support \"tied_only\"; primary_reads \"0\"; contested_primaries \"{cp}\"; own_chain_reads \"{cp}\"; layer \"tied_only\";\n", l.trim_end_matches('\n').trim_end().trim_end_matches(';'));
            continue;
        }
        if ties.is_some() && l.contains("\texon\t") {
            let f: Vec<&str> = l.splitn(6, '\t').collect();
            if let Some(g) = quoted(l, "gene_id \"") {
                exons.entry(f[0]).or_default().push((int(f[3])?, int(f.get(4).with_context(|| format!("{gtf}: a short line: {l}"))?)?, g));
            }
        }
        let li = if k >= 2 { 0 } else if k == 1 { 1 } else { 2 };
        layer.insert(tid, LAYERS[li]);
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "transcript" {
            *(if k > 0 { &mut n_primary } else { &mut n_tied }) += 1;
            per[li].0 += 1;
            if let Some(g) = quoted(l, "gene_id \"") {
                per[li].1.insert(g);
            }
            *per[li].2.entry(quoted(l, "copies_status \"").unwrap_or("unlabelled")).or_default() += 1;
        }
        let line = format!("{}; support \"{}\"; primary_reads \"{k}\"; contested_primaries \"{cp}\"; own_chain_reads \"{}\"; layer \"{}\";\n", l.trim_end_matches('\n').trim_end().trim_end_matches(';'), if k > 0 { "primary" } else { "tied_only" }, k + cp, LAYERS[li]);  // own_chain_reads: register 2402
        fh[0].write_all(line.as_bytes())?;
        fh[if li == 0 { 1 } else { 2 }].write_all(line.as_bytes())?;
        if score {
            fh[if k > 0 { 3 } else { 4 }].write_all(line.as_bytes())?;
        }
    }
    for (w, x) in fh.iter_mut().zip(&names) {
        w.flush()?;
        std::fs::rename(format!("{out}{x}.tmp"), format!("{out}{x}"))?;
    }
    let mut t = String::from("section\titem\tvalue\n");
    for (i, name) in LAYERS.iter().enumerate() {
        t += &format!("layer {name}\ttranscripts\t{}\nlayer {name}\tloci\t{}\n", per[i].0, per[i].1.len());
        per[i].2.iter().for_each(|(s, v)| t += &format!("layer {name}\ttranscripts labelled {s}\t{v}\n"));
    }
    t += &format!(
        "loci\twith a transcript of layer primary\t{}\nloci\tadded by tied_support (no primary-layer transcript)\t{}\nloci\tadded by tied_only alone\t{}\n",
        per[0].1.len(),
        per[1].1.difference(&per[0].1).count(),
        per[2].1.iter().filter(|g| !per[0].1.contains(*g) && !per[1].1.contains(*g)).count()
    );
    if let Some(r) = reads {
        // {read: assembled loci within 10 ms of its best}
        let mut tied: HashMap<String, HashSet<String>> = HashMap::new();
        if let Some(p) = ties {
            each_line(p, true, |l, _| {
                if l.starts_with('#') || l.starts_with("read\t") {
                    return Ok(());
                }
                let f: Vec<&str> = l.splitn(4, '\t').collect();
                anyhow::ensure!(f.len() >= 3, "{p}: a short line: {l}");
                if f[1] != "outside" && int(f[2])? <= 10 {
                    tied.entry(f[0].to_string()).or_default().insert(f[1].to_string());
                }
                Ok(())
            })?;
            exons.values_mut().for_each(|v| v.sort_unstable());
        }
        let longest: HashMap<&str, i64> = exons.iter().map(|(c, v)| (*c, v.iter().map(|e| e.1 - e.0).max().unwrap_or(0))).collect();
        // is a tied locus of the read somewhere else than under its primary?
        let elsewhere = |x: &[String]| -> Result<bool> {
            let (Some(loci), c, a, b) = (tied.get(&x[rcol("read")?]), x[rcol("contig")?].as_str(), int(&x[rcol("start")?])?, int(&x[rcol("end")?])?) else { return Ok(false) };
            let v = exons.get(c).map(Vec::as_slice).unwrap_or(&[]);
            let from = v.partition_point(|e| e.0 < a - longest.get(c).copied().unwrap_or(0));
            let under: HashSet<&str> = v[from..].iter().take_while(|e| e.0 <= b).filter(|e| e.1 >= a).map(|e| e.2).collect();
            Ok(loci.iter().any(|g| !under.contains(g.as_str())))
        };
        let (rel, tr) = (rcol("relation")?, rcol("transcript")?);
        let mut c: IndexMap<String, i64> = IndexMap::new();
        for x in &rows {
            let key = match x[rel].as_str() {
                "none" => {
                    let why = without_count(&x[rcol("reason")?]);
                    if ties.is_none() {
                        format!("carried by no transcript: {why}")
                    } else if elsewhere(x)? {
                        format!("no transcript at the primary, a tied alignment sits at another assembled locus: {why}")
                    } else {
                        format!("carried at no tied locus: {why}")
                    }
                }
                "unspliced_in_exon" => "unspliced, inside an exon of a spliced transcript (not counted as support)".to_string(),
                _ => format!("carried by a transcript of layer {}", layer.get(x[tr].split(',').next().unwrap_or("")).unwrap_or(&"tied_only")),
            };
            *c.entry(key).or_default() += 1;
        }
        let tot: i64 = c.values().sum();
        t += &format!("near-tied reads\ttotal (primary alignments with a rival within 10 ms)\t{tot}\n");
        let mut order: Vec<(&String, &i64)> = c.iter().collect();
        order.sort_by_key(|(k, v)| (!k.starts_with("carried by a"), k.starts_with("carried at no"), -**v));
        order.iter().for_each(|(k, v)| t += &format!("near-tied reads\t{k}\t{v}\n"));
        if ties.is_some() {
            let n0: i64 = c.iter().filter(|(k, _)| k.starts_with("carried at no tied locus")).map(|(_, v)| v).sum();
            t += &format!("near-tied reads\tUNEXPLAINED: carried at no tied locus, all reasons\t{n0}\nnear-tied reads\tunexplained share\t{:.3}\n", n0 as f64 / tot.max(1) as f64);
        }
        let _ = r;
    }
    rustle::put_file(&format!("{out}.layers.tsv"), &t)?;
    if let Some(p) = rescue_out {
        rustle::put_file(p, &moved)?;
        println!("support_tier: {} rescued transcripts without an uncontested read of their own -> {p}", moved.matches("\ttranscript\t").count());
    }
    println!("support_tier: {n_primary} transcripts with an uncontested primary alignment ({} stand on primaries alone, {} with tied support), {n_tied} tied-only -> {out}.gtf", per[0].0, per[1].0);
    Ok((n_primary, n_tied))
}

// ---------------------------------------------------------------- the strict family table (stage `proteins`)

/// Python's lines of a text file: each without its `\n` (a carriage return stays).
fn py_lines(text: &str) -> Vec<&str> {
    text.split_inclusive('\n').map(|l| l.strip_suffix('\n').unwrap_or(l)).collect()
}

/// Union-find root with path halving.
fn root(p: &mut [usize], mut x: usize) -> usize {
    while p[x] != x {
        p[x] = p[p[x]];
        x = p[x];
    }
    x
}

/// tools/family_tiers.py: inside each family of COPIES, loci joined by a stored alignment record of identity
/// >= `thr` (>= 300 columns); the table with family_id = FAMILY.k for every group of two or more, other rows dropped.
fn family_tiers(copies: &str, pafs: &str, thr: f64, out: &str) -> Result<()> {
    let text = std::fs::read_to_string(copies).with_context(|| format!("read {copies}"))?;
    let header = text.split_inclusive('\n').next().with_context(|| format!("{copies} is empty"))?;
    let ls = py_lines(&text);
    let rows: Vec<Vec<&str>> = ls[1..].iter().map(|l| l.split('\t').collect()).collect();
    let (mut keys, names) = (Vec::with_capacity(rows.len()), table_keys(copies)?);
    let cg = ls[0].split('\t').position(|h| h == "gene_id").unwrap_or(12);
    for r in &rows {
        anyhow::ensure!(r.len() > 19.max(cg), "{copies}: a row with {} columns", r.len());
        // the loci GFF's span names the PAF record; the table's locus_start / locus_end can be clipped (audit 2026-12-17)
        keys.push(match names.get(r[cg]) {
            Some(k) => k.clone(),
            None => format!("{}:{}-{}", r[3], r[18].parse::<i64>().with_context(|| format!("locus_start {}", r[18]))? + 1, r[19]),
        });
    }
    let mut fam: IndexMap<&str, &str> = IndexMap::new(); // locus -> family: the place of its first row, the family of its last
    for (k, r) in keys.iter().zip(&rows) {
        fam.insert(k, r[0]);
    }
    let (mut seen, mut edges): (HashSet<usize>, Vec<(usize, usize)>) = (HashSet::new(), Vec::new());
    let paf_texts: Vec<String> = pafs.split(',').map(|p| std::fs::read_to_string(p).with_context(|| format!("read {p}"))).collect::<Result<_>>()?;
    for t in &paf_texts {
        for l in t.split_inclusive('\n') {
            let c: Vec<&str> = l.split('\t').collect();
            anyhow::ensure!(c.len() > 5, "a PAF line with {} columns", c.len());
            let (Some(a), Some(b)) = (fam.get_index_of(c[0]), fam.get_index_of(c[5])) else { continue };
            if a == b {
                continue;
            }
            seen.insert(a);
            seen.insert(b);
            anyhow::ensure!(c.len() > 10, "a PAF line with {} columns", c.len());
            if fam[a] != fam[b] || c[10].trim().parse::<i64>().with_context(|| format!("PAF block length {}", c[10]))? < 300 {
                continue;
            }
            if let Some(x) = c[12..].iter().find(|x| x.starts_with("de:f:")) {
                if 1.0 - x[5..].trim().parse::<f64>().with_context(|| format!("PAF tag {x}"))? >= thr {
                    edges.push((a, b));
                }
            }
        }
    }
    let mut byf: IndexMap<&str, Vec<usize>> = IndexMap::new();
    for (i, f) in fam.values().enumerate() {
        byf.entry(*f).or_default().push(i);
    }
    let mut p: Vec<usize> = (0..fam.len()).collect();
    for &(a, b) in &edges {
        let (x, y) = (root(&mut p, a), root(&mut p, b));
        p[x] = y;
    }
    let mut new: HashMap<usize, String> = HashMap::new();
    let mut parts = 0;
    for (f, ks) in &byf {
        let mut groups: IndexMap<usize, Vec<usize>> = IndexMap::new(); // in the order of each group's first locus
        for &k in ks {
            groups.entry(root(&mut p, k)).or_default().push(k);
        }
        let multi: Vec<&Vec<usize>> = groups.values().filter(|g| g.len() > 1).collect();
        parts += usize::from(!multi.is_empty());
        for (i, g) in multi.iter().enumerate() {
            for &k in g.iter() {
                new.insert(k, format!("{f}.{i}"));
            }
        }
    }
    let mut o = BufWriter::new(std::fs::File::create(out).with_context(|| format!("write {out}"))?);
    o.write_all(header.as_bytes())?;
    for (k, r) in keys.iter().zip(&rows) {
        if let Some(n) = new.get(&fam.get_index_of(k.as_str()).expect("every key is in fam")) {
            writeln!(o, "{n}\t{}", r[1..].join("\t"))?;
        }
    }
    o.flush()?;
    let names: HashSet<&String> = new.values().collect();
    println!(
        "tier {}: loci {} in {} families; without a stored record {}; joined {} in {} multi-copy families; families with a multi-copy part {parts}",
        pyfloat(thr),
        fam.len(),
        byf.len(),
        fam.len() - seen.len(),
        new.len(),
        names.len()
    );
    Ok(())
}

/// tools/protein_tier.py: the protein tier's family tables (OUT.protein / .both / .union / .veto .copies.tsv).
fn protein_tier(gtf: &str, units: &str, stage: &str, out: &str) -> Result<()> {
    let gtf_text = std::fs::read_to_string(gtf).with_context(|| format!("read {gtf}"))?;
    let mut ex: HashMap<&str, Vec<(i64, i64)>> = HashMap::new();
    let mut pos: HashMap<&str, (&str, &str)> = HashMap::new();
    for l in gtf_text.split_inclusive('\n') {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && f[2] == "exon" {
            let t = f[8].split("transcript_id \"").nth(1).and_then(|x| x.split('"').next()).with_context(|| format!("{gtf}: an exon without transcript_id"))?;
            ex.entry(t).or_default().push((f[3].parse::<i64>()? - 1, f[4].parse()?));
            pos.insert(t, (f[0], f[6]));
        }
    }
    for v in ex.values_mut() {
        v.sort_unstable();
    }
    let units_text = std::fs::read_to_string(units).with_context(|| format!("read {units}"))?;
    let ul = py_lines(&units_text);
    let u: Vec<Vec<&str>> = ul.iter().skip(1).map(|l| l.split('\t').collect::<Vec<_>>()).filter(|u| u.len() > 2 && ex.contains_key(u[2])).collect();
    let row = |fam: &str, t: &str| {
        let e: Vec<String> = ex[t].iter().map(|(s, e)| format!("{s}-{e}")).collect();
        format!("{fam}\t{}\t{}\t{}\n", pos[t].0, pos[t].1, e.join(","))
    };
    let hd = "family_id\tchrom\tstrand\texons\n";
    fn mcl<'a>(u: &Vec<&'a str>) -> Option<&'a str> {
        let n: &'a str = u[0];
        n.starts_with("MCL").then(|| n.split('|').next().expect("split yields one piece"))
    }
    let mut n: IndexMap<&str, usize> = IndexMap::new();
    for x in &u {
        *n.entry(x[1]).or_default() += 1;
    }
    let create = |ext: &str| -> Result<BufWriter<std::fs::File>> {
        let p = format!("{out}.{ext}.copies.tsv");
        Ok(BufWriter::new(std::fs::File::create(&p).with_context(|| format!("write {p}"))?))
    };
    let mut o = create("protein")?;
    o.write_all(hd.as_bytes())?;
    for x in u.iter().filter(|x| n[x[1]] > 1) {
        o.write_all(row(&format!("P{}", x[1]), x[2]).as_bytes())?;
    }
    o.flush()?;
    let mut o = create("both")?;
    o.write_all(hd.as_bytes())?;
    for x in &u {
        if let Some(m) = mcl(x) {
            o.write_all(row(&format!("{m}&{}", x[1]), x[2]).as_bytes())?;
        }
    }
    o.flush()?;
    let stage_text = std::fs::read_to_string(stage).with_context(|| format!("read {stage}"))?;
    let header = stage_text.split_inclusive('\n').next().with_context(|| format!("{stage} is empty"))?;
    let sl = py_lines(&stage_text);
    let h: HashMap<&str, usize> = sl[0].split('\t').enumerate().map(|(i, k)| (k, i)).collect();
    let col = |k: &str| h.get(k).copied().with_context(|| format!("{stage}: no column {k}"));
    let (cf, cc, cs, ce, c0, c1) = (col("family_id")?, col("chrom")?, col("strand")?, col("exons")?, col("locus_start")?, col("locus_end")?);
    let s: Vec<Vec<&str>> = sl[1..].iter().map(|l| l.split('\t').collect()).collect();
    for r in &s {
        anyhow::ensure!(r.len() > cf.max(cc).max(cs).max(ce).max(c0).max(c1), "{stage}: a short row");
    }
    // union: rows joined through a protein family ('P') or a stage family ('S'); ids in the order of first appearance
    let mut links: Vec<(usize, (char, &str))> = Vec::new(); // (row, group key)
    for (i, x) in u.iter().enumerate() {
        links.push((i, ('P', x[1])));
        if let Some(m) = mcl(x) {
            links.push((i, ('S', m)));
        }
    }
    links.extend(s.iter().enumerate().map(|(j, r)| (u.len() + j, ('S', r[cf]))));
    let mut node: HashMap<(char, &str), usize> = HashMap::new();
    let mut p: Vec<usize> = (0..u.len() + s.len()).collect();
    for (i, k) in links {
        let j = *node.entry(k).or_insert_with(|| {
            p.push(p.len());
            p.len() - 1
        });
        let (x, y) = (root(&mut p, i), root(&mut p, j));
        p[x] = y;
    }
    let mut ids: HashMap<usize, usize> = HashMap::new();
    let mut o = create("union")?;
    o.write_all(hd.as_bytes())?;
    for (i, x) in u.iter().enumerate() {
        let (r, k) = (root(&mut p, i), ids.len());
        o.write_all(row(&format!("U{}", ids.entry(r).or_insert(k)), x[2]).as_bytes())?;
    }
    for (j, r) in s.iter().enumerate() {
        let (c, k) = (root(&mut p, u.len() + j), ids.len());
        writeln!(o, "U{}\t{}\t{}\t{}", ids.entry(c).or_insert(k), r[cc], r[cs], r[ce])?;
    }
    o.flush()?;
    // row 2168, veto: a locus whose protein is in another protein family than most of its stage family's leaves it
    let vs = std::env::var("PT_VETO_SOURCE").ok().filter(|v| !v.is_empty());
    let mut pf: HashMap<&str, &str> = HashMap::new();
    for x in &u {
        if mcl(x).is_some() && vs.as_deref().map_or(true, |v| x.get(4) == Some(&v)) {
            pf.insert(x[0], x[1]);
        }
    }
    let (mut skeys, names, cg) = (Vec::with_capacity(s.len()), table_keys(stage)?, col("gene_id")?);
    for r in &s {
        anyhow::ensure!(r.len() > cg, "{stage}: a short row");
        let span = match names.get(r[cg]) {
            Some(k) => k.clone(), // the protein units carry the loci GFF's span, not a clipped one
            None => format!("{}:{}-{}", r[cc], r[c0].parse::<i64>().with_context(|| format!("locus_start {}", r[c0]))? + 1, r[c1]),
        };
        skeys.push(format!("{}|{span}", r[cf]));
    }
    let mut own: HashMap<&str, IndexMap<&str, usize>> = HashMap::new();
    for (r, k) in s.iter().zip(&skeys) {
        if let Some(f) = pf.get(k.as_str()) {
            *own.entry(r[cf]).or_default().entry(f).or_default() += 1;
        }
    }
    let (mut left, mut with) = (0, 0);
    let mut o = create("veto")?;
    o.write_all(header.as_bytes())?;
    for (r, k) in s.iter().zip(&skeys) {
        let k = pf.get(k.as_str());
        with += usize::from(k.is_some());
        let mut fam = r[cf].to_string();
        if let (Some(c), Some(k)) = (own.get(r[cf]), k) {
            // Counter.most_common(1): the first of the most frequent
            let top = c.iter().fold(None, |b: Option<(&str, usize)>, (f, &v)| if b.map_or(true, |b| v > b.1) { Some((f, v)) } else { b });
            if c.values().sum::<usize>() > 1 && top.map(|t| t.0) != Some(*k) {
                fam = format!("{fam}&{k}");
                left += 1;
            }
        }
        let mut r2: Vec<&str> = r.clone();
        r2[cf] = &fam;
        writeln!(o, "{}", r2.join("\t"))?;
    }
    o.flush()?;
    println!("veto: stage loci {}, with a protein {with}, leaving their family {left}", s.len());
    println!(
        "units with a protein and exons {}; protein families of two or more {} (largest {}); units on a stage locus {}; union families {}",
        u.len(),
        n.values().filter(|&&v| v > 1).count(),
        n.values().max().copied().unwrap_or(0),
        u.iter().filter(|x| mcl(x).is_some()).count(),
        ids.len()
    );
    Ok(())
}

/// tools/veto_two_lines.py: a veto is undone for a locus that shares an identity group with a locus that stays.
fn veto_two_lines(stage: &str, veto: &str, tier: &str, out: &str) -> Result<()> {
    type Key = (String, String, String, String);
    #[allow(clippy::type_complexity)]
    let load = |p: &str| -> Result<(Vec<Vec<String>>, [usize; 5], HashMap<Key, String>)> {
        let text = std::fs::read_to_string(p).with_context(|| format!("read {p}"))?;
        let l: Vec<Vec<String>> = py_lines(&text).iter().map(|l| l.split('\t').map(str::to_string).collect()).collect();
        anyhow::ensure!(!l.is_empty(), "{p} is empty");
        let col = |k: &str| l[0].iter().position(|x| x == k).with_context(|| format!("{p}: no column {k}"));
        let h = [col("chrom")?, col("locus_start")?, col("locus_end")?, col("tid")?, col("family_id")?];
        let mut d = HashMap::new();
        for r in &l[1..] {
            anyhow::ensure!(r.len() > *h.iter().max().expect("five columns"), "{p}: a short row");
            d.insert((r[h[0]].clone(), r[h[1]].clone(), r[h[2]].clone(), r[h[3]].clone()), r[h[4]].clone());
        }
        Ok((l, h, d))
    };
    let (l, h, st) = load(stage)?;
    let (_, _, ve) = load(veto)?;
    let (_, _, ti) = load(tier)?;
    let keys: Vec<Key> = l[1..].iter().map(|r| (r[h[0]].clone(), r[h[1]].clone(), r[h[2]].clone(), r[h[3]].clone())).collect();
    let s: Vec<&String> = keys.iter().map(|k| &st[k]).collect();
    let v: Vec<&String> = keys.iter().zip(&s).map(|(k, s)| ve.get(k).unwrap_or(s)).collect();
    let t: Vec<&String> = keys.iter().zip(&s).map(|(k, s)| ti.get(k).unwrap_or(s)).collect();
    let stay: HashSet<&String> = (0..s.len()).filter(|&i| v[i] == s[i] && t[i] != s[i]).map(|i| t[i]).collect(); // identity groups holding a staying locus
    let fin: Vec<&String> = (0..s.len()).map(|i| if v[i] == s[i] || stay.contains(t[i]) { s[i] } else { v[i] }).collect();
    let mut o = BufWriter::new(std::fs::File::create(out).with_context(|| format!("write {out}"))?);
    writeln!(o, "{}", l[0].join("\t"))?;
    for (r, f) in l[1..].iter().zip(&fin) {
        let mut r: Vec<&str> = r.iter().map(String::as_str).collect();
        r[h[4]] = f;
        writeln!(o, "{}", r.join("\t"))?;
    }
    o.flush()?;
    println!(
        "loci {}; flagged by the veto {}; still leaving {}",
        keys.len(),
        (0..s.len()).filter(|&i| v[i] != s[i]).count(),
        (0..s.len()).filter(|&i| fin[i] != s[i]).count()
    );
    Ok(())
}

// ---------------------------------------------------------------- the copy table with extra locus representatives (famreps)

/// A gene id without its piece suffix `.pK`, and whether it had one (the scripts' `re.sub(r'\.p\d+$', '', g)`).
fn piece_parent(g: &str) -> (&str, bool) {
    let b = locus_base(g);
    (b, b.len() != g.len())
}

/// One row of a copy table for the piece steps: its raw line (with `\n`) and the columns they read.
struct PieceRow<'a> {
    line: &'a str,
    fam: &'a str,
    gene: &'a str,
    key: String,
    reads: f64,
}

/// (header line, rows) of a copy table.
fn piece_rows<'a>(text: &'a str, keys: &HashMap<String, String>) -> Result<(&'a str, Vec<PieceRow<'a>>)> {
    let mut it = text.split_inclusive('\n');
    let hdr = it.next().context("an empty copy table")?;
    let cols: Vec<&str> = hdr.strip_suffix('\n').unwrap_or(hdr).split('\t').collect();
    let col = |k: &str| cols.iter().position(|c| *c == k).with_context(|| format!("the copy table has no column {k}"));
    let (cf, cg, cc, cs, ce, cn) = (col("family_id")?, col("gene_id")?, col("chrom")?, col("locus_start")?, col("locus_end")?, col("n_reads")?);
    let mut rows = Vec::new();
    for line in it {
        let f: Vec<&str> = line.strip_suffix('\n').unwrap_or(line).split('\t').collect();
        anyhow::ensure!(f.len() > cf.max(cg).max(cc).max(cs).max(ce).max(cn), "a short row in the copy table");
        rows.push(PieceRow {
            line,
            fam: f[cf],
            gene: f[cg],
            key: match keys.get(f[cg]) {
                Some(k) => k.clone(), // the loci GFF's span: a clipped locus_start / locus_end names no PAF record
                None => format!("{}:{}-{}", f[cc], f[cs].parse::<i64>().with_context(|| format!("locus_start {}", f[cs]))? + 1, f[ce]),
            },
            reads: f[cn].trim().parse().with_context(|| format!("n_reads {}", f[cn]))?,
        });
    }
    Ok((hdr, rows))
}

/// piece_merge.merge: `rows` = (family, parent locus, key, reads) by index; linked pieces are separate copies and all stay,
/// the unlinked ones of a (family, parent) are one gene and its most-read piece stays. Returns the indices kept.
fn piece_keep(rows: &[(&str, &str, &str, f64)], linked: &dyn Fn(&str, &str) -> bool) -> std::collections::BTreeSet<usize> {
    let mut groups: IndexMap<(&str, &str), Vec<usize>> = IndexMap::new();
    for (i, r) in rows.iter().enumerate() {
        groups.entry((r.0, r.1)).or_default().push(i);
    }
    let mut keep = std::collections::BTreeSet::new();
    for g in groups.values() {
        let mut p: Vec<usize> = (0..g.len()).collect();
        for a in 0..g.len() {
            for b in a + 1..g.len() {
                if linked(rows[g[a]].2, rows[g[b]].2) {
                    let (x, y) = (root(&mut p, a), root(&mut p, b));
                    p[x] = y;
                }
            }
        }
        let mut size = vec![0; g.len()];
        for a in 0..g.len() {
            size[root(&mut p, a)] += 1;
        }
        let mut lone: Option<usize> = None; // the most reads, then the first row
        for a in 0..g.len() {
            let r = root(&mut p, a);
            if size[r] > 1 {
                keep.insert(g[a]);
            } else if lone.map_or(true, |l| rows[g[a]].3 > rows[l].3) {
                lone = Some(g[a]);
            }
        }
        keep.extend(lone);
    }
    keep
}

/// The pairs of `keys` that a gated-PAF record of >= 300 columns at >= 0.70 identity joins.
fn piece_pairs(paf: &str, keys: &HashSet<&str>) -> Result<HashSet<(String, String)>> {
    let text = std::fs::read_to_string(paf).with_context(|| format!("read {paf}"))?;
    let mut pairs = HashSet::new();
    for line in text.split_inclusive('\n') {
        let f: Vec<&str> = line.splitn(13, '\t').collect();
        anyhow::ensure!(f.len() > 5, "{paf}: a line with {} columns", f.len());
        if !keys.contains(f[0]) || !keys.contains(f[5]) || f[0] == f[5] {
            continue;
        }
        anyhow::ensure!(f.len() > 10, "{paf}: a line with {} columns", f.len());
        let (m, n): (i64, i64) = (f[9].trim().parse()?, f[10].trim().parse()?);
        if n >= 300 && m as f64 / n as f64 >= 0.70 {
            pairs.insert((f[0].min(f[5]).to_string(), f[0].max(f[5]).to_string()));
        }
    }
    Ok(pairs)
}

/// tools/piece_merge.py: pieces of one gene in one family stay separate copies only when their loci align to each other.
fn piece_merge(prefix: &str, out: &str) -> Result<()> {
    let p = format!("{prefix}.fam.copies.tsv");
    let text = std::fs::read_to_string(&p).with_context(|| format!("read {p}"))?;
    let lk = loci_keys(prefix)?;
    let (hdr, rows) = piece_rows(&text, &lk)?;
    let r: Vec<(&str, &str, &str, f64)> = rows.iter().map(|x| (x.fam, piece_parent(x.gene).0, x.key.as_str(), x.reads)).collect();
    let mut need: HashMap<(&str, &str), usize> = HashMap::new();
    for x in &r {
        *need.entry((x.0, x.1)).or_default() += 1;
    }
    let keys: HashSet<&str> = r.iter().filter(|x| need[&(x.0, x.1)] > 1).map(|x| x.2).collect();
    let pairs = piece_pairs(&loci_paf(prefix), &keys)?;
    let keep = piece_keep(&r, &|a, b| pairs.contains(&(a.min(b).to_string(), a.max(b).to_string())));
    let mut o = BufWriter::new(std::fs::File::create(out).with_context(|| format!("write {out}"))?);
    o.write_all(hdr.as_bytes())?;
    for &i in &keep {
        o.write_all(rows[i].line.as_bytes())?;
    }
    o.flush()?;
    eprintln!("[piece_merge] copies {} -> {}; family x locus groups with >= 2 pieces {}", rows.len(), keep.len(), need.values().filter(|&&n| n > 1).count());
    Ok(())
}

/// tools/piece_attach.py: the pieces of the second run attached to the unchanged families of the first.
fn piece_attach(a_copies: &str, c_prefix: &str, cm_copies: &str, out: &str, keep_all: bool, direct: bool) -> Result<()> {
    let a_text = std::fs::read_to_string(a_copies).with_context(|| format!("read {a_copies}"))?;
    let c_text = std::fs::read_to_string(cm_copies).with_context(|| format!("read {cm_copies}"))?;
    let (hdr, a_rows) = piece_rows(&a_text, &HashMap::new())?; // the first run's keys are not looked up
    let ck = loci_keys(c_prefix)?;
    let (_, mut c_rows) = piece_rows(&c_text, &ck)?;
    if direct {
        // row 1662: a piece counts only beside an unsplit member of a family of the first run
        let a_ids: HashSet<&str> = a_rows.iter().filter(|r| !r.fam.is_empty()).map(|r| r.gene).collect();
        let anchored: HashSet<&str> = c_rows.iter().filter(|r| !piece_parent(r.gene).1 && a_ids.contains(r.gene)).map(|r| r.fam).collect();
        c_rows.retain(|r| !piece_parent(r.gene).1 || anchored.contains(r.fam));
    }
    let pairs = if keep_all {
        HashSet::new()
    } else {
        let keys: HashSet<&str> = c_rows.iter().filter(|r| piece_parent(r.gene).1).map(|r| r.key.as_str()).collect();
        piece_pairs(&loci_paf(c_prefix), &keys)?
    };
    let linked = |a: &str, b: &str| keep_all || pairs.contains(&(a.min(b).to_string(), a.max(b).to_string()));
    let mut fams_of: HashMap<&str, HashSet<&str>> = HashMap::new(); // locus -> the families of the first run holding it
    for r in &a_rows {
        fams_of.entry(piece_parent(r.gene).0).or_default().insert(r.fam);
    }
    let mut c_members: HashMap<&str, HashSet<&str>> = HashMap::new();
    for r in &c_rows {
        c_members.entry(r.fam).or_default().insert(piece_parent(r.gene).0);
    }
    let mut placed: IndexMap<(&str, &str), Vec<usize>> = IndexMap::new(); // (family, parent locus) -> its pieces, in the order met
    for (i, r) in c_rows.iter().enumerate() {
        let (parent, is_piece) = piece_parent(r.gene);
        if !is_piece {
            continue;
        }
        let mut n: HashMap<&str, usize> = HashMap::new();
        for g in c_members[r.fam].iter().filter(|g| **g != parent) {
            for f in fams_of.get(g).into_iter().flatten() {
                *n.entry(f).or_default() += 1;
            }
        }
        // most shared mates; ties: the first family by name
        if let Some((best, _)) = n.iter().min_by(|a, b| b.1.cmp(a.1).then(a.0.cmp(b.0))) {
            placed.entry((best, parent)).or_default().push(i);
        }
    }
    let mut lines: Vec<String> = a_rows.iter().filter(|r| !placed.contains_key(&(r.fam, piece_parent(r.gene).0))).map(|r| r.line.to_string()).collect();
    for ((fam, parent), ps) in &placed {
        let rows: Vec<(&str, &str, &str, f64)> = ps.iter().map(|&i| (*fam, *parent, c_rows[i].key.as_str(), c_rows[i].reads)).collect();
        for i in piece_keep(&rows, &linked) {
            let r = &c_rows[ps[i]];
            match r.line.strip_prefix(r.fam).filter(|rest| rest.starts_with('\t')) {
                Some(rest) => lines.push(format!("{fam}{rest}")),
                None => lines.push(r.line.to_string()),
            }
        }
    }
    let mut o = BufWriter::new(std::fs::File::create(out).with_context(|| format!("write {out}"))?);
    o.write_all(hdr.as_bytes())?;
    for l in &lines {
        o.write_all(l.as_bytes())?;
    }
    o.flush()?;
    eprintln!("[piece_attach] A copies {} -> {}", a_rows.len(), lines.len());
    Ok(())
}

/// reps_table.read_fa: (family, copy_idx) -> the lines under its header (a repeated header: the last record).
fn copy_fasta(path: &str) -> Result<HashMap<(String, String), String>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("read {path}"))?;
    let mut out: HashMap<(String, String), String> = HashMap::new();
    let mut k = None;
    for l in text.split_inclusive('\n') {
        if let Some(h) = l.strip_prefix('>') {
            let mut p = h.split('|');
            let key = (p.next().unwrap_or("").to_string(), p.next().unwrap_or("").to_string());
            out.insert(key.clone(), String::new());
            k = Some(key);
        } else {
            out.get_mut(k.as_ref().with_context(|| format!("{path}: sequence before a header"))?).expect("inserted at its header").push_str(l);
        }
    }
    Ok(out)
}

/// tools/reps_table.py: the complete copy table (tsv + fa + regions) of the families with their attached representatives.
fn reps_table(a_prefix: &str, c_prefix: &str, cm: &str, att: &str, out: &str) -> Result<()> {
    let read = |p: String| std::fs::read_to_string(&p).with_context(|| format!("read {p}"));
    let (a_text, cm_text, att_text) = (read(format!("{a_prefix}.tsv"))?, read(cm.to_string())?, read(att.to_string())?);
    let a: Vec<&str> = a_text.split_inclusive('\n').collect();
    anyhow::ensure!(!a.is_empty(), "{a_prefix}.tsv is empty");
    let f = |l: &'_ str| -> Vec<String> { l.strip_suffix('\n').unwrap_or(l).split('\t').map(str::to_string).collect() };
    let hdr = f(a[0]);
    let col = |k: &str| hdr.iter().position(|c| c == k).with_context(|| format!("{a_prefix}.tsv: no column {k}"));
    let (ct, cc, cs, ce, cx, cn) = (col("tid")?, col("chrom")?, col("start")?, col("end")?, col("strand")?, col("n_exon")?);
    let width = ct.max(cc).max(cs).max(ce).max(cx).max(cn).max(1);
    let a_set: HashSet<&str> = a[1..].iter().copied().collect();
    let mut c_of: HashMap<String, (String, String)> = HashMap::new();
    for l in cm_text.split_inclusive('\n').skip(1) {
        let r = f(l);
        anyhow::ensure!(r.len() > width, "{cm}: a short row");
        c_of.insert(r[ct].clone(), (r[0].clone(), r[1].clone()));
    }
    let mut n_a: IndexMap<String, usize> = IndexMap::new(); // the families of the first run, in their order
    for l in &a[1..] {
        *n_a.entry(f(l).swap_remove(0)).or_default() += 1;
    }
    let (mut kept, mut added): (HashMap<String, Vec<Vec<String>>>, HashMap<String, Vec<Vec<String>>>) = (HashMap::new(), HashMap::new());
    let mut n_att = 0;
    for l in att_text.split_inclusive('\n').skip(1) {
        let r = f(l);
        anyhow::ensure!(r.len() > width, "{att}: a short row");
        n_att += 1;
        if a_set.contains(l) { &mut kept } else { &mut added }.entry(r[0].clone()).or_default().push(r);
    }
    let have: HashSet<String> = kept.values().flatten().map(|r| r[ct].clone()).collect();
    let mut rows: Vec<(Vec<String>, (char, String, String))> = Vec::new();
    for (fam, &n) in &n_a {
        let k = kept.remove(fam).unwrap_or_default();
        let mut ad: Vec<Vec<String>> = added.remove(fam).unwrap_or_default().into_iter().filter(|r| !have.contains(&r[ct])).collect();
        let changed = !ad.is_empty() || k.len() != n;
        let mut start = Vec::with_capacity(ad.len());
        for r in &ad {
            start.push(r[cs].parse::<i64>().with_context(|| format!("start {}", r[cs]))?);
        }
        let mut order: Vec<usize> = (0..ad.len()).collect();
        order.sort_by(|&x, &y| (&ad[x][cc], start[x], &ad[x][ct]).cmp(&(&ad[y][cc], start[y], &ad[y][ct])));
        let mut fam_rows: Vec<(Vec<String>, (char, String, String))> = k.into_iter().map(|r| { let i = r[1].clone(); (r, ('A', fam.clone(), i)) }).collect();
        for i in order {
            let r = std::mem::take(&mut ad[i]);
            let (cf, ci) = c_of.get(&r[ct]).with_context(|| format!("{} is in no row of {cm}", r[ct]))?.clone();
            fam_rows.push((r, ('C', cf, ci)));
        }
        for (i, (mut r, src)) in fam_rows.into_iter().enumerate() {
            if changed {
                r[1] = i.to_string();
            }
            rows.push((r, src));
        }
    }
    let tids: HashSet<&String> = rows.iter().map(|(r, _)| &r[ct]).collect();
    anyhow::ensure!(rows.len() <= n_att && tids.len() == rows.len(), "a transcript is a copy of two families");
    let fa = [copy_fasta(&format!("{a_prefix}.fa"))?, copy_fasta(&format!("{c_prefix}.fa"))?];
    let create = |ext: &str| -> Result<BufWriter<std::fs::File>> { Ok(BufWriter::new(std::fs::File::create(format!("{out}.{ext}")).with_context(|| format!("write {out}.{ext}"))?)) };
    let (mut t, mut q) = (create("tsv")?, create("fa")?);
    t.write_all(a[0].as_bytes())?;
    let mut hull: IndexMap<(&str, &str), (i64, i64)> = IndexMap::new();
    for (r, (run, fam, idx)) in &rows {
        writeln!(t, "{}", r.join("\t"))?;
        let seq = fa[usize::from(*run == 'C')].get(&(fam.clone(), idx.clone())).with_context(|| format!("no FASTA record {fam}|{idx} in run {run}"))?;
        write!(q, ">{}|{}|{}:{}-{}|{}|nexon={}\n{seq}", r[0], r[1], r[cc], r[cs], r[ce], r[cx], r[cn])?;
        let (s, e): (i64, i64) = (r[cs].parse()?, r[ce].parse()?);
        let h = hull.entry((&r[0], &r[cc])).or_insert((s, e));
        *h = (h.0.min(s), h.1.max(e));
    }
    t.flush()?;
    q.flush()?;
    let mut g = create("regions")?;
    for ((fam, c), (s, e)) in &hull {
        writeln!(g, "{fam}\t{c}:{}-{}", (s - 5000).max(0), e + 5000)?;
    }
    g.flush()?;
    println!("[reps_table] {} -> {} copies, {} attached representatives -> {out}.tsv/.fa/.regions", a.len() - 1, rows.len(), rows.iter().filter(|(_, s)| s.0 == 'C').count());
    Ok(())
}

/// tools/copy_table_check.py: the first problems of PREFIX.tsv / PREFIX.fa against the rules `assign` relies on (none = ok).
fn copy_table_problems(prefix: &str) -> Result<Vec<String>> {
    let text = std::fs::read_to_string(format!("{prefix}.tsv")).with_context(|| format!("read {prefix}.tsv"))?;
    let ls = py_lines(&text);
    let head: Vec<&str> = ls.first().copied().unwrap_or("").split('\t').collect();
    let col = |k: &str| head.iter().position(|c| *c == k).with_context(|| format!("{prefix}.tsv: no column {k}"));
    let (fi, ci) = (col("family_id")?, col("copy_idx")?);
    let mut out = Vec::new();
    let mut rows: IndexMap<&str, Vec<i64>> = IndexMap::new();
    for (n, l) in ls.iter().enumerate().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        match (f.get(fi), f.get(ci).and_then(|x| x.trim().parse::<i64>().ok())) {
            (Some(fam), Some(i)) => rows.entry(fam).or_default().push(i),
            _ => out.push(format!("{prefix}.tsv line {}: no integer copy_idx", n + 1)),
        }
    }
    let quote = |s: &str| format!("'{}'", s.replace('\\', "\\\\").replace('\n', "\\n").replace('\'', "\\'"));
    let mut keys: std::collections::BTreeSet<(&str, i64)> = std::collections::BTreeSet::new();
    for (fam, idx) in &rows {
        let mut s = idx.clone();
        s.sort_unstable();
        if s.iter().enumerate().any(|(i, &v)| v != i as i64) {
            out.push(format!("{fam}: copy_idx [{}] is not 0..{}", s.iter().take(8).map(i64::to_string).collect::<Vec<_>>().join(", "), s.len() as i64 - 1));
        }
        keys.extend(idx.iter().map(|&i| (*fam, i)));
    }
    let fa = std::fs::read_to_string(format!("{prefix}.fa")).with_context(|| format!("read {prefix}.fa"))?;
    let mut seen: IndexMap<(&str, i64), usize> = IndexMap::new();
    for l in fa.split_inclusive('\n') {
        if let Some(h) = l.strip_prefix('>') {
            let mut p = h.split('|');
            let (a, b) = (p.next().unwrap_or(""), p.next());
            let i = b.filter(|b| !b.is_empty() && b.bytes().all(|c| c.is_ascii_digit())).and_then(|b| b.parse().ok()).unwrap_or(-1);
            *seen.entry((a, i)).or_default() += 1;
        }
    }
    let show = |k: &(&str, i64)| format!("({}, {})", quote(k.0), k.1);
    let dup: Vec<&(&str, i64)> = seen.iter().filter(|(_, &c)| c > 1).map(|(k, _)| k).collect();
    if let Some(d) = dup.first() {
        out.push(format!("{} FASTA record(s) repeated, first {}", dup.len(), show(d)));
    }
    let in_fa: std::collections::BTreeSet<(&str, i64)> = seen.keys().copied().collect();
    let extra: Vec<&(&str, i64)> = in_fa.difference(&keys).collect();
    if let Some(x) = extra.first() {
        out.push(format!("{} FASTA record(s) with no table row, first {}", extra.len(), show(x)));
    }
    let missing: Vec<&(&str, i64)> = keys.difference(&in_fa).collect();
    if let Some(x) = missing.first() {
        out.push(format!("{} table row(s) with no FASTA record, first {}", missing.len(), show(x)));
    }
    out.truncate(10);
    Ok(out)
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
        merged_table(&g, &t, &c, &o, Some(&a), None).unwrap();
        let r = rows(&o);
        assert_eq!(r["A"], ["1", "6", "1", "L1", "yes"]); // the contested read stays with its primary
        assert_eq!(r["A--B"], ["2", "1", "0", "L1,L2", "yes"]);
        assert_eq!(r["B"], ["1", "3", "0", "L2,L3", "yes"]); // two loci of one gene
        assert_eq!(r["L4"], ["1", "2", "0", "L4", "no"]); // unnamed locus
        merged_table(&g, &t, &c, &p("copies"), None, None).unwrap();
        let s = fs::read_to_string(p("copies")).unwrap();
        assert!(s.contains("L1--L2\t2\t1\t0") && !s.contains("\tyes\n"));
        merged_join(&p("j"), &[format!("x={o}"), format!("y={o}")]).unwrap();
        assert_eq!(fs::read_to_string(p("j")).unwrap(), "feature\tx\ty\nA\t6\t6\nA--B\t1\t1\nB\t3\t3\n");
        // a table with the column `primary`: rX's primary is on no locus (counted nowhere), rY's primary is on L1
        gz(&t, "#x\nread\tlocus\tgap\tbest_ms\tprimary\nrX\toutside\t0\t9\t1\nrX\tL4\t7\t9\t0\nrY\tL1\t15\t9\t1\nrY\tL4\t0\t9\t0\n");
        gz(&c, "read\tclass\tprimary_locus\tidentical_loci\tdifferent_loci\n");
        merged_table(&g, &t, &c, &p("missing"), None, None).unwrap();
        // a locus of the moved file (rescue rule) is no place: its reads placed alone and a primary on it are counted nowhere
        gz(&p("t9.gz"), "#x\nread\tlocus\tgap\tbest_ms\tprimary\nrZ\tL9\t0\t9\t1\nrZ\tL1\t3\t9\t0\n");
        fs::write(p("t9.gz.placed.tsv"), "locus\treads_placed_alone\nL1\t5\nL9\t4\n").unwrap();
        fs::write(p("moved.gtf"), "c\tx\ttranscript\t1\t9\t.\t+\t.\tgene_id \"L9\"; transcript_id \"T9\";\n").unwrap();
        merged_table(&g, &p("t9.gz"), &c, &p("m9"), None, Some(&p("moved.gtf"))).unwrap();
        let m9 = fs::read_to_string(p("m9")).unwrap();
        assert!(!m9.contains("L9") && m9.contains("L1\t1\t5\t0"), "{m9}");
        let r = rows(&p("missing"));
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

    /// The cases of `tools/sdcore.py --selftest`.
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
    /// the names the two PAFs carry must reach their genes: a drifted key format gives every pair (0, 0) and no failing run
    #[test]
    fn copy_keys_join_the_paf_names_to_genes() {
        // g3's locus was clipped in the table (chr3 300-350) but its alignments carry the loci GFF's span chr3:251-400
        let rows = vec![vec!["g1", "F1", "chr1", "100", "200", "0"], vec!["g2", "F1", "chr2", "500", "900", "1"], vec!["g3", "F1", "chr3", "300", "350", "2"]];
        let keys: HashMap<String, String> = [("g3".to_string(), "chr3:251-400".to_string())].into_iter().collect();
        let (members, span, tx) = copy_keys(&rows, [0, 1, 2, 3, 4, 5], &keys).unwrap();
        assert_eq!(span.get("chr3:251-400"), Some(&"g3"));
        assert_eq!(members["g2"], "F1");
        let paf = |q: &str, t: &str| format!("{q}\t100\t0\t100\t+\t{t}\t400\t0\t100\t100\t100\t60");
        let loci = [paf("chr1:100-200", "chr2:501-900")]; // start 0-based or 1-based
        let g = paf_pairs(loci.iter().map(String::as_str), |n| span.get(n).copied()).unwrap();
        assert!(g.contains_key(&("g1".to_string(), "g2".to_string())));
        let txp = [paf("F1|0", "F1|1|extra")];
        let t = paf_pairs(txp.iter().map(String::as_str), |n| tx_gene(&tx, n)).unwrap();
        assert!(t.contains_key(&("g1".to_string(), "g2".to_string())));
    }
    #[test]
    fn partner_psvs_take_the_closest_copy() {
        let names = ["A", "B", "C", "D.p1", "D.p2", "E"];
        let members: IndexMap<String, String> = names.iter().map(|g| (g.to_string(), if *g == "E" { "f2" } else { "f1" }.to_string())).collect();
        let key = |g: &str| format!("{}|{}", members[g], names.iter().position(|x| *x == g).unwrap());
        let tx: HashMap<String, &str> = names.iter().map(|g| (key(g), *g)).collect();
        let paf = |q: &str, t: &str, span: i64, cg: &str| format!("{}|x\t1000\t0\t{span}\t+\t{}|x\t1000\t0\t{span}\t0\t0\t60\tNM:i:0\tcg:Z:{cg}\n", key(q), key(t));
        let run = |s: &str| partner_psvs(s, &members, &tx, 0.8, 0.995);
        let s = [
            paf("A", "B", 1000, "500=2X498="),
            paf("A", "C", 1000, "400=1X300=60D239="), // the closest: one PSV, a missing exon is one difference
            paf("B", "C", 700, "700="),               // covers too little
            paf("B", "D.p1", 1000, "990=10X"),        // under 0.995
            paf("D.p1", "D.p2", 1000, "1000="),       // pieces of one locus
            paf("A", "E", 1000, "1000="),             // another family
        ]
        .concat();
        let d = run(&s).unwrap();
        let v = |x: i64, i: i64, o: &str| Some((x, i, o.to_string()));
        assert_eq!((d.get("A").cloned(), d.get("B").cloned(), d.get("C").cloned(), d.len()), (v(1, 1, "C"), v(2, 0, "A"), v(1, 1, "A"), 3));
        assert!(run(&paf("A", "B", 1000, "1000M")).is_err()); // M hides the PSVs: never read as none
    }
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
        // the script's selftest case: another family or contig does not count, nor a piece of the same locus
        let gap = tandem_gaps(&[("A", "f", "c1", 100, 200), ("B", "f", "c1", 700, 900), ("B.p1", "f", "c1", 150, 180), ("C", "f", "c2", 1, 9), ("D", "g", "c1", 201, 300), ("E.p1", "f", "c2", 5, 20), ("E.p2", "f", "c2", 30, 40)]);
        let want = [("A", "0"), ("B", "500"), ("B.p1", "0"), ("C", "0"), ("D", "."), ("E.p1", "0"), ("E.p2", "21")];
        assert!(want.iter().all(|(g, d)| gap[*g] == *d), "{gap:?}");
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

    #[test]
    fn unspliced_members_follow_the_script() {
        // unspliced_members.py --selftest
        let m = |v: &[(&str, &str)]| v.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect::<HashMap<String, String>>();
        let fam = m(&[("S1", "F1"), ("S2", "F1"), ("U1", "F9"), ("U3", "F2"), ("S4", "F2"), ("S5.p2", "F3"), ("S5.p1", "F3"), ("S6", "F3")]);
        let edges: HashMap<String, (usize, f64, String)> = [("U1", 3, 0.9, "S1"), ("U2", 2, 0.95, "S3"), ("U3", 2, 0.9, "S1"), ("U5", 2, 0.9, "S5")].iter().map(|(u, n, i, s)| (u.to_string(), (*n, *i, s.to_string()))).collect();
        let (u, rows) = mingle(&fam, &edges);
        assert_eq!(u.iter().map(|r| (r[5].as_str(), r[6].as_str())).collect::<Vec<_>>(), [("joined", "."), ("joined", "."), ("moved", "F2"), ("joined", ".")]);
        assert_eq!(u[3][4], "F3"); // the member of a locus split into pieces joins the pieces' family, not UM_S5
        let has = |a: [&str; 4]| rows.iter().any(|r| r.iter().map(String::as_str).eq(a));
        assert!(has(["F1", "U1", "unspliced_member", "F9"]) && has(["UM_S3", "S3", "spliced_locus", "."]) && has(["UM_S3", "U2", "unspliced_member", "."]));
        assert!(has(["F1", "U3", "unspliced_member", "F2"]) && has(["F2", "S4", "family_copy", "F2"]));
        assert!(has(["F3", "U5", "unspliced_member", "."]) && !rows.iter().any(|r| r[1] == "S5"));
        assert!(!rows.iter().any(|r| (r[1] == "U1" || r[1] == "U3") && r[2] == "family_copy"));
        // the copy table of the report: U1 moves to F1, S3 and U2 (not in the table) get rows, a member with no locus gets none
        let t = copies_with_members("family_id\tgene_id\tchrom\tstart\tend\tstrand\tx\nF1\tS1\tc\t0\t9\t+\tk\nF9\tU1\tc\t20\t30\t-\tk\n", &rows, |g| (g != "S3").then(|| ("c2".to_string(), "-".to_string(), 5, 50)));
        assert_eq!(t[..2], ["F1\tS1\tc\t0\t9\t+\tk\n", "F1\tU1\tc\t20\t30\t-\tk\n"]);
        // + the F3 rows of the split locus S5 (S5.p1, S5.p2, S6) and its unspliced member U5
        assert!(t.len() == 10 && t.contains(&"UM_S3\tU2\tc2\t5\t50\t-\t.\n".to_string()) && !t.iter().any(|r| r.contains("\tS3\t")), "{t:?}");
        assert!(t.contains(&"F3\tU5\tc2\t5\t50\t-\t.\n".to_string()), "{t:?}");
        // a junction counts when covered by 15 bases on both sides and no long indel lies within 15 of it
        assert_eq!(spanned(0, 300, "300M", &[100, 200, 290]), 2);
        assert_eq!(spanned(0, 312, "95M12D205M", &[100, 200]), 1);
        assert_eq!(spanned(0, 309, "95M9D205M", &[100, 200]), 2);
        assert_eq!((reads_count("gene_id \"g\"; cap_reads \"3\"; reads \"7\";"), reads_count("reads \"x\"; reads \"12\""), reads_count("a \"b\";")), (3, 12, 0));
    }

    #[test]
    fn support_tiers_follow_the_script() {
        // the first case of support_tier.py --selftest
        assert_eq!(without_count("under the read floor (1 distinct alignment)"), "under the read floor");
        assert_eq!(without_count("a (12 distinct alignments) b (x) (3 distinct alignment)"), "a b (x)");
        let d = std::env::temp_dir().join(format!("support_tier_{}", std::process::id()));
        fs::create_dir_all(&d).unwrap();
        let p = |n: &str| d.join(n).display().to_string();
        let l = |f: &str, tid: &str| format!("c\tx\t{f}\t1\t9\t.\t+\t.\tgene_id \"G\"; transcript_id \"{tid}\";\n");
        let g = format!("# h\n{}{}{}{}{}{}{}", l("transcript", "A"), l("exon", "A"), l("transcript", "B"), l("exon", "B"), l("transcript", "M"), l("transcript", "N"), l("transcript", "P").replace("transcript_id \"P\";", "transcript_id \"P\"; copies_status \"shared\";"));
        fs::write(p("x.gtf"), g).unwrap();
        fs::write(p("t.tsv"), "transcript\tgene\texact\texact_after_replacement\tpartial\tunspliced\nA\tG\t0\t1\t3\t0\nB\tG\t0\t0\t7\t0\nM\tG\t0\t0\t0\t2\nP\tG\t3\t0\t0\t0\n").unwrap();
        gz(&p("r.tsv.gz"), "read\trelation\ttranscript\trival_within_10ms\treason\nr1\texact\tP\tyes\t.\nr2\texact\tA\tyes\t.\nr3\tnone\t.\tyes\tunder the read floor (1 distinct alignment)\nr4\texact\tP\tno\t.\nr5\tpartial\tB,P\tyes\t.\n");
        // M unspliced, P (3 primaries, 1 contested); A's only primary is contested; B has only partial reads; N is not in the table
        assert_eq!(support_tier(&p("x.gtf"), &p("t.tsv"), &p("o"), Some(&p("r.tsv.gz")), None, None).unwrap(), (2, 3));
        // the rescue rule: A (no uncontested primary) and P (two) marked as rescued: A alone leaves every product
        fs::write(p("y.gtf"), fs::read_to_string(p("x.gtf")).unwrap().replace("\ttranscript\t1\t9\t.\t+\t.\tgene_id \"G\"; transcript_id \"A\";", "\ttranscript\t1\t9\t.\t+\t.\tgene_id \"G\"; transcript_id \"A\"; multicopy_rescue \"1\";").replace("copies_status \"shared\";", "copies_status \"shared\"; multicopy_rescue \"1\";")).unwrap();
        assert_eq!(support_tier(&p("y.gtf"), &p("t.tsv"), &p("q"), Some(&p("r.tsv.gz")), None, Some(&p("q.moved.gtf"))).unwrap(), (2, 2));
        let (q, m) = (fs::read_to_string(p("q.gtf")).unwrap(), fs::read_to_string(p("q.moved.gtf")).unwrap());
        assert!(!q.contains("transcript_id \"A\"") && q.contains("transcript_id \"P\"") && !fs::read_to_string(p("q.tied.gtf")).unwrap().contains("transcript_id \"A\""), "{q}");
        assert!(m.matches("transcript_id \"A\"").count() == 2 && m.matches("transcript_id").count() == 2 && m.contains("primary_reads \"0\"; contested_primaries \"1\""), "{m}");
        assert!(fs::read_to_string(p("q.layers.tsv")).unwrap().contains("near-tied reads\tcarried by a transcript of layer rescue_unsupported\t1\n"));
        let o = fs::read_to_string(p("o.gtf")).unwrap();
        assert!(o.starts_with("# h") && o.matches("support \"primary\"").count() == 2 && o.matches("support \"tied_only\"").count() == 5, "{o}");
        assert!(o.contains("transcript_id \"P\"; copies_status \"shared\"; support \"primary\"; primary_reads \"2\"; contested_primaries \"1\"; own_chain_reads \"3\""), "{o}");
        assert_eq!(fs::read_to_string(p("o.primary.gtf")).unwrap().matches("transcript_id").count(), 2);
        let t = fs::read_to_string(p("o.layers.tsv")).unwrap();
        for need in ["layer primary\ttranscripts\t2\n", "layer primary\ttranscripts labelled shared\t1\n", "near-tied reads\ttotal (primary alignments with a rival within 10 ms)\t4\n", "near-tied reads\tcarried by a transcript of layer primary\t1\n", "near-tied reads\tcarried by a transcript of layer tied_only\t2\n", "near-tied reads\tcarried by no transcript: under the read floor\t1\n"] {
            assert!(t.contains(need), "{need:?} not in\n{t}");
        }
        let _ = fs::remove_dir_all(&d);
    }

    /// The strict family table on one fixture, against what the three scripts write for it: identity groups, the four
    /// protein-tier tables, a veto, and the veto undone because the locus shares an identity group with one that stays.
    #[test]
    fn strict_family_table_follows_the_scripts() {
        let d = std::env::temp_dir().join(format!("annot_utils_strict_{}", std::process::id()));
        fs::create_dir_all(&d).unwrap();
        let p = |n: &str| d.join(n).to_str().unwrap().to_string();
        let loci = [("MCL0", "a", "c1", 0, 500), ("MCL0", "b", "c1", 1000, 1500), ("MCL0", "c", "c2", 0, 500), ("MCL1", "d", "c2", 1000, 1500), ("MCL1", "e", "c3", 0, 400), ("MCL0", "f", "c3", 900, 1400)];
        let mut t = format!("family_id\ttid\tgene_id\tchrom\tstrand\texons{}\tlocus_start\tlocus_end\n", (6..18).map(|i| format!("\tc{i}")).collect::<String>());
        for (f, n, c, s, e) in loci {
            t += &format!("{f}\t{n}\tg{n}\t{c}\t+\t{s}-{e}{}\t{s}\t{e}\n", "\t.".repeat(12));
        }
        fs::write(p("copies.tsv"), t).unwrap();
        let k = |i: usize| format!("{}:{}-{}", loci[i].2, loci[i].3 + 1, loci[i].4);
        let paf = |a: usize, b: usize, n: i64, de: &str| format!("{}\t500\t0\t500\t+\t{}\t500\t0\t500\t{}\t{n}\t60\ttp:A:P\tde:f:{de}\n", k(a), k(b), n - 5);
        fs::write(p("g.paf"), paf(0, 1, 400, "0.01") + &paf(1, 2, 400, "0.05") + &paf(3, 4, 200, "0.0") + &paf(0, 3, 400, "0.0") + &paf(2, 5, 400, "0.03")).unwrap();
        fs::write(p("g2.paf"), paf(3, 4, 300, "0.03")).unwrap();
        let ex = |t: &str, c: &str, s: i64, e: i64| format!("{c}\tx\texon\t{}\t{e}\t.\t+\t.\ttranscript_id \"{t}\";\n", s + 1);
        fs::write(p("prot.gtf"), ex("a", "c1", 300, 500) + &ex("a", "c1", 0, 200) + &ex("b", "c1", 1000, 1500) + &ex("c", "c2", 0, 500) + &ex("f", "c3", 900, 1400) + &ex("z", "c4", 0, 90) + &ex("y", "c4", 200, 290)).unwrap();
        let mut u = "unit\tprotein_family\ttranscript\tprotein_aa\tframe_source\n".to_string();
        for (unit, pf, t) in [(format!("MCL0|{}", k(0)), "p1", "a"), (format!("MCL0|{}", k(1)), "p1", "b"), (format!("MCL0|{}", k(2)), "p2", "c"), (format!("MCL0|{}", k(5)), "p1", "f"), ("free1".into(), "p2", "z"), ("free2".into(), "p9", "y"), ("gone".into(), "p9", "nope")] {
            u += &format!("{unit}\t{pf}\t{t}\t100\topen\n");
        }
        fs::write(p("units.tsv"), u).unwrap();
        family_tiers(&p("copies.tsv"), &format!("{},{}", p("g.paf"), p("g2.paf")), 0.97, &p("tier.tsv")).unwrap();
        protein_tier(&p("prot.gtf"), &p("units.tsv"), &p("copies.tsv"), &p("pf")).unwrap();
        veto_two_lines(&p("copies.tsv"), &p("pf.veto.copies.tsv"), &p("tier.tsv"), &p("strict.tsv")).unwrap();
        let ids = |n: &str| fs::read_to_string(p(n)).unwrap().lines().skip(1).map(|l| l.split('\t').next().unwrap().to_string()).collect::<Vec<_>>().join(" ");
        assert_eq!(ids("tier.tsv"), "MCL0.0 MCL0.0 MCL0.1 MCL1.0 MCL1.0 MCL0.1");
        assert_eq!(fs::read_to_string(p("pf.protein.copies.tsv")).unwrap(), "family_id\tchrom\tstrand\texons\nPp1\tc1\t+\t0-200,300-500\nPp1\tc1\t+\t1000-1500\nPp2\tc2\t+\t0-500\nPp1\tc3\t+\t900-1400\nPp2\tc4\t+\t0-90\n");
        assert_eq!(ids("pf.both.copies.tsv"), "MCL0&p1 MCL0&p1 MCL0&p2 MCL0&p1");
        assert_eq!(ids("pf.union.copies.tsv"), "U0 U0 U0 U0 U0 U1 U0 U0 U0 U2 U2 U0");
        assert_eq!(ids("pf.veto.copies.tsv"), "MCL0 MCL0 MCL0&p2 MCL1 MCL1 MCL0");
        assert_eq!(fs::read_to_string(p("strict.tsv")).unwrap(), fs::read_to_string(p("copies.tsv")).unwrap());
        let _ = fs::remove_dir_all(&d);
    }

    /// A locus whose copy-table span was clipped is found under its loci-GFF span (the name of its PAF records and protein unit).
    #[test]
    fn strict_tables_find_a_clipped_locus_by_its_gff_span() {
        let d = std::env::temp_dir().join(format!("annot_utils_clipped_{}", std::process::id()));
        fs::create_dir_all(&d).unwrap();
        let p = |n: &str| d.join(n).to_str().unwrap().to_string();
        let mut t = format!("family_id\ttid\tgene_id\tchrom\tstrand\texons{}\tlocus_start\tlocus_end\n", (6..18).map(|i| format!("\tc{i}")).collect::<String>());
        // gb's locus is clipped to 1100-1400 in the table; its GFF gene line (and so its PAF name) is c1:1001-1500
        for (n, s, e) in [("a", 0, 500), ("b", 1100, 1400)] {
            t += &format!("MCL0\t{n}\tg{n}\tc1\t+\t{s}-{e}{}\t{s}\t{e}\n", "\t.".repeat(12));
        }
        fs::write(p("r.fam.copies.tsv"), t).unwrap();
        fs::write(p("r.fam.loci.gff3"), "c1\t.\tgene\t1\t500\t.\t+\t.\tID=gene-ga;Name=ga\nc1\t.\tgene\t1001\t1500\t.\t+\t.\tID=gene-gb;Name=gb\n").unwrap();
        fs::write(p("g.paf"), "c1:1-500\t500\t0\t500\t+\tc1:1001-1500\t500\t0\t500\t395\t400\t60\ttp:A:P\tde:f:0.0\n").unwrap();
        family_tiers(&p("r.fam.copies.tsv"), &p("g.paf"), 0.97, &p("tier.tsv")).unwrap();
        let ids = fs::read_to_string(p("tier.tsv")).unwrap().lines().skip(1).map(|l| l.split('\t').next().unwrap().to_string()).collect::<Vec<_>>();
        assert_eq!(ids, ["MCL0.0", "MCL0.0"]);
        let _ = fs::remove_dir_all(&d);
    }

    /// The cases of the `--selftest` of `tools/piece_merge.py`, `piece_attach.py`, `reps_table.py` and `copy_table_check.py`.
    #[test]
    fn famreps_table_steps_follow_the_scripts() {
        let rows = [("F", "G", "a", 5.0), ("F", "G", "b", 9.0), ("F", "H", "c", 3.0), ("F", "H", "d", 4.0), ("E", "G", "e", 1.0)];
        let keep = piece_keep(&rows, &|x, y| (x == "c" && y == "d") || (x == "d" && y == "c"));
        assert_eq!(keep.into_iter().collect::<Vec<_>>(), [1, 2, 3, 4]);
        assert_eq!((piece_parent("G.p12"), piece_parent("G.p"), piece_parent("G.px1"), piece_parent("G")), (("G", true), ("G.p", false), ("G.px1", false), ("G", false)));
        let d = std::env::temp_dir().join(format!("annot_utils_famreps_{}", std::process::id()));
        fs::create_dir_all(&d).unwrap();
        let p = |n: &str| d.join(n).to_str().unwrap().to_string();
        let hdr = "family_id\tcopy_idx\ttid\tgene_id\tchrom\tstart\tend\tn_exon\tstrand\tlocus_start\tlocus_end\tn_reads\n";
        let mk = |fam: &str, i: usize, g: &str, s: i64, reads: i64| format!("{fam}\t{i}\tT{g}\t{g}\tchr1\t{s}\t{}\t1\t+\t{s}\t{}\t{reads}\n", s + 10, s + 10);
        let fa = |rows: &[(&str, usize)]| rows.iter().map(|(f, i)| format!(">{f}|{i}|x\nSEQ{f}{i}\n")).collect::<String>();
        // A: families A1 (L, M, N) and A2 (Q). C: L is cut into two pieces; p2 sits with M, N (-> A1, replacing L), p1 with Q
        // (-> A2); the piece Z.p1 has no mate in A and is dropped
        fs::write(p("a.tsv"), hdr.to_string() + &mk("A1", 0, "L", 0, 5) + &mk("A1", 1, "M", 100, 5) + &mk("A1", 2, "N", 200, 5) + &mk("A2", 0, "Q", 300, 5)).unwrap();
        fs::write(p("a.fa"), fa(&[("A1", 0), ("A1", 1), ("A1", 2), ("A2", 0)])).unwrap();
        fs::write(p("c.fam.copies.tsv"), hdr.to_string() + &mk("C1", 0, "L.p2", 20, 5) + &mk("C1", 1, "M", 100, 5) + &mk("C1", 2, "N", 200, 5) + &mk("C2", 0, "L.p1", 0, 5) + &mk("C2", 1, "Q", 300, 5) + &mk("C3", 0, "Z.p1", 900, 5) + &mk("C3", 1, "Y", 950, 5)).unwrap();
        fs::write(p("c.fam.copies.fa"), fa(&[("C1", 0), ("C1", 1), ("C1", 2), ("C2", 0), ("C2", 1), ("C3", 0), ("C3", 1)])).unwrap();
        fs::write(p("c.fam.loci.gated.paf"), "").unwrap();
        piece_merge(&p("c"), &p("cm.tsv")).unwrap();
        assert_eq!(fs::read_to_string(p("cm.tsv")).unwrap(), fs::read_to_string(p("c.fam.copies.tsv")).unwrap());
        piece_attach(&p("a.tsv"), &p("c"), &p("cm.tsv"), &p("att.tsv"), true, true).unwrap();
        let col = |n: &str, i: usize| fs::read_to_string(p(n)).unwrap().lines().skip(1).map(|l| l.split('\t').nth(i).unwrap().to_string()).collect::<Vec<_>>().join(" ");
        assert_eq!((col("att.tsv", 0), col("att.tsv", 3)), ("A1 A1 A2 A1 A2".to_string(), "M N Q L.p2 L.p1".to_string()));
        reps_table(&p("a"), &p("c.fam.copies"), &p("cm.tsv"), &p("att.tsv"), &p("t")).unwrap();
        assert_eq!((col("t.tsv", 0), col("t.tsv", 1), col("t.tsv", 3)), ("A1 A1 A1 A2 A2".to_string(), "0 1 2 0 1".to_string(), "M N L.p2 Q L.p1".to_string()));
        assert_eq!(fs::read_to_string(p("t.fa")).unwrap().lines().filter(|l| !l.starts_with('>')).collect::<Vec<_>>().join(" "), "SEQA11 SEQA12 SEQC10 SEQA20 SEQC20");
        assert_eq!(fs::read_to_string(p("t.regions")).unwrap(), "A1\tchr1:0-5210\nA2\tchr1:0-5310\n");
        assert_eq!(copy_table_problems(&p("t")).unwrap(), Vec::<String>::new());
        fs::write(p("t.tsv"), "family_id\tcopy_idx\nA1\t0\nA1\t2\nA2\t0\nA3\t0\n").unwrap();
        let bad = copy_table_problems(&p("t")).unwrap();
        assert_eq!(bad, ["A1: copy_idx [0, 2] is not 0..1", "2 FASTA record(s) with no table row, first ('A1', 1)", "1 table row(s) with no FASTA record, first ('A3', 0)"]);
        let _ = fs::remove_dir_all(&d);
    }
}
