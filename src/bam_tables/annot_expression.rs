//! `annot-expression`: expression of named gene families counted on ANNOTATED genes, straight from the BAM (no assembly; row 2596;
//! tools/annot_expression.py until 2026-12-24).
//!   genes    every annotated gene whose name or description fits a family -> OUT.genes.tsv, OUT.genes.fa. The exons of its longest
//!            transcript are its sequence. A GROUP = genes of one family linked by either rule: the sequences align over >= 0.8 of the
//!            shorter at >= 0.99 identity (minimap2 asm20), or no read can tell them apart (the transcript, or its 3' 70 %, mapped to
//!            the genome like a read has a place with the same `ms` on the other gene). An annotated gene outside the list on which a
//!            member's WHOLE transcript has a place within 10 `ms` of its best, and whose own has one on a member, joins that member's
//!            family and group: a copy under another name. --alleles: two genes are also linked when >= --least alleles of the one
//!            have their best place on the other (copies that trade sequence between people are one group)
//!   alleles  the listed genes as each panel haplotype carries them AT THE GENE'S OWN PLACE -> OUT.alleles.fa (`GENE|HAPLOTYPE`,
//!            transcript strand; for `genes --alleles`), OUT.alleles.tsv. The gene's span is searched in the haplotype (asm20, >= 0.8 of
//!            it aligned), each hit's place is carried to the genome through 200 kb flanks (placed_label), the best hit that comes back
//!            onto the gene is its allele, and the exons are cut out of the haplotype along the alignment
//!   count    the rule of `family-expression` on those genes -> OUT.expression.tsv. A read belongs to the gene its primary alignment
//!            covers (>= 50 exon bases) and to every place where it aligns with the SAME `ms`. All of those in one group: the group
//!            gets the read. Several groups of one family: the family alone (`unresolved`). A tied place in another family or on no
//!            listed gene: counted nowhere, tallied `tied_outside`. A near-tie (rival within 10 ms, not equal) stays with the primary;
//!            `contested` counts those reads. Rows: level family / group / gene (gene: reads whose primary is there; `tied` = of
//!            those, with an equal place elsewhere)
use super::placed::{al, fetch, name, tag};
use super::placed_label::{cs_ops, faidx, minimap2, paf_tag, panel, places, span, write_windows, Hit, Place, Work};
use super::{rc, windows};
use anyhow::{ensure, Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use rustle::{int, put_file, read_text};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::process::Command;

type Iv = (i64, i64);

#[derive(clap::Subcommand)]
pub enum Cmd {
    /// The annotated genes of the named families, in groups no read can split -> OUT.genes.tsv, OUT.genes.fa
    Genes {
        annot: String,
        genome: String,
        out: String,
        /// only this chromosome
        #[arg(long)]
        chrom: Option<String>,
        /// lines `family<TAB>name pattern<TAB>description pattern` (Perl patterns); default: the Y ampliconic genes
        #[arg(long)]
        families: Option<String>,
        /// KEY=VALUE=FAMILY: also the genes whose annotation attribute KEY is VALUE (e.g. related_group=RG00060=NPIP)
        #[arg(long)]
        attr: Option<String>,
        /// FASTA `GENE|NAME`: the genes' transcripts as other individuals carry them
        #[arg(long)]
        alleles: Option<String>,
        /// alleles that must fit the other gene best before two genes are linked
        #[arg(long, default_value_t = 2)]
        least: usize,
    },
    /// The listed genes as each haplotype of a panel carries them -> OUT.alleles.fa, OUT.alleles.tsv
    Alleles {
        genes: String,
        genome: String,
        /// one haplotype FASTA per line
        panel: String,
        out: String,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Reads per gene, group and family -> OUT.expression.tsv
    Count {
        genes: String,
        bam: String,
        out: String,
        #[arg(long, default_value_t = 8)]
        threads: usize,
        /// also OUT.reads.tsv: read, gene of the primary, equal places, near-tie, decision
        #[arg(long)]
        reads: bool,
    },
}

const YAG: &str = "TSPY\tTSPY\\d+P?\ttestis-specific Y-encoded protein
RBMY\tRBMY\\w+\tRNA-binding motif protein, Y chromosome
DAZ\tDAZ\\d+\tdeleted in azoospermia(?! ?-?(like|associated))
CDY\tCDY\\d+\\w*\ttestis-specific chromodomain protein Y
BPY2\tBPY2\\w*\ttestis-specific basic protein Y 2
VCY\tVCY\\w*\ttestis-specific basic protein Y 1|variable charge.* Y
XKRY\tXKRY\\w*\tXK-related protein.*Y
HSFY\tHSFY\\w+\theat shock transcription factor.*Y
PRY\tPRY\\w*\tPTPN13-like protein.*Y
";

struct Gene {
    /// NAME@CHROM:START
    id: String,
    family: String,
    chrom: String,
    strand: String,
    /// 0-based half-open, sorted
    ex: Vec<Iv>,
}

impl Gene {
    fn regions(&self) -> impl Iterator<Item = String> + '_ {
        self.ex.iter().map(|&(a, b)| span(&self.chrom, a, b))
    }
    fn span(&self) -> Iv {
        (self.ex[0].0, self.ex[self.ex.len() - 1].1)
    }
    fn stranded(&self, x: Vec<u8>) -> Vec<u8> {
        if self.strand == "-" { rc(&x) } else { x }
    }
}

/// the exons of every gene in upper case, joined, as the genome's plus strand reads
fn exonic(genes: &[&Gene], genome: &str, dir: &str) -> Result<Vec<Vec<u8>>> {
    let mut s = faidx(genome, &genes.iter().flat_map(|g| g.regions()).collect::<Vec<_>>(), &format!("{dir}/regions"))?.into_iter();
    Ok(genes.iter().map(|g| s.by_ref().take(g.ex.len()).flatten().map(|c| c.to_ascii_uppercase()).collect()).collect())
}

fn utf(x: &[u8]) -> &str {
    std::str::from_utf8(x).unwrap_or("")
}

// ---- genes ----

/// The attributes of a GTF or GFF3 line; the last of a repeated key counts.
fn attrs(s: &str) -> HashMap<&str, &str> {
    if !s.contains('"') || s.split('"').next().unwrap().contains('=') {
        return s.trim().split(';').filter_map(|x| x.split_once('=')).collect();
    }
    // every KEY "VALUE", KEY of word characters
    let (mut out, mut from) = (HashMap::new(), 0);
    while let Some(p) = s[from..].find(" \"").map(|p| from + p) {
        let key = s[from..p].rfind(|c: char| !(c.is_alphanumeric() || c == '_')).map_or(from, |i| from + i + s[from + i..].chars().next().unwrap().len_utf8());
        match s[p + 2..].find('"') {
            Some(n) if key < p => {
                out.insert(&s[key..p], &s[p + 2..p + 2 + n]);
                from = p + 3 + n;
            }
            _ => from = p + 1,
        }
    }
    out
}

/// The lines (numbers from 0) a pattern fits: `grep -P`, as no crate here has regular expressions. `whole`: the line, not a part.
fn fitting(pattern: &str, lines: &str, whole: bool, file: &str) -> Result<Vec<usize>> {
    std::fs::write(file, lines)?;
    let o = Command::new("grep").env("LC_ALL", "C").args(["-naP", if whole { "-x" } else { "-e" }]).args(whole.then_some("-e")).args([pattern, file]).output().context("run grep")?;
    ensure!(o.status.code().is_some_and(|c| c < 2), "annot_expression: pattern `{pattern}`: {}", String::from_utf8_lossy(&o.stderr).trim());
    String::from_utf8_lossy(&o.stdout).lines().map(|l| Ok(int(l.split(':').next().unwrap())? as usize - 1)).collect()
}

/// The genes of the listed families, and every other gene with exons (family empty), in the order of the file.
fn read_annot(path: &str, chrom: Option<&str>, fams: &str, attr: Option<&str>, dir: &str) -> Result<(Vec<Gene>, Vec<Gene>)> {
    struct Line {
        name: String,
        chrom: String,
        strand: String,
        family: Option<String>,
    }
    let by_attr = attr.map(|a| a.splitn(3, '=').collect::<Vec<_>>());
    ensure!(by_attr.as_ref().is_none_or(|a| a.len() == 3), "annot_expression: --attr needs KEY=VALUE=FAMILY");
    let text = read_text(path)?;
    let mut parent: HashMap<&str, &str> = HashMap::new();
    let mut exons: HashMap<String, IndexMap<String, Vec<Iv>>> = HashMap::new();
    let mut lines: Vec<(String, Line)> = Vec::new();
    let (mut names, mut descriptions) = (String::new(), String::new());
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || chrom.is_some_and(|c| c != f[0]) {
            continue;
        }
        let a = attrs(f[8]);
        let get = |k: &str| a.get(k).copied().filter(|v| !v.is_empty());
        let id = get("ID").or_else(|| get(if f[2] == "gene" { "gene_id" } else { "transcript_id" }));
        let up = get("Parent").or_else(|| get("gene_id"));
        if matches!(f[2], "gene" | "pseudogene") {
            let id = id.unwrap_or("");
            let name = get("gene_name").or_else(|| get("gene")).or_else(|| get("Name")).unwrap_or(id);
            names += &format!("{name}\n");
            descriptions += &format!("{}\n", get("description").unwrap_or("").replace("%2C", ","));
            let family = by_attr.as_ref().filter(|b| a.get(b[0]) == Some(&b[1])).map(|b| b[2].to_string());
            lines.push((id.into(), Line { name: name.into(), chrom: f[0].into(), strand: f[6].into(), family }));
        } else if f[2] == "exon" {
            let p = get("Parent").unwrap_or("");
            let g = get("gene_id").unwrap_or_else(|| parent.get(p).copied().unwrap_or(p));
            let t = get("transcript_id").unwrap_or(p);
            exons.entry(g.into()).or_default().entry(t.into()).or_default().push((int(f[3])? - 1, int(f[4])?));
        } else if let (Some(id), Some(up)) = (id, up) {
            parent.insert(id, up);
        }
    }
    // the first family of the list that fits, before --attr
    let mut fit: Vec<Option<&str>> = vec![None; lines.len()];
    for l in fams.lines().filter(|l| !l.trim().is_empty()) {
        let [k, rn, rd] = l.split('\t').collect::<Vec<_>>()[..] else { anyhow::bail!("annot_expression: --families needs three columns (family, name pattern, description pattern): {l}") };
        let mut hit = fitting(rn, &names, true, &format!("{dir}/names"))?;
        if !rd.is_empty() {
            hit.extend(fitting(rd, &descriptions, false, &format!("{dir}/descriptions"))?);
        }
        hit.into_iter().for_each(|i| fit[i] = fit[i].or(Some(k)));
    }
    let (mut listed, mut other): (IndexMap<String, Line>, IndexMap<String, Line>) = Default::default();
    for ((id, mut l), k) in lines.into_iter().zip(fit) {
        l.family = k.map(String::from).or(l.family);
        if l.family.is_some() { &mut listed } else { &mut other }.insert(id, l);
    }
    other.retain(|id, _| !listed.contains_key(id));
    let genes = |m: IndexMap<String, Line>| -> Vec<Gene> {
        let one = |(id, l): (String, Line)| {
            let mut ex = exons.get(&id)?.values().rev().max_by_key(|e| e.iter().map(|(a, b)| b - a).sum::<i64>())?.clone(); // the first of the longest
            ex.sort_unstable();
            Some(Gene { id: format!("{}@{}:{}", l.name, l.chrom, ex[0].0), family: l.family.unwrap_or_default(), chrom: l.chrom, strand: l.strand, ex })
        };
        m.into_iter().filter_map(one).collect()
    };
    Ok((genes(listed), genes(other)))
}

/// The listed genes by chromosome, in list order.
type Index<'a> = HashMap<&'a str, Vec<&'a Gene>>;

fn index<'a>(genes: impl Iterator<Item = &'a Gene>) -> Index<'a> {
    let mut idx = Index::new();
    genes.for_each(|g| idx.entry(&g.chrom).or_default().push(g));
    idx
}

/// the gene an alignment covers with the most exon bases (>= 50); the first of equals
fn gene_at<'a>(idx: &Index<'a>, chrom: &str, blocks: &[Iv]) -> Option<&'a Gene> {
    let (from, to) = (blocks.first()?.0, blocks.last()?.1);
    let mut best = (49, None);
    for g in idx.get(chrom).into_iter().flatten() {
        if g.span().0 < to && g.span().1 > from {
            let o = blocks.iter().map(|b| g.ex.iter().map(|x| (b.1.min(x.1) - b.0.max(x.0)).max(0)).sum::<i64>()).sum();
            if o > best.0 {
                best = (o, Some(*g));
            }
        }
    }
    best.1
}

/// An alignment: is it the primary, its `ms`, the gene under it.
type At<'a> = (bool, i64, Option<&'a Gene>);

/// sequences mapped to the genome as the reads are, in the order of the file
fn like_reads<'a>(fa: &str, genome: &str, idx: &Index<'a>) -> Result<IndexMap<String, Vec<At<'a>>>> {
    let sam = minimap2(&["-a", "-x", "splice:hq", "-uf", "--secondary=yes", "-N", "100", "-p", "0.5"], 8, &[genome, fa])?;
    let mut by: IndexMap<String, Vec<At>> = IndexMap::new();
    for l in sam.lines().filter(|l| !l.starts_with('@')) {
        let f: Vec<&str> = l.split('\t').collect();
        let flag = int(f[1])?;
        if flag & 0x804 != 0 {
            continue;
        }
        let (mut p, mut blocks) = (int(f[3])? - 1, Vec::new());
        for (n, o) in rustle::cigar_ops(f[5], b"MIDNSHP=X") {
            if matches!(o, b'M' | b'=' | b'X') {
                blocks.push((p, p + n));
            }
            p += if matches!(o, b'M' | b'=' | b'X' | b'D' | b'N') { n } else { 0 };
        }
        let ms = f[11..].iter().find_map(|x| x.strip_prefix("ms:i:")).context("minimap2 gave no ms tag")?;
        by.entry(f[0].into()).or_default().push((flag & 0x100 == 0, int(ms)?, gene_at(idx, f[2], &blocks)));
    }
    Ok(by)
}

type Pairs = HashSet<(String, String)>;

/// -> pairs of genes of one family no read can tell apart (a place with the same `ms` as the best), and the genes outside the list
/// that are copies under another name, {gene: (family, member)}: a member's transcript scores within 10 ms of its best on them AND
/// theirs does so on a member
fn equal_places(rows: &[Gene], cand: &IndexMap<String, Gene>, genome: &str, reference: &str, dir: &str) -> Result<(Pairs, IndexMap<String, (String, String)>)> {
    let fam: HashMap<&str, &str> = rows.iter().map(|r| (r.id.as_str(), r.family.as_str())).collect();
    let idx = index(rows.iter().chain(cand.values()));
    let map = |genes: Vec<&Gene>| -> Result<_> {
        // the transcript, and its 3' 70 % as NAME|3: a read rarely starts at the first base
        let mut fa = String::new();
        for (g, x) in genes.iter().zip(exonic(&genes, genome, dir)?) {
            let x = g.stranded(x);
            fa += &format!(">{}\n{}\n>{}|3\n{}\n", g.id, utf(&x), g.id, utf(&x[(0.3 * x.len() as f64) as usize..]));
        }
        std::fs::write(format!("{dir}/q.fa"), fa)?;
        like_reads(&format!("{dir}/q.fa"), reference, &idx)
    };
    let (mut same, mut extra) = (Pairs::new(), IndexMap::new());
    for (q3, v) in map(rows.iter().collect())? {
        let q = q3.split("|3").next().unwrap();
        for p in v.iter().filter(|a| a.0) {
            let on = |least: i64| v.iter().filter(move |a| a.1 >= least).filter_map(|a| Some(a.2?.id.as_str()));
            same.extend(v.iter().filter(|a| a.1 == p.1).filter_map(|a| a.2).filter(|g| g.id != q && fam.get(g.id.as_str()) == Some(&fam[q])).map(|g| (q.to_string(), g.id.clone())));
            if q3 == q {
                // whole transcripts only: a shared part is not a copy
                extra.extend(on(p.1 - 10).filter(|g| !fam.contains_key(g)).map(|g| (g.to_string(), (fam[q].to_string(), q.to_string()))));
            }
        }
    }
    if !extra.is_empty() {
        // the reverse condition: a neighbour that only shares an exon with a long member transcript does not come back
        let back = map(cand.values().filter(|g| extra.contains_key(&g.id)).collect())?;
        extra.retain(|k, (f, _)| {
            back.get(k).is_some_and(|v| v.iter().filter(|p| p.0).any(|p| v.iter().any(|a| a.1 >= p.1 - 10 && a.2.is_some_and(|g| fam.get(g.id.as_str()) == Some(&f.as_str())))))
        });
    }
    Ok((same, extra))
}

/// alleles `GENE|NAME` -> pairs of genes of one family where at least `least` alleles of the one have their best place on the other
fn allele_pairs(fa: &str, reference: &str, rows: &[Gene], least: usize) -> Result<Pairs> {
    let fam: HashMap<&str, &str> = rows.iter().map(|r| (r.id.as_str(), r.family.as_str())).collect();
    let mut n: HashMap<(String, String), usize> = HashMap::new();
    for (q, v) in like_reads(fa, reference, &index(rows.iter()))? {
        let g = q.split('|').next().unwrap();
        let (Some(f), Some(p)) = (fam.get(g), v.iter().find(|a| a.0)) else { continue };
        let on: HashSet<&str> = v.iter().filter(|a| a.1 == p.1).filter_map(|a| Some(a.2?.id.as_str())).collect();
        on.into_iter().filter(|b| *b != g && fam.get(b) == Some(f)).for_each(|b| *n.entry((g.into(), b.into())).or_default() += 1);
    }
    Ok(n.into_iter().filter(|x| x.1 >= least).map(|x| x.0).collect())
}

fn genes(annot: &str, genome: &str, out: &str, chrom: Option<&str>, families: Option<&str>, attr: Option<&str>, alleles: Option<&str>, least: usize) -> Result<()> {
    let d = Work::beside(out)?;
    let fams = families.map_or(Ok(YAG.to_string()), read_text)?;
    let (mut rows, other) = read_annot(annot, chrom, &fams, attr, &d.0)?;
    ensure!(!rows.is_empty(), "annot_expression: no gene of the listed families in {annot}{}", chrom.map_or(String::new(), |c| format!(" on {c}")));
    let mut cand: IndexMap<String, Gene> = other.into_iter().map(|g| (g.id.clone(), g)).collect();
    let mut reference = genome.to_string();
    if let Some(c) = chrom {
        reference = format!("{}/ref.fa", d.0);
        std::fs::write(&reference, format!(">{c}\n{}\n", utf(&faidx(genome, &[c.to_string()], &format!("{}/regions", d.0))?[0])))?;
    }
    let (mut links, mut added) = (Pairs::new(), Vec::new());
    let mut near = Pairs::new();
    for _ in 0..3 {
        let (same, extra) = equal_places(&rows, &cand, genome, &reference, &d.0)?;
        links = same;
        if extra.is_empty() {
            break;
        }
        for (k, (f, q)) in extra {
            // and its group: it takes that member's reads
            let mut g = cand.shift_remove(&k).unwrap();
            g.family = f;
            rows.push(g);
            near.insert((q, k.clone()));
            added.push(k);
        }
    }
    links.extend(near);
    let by_alleles = alleles.map(|a| allele_pairs(a, &reference, &rows, least)).transpose()?;
    links.extend(by_alleles.iter().flatten().cloned());
    let mut fa = String::new();
    for (g, x) in rows.iter().zip(exonic(&rows.iter().collect::<Vec<_>>(), genome, &d.0)?) {
        fa += &format!(">{}\n{}\n", g.id, utf(&x));
    }
    let gfa = format!("{out}.genes.fa");
    std::fs::write(&gfa, fa).with_context(|| format!("write {gfa}"))?;
    let at: HashMap<&str, usize> = rows.iter().enumerate().map(|(i, r)| (r.id.as_str(), i)).collect();
    let mut up: Vec<usize> = (0..rows.len()).collect();
    links.iter().for_each(|(a, b)| rustle::uf_union(&mut up, at[a.as_str()], at[b.as_str()]));
    for l in minimap2(&["-x", "asm20", "-c", "-X", "-N", "100", "-p", "0.1"], 3, &[&gfa, &gfa])?.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let (a, b) = (at[f[0]], at[f[5]]);
        if rows[a].family == rows[b].family && (int(f[3])? - int(f[2])?) as f64 >= 0.8 * int(f[1])?.min(int(f[6])?) as f64 && int(f[9])? as f64 >= 0.99 * int(f[10])? as f64 {
            rustle::uf_union(&mut up, a, b);
        }
    }
    let mut group: IndexMap<usize, String> = IndexMap::new();
    let mut text = String::from("gene\tfamily\tgroup\tchrom\tstrand\texons\n");
    let of = |group: &IndexMap<usize, String>, f: &str| group.values().filter(|g| g.starts_with(&format!("{f}.G"))).count();
    for r in &rows {
        let root = rustle::uf_find(&mut up, at[r.id.as_str()]);
        let next = format!("{}.G{}", r.family, of(&group, &r.family) + 1);
        let g = group.entry(root).or_insert(next);
        text += &format!("{}\t{}\t{g}\t{}\t{}\t{}\n", r.id, r.family, r.chrom, r.strand, r.ex.iter().map(|(a, b)| format!("{a}-{b}")).collect::<Vec<_>>().join(","));
    }
    put_file(&format!("{out}.genes.tsv"), &text)?;
    let mut n: BTreeMap<&str, usize> = BTreeMap::new();
    rows.iter().for_each(|r| *n.entry(&r.family).or_default() += 1);
    println!(
        "annot_expression: {} genes; {} -> {out}.genes.tsv{}{}",
        rows.len(),
        n.iter().map(|(k, v)| format!("{k} {v} in {} groups", of(&group, k))).collect::<Vec<_>>().join(", "),
        if added.is_empty() { String::new() } else { format!("; joined as copies under another name: {}", added.join(", ")) },
        by_alleles.map_or(String::new(), |a| format!("; {} pairs linked by alleles", a.len()))
    );
    Ok(())
}

// ---- the table of genes ----

/// OUT.genes.tsv -> the genes, {gene: group}
fn read_genes(path: &str) -> Result<(Vec<Gene>, HashMap<String, String>)> {
    let (mut genes, mut group) = (Vec::new(), HashMap::new());
    for l in read_text(path)?.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() == 6, "{path}: not a line of a genes table: {l}");
        let ex = f[5].split(',').map(|x| x.split_once('-').context("an exon without `-`").and_then(|(a, b)| Ok((int(a)?, int(b)?)))).collect::<Result<_>>()?;
        group.insert(f[0].to_string(), f[2].to_string());
        genes.push(Gene { id: f[0].into(), family: f[1].into(), chrom: f[3].into(), strand: f[4].into(), ex });
    }
    Ok((genes, group))
}

// ---- alleles ----

/// PAF fields with cs -> aligned bases (gene from, haplotype from, length), 0-based
fn aligned(f: &[&str]) -> Result<Vec<(i64, i64, i64)>> {
    let up = f[4] == "+";
    let (mut q, mut t, mut out) = (int(f[if up { 2 } else { 3 }])?, int(f[7])?, Vec::new());
    for (o, n) in cs_ops(paf_tag(f, "cs:Z:")?) {
        let on_gene = if o == b'-' { 0 } else { n };
        q -= if up { 0 } else { on_gene };
        if matches!(o, b':' | b'*') {
            out.push((q, t, n));
        }
        q += if up { on_gene } else { 0 };
        t += if o == b'+' { 0 } else { n };
    }
    Ok(out)
}

/// gene position -> haplotype position, or None where the gene base is not aligned
fn project(blocks: &[(i64, i64, i64)], up: bool, p: i64) -> Option<i64> {
    blocks.iter().find(|(q, _, n)| *q <= p && p < q + n).map(|(q, t, n)| if up { t + p - q } else { t + q + n - 1 - p })
}

fn alleles(table: &str, genome: &str, panel_file: &str, out: &str, threads: usize) -> Result<()> {
    let (rows, _) = read_genes(table)?;
    let haps = panel(panel_file, "annot_expression")?;
    ensure!(!haps.is_empty(), "annot_expression: {panel_file}: no haplotype listed");
    let d = Work::beside(&format!("{out}.alleles"))?;
    let of: IndexMap<&str, &Gene> = rows.iter().map(|g| (g.id.as_str(), g)).collect();
    let q = format!("{}/q.fa", d.0);
    let spans = faidx(genome, &of.values().map(|g| span(&g.chrom, g.span().0, g.span().1)).collect::<Vec<_>>(), &format!("{}/regions", d.0))?;
    std::fs::write(&q, of.keys().zip(&spans).map(|(k, s)| format!(">{k}\n{}\n", utf(s))).collect::<String>())?;
    let per = threads.clamp(1, 14);
    let pool = rustle::pool(threads / per)?;
    let win = |i: usize| format!("{}/h{i}.win.fa", d.0);
    // per haplotype the eight best hits of each gene, with their PAF lines
    let found: Vec<Vec<(Hit, String)>> = pool.install(|| {
        (0..haps.len())
            .into_par_iter()
            .with_max_len(1) // each waits on minimap2: one at a time to a free worker
            .map(|i| {
                let paf = minimap2(&["-x", "asm20", "-c", "--cs", "-N", "50", "-p", "0.3", "-I", "8G"], per, &[&haps[i], &q])?;
                let mut best: IndexMap<&str, Vec<(i64, &str)>> = IndexMap::new();
                for l in paf.lines() {
                    let f: Vec<&str> = l.splitn(11, '\t').collect();
                    if (int(f[3])? - int(f[2])?) as f64 >= 0.8 * int(f[1])? as f64 {
                        best.entry(f[0]).or_default().push((int(f[9])?, l));
                    }
                }
                let (mut hits, mut lines) = (Vec::new(), Vec::new());
                for (g, mut v) in best {
                    v.sort_by_key(|x| -x.0);
                    for (k, (_, l)) in v.into_iter().take(8).enumerate() {
                        let f: Vec<&str> = l.splitn(10, '\t').collect();
                        hits.push(Hit::new(i, g, k, f[5], (int(f[7])?, int(f[8])?), int(f[6])?));
                        lines.push(l.to_string());
                    }
                }
                write_windows(&haps[i], &hits, &win(i))?;
                Ok(hits.into_iter().zip(lines).collect())
            })
            .collect::<Result<_>>()
    })?;
    let (hits, lines): (Vec<Hit>, Vec<String>) = found.into_iter().flatten().unzip();
    let at = places(&hits, genome, &(0..haps.len()).map(win).collect::<Vec<_>>(), &d, threads)?;
    // the best hit that comes back onto the gene; hits are best first per haplotype and gene
    let (mut seen, mut own): (HashSet<(usize, &str)>, Vec<Vec<usize>>) = (HashSet::new(), vec![Vec::new(); haps.len()]);
    for (i, (h, p)) in hits.iter().zip(&at).enumerate() {
        let (g, (a, z)) = (of[h.seq.as_str()], of[h.seq.as_str()].span());
        if matches!(p, Place::Ref(c, x, y) if *c == g.chrom && (z.min(*y) - a.max(*x)) as f64 >= 0.5 * (z - a) as f64) && seen.insert((h.hap, &h.seq)) {
            own[h.hap].push(i);
        }
    }
    let reference: HashMap<&str, Vec<u8>> = of.keys().copied().zip(exonic(&of.values().copied().collect::<Vec<_>>(), genome, &d.0)?).collect();
    // per haplotype: FASTA, table, alleles, equal to the reference, without an exon end
    let cut: Vec<(String, String, [usize; 3])> = pool.install(|| {
        own.par_iter()
            .enumerate()
            .map(|(i, own)| {
                let hap = std::path::Path::new(&haps[i]).file_name().unwrap().to_string_lossy();
                let hap = hap.split(".fa").next().unwrap();
                let (mut n, mut keep, mut regions) = ([0; 3], Vec::new(), Vec::new());
                for &h in own {
                    let (g, f) = (of[hits[h].seq.as_str()], lines[h].split('\t').collect::<Vec<_>>());
                    let (bl, up, a0) = (aligned(&f)?, f[4] == "+", g.span().0);
                    let ends = g.ex.iter().map(|&(a, b)| Some((project(&bl, up, a - a0)?, project(&bl, up, b - 1 - a0)?)));
                    // an exon end the haplotype does not have: no allele from this haplotype
                    let Some(ends) = ends.collect::<Option<Vec<_>>>() else {
                        n[2] += 1;
                        continue;
                    };
                    regions.extend(ends.iter().map(|&(x, y)| span(f[5], x.min(y), x.max(y) + 1)));
                    keep.push((g, f));
                }
                let mut s = faidx(&haps[i], &regions, &format!("{}/h{i}.exons", d.0))?.into_iter();
                let (mut fa, mut t) = (String::new(), String::new());
                for (g, f) in keep {
                    let x: Vec<u8> = s.by_ref().take(g.ex.len()).flat_map(|x| if f[4] == "+" { x } else { rc(&x) }).map(|c| c.to_ascii_uppercase()).collect();
                    let same = x == reference[g.id.as_str()];
                    n[0] += 1;
                    n[1] += same as usize;
                    fa += &format!(">{}|{hap}\n{}\n", g.id, utf(&g.stranded(x)));
                    t += &format!("{}\t{hap}\t{}\t{}\t{}\t{}\t{}\n", g.id, f[5], f[7], f[8], f[4], same as u8);
                }
                Ok((fa, t, n))
            })
            .collect::<Result<_>>()
    })?;
    put_file(&format!("{out}.alleles.fa"), &cut.iter().map(|x| x.0.as_str()).collect::<String>())?;
    put_file(&format!("{out}.alleles.tsv"), &(String::from("gene\thaplotype\tcontig\tstart\tend\tstrand\tsame_as_reference\n") + &cut.iter().map(|x| x.1.as_str()).collect::<String>()))?;
    let n = |k: usize| cut.iter().map(|x| x.2[k]).sum::<usize>();
    println!(
        "annot_expression: {} alleles of {} of {} genes in {} haplotypes ({} equal to the reference; {} left out, an exon end not aligned) -> {out}.alleles.fa",
        n(0), seen.iter().map(|x| x.1).collect::<HashSet<_>>().len(), rows.len(), haps.len(), n(1), n(2)
    );
    Ok(())
}

// ---- count ----

#[derive(Debug, PartialEq, Clone, Copy)]
enum Decision<'a> {
    Group(&'a str),
    Family(&'a str),
    Outside(&'a str),
}

/// places = (family, group) (None = no listed gene) of the primary and of its equal-`ms` alignments
fn decide<'a>((family, group): (&'a str, &'a str), tied: &[Option<(&str, &str)>]) -> Decision<'a> {
    if tied.iter().any(|p| p.is_none_or(|p| p.0 != family)) {
        Decision::Outside(family)
    } else if tied.iter().flatten().all(|p| p.1 == group) {
        Decision::Group(group)
    } else {
        Decision::Family(family)
    }
}

fn count(table: &str, bam: &str, out: &str, threads: usize, reads: bool) -> Result<()> {
    let (rows, group) = read_genes(table)?;
    let idx = index(rows.iter());
    let contigs = super::contigs_of(bam)?;
    let pool = rustle::pool(threads)?;
    if let Some(c) = rows.iter().map(|g| &g.chrom).find(|c| !contigs.iter().any(|x| x.0 == **c)) {
        anyhow::bail!("annot_expression: {c} of {table} is not in {bam}");
    }
    let names: Vec<HashSet<Vec<u8>>> = pool.install(|| {
        rows.par_iter()
            .map(|g| {
                let mut n = HashSet::new();
                fetch(bam, &g.chrom, g.span().0, g.span().1, |r, a| {
                    if !a.skip() && gene_at(&idx, &g.chrom, &a.blocks()).is_some() {
                        n.insert(name(r).into_bytes());
                    }
                    Ok(())
                })?;
                Ok(n)
            })
            .collect::<Result<_>>()
    })?;
    let names: HashSet<Vec<u8>> = names.into_iter().flatten().collect();
    // every alignment of those reads, in file order
    let parts: Vec<Vec<(String, At)>> = pool.install(|| {
        windows(&contigs, 20_000_000)
            .par_iter()
            .map(|&(c, lo, hi)| {
                let mut v = Vec::new();
                super::each_record(bam, c, lo, hi, |r, _| {
                    if r.flags().bits() & 0x804 == 0 && r.name().is_some_and(|n| names.contains::<[u8]>(n.as_ref())) {
                        let a = al(r)?;
                        let ms = tag(r, b"ms")?.with_context(|| format!("read {} has no ms tag", name(r)))?;
                        v.push((name(r), (!a.secondary(), ms, gene_at(&idx, c, &a.blocks()))));
                    }
                    Ok(())
                })?;
                Ok(v)
            })
            .collect::<Result<_>>()
    })?;
    let mut by: IndexMap<String, Vec<At>> = IndexMap::new();
    parts.into_iter().flatten().for_each(|(q, a)| by.entry(q).or_default().push(a));
    let family: BTreeMap<&str, &str> = rows.iter().map(|g| (g.id.as_str(), g.family.as_str())).collect();
    let place = |g: &Gene| (family[g.id.as_str()], group[&g.id].as_str());
    // family: reads, unresolved, tied outside; gene: reads, tied, contested
    let (mut fam, mut grp, mut gen): (HashMap<&str, [i64; 3]>, HashMap<&str, i64>, HashMap<&str, [i64; 3]>) = Default::default();
    let mut list = String::new();
    for (q, v) in &by {
        let mut first = v.iter().filter(|a| a.0);
        let (Some(&(_, ms, Some(g))), None) = (first.next(), first.next()) else { continue };
        let tied: Vec<Option<(&str, &str)>> = v.iter().filter(|a| !a.0 && a.1 == ms).map(|a| a.2.map(place)).collect();
        let near = v.iter().any(|a| !a.0 && ms - 10 <= a.1 && a.1 < ms);
        let (f, k) = place(g);
        let t = gen.entry(&g.id).or_default();
        *t = [t[0] + 1, t[1] + !tied.is_empty() as i64, t[2] + (near && tied.is_empty()) as i64];
        let t = fam.entry(f).or_default();
        let to = match decide((f, k), &tied) {
            Decision::Group(k) => {
                *grp.entry(k).or_default() += 1;
                t[0] += 1;
                format!("group\t{k}")
            }
            Decision::Family(f) => {
                *t = [t[0] + 1, t[1] + 1, t[2]];
                format!("family\t{f}")
            }
            Decision::Outside(f) => {
                t[2] += 1;
                format!("outside\t{f}")
            }
        };
        if reads {
            list += &format!("{q}\t{}\t{}\t{}\t{to}\n", g.id, tied.len(), near as u8);
        }
    }
    if reads {
        put_file(&format!("{out}.reads.tsv"), &list)?;
    }
    let mut text = String::from("family\tlevel\tname\tgenes\treads\tunresolved\ttied_outside\ttied\tcontested\n");
    let families: BTreeSet<&str> = family.values().copied().collect();
    for f in &families {
        let genes: Vec<&str> = family.iter().filter(|x| x.1 == f).map(|x| *x.0).collect();
        let [n, u, o] = fam.get(f).copied().unwrap_or_default();
        text += &format!("{f}\tfamily\t.\t{}\t{n}\t{u}\t{o}\t.\t.\n", genes.len());
        for g in genes.iter().map(|g| group[*g].as_str()).collect::<BTreeSet<_>>() {
            text += &format!("{f}\tgroup\t{g}\t{}\t{}\t.\t.\t.\t.\n", group.values().filter(|x| *x == g).count(), grp.get(g).unwrap_or(&0));
        }
        for g in genes {
            let [n, t, c] = gen.get(g).copied().unwrap_or_default();
            text += &format!("{f}\tgene\t{g}\t1\t{n}\t.\t.\t{t}\t{c}\n");
        }
    }
    put_file(&format!("{out}.expression.tsv"), &text)?;
    let sum = |k: usize| fam.values().map(|v| v[k]).sum::<i64>();
    println!(
        "annot_expression: {} reads on {} families ({} in a group, {} family only), {} tied outside -> {out}.expression.tsv",
        sum(0), families.len(), grp.values().sum::<i64>(), sum(1), sum(2)
    );
    Ok(())
}

pub(super) fn run(cmd: Cmd) -> Result<()> {
    match cmd {
        Cmd::Genes { annot, genome, out, chrom, families, attr, alleles, least } => genes(&annot, &genome, &out, chrom.as_deref(), families.as_deref(), attr.as_deref(), alleles.as_deref(), least),
        Cmd::Alleles { genes, genome, panel, out, threads } => alleles(&genes, &genome, &panel, &out, threads),
        Cmd::Count { genes, bam, out, threads, reads } => count(&genes, &bam, &out, threads, reads),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ties_go_to_the_level_that_holds_them() {
        let (a, b, c, d) = (("T", "T.G1"), ("T", "T.G1"), ("T", "T.G2"), ("R", "R.G1"));
        assert_eq!((decide(a, &[]), decide(a, &[Some(b)])), (Decision::Group("T.G1"), Decision::Group("T.G1")));
        assert_eq!((decide(a, &[Some(c)]), decide(a, &[Some(d)]), decide(a, &[Some(b), None])), (Decision::Family("T"), Decision::Outside("T"), Decision::Outside("T")));
    }

    #[test]
    fn attributes_of_both_formats() {
        let a = attrs("gene_id \"G1\"; gene_name \"TSPY3\"; note \"a = b; c\"; empty \"\"; gene_id \"G2\";");
        assert_eq!((a["gene_name"], a["note"], a["empty"], a["gene_id"]), ("TSPY3", "a = b; c", "", "G2"));
        assert_eq!(attrs("ID=gene-X;description=testis-specific Y-encoded protein 3;Note=say \"x\"")["ID"], "gene-X");
    }

    #[test]
    fn families_come_from_names_and_descriptions() {
        let d = tempfile::tempdir().unwrap();
        let (dir, p) = (d.path().display().to_string(), d.path().join("a.gff").display().to_string());
        let gene = |id: &str, name: &str, desc: &str| format!("Y\tx\tgene\t1\t900\t.\t+\t.\tID={id};Name={name};description={desc};grp=RG1\n");
        let text = gene("g1", "L1", "testis-specific Y-encoded protein 3-like")
            + "Y\tx\tmRNA\t1\t900\t.\t+\t.\tID=r1;Parent=g1\nY\tx\texon\t801\t900\t.\t+\t.\tParent=r1\nY\tx\texon\t1\t100\t.\t+\t.\tParent=r1\nY\tx\texon\t1\t50\t.\t+\t.\tParent=r0\n"
            + &gene("g2", "TSPYL1", "testis-specific Y-encoded-like protein 1")
            + "Y\tx\texon\t1\t100\t.\t-\t.\tParent=g2\n"
            + &gene("g3", "DAZL", "deleted in azoospermia like")
            + "Y\tx\texon\t1\t100\t.\t-\t.\tParent=g3\n"
            + &gene("g4", "DAZ1", "none");
        std::fs::write(&p, &text).unwrap();
        let (g, o) = read_annot(&p, Some("Y"), YAG, None, &dir).unwrap();
        assert_eq!(g.iter().map(|g| (g.id.as_str(), g.family.as_str(), g.ex.clone())).collect::<Vec<_>>(), [("L1@Y:0", "TSPY", vec![(0, 100), (800, 900)])]); // DAZ1 has no exon
        assert_eq!(o.iter().map(|g| g.id.as_str()).collect::<Vec<_>>(), ["TSPYL1@Y:0", "DAZL@Y:0"]);
        assert_eq!(read_annot(&p, Some("Y"), "A\tDAZL\t\n", Some("grp=RG1=B"), &dir).unwrap().0.iter().map(|g| g.family.as_str()).collect::<Vec<_>>(), ["B", "B", "A"]);
        assert!(read_annot(&p, Some("X"), YAG, None, &dir).unwrap().0.is_empty());
        assert!(read_annot(&p, None, "A\t(\t\n", None, &dir).is_err());
    }

    #[test]
    fn gene_positions_carried_along_an_alignment() {
        let mut f = ["g", "20", "0", "20", "+", "h", "100", "50", "67", "19", "20", "60", "cs:Z::5*ag:4-ttt:10"];
        let b = aligned(&f).unwrap();
        assert_eq!([0, 5, 9, 10, 19, 20].map(|p| project(&b, true, p)), [Some(50), Some(55), Some(59), Some(63), Some(72), None]);
        f[4] = "-";
        let b = aligned(&f).unwrap();
        assert_eq!([19, 0].map(|p| project(&b, false, p)), [Some(50), Some(72)]);
    }

    #[test]
    fn a_read_sits_on_the_gene_with_most_exon_bases() {
        let g = |id: &str, ex: &[Iv]| Gene { id: id.into(), family: "F".into(), chrom: "c".into(), strand: "+".into(), ex: ex.to_vec() };
        let genes = [g("a", &[(0, 100), (200, 300)]), g("b", &[(0, 100), (200, 300)]), g("c", &[(0, 140)])];
        let idx = index(genes.iter());
        let at = |b: &[Iv]| gene_at(&idx, "c", b).map(|g| g.id.as_str());
        assert_eq!((at(&[(50, 100), (200, 250)]), at(&[(20, 140)]), at(&[(251, 300)]), at(&[])), (Some("a"), Some("c"), None, None));
    }
}
