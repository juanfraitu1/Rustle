//! `family-expression`: expression of gene families, every read counted ONCE, at the finest level at which its place is known
//! (row 2587; tools/family_expression.py until 2026-12-24). Reads the products of stage `copies` (PREFIX.copies.{copies.tsv,
//! ties.tsv.gz, ties.tsv.gz.placed.tsv, read_class.tsv.gz}); no pass over the BAM. Column `level`:
//!   family     all reads of the family
//!   group      loci of the family that are near-identical (one cluster of `cluster-verdict`, spliced sequence >= 0.99
//!              identical); a locus in no cluster is its own group
//!   read_only  with --placed: a sequence the reads carry and the genome lacks (PLACED_i), column `loci` = the locus it was found
//!              at. A copy OR an allele. Its reads (best alignment on it, by >= 1 `ms`) leave the group their genome alignment sits
//!              in and stay in the family. One sequence found at two near-identical loci is ONE row (its first name)
//! The rule is the one of the merged counts (user 2026-12-06): a read belongs to its primary's locus and to every locus where it
//! aligns identically (class `shared`); a contested read stays with its primary. When those places lie in one group the read
//! counts for the group; when they span groups of one family, for the family alone (`unresolved`); when they reach outside the
//! family, nowhere (tallied in `between_families`). A locus without a family row in a cluster with loci of exactly ONE family is
//! counted as a member here (`loci_added`; the family table is not changed).
//!   reads_clear  the part whose near-tied places (within 10 `ms`) ALL lie in the row's own loci: a lower bound (Guitart 2024)
//!   reads_max    reads + unresolved reads that touch the row (group) / + between_families (family): an upper bound
//!   cpm          reads per million reads counted at any locus of the run
//!   share        group: reads / all resolved reads of the family
//! A group of N loci says "one of N": quote `loci_n` with it. Reads include unspliced reads and reads no transcript carries, so
//! the total is not the `reads` of PREFIX.copies.families.tsv.
use super::placed::{fetch, name, scan, tag, Tsv};
use anyhow::{ensure, Context, Result};
use indexmap::IndexMap;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::io::BufRead;
use std::path::Path;

/// (contig, start) a locus id carries: (MC_)DN_CONTIG_START_EXONS, then a tail `rest` accepts; a contig may hold `_` itself
pub(super) fn locus_id(l: &str, rest: impl Fn(&str) -> bool) -> Option<(&str, i64)> {
    let b = l.strip_prefix("MC_").unwrap_or(l).strip_prefix("DN_")?;
    let digits = |s: &str| s.bytes().take_while(u8::is_ascii_digit).count();
    b.rmatch_indices('_').find_map(|(i, _)| {
        let start = &b[i + 1..i + 1 + digits(&b[i + 1..])];
        let tail = b[i + 1 + start.len()..].strip_prefix('_')?;
        let n = digits(tail);
        if i == 0 || n == 0 || !rest(&tail[n..]) {
            return None;
        }
        Some((&b[..i], start.parse().ok()?))
    })
}

/// The family table PREFIX.copies.copies.tsv: the family of a locus.
pub(super) struct Families {
    id: HashMap<String, String>,
    spans: HashMap<String, Vec<(i64, i64, String)>>,
}

impl Families {
    pub fn read(path: &str) -> Result<Families> {
        let t = Tsv::read(path)?;
        let (g, f, c, s, e) = (t.col("gene_id")?, t.col("family_id")?, t.col("chrom")?, t.col("start")?, t.col("end")?);
        let mut out = Families { id: HashMap::new(), spans: HashMap::new() };
        for r in &t.rows {
            out.id.insert(r[g].clone(), r[f].clone());
            if !r[c].is_empty() {
                out.spans.entry(r[c].clone()).or_default().push((rustle::int(&r[s])?, rustle::int(&r[e])?, r[f].clone()));
            }
        }
        Ok(out)
    }
    /// by id, else by the start the id carries inside ONE family's member spans: the table lists a member under one locus id, and
    /// a second locus inside its span is the same member (audit 2026-12-08)
    pub fn of(&self, l: &str, rest: impl Fn(&str) -> bool) -> Option<&str> {
        if let Some(f) = self.id.get(l) {
            return Some(f);
        }
        let (c, p) = locus_id(l, rest)?;
        let mut hit = self.spans.get(c)?.iter().filter(|(a, b, _)| *a <= p && p <= *b).map(|x| x.2.as_str());
        let f = hit.next()?;
        hit.all(|x| x == f).then_some(f)
    }
}

/// Which family and group a locus (or a read-only sequence) belongs to.
pub(super) struct Units {
    fam: Families,
    cluster: HashMap<String, String>,
    added: HashMap<String, String>,
    /// read-only sequence -> the locus it was found at
    at: IndexMap<String, String>,
}

impl Units {
    fn new(fam: Families, cluster: HashMap<String, String>) -> Units {
        let mut u = Units { fam, cluster, added: HashMap::new(), at: IndexMap::new() };
        // a no-family locus joins the family of its cluster when the cluster holds loci of exactly one family
        let mut fams: HashMap<&str, BTreeSet<&str>> = HashMap::new();
        for (l, c) in &u.cluster {
            fams.entry(c).or_default().extend(u.family(l));
        }
        let new = u.cluster.iter().filter(|(l, c)| u.family(l).is_none() && fams[c.as_str()].len() == 1);
        u.added = new.map(|(l, c)| (l.clone(), fams[c.as_str()].first().unwrap().to_string())).collect();
        u
    }
    fn family(&self, l: &str) -> Option<&str> {
        let l = self.at.get(l).map_or(l, String::as_str);
        self.added.get(l).map(String::as_str).or_else(|| self.fam.of(l, |r| r.is_empty() || (r.len() > 1 && r.starts_with('.'))))
    }
    /// a cluster can hold loci of two families: a group never crosses a family
    fn group<'a>(&'a self, l: &'a str) -> (Option<&'a str>, &'a str) {
        (self.family(l), self.cluster.get(l).map_or(l, String::as_str))
    }
}

#[derive(Default, Clone, Copy, PartialEq, Debug)]
pub(super) struct Tally {
    pub reads: i64,
    clear: i64,
    unresolved: i64,
    between: i64,
}

/// A read's own loci (the primary's and the identical ones), and the other near-tied ones (`None` = not known).
type Placed = (BTreeSet<String>, Option<Vec<String>>);

pub(super) struct Reads {
    /// reads with one place, per locus
    alone: HashMap<String, i64>,
    named: HashMap<String, Placed>,
}

#[derive(Default)]
pub(super) struct Counts {
    pub families: HashMap<String, Tally>,
    /// (family, group) -> counts, loci seen
    pub groups: HashMap<(String, String), (Tally, BTreeSet<String>)>,
    pub total: i64,
}

pub(super) fn count(r: &Reads, u: &Units) -> Counts {
    let mut c = Counts::default();
    let mut add = |home: &BTreeSet<String>, other: Option<&[String]>, n: i64| {
        c.total += n;
        let own = |(f, g): (Option<&str>, &str)| f.map(|f| (f.to_string(), g.to_string()));
        for l in home {
            if let Some(k) = own(u.group(l)) {
                c.groups.entry(k).or_default().1.insert(l.clone());
            }
        }
        let fs: BTreeSet<Option<&str>> = home.iter().map(|l| u.family(l)).collect();
        if fs.len() > 1 {
            fs.iter().flatten().for_each(|f| c.families.entry(f.to_string()).or_default().between += n);
            return;
        }
        let Some(Some(f)) = fs.first() else { return };
        let gs: BTreeSet<_> = home.iter().map(|l| u.group(l)).collect();
        let t = c.families.entry(f.to_string()).or_default();
        t.reads += n;
        t.clear += if other.is_some_and(|o| o.iter().all(|l| u.family(l) == Some(f))) { n } else { 0 };
        t.unresolved += if gs.len() > 1 { n } else { 0 };
        for g in &gs {
            let t = &mut c.groups.entry(own(*g).unwrap()).or_default().0;
            if gs.len() > 1 {
                t.unresolved += n;
            } else {
                t.reads += n;
                t.clear += if other.is_some_and(|o| o.iter().all(|l| u.group(l) == *g)) { n } else { 0 };
            }
        }
    };
    r.alone.iter().for_each(|(l, n)| add(&BTreeSet::from([l.clone()]), Some(&[]), *n));
    r.named.values().for_each(|(home, other)| add(home, other.as_deref(), 1));
    c
}

/// {read: locus of its primary (None = no locus there)} for the reads of `want` in the regions of `bed`, by the tie table's rule
fn primary_loci(gtf: &str, bam: &str, bed: &str, want: &HashMap<String, (String, i64)>) -> Result<HashMap<String, Option<String>>> {
    let loci = super::load_loci(gtf)?;
    let by_junctions = std::env::var("RUSTLE_LOCUS_BY_JUNCTIONS").map_or(true, |v| v != "0");
    let text = rustle::read_text(bed)?;
    let mut out = HashMap::new();
    for l in text.lines().collect::<BTreeSet<_>>() {
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() > 2, "{bed}: not a BED line: {l}");
        fetch(bam, f[0], rustle::int(f[1])?, rustle::int(f[2])?, |r, a| {
            if a.secondary() || a.skip() {
                return Ok(());
            }
            let q = name(r);
            if want.contains_key(&q) && !out.contains_key(&q) {
                let g = super::parse(r)?.map_or(super::OUTSIDE, |x| super::locus_of(&loci, f[0], &x, by_junctions));
                out.insert(q, (g != super::OUTSIDE).then(|| loci.name(g).to_string()));
            }
            Ok(())
        })?;
    }
    Ok(out)
}

/// The number i of a sequence PREFIX_i = its row in the calls table.
pub(super) fn call_row(contig: &str) -> Result<usize> {
    contig.split('_').nth(1).and_then(|x| x.parse().ok()).with_context(|| format!("{contig}: not a name like PLACED_3"))
}

/// {contig: first contig of its sequence}: contigs whose clusters share >= half of the smaller one's reads are one sequence
fn twins(calls: &[&str], contigs: &[&str]) -> Result<HashMap<String, String>> {
    let reads: Vec<HashSet<&str>> = contigs.iter().map(|c| Ok(calls.get(call_row(c)?).with_context(|| format!("{c}: no such call"))?.split(',').collect())).collect::<Result<_>>()?;
    let mut up: Vec<usize> = (0..contigs.len()).collect();
    for b in 0..contigs.len() {
        for a in 0..b {
            let both = reads[a].intersection(&reads[b]).count();
            if both > 0 && 2 * both >= reads[a].len().min(reads[b].len()) {
                let (x, y) = (rustle::uf_find(&mut up, a), rustle::uf_find(&mut up, b));
                up[x.max(y)] = x.min(y);
            }
        }
    }
    Ok((0..contigs.len()).map(|i| (contigs[i].to_string(), contigs[rustle::uf_find(&mut up, i)].to_string())).collect())
}

/// {read: (sequence, lead)} over the realigned reads: best `ms` on a sequence, its twins counted as one, minus the best elsewhere
fn leads(bam: &str, one: &HashMap<String, String>) -> Result<HashMap<String, (String, i64)>> {
    let mut best: HashMap<String, HashMap<&str, i64>> = HashMap::new();
    scan(bam, |names, id, r| {
        let (Some(id), 0, Some(ms)) = (id, r.flags().bits() & 0x804, tag(r, b"ms")?) else { return Ok(()) };
        let e = best.entry(name(r)).or_default().entry(one.get(&names[id]).map_or(".", String::as_str)).or_insert(0);
        *e = ms.max(*e);
        Ok(())
    })?;
    let mut out = HashMap::new();
    for (q, d) in best {
        let mut v: Vec<(i64, &str)> = d.into_iter().map(|(k, m)| (m, k)).collect();
        v.sort_unstable_by(|a, b| b.cmp(a)); // two best sequences at one score give a lead of 0: dropped
        let lead = v[0].0 - v.get(1).map_or(0, |x| x.0);
        if v[0].1 != "." && lead > 0 {
            out.insert(q, (v[0].1.to_string(), lead));
        }
    }
    Ok(out)
}

/// the reads that fit a read-only sequence better than the genome leave their genome locus
fn move_placed(r: &mut Reads, home: HashMap<String, Option<String>>, on: &HashMap<String, (String, i64)>) -> Result<()> {
    for (q, l) in home {
        let (c, lead) = &on[&q];
        if let (false, Some(l)) = (r.named.contains_key(&q), l) {
            *r.alone.get_mut(&l).with_context(|| format!("read {q} sits alone at {l}, which holds no such read"))? -= 1;
        }
        r.named.insert(q, (BTreeSet::from([c.clone()]), (*lead >= 10).then(Vec::new)));
    }
    Ok(())
}

/// The files of one count; a sample's own tables on the loci of a pooled run take the shared ones from there (family-compare).
pub(super) struct Input<'a> {
    pub ties: String,
    pub classes: String,
    pub copies: String,
    pub clusters: String,
    /// PREFIX.placed, the assembly the reads were placed on, the BAM
    pub placed: Option<(&'a str, String, &'a str)>,
}

/// -> the reads, the units, {read-only sequence: the loci it was found at}
pub(super) fn load(i: &Input) -> Result<(Reads, Units, IndexMap<String, String>)> {
    let t = Tsv::read(&i.clusters)?;
    let (l, c) = (t.col("locus")?, t.col("cluster")?);
    let mut u = Units::new(Families::read(&i.copies)?, t.rows.iter().map(|r| (r[l].clone(), r[c].clone())).collect());
    let mut r = Reads { alone: HashMap::new(), named: HashMap::new() };
    let t = Tsv::read(&format!("{}.placed.tsv", i.ties))?;
    let (l, n) = (t.col("locus")?, t.col("reads_placed_alone")?);
    for x in t.rows.iter().filter(|x| x[l] != "outside") {
        r.alone.insert(x[l].clone(), rustle::int(&x[n])?);
    }
    let t = Tsv::read(&i.classes)?;
    let (q, k, p, same, diff) = (t.col("read")?, t.col("class")?, t.col("primary_locus")?, t.col("identical_loci")?, t.col("different_loci")?);
    let split = |s: &str| -> Vec<String> { if matches!(s, "." | "") { vec![] } else { s.split(',').map(String::from).collect() } };
    // class `clear`: listed for its placed sequence only: it has one place and is in `alone`
    for x in t.rows.iter().filter(|x| x[k] != "clear") {
        let mut home: BTreeSet<String> = split(&x[same]).into_iter().collect();
        home.insert(x[p].clone());
        r.named.insert(x[q].clone(), (home, Some(split(&x[diff]))));
    }
    // reads of the tie table without a class (a place on no locus): at the primary's locus, never `clear`
    for l in rustle::open_text(&i.ties)?.lines() {
        let l = l?;
        if l.starts_with('#') || l.starts_with("read\t") {
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() == 5, "{}: not a line of a tie table: {l}", i.ties);
        if f[4] == "1" && f[1] != "outside" && !r.named.contains_key(f[0]) {
            r.named.insert(f[0].to_string(), (BTreeSet::from([f[1].to_string()]), None));
        }
    }
    let mut near: IndexMap<String, String> = IndexMap::new();
    if let Some((p, gtf, bam)) = &i.placed {
        let t = Tsv::read(&format!("{p}.tsv"))?;
        let (c, l) = (t.col("contig")?, t.col("locus")?);
        u.at = t.rows.iter().map(|r| (r[c].clone(), r[l].clone())).collect();
        let t = Tsv::read(&format!("{p}.calls.tsv"))?;
        let k = t.col("read_names")?;
        let one = twins(&t.rows.iter().map(|r| r[k].as_str()).collect::<Vec<_>>(), &u.at.keys().map(String::as_str).collect::<Vec<_>>())?;
        let t = Tsv::read(&format!("{p}.reads.tsv.gz"))?;
        let (q, c, m) = (t.col("read")?, t.col("contig")?, t.col("ms_lead")?);
        let mut on: HashMap<String, (String, i64)> = HashMap::new();
        for x in &t.rows {
            let lead = rustle::int(&x[m])?;
            if lead > 0 {
                on.insert(x[q].clone(), (x[c].clone(), lead));
            }
        }
        // twins tie with each other, so the table's leads are 0 there: measured again
        let twin: HashSet<&str> = one.iter().filter(|(c, o)| c != o).map(|x| x.1.as_str()).collect();
        if !twin.is_empty() {
            on.retain(|_, v| one.get(&v.0).is_none_or(|o| !twin.contains(o.as_str())));
            on.extend(leads(&format!("{p}.bam"), &one)?.into_iter().filter(|(_, v)| twin.contains(v.0.as_str())));
        }
        let home = primary_loci(gtf, bam, &format!("{p}.d/contigs.bed"), &on)?;
        move_placed(&mut r, home, &on)?;
        for (c, l) in &u.at {
            let e: &mut String = near.entry(one[c].clone()).or_default();
            *e += &format!("{}{l}", if e.is_empty() { "" } else { "," });
        }
    }
    Ok((r, u, near))
}

fn table(c: &Counts, u: &Units, near: &IndexMap<String, String>) -> String {
    let mut by: HashMap<&str, Vec<(&str, &Tally, &BTreeSet<String>)>> = HashMap::new();
    c.groups.iter().for_each(|((f, g), (t, l))| by.entry(f).or_default().push((g, t, l)));
    let cpm = |n: i64| if c.total != 0 { format!("{:.2}", 1e6 * n as f64 / c.total as f64) } else { "0.00".into() };
    let added = |l: &BTreeSet<String>| l.iter().filter(|l| u.added.contains_key(*l)).count();
    let mut out = String::from("family_id\tlevel\tgroup\tloci_n\tloci_added\treads\treads_clear\treads_max\tunresolved\tbetween_families\tcpm\tshare\tloci\n");
    let mut fams: Vec<(&String, &Tally)> = c.families.iter().collect();
    fams.sort_unstable_by_key(|(f, t)| (-t.reads, *f));
    for (f, t) in fams {
        let mut gs = by.remove(f.as_str()).unwrap_or_default();
        gs.sort_unstable_by_key(|(g, t, _)| (-t.reads, *g));
        let done: i64 = gs.iter().map(|g| g.1.reads).sum();
        let loci: usize = gs.iter().map(|g| g.2.iter().filter(|l| !near.contains_key(*l)).count()).sum();
        out += &format!(
            "{f}\tfamily\t.\t{loci}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t.\t.\n",
            gs.iter().map(|g| added(g.2)).sum::<usize>(), t.reads, t.clear, t.reads + t.between, t.unresolved, t.between, cpm(t.reads)
        );
        let mut i = 0;
        for (g, t, l) in gs {
            let share = if done != 0 { format!("{:.4}", t.reads as f64 / done as f64) } else { ".".into() };
            let (what, n, loci) = match near.get(g) {
                Some(at) => (format!("read_only\t{g}"), 0, at.clone()),
                None => {
                    i += 1;
                    (format!("group\t{f}.G{i}"), l.len(), l.iter().map(String::as_str).collect::<Vec<_>>().join(","))
                }
            };
            out += &format!("{f}\t{what}\t{n}\t{}\t{}\t{}\t{}\t{}\t.\t{}\t{share}\t{loci}\n", added(l), t.reads, t.clear, t.reads + t.unresolved, t.unresolved, cpm(t.reads));
        }
    }
    out
}

pub(super) fn family_expression(prefix: &str, clusters: Option<String>, placed: Option<&str>, bam: Option<&str>, out: Option<String>) -> Result<()> {
    let p = |x: &str| format!("{prefix}.copies.{x}");
    let i = Input {
        ties: p("ties.tsv.gz"),
        classes: p("read_class.tsv.gz"),
        copies: p("copies.tsv"),
        clusters: clusters.unwrap_or_else(|| p("cluster_loci.tsv")),
        placed: match placed {
            Some(x) => Some((x, format!("{prefix}.multicopy.gtf"), bam.context("family_expression: --placed needs --bam")?)),
            None => None,
        },
    };
    for f in [&i.copies, &i.ties, &format!("{}.placed.tsv", i.ties), &i.classes, &i.clusters] {
        ensure!(Path::new(f).exists(), "family_expression: missing {f}{}", if *f == i.clusters { " (run stage copies with RUSTLE_COPIES_CLUSTERS=1)" } else { "" });
    }
    let out = out.unwrap_or_else(|| p("family_expression.tsv"));
    let (r, u, near) = load(&i)?;
    let c = count(&r, &u);
    rustle::put_file(&out, &table(&c, &u, &near))?;
    let sum = |f: fn(&Tally) -> i64| c.families.values().map(f).sum::<i64>();
    let (n, un) = (sum(|t| t.reads), sum(|t| t.unresolved));
    println!(
        "family_expression: {} families, {n} of {} reads; {} resolved to a group ({:.3}), {un} to the family only, {} tallies between families -> {out}",
        c.families.len(), c.total, n - un, if n != 0 { (n - un) as f64 / n as f64 } else { 0.0 }, sum(|t| t.between)
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn set(l: &[&str]) -> BTreeSet<String> {
        l.iter().map(|x| x.to_string()).collect()
    }
    fn units(fam: &[(&str, &str)], cluster: &[(&str, &str)]) -> Units {
        let m = |v: &[(&str, &str)]| v.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect::<HashMap<_, _>>();
        Units::new(Families { id: m(fam), spans: HashMap::new() }, m(cluster))
    }
    fn columns(t: &str, k: &[usize]) -> Vec<String> {
        t.lines().skip(1).map(|l| l.split('\t').collect::<Vec<_>>()).map(|f| k.iter().map(|i| f[*i]).collect::<Vec<_>>().join(" ")).collect()
    }

    #[test]
    fn a_read_counts_once_at_the_finest_level() {
        let u = units(&[("a", "F"), ("b", "F"), ("c", "F"), ("x", "H")], &[("a", "C"), ("b", "C")]);
        let named = [
            (set(&["a", "b"]), Some(vec![])),               // identical at two loci of one group: the group's, clear
            (set(&["a"]), Some(vec!["c".to_string()])),     // contested across groups: the primary's group, not clear; clear for the family
            (set(&["b", "c"]), Some(vec![])),               // identical across groups: the family's alone
            (set(&["c", "x"]), Some(vec![])),               // identical across families: nobody's
            (set(&["c"]), None),                            // not classed: counted, not clear
            (set(&["z"]), Some(vec![])),                    // no family: the total only
        ];
        let r = Reads { alone: [("a", 5), ("c", 2), ("z", 1)].map(|(l, n)| (l.to_string(), n)).into(), named: named.into_iter().enumerate().map(|(i, v)| (i.to_string(), v)).collect() };
        let c = count(&r, &u);
        assert_eq!(c.total, 14);
        assert_eq!(c.families["F"], Tally { reads: 11, clear: 10, unresolved: 1, between: 1 });
        assert_eq!(c.families["H"], Tally { between: 1, ..Default::default() });
        let g = |n: &str| c.groups[&("F".to_string(), n.to_string())].0;
        assert_eq!((g("C").reads, g("C").clear, g("C").unresolved, g("c").reads, g("c").clear), (7, 6, 1, 3, 2));
        let t = table(&c, &u, &IndexMap::new());
        assert_eq!(columns(&t, &[5]), ["11", "7", "3", "0", "0"]);
        assert!(t.lines().all(|l| l.split('\t').count() == 13));
    }

    #[test]
    fn a_locus_joins_by_cluster_or_by_place() {
        let u = units(&[("a", "F"), ("x", "H"), ("y", "F")], &[("a", "C1"), ("n", "C1"), ("x", "C2"), ("y", "C2"), ("m", "C2"), ("k", "C3")]);
        assert_eq!((u.family("n"), u.family("m"), u.family("k"), u.family("x")), (Some("F"), None, None, Some("H"))); // two families in C2: nobody joins
        let f = Families { id: HashMap::from([("DN_chr1_100_3".into(), "F".into())]), spans: HashMap::from([("chr1".into(), vec![(90, 500, "F".into())])]) };
        let any = |r: &str| r.is_empty() || (r.len() > 1 && r.starts_with('.'));
        assert_eq!((f.of("MC_DN_chr1_200_2", any), f.of("DN_chr1_300_2.fus1", any), f.of("DN_chr1_900_2", any), f.of("DN_chr1_200_2x", any)), (Some("F"), Some("F"), None, None));
        assert_eq!(locus_id("DN_c_7_1_20_3.fus1", |_| true), Some(("c_7_1", 20))); // a contig name with underscores
        assert_eq!(locus_id("DN_20_3", |_| true), None);
    }

    #[test]
    fn reads_of_a_read_only_sequence_leave_their_group() {
        // two reads of a read-only sequence: one was placed alone at a, one tied; both leave the genome groups, the family total stays
        let mut r = Reads { alone: HashMap::from([("a".into(), 5)]), named: HashMap::from([("r1".into(), (set(&["a", "c"]), Some(vec![]))), ("r2".into(), (set(&["c"]), Some(vec![])))]) };
        let on = [("r0", 30), ("r1", 4), ("r9", 12)].map(|(q, l)| (q.to_string(), ("P".to_string(), l))).into();
        move_placed(&mut r, [("r0", Some("a")), ("r1", Some("a")), ("r9", None)].map(|(q, l)| (q.to_string(), l.map(String::from))).into(), &on).unwrap();
        assert_eq!((r.alone["a"], &r.named["r0"], &r.named["r1"]), (4, &(set(&["P"]), Some(vec![])), &(set(&["P"]), None)));
        let mut u = units(&[("a", "F"), ("c", "F")], &[]);
        let near = IndexMap::from([("P".to_string(), "a".to_string())]);
        u.at = near.clone();
        let t = table(&count(&r, &u), &u, &near);
        assert_eq!(columns(&t, &[1, 2, 3, 5, 12]), ["family . 2 8 .", "group F.G1 1 4 a", "read_only P 0 3 a", "group F.G2 1 1 c"]);
        let one = twins(&["a,b,c", "a,b", "c,d,e"], &["P_0", "P_1", "P_2"]).unwrap();
        assert_eq!((one["P_0"].as_str(), one["P_1"].as_str(), one["P_2"].as_str()), ("P_0", "P_0", "P_2"));
    }

    /// a read class `clear` (written after stage `placed`) must not be counted a second time
    #[test]
    fn a_clear_read_is_not_counted_twice() {
        let d = tempfile::tempdir().unwrap();
        let x = d.path().join("x").display().to_string();
        for (n, t) in [
            ("copies.tsv", "gene_id\tfamily_id\tchrom\tstart\tend\na\tF\tc\t1\t9\nb\tF\tc\t20\t30\n"),
            ("cluster_loci.tsv", "locus\tcluster\n"),
            ("ties.tsv.gz.placed.tsv", "locus\treads_placed_alone\na\t3\noutside\t2\n"),
            ("ties.tsv.gz", "#x\nread\tlocus\tgap\tbest_ms\tprimary\nt\ta\t0\t9\t1\nt\tb\t0\t9\t0\nu\tb\t0\t9\t1\n"),
            ("read_class.tsv.gz", "read\tclass\tprimary_locus\tidentical_loci\tdifferent_loci\tplaced_sequence\nt\tshared\ta\tb\t.\t.\nk\tclear\ta\t.\t.\tP\n"),
        ] {
            let mut z = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
            std::io::Write::write_all(&mut z, t.as_bytes()).unwrap();
            std::fs::write(format!("{x}.copies.{n}"), if n.ends_with(".gz") { z.finish().unwrap() } else { t.into() }).unwrap();
        }
        family_expression(&x, None, None, None, None).unwrap();
        let t = std::fs::read_to_string(format!("{x}.copies.family_expression.tsv")).unwrap();
        assert_eq!(columns(&t, &[0, 1, 5, 8, 10]), ["F family 5 1 1000000.00", "F group 3 1 600000.00", "F group 1 1 200000.00"]);
        assert!(family_expression(&format!("{x}y"), None, None, None, None).unwrap_err().to_string().contains("missing"));
    }
}
