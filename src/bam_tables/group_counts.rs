//! `bam_tables group-counts`: reads per group of near-identical copies (stage copies, default; rows 2613 / 2615).
//! A group = members of one family whose transcripts are linked at >= --identity over >= --cover of the shorter. Every primary
//! alignment counts once, for the group of the member that holds >= half of its aligned bases. Needs only the genome's own copies:
//! no annotation, no panel. With --expressed: per copy the reads that lead by >= 10 `ms` over every other place, and the copies
//! with >= --min-clear of them. That is evidence that the copy is expressed, never its amount: most near-identical copies have none.
use super::{int, lines, locus_of, parse, Loci, BAND, OUTSIDE};
use anyhow::{bail, Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use rustle::copy_align::{align_copies, locus_base, pairs};
use std::collections::{HashMap, HashSet};
use std::io::BufRead as _;

pub struct Args<'a> {
    pub copies: &'a str,
    pub fasta: &'a str,
    pub bam: &'a str,
    pub out: &'a str,
    pub cover: f64,
    pub identity: f64,
    pub expressed: Option<&'a str>,
    pub min_clear: u64,
    pub threads: usize,
}

/// The reads of a tie table with a rival less than 10 below their primary (a second record on the primary's locus is no rival).
fn not_clear(ties: &str) -> Result<HashSet<Vec<u8>>> {
    let mut gap: HashMap<Vec<u8>, (i64, i64)> = HashMap::new(); // the primary's gap, the best rival's
    for l in lines(ties)?.lines() {
        let l = l?;
        if l.starts_with('#') || l.starts_with("read\t") {
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        anyhow::ensure!(f.len() >= 5, "{ties}: a line with fewer than five fields: {l}");
        let (g, e) = (int(f[2])?, gap.entry(f[0].as_bytes().to_vec()).or_insert((0, i64::MAX)));
        if f[4] == "1" { e.0 = e.0.max(g) } else { e.1 = e.1.min(g) }
    }
    Ok(gap.into_iter().filter(|(_, (p, r))| *r != i64::MAX && r - p < BAND).map(|x| x.0).collect())
}

/// member -> group, by the member's place in the table: the pieces of a locus and the linked members share one
fn groups(members: &IndexMap<String, String>, links: &[(&str, &str)]) -> Vec<usize> {
    let mut p: Vec<usize> = (0..members.len()).collect();
    let mut first: HashMap<(&str, &str), usize> = HashMap::new(); // pieces of a locus that lie in two families stay apart
    for (i, (g, f)) in members.iter().enumerate() {
        let j = *first.entry((f, locus_base(g))).or_insert(i);
        rustle::uf_union(&mut p, i, j);
    }
    for (a, b) in links {
        rustle::uf_union(&mut p, members.get_index_of(*a).unwrap(), members.get_index_of(*b).unwrap());
    }
    (0..p.len()).map(|i| rustle::uf_find(&mut p, i)).collect()
}

/// member -> (primary reads, those that lead by >= 10)
fn count(a: &Args, loci: &Loci, near: Option<&HashSet<Vec<u8>>>) -> Result<Vec<(u64, u64)>> {
    let mut exons: Vec<Vec<(i64, i64)>> = vec![Vec::new(); loci.names.len()];
    let mut spans: IndexMap<&str, Vec<(i64, i64)>> = IndexMap::new();
    for (c, m) in &loci.gex {
        for x in m.values().flat_map(|v| &v.0) {
            exons[x.2 as usize].push((x.0, x.1));
            spans.entry(c).or_default().push((x.0 - 1, x.1));
        }
    }
    exons.iter_mut().for_each(|e| { e.sort_unstable(); e.dedup() }); // a member without a strand is listed on both
    // the exons with less than 1 Mb between them are read as one region, in pieces of 5 Mb; a region's first piece also takes the
    // records that start before it
    let mut pieces: Vec<(&str, i64, i64, bool)> = Vec::new();
    for (c, iv) in spans {
        for (s, e) in rustle::merge_ivs(iv.into_iter().map(|(s, e)| (s, e + 1_000_000)).collect()) {
            let e = e - 1_000_000;
            pieces.extend((s..e).step_by(5_000_000).map(|x| (c, x, e.min(x + 5_000_000), x == s)));
        }
    }
    let one = |&(c, lo, hi, head): &(&str, i64, i64, bool)| -> Result<HashMap<u32, (u64, u64)>> {
        let mut n: HashMap<u32, (u64, u64)> = HashMap::new();
        rustle::bam::records_before(a.bam, c, lo as u64, if head { 0 } else { lo as u64 }, hi as u64, |rec, _| {
            if rec.flags().is_secondary() {
                return Ok(());
            }
            let Some(r) = parse(rec)? else { return Ok(()) };
            let g = locus_of(loci, c, &r, false);
            if g == OUTSIDE {
                return Ok(());
            }
            let held: i64 = r.blocks.iter().flat_map(|b| exons[g as usize].iter().map(move |e| (b.1.min(e.1) - b.0.max(e.0) + 1).max(0))).sum();
            if 2 * held >= r.blocks.iter().map(|b| b.1 - b.0 + 1).sum() {
                let e = n.entry(g).or_default();
                e.0 += 1;
                e.1 += near.is_some_and(|s| !s.contains(rec.name().map(|x| -> &[u8] { x.as_ref() }).unwrap_or(b""))) as u64;
            }
            Ok(())
        })?;
        Ok(n)
    };
    let parts: Vec<_> = rustle::pool(a.threads)?.install(|| pieces.par_iter().map(one).collect::<Result<_>>())?;
    let mut all = vec![(0, 0); loci.names.len()];
    for (g, (n, c)) in parts.into_iter().flatten() {
        let e: &mut (u64, u64) = &mut all[g as usize];
        *e = (e.0 + n, e.1 + c);
    }
    Ok(all)
}

pub fn group_counts(a: &Args) -> Result<()> {
    let text = rustle::read_text(a.copies)?;
    let mut rows = text.lines().map(|l| l.split('\t').collect::<Vec<&str>>());
    let head = rows.next().context("an empty copy table")?;
    let col = |n: &str| head.iter().position(|c| *c == n).with_context(|| format!("{} has no column {n}", a.copies));
    let (gene, family, idx, chrom, strand, exons) = (col("gene_id")?, col("family_id")?, col("copy_idx")?, col("chrom")?, col("strand")?, col("exons")?);
    let mut members: IndexMap<String, String> = IndexMap::new();
    let mut tx: HashMap<String, &str> = HashMap::new();
    let mut gex: HashMap<String, HashMap<String, (Vec<(i64, i64, u32)>, Vec<i64>, i64)>> = HashMap::new();
    for r in rows {
        if r.len() != head.len() {
            bail!("{}: a row of {} fields: {}", a.copies, r.len(), r.join("\t"));
        }
        let (g, new) = members.insert_full(r[gene].to_string(), r[family].to_string());
        if new.is_some() {
            bail!("{}: {} is listed twice", a.copies, r[gene]);
        }
        tx.insert(format!("{}|{}", r[family], r[idx]), r[gene]);
        for e in r[exons].split(',') {
            let (s, e) = e.split_once('-').with_context(|| format!("{}: exons {}", a.copies, r[exons]))?;
            for st in if matches!(r[strand], "+" | "-") { vec![r[strand]] } else { vec!["+", "-"] } {
                gex.entry(r[chrom].to_string()).or_default().entry(st.to_string()).or_default().0.push((int(s)? + 1, int(e)?, g as u32)); // the table's starts are 0-based
            }
        }
    }
    let names: Vec<String> = members.keys().cloned().collect();
    for v in gex.values_mut().flat_map(|m| m.values_mut()) {
        v.0.sort_unstable_by(|x, y| (x.0, x.1, &names[x.2 as usize]).cmp(&(y.0, y.1, &names[y.2 as usize])));
        v.1 = v.0.iter().map(|x| x.0).collect();
        v.2 = v.0.iter().map(|x| x.1 - x.0).max().unwrap_or(0);
    }
    let loci = Loci { junc: vec![HashSet::new(); names.len()], names, gex };
    let near = a.expressed.map(not_clear).transpose()?;
    let mm = align_copies(a.fasta, a.threads)?.wait_with_output().context("wait for minimap2")?;
    if !mm.status.success() {
        let e = String::from_utf8_lossy(&mm.stderr);
        bail!("minimap2 failed ({}): {}", mm.status, e.lines().last().unwrap_or(""));
    }
    let paf = String::from_utf8(mm.stdout).context("minimap2 output is not UTF-8")?;
    let links: Vec<(&str, &str)> = pairs(&paf, &members, &tx, a.cover, a.identity)?.iter().map(|p| (p.a, p.b)).collect();
    let group = groups(&members, &links);
    let n = count(a, &loci, near.as_ref())?;
    // groups in the order of the table; per group its loci (the pieces of one locus together)
    let mut table: IndexMap<usize, IndexMap<&str, (u64, u64)>> = IndexMap::new();
    let mut family_reads: HashMap<&str, u64> = HashMap::new();
    for (i, (g, f)) in members.iter().enumerate() {
        let e = table.entry(group[i]).or_default().entry(locus_base(g)).or_default();
        *e = (e.0 + n[i].0, e.1 + n[i].1);
        *family_reads.entry(f).or_default() += n[i].0;
    }
    let mut nth: HashMap<&str, usize> = HashMap::new();
    let mut o = String::from("family_id\tgroup\tcopies\treads\tfamily_reads\tshare\tloci");
    o += if near.is_some() { "\tclear_reads\texpressed\n" } else { "\n" };
    let (mut several, mut shown, mut total) = (0, 0, 0);
    for (i, l) in &table {
        let f = members[*i].as_str();
        let k = nth.entry(f).or_default();
        *k += 1;
        let (reads, all) = (l.values().map(|x| x.0).sum::<u64>(), family_reads[f]);
        (several, total) = (several + (l.len() > 1) as usize, total + reads);
        let join = |v: Vec<String>| if v.is_empty() { ".".to_string() } else { v.join(",") };
        let share = if all == 0 { ".".to_string() } else { format!("{:.4}", reads as f64 / all as f64) };
        o += &format!("{f}\t{f}.G{k}\t{}\t{reads}\t{all}\t{share}\t{}", l.len(), join(l.keys().map(|x| x.to_string()).collect()));
        if near.is_some() {
            let e: Vec<String> = l.iter().filter(|x| x.1 .1 >= a.min_clear).map(|x| x.0.to_string()).collect();
            shown += e.len();
            o += &format!("\t{}\t{}", join(l.values().map(|x| x.1.to_string()).collect()), join(e));
        }
        o.push('\n');
    }
    rustle::put_file(a.out, &o)?;
    let e = if near.is_some() { format!("; {shown} copies with >= {} reads that lead by >= 10", a.min_clear) } else { String::new() };
    println!("group_counts: {total} reads in {} groups of {} families, {several} groups of several copies{e} -> {}", table.len(), nth.len(), a.out);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn groups_join_links_and_pieces() {
        let m: IndexMap<String, String> = ["A", "B", "C.p1", "C.p2", "D", "C.p3"].iter().map(|g| (g.to_string(), if *g == "C.p3" { "f2" } else { "f" }.to_string())).collect();
        let g = groups(&m, &[("A", "B"), ("B", "C.p2")]);
        assert!(g[0] == g[1] && g[1] == g[2] && g[2] == g[3] && g[4] != g[0] && g[5] != g[2]); // a piece in another family is not joined
    }

    #[test]
    fn a_lead_of_ten_is_clear_and_nine_is_not() {
        let d = tempfile::tempdir().unwrap();
        let p = d.path().join("t.tsv").to_str().unwrap().to_string();
        // r1 lead 10; r2 lead 9; r3 its other record is on the primary's locus; r4 the primary itself is 8 below, the rival 12; r5 a rival above the primary
        std::fs::write(&p, "#tie_table\nread\tlocus\tgap\tbest_ms\tprimary\nr1\tA\t0\t99\t1\nr1\tB\t10\t99\t0\nr2\tA\t0\t99\t1\nr2\toutside\t9\t99\t0\nr3\tA\t0\t99\t1\nr3\tA\t3\t99\t1\nr4\tA\t8\t99\t1\nr4\tB\t12\t99\t0\nr5\tA\t5\t99\t1\nr5\tB\t0\t99\t0\n").unwrap();
        let n = not_clear(&p).unwrap();
        let mut v: Vec<&str> = n.iter().map(|x| std::str::from_utf8(x).unwrap()).collect();
        v.sort_unstable();
        assert_eq!(v, ["r2", "r4", "r5"]);
    }
}
