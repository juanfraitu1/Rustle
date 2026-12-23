//! tools/locus_sequences.py in Rust, same bytes (register 2570): more expressed sequences than two alleles per locus.
//! Every read of a locus is read (primaries + secondaries exactly tied on ms), the decision of `recurrence` gives the
//! sequences per locus and isoform, sequences sharing reads across loci are one, and a group is flagged when a class
//! holds more sequences than two per locus. The stderr progress lines of the script are not written.
use super::eq_classes::load_meta;
use super::recurrence::{ag_keys, base_at, by_isoform, decide, fold_edited, indel_runs, read_rec, tie_groups, Pat, ReadRec};
use super::{contigs_of, locus_of, parse, Iv, OUTSIDE};
use anyhow::{Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use rustle::genome::IndexedFasta;
use rustle::py_g;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fmt::Write as _;

pub struct Args<'a> {
    pub gtf: &'a str,
    pub bam: &'a str,
    pub tab: &'a str,
    pub fasta: &'a str,
    pub out: &'a str,
    pub min_seq_reads: usize,
    pub alpha: f64,
    pub names: bool,
    pub conflicts: bool,
    pub dump: Option<&'a str>,
    pub threads: usize,
    pub editing: usize,
    pub change: &'a str,
}

/// cands [(cell, reads)], cell = (locus, isoform) -> {cell: (distinct sequences in the cell's class, loci of the class)};
/// two candidates are one sequence when they share >= half of the smaller one's reads; cells holding one sequence are
/// one class
fn count_classes<C: Copy + Eq + std::hash::Hash, L: Copy + Eq + std::hash::Hash>(cands: &[(C, Vec<&[u8]>)], locus: impl Fn(C) -> L) -> HashMap<C, (usize, usize)> {
    use rustle::uf_find as find;
    let mut by: HashMap<&[u8], Vec<usize>> = HashMap::new();
    for (i, (_, rs)) in cands.iter().enumerate() {
        rs.iter().for_each(|q| by.entry(q).or_default().push(i));
    }
    let mut share: HashMap<(usize, usize), usize> = HashMap::new();
    for v in by.values() {
        for (a, i) in v.iter().enumerate() {
            v[a + 1..].iter().for_each(|j| *share.entry((*i, *j)).or_default() += 1);
        }
    }
    let mut p: Vec<usize> = (0..cands.len()).collect();
    for ((i, j), n) in share {
        if 2 * n >= cands[i].1.len().min(cands[j].1.len()) {
            let (a, b) = (find(&mut p, i), find(&mut p, j));
            p[b] = a;
        }
    }
    let mut cell: IndexMap<C, usize> = IndexMap::new();
    cands.iter().for_each(|c| { let n = cell.len(); cell.entry(c.0).or_insert(n); });
    let mut cp: Vec<usize> = (0..cell.len()).collect();
    let mut first: HashMap<usize, usize> = HashMap::new(); // sequence -> its first candidate
    for i in 0..cands.len() {
        let f = *first.entry(find(&mut p, i)).or_insert(i);
        let (a, b) = (find(&mut cp, cell[&cands[f].0]), find(&mut cp, cell[&cands[i].0]));
        cp[b] = a;
    }
    let (mut n, mut loci): (HashMap<usize, usize>, HashMap<usize, HashSet<L>>) = Default::default();
    first.values().for_each(|f| *n.entry(find(&mut cp, cell[&cands[*f].0])).or_default() += 1);
    cands.iter().for_each(|c| { loci.entry(find(&mut cp, cell[&c.0])).or_default().insert(locus(c.0)); });
    cell.keys().map(|c| { let r = find(&mut cp, cell[c]); (*c, (n[&r], loci[&r].len())) }).collect()
}

/// size of the largest set of sequences that pairwise disagree at a site both cover (register 1985)
fn max_conflict(pats: &[&Pat]) -> usize {
    let n = pats.len();
    let clash = |i: usize, j: usize| pats[i].iter().any(|(x, v)| pats[j].binary_search_by_key(x, |e| e.0).is_ok_and(|k| pats[j][k].1 != *v));
    let adj: Vec<Vec<bool>> = (0..n).map(|i| (0..n).map(|j| j != i && clash(i, j)).collect()).collect();
    fn grow(size: usize, cand: &[usize], adj: &[Vec<bool>], best: &mut usize) {
        *best = (*best).max(size);
        if size + cand.len() <= *best {
            return;
        }
        for &v in cand {
            grow(size + 1, &cand.iter().copied().filter(|u| *u > v && adj[v][*u]).collect::<Vec<_>>(), adj, best);
        }
    }
    let mut best = 0;
    grow(0, &(0..n).collect::<Vec<_>>(), &adj, &mut best);
    best
}

/// exons [(start1, end)] -> windows (lo, start0, end) that cover them, joined when closer than gap. A record that starts
/// before lo also lies in the window before and was read there: the caller skips it, so each record comes once.
fn exon_windows(mut ex: Vec<Iv>, gap: i64) -> Vec<(i64, i64, i64)> {
    ex.sort_unstable();
    let mut w: Vec<Iv> = Vec::new();
    for (x, e) in ex {
        match w.last_mut() {
            Some(l) if x - 1 <= l.1 + gap => l.1 = l.1.max(e),
            _ => w.push((x - 1, e)),
        }
    }
    (0..w.len()).map(|i| (if i > 0 { w[i - 1].1 } else { 0 }, w[i].0, w[i].1)).collect()
}

/// one sequence the test keeps: isoform, its reads, the sites it covers, its line of the dump
struct Seq {
    iso: usize,
    reads: Vec<Vec<u8>>,
    pat: Pat,
    line: String,
}

pub fn locus_sequences(a: &Args) -> Result<()> {
    let tg = tie_groups(a.gtf, a.bam, a.tab, a.threads, None)?;
    let meta = load_meta(a.gtf)?;
    let fa = IndexedFasta::open(a.fasta).with_context(|| format!("open {}", a.fasta))?;
    let name = |g: u32| tg.loci.names[g as usize].as_str();
    let text = |q: &[u8]| std::str::from_utf8(q).map(str::to_string).context("a read name is not UTF-8");
    let by_junctions = std::env::var("RUSTLE_LOCUS_BY_JUNCTIONS").map_or(true, |v| v != "0");
    let pool = rustle::pool(a.threads)?;
    // the records of one exon window: (locus, read, record, primary) of every primary and every secondary exactly tied on
    // ms with its read's best
    let window = |c: &str, (lo, a0, b0): (i64, i64, i64)| -> Result<Vec<(u32, Vec<u8>, ReadRec, bool)>> {
        let mut keep = Vec::new();
        rustle::bam::records_before(a.bam, c, a0 as u64, lo as u64, b0 as u64, |rec, start| {
            let q: &[u8] = rec.name().map(|n| n.as_ref()).unwrap_or(b"");
            let best = tg.best.get(q);
            if best.is_none() && rec.flags().is_secondary() {
                return Ok(());
            }
            let Some(r) = parse(rec)? else { return Ok(()) };
            if r.blocks.last().map_or(start + 1, |b| b.1) <= a0 {
                return Ok(()); // it ends before the window
            }
            if r.secondary && r.ms.with_context(|| format!("a secondary record of {} has no ms tag", String::from_utf8_lossy(q)))? != *best.unwrap() {
                return Ok(());
            }
            let g = locus_of(&tg.loci, c, &r, by_junctions); // the tie table's rule
            if g != OUTSIDE {
                keep.push((g, q.to_vec(), read_rec(rec, start)?, !r.secondary));
            }
            Ok(())
        })?;
        Ok(keep)
    };
    // the sequences of each isoform of one locus, and its editing lines
    let one_locus = |g: u32, rd: &IndexMap<Vec<u8>, ReadRec>, c: &str| -> Result<(u32, Vec<Seq>, Vec<String>)> {
        let mult = indel_runs(&fa, c, rd.values())?;
        let chains: Vec<&[Iv]> = rd.values().map(|r| r.chain.as_slice()).collect();
        let (iso, _) = by_isoform(&chains);
        let mut order: Vec<&Vec<Iv>> = iso.keys().collect();
        order.sort_unstable();
        let (mut seqs, mut edited) = (Vec::new(), Vec::new());
        for (ci, ch) in order.iter().enumerate().map(|(i, c)| (i + 1, *c)) {
            let sub: Vec<&ReadRec> = iso[ch].iter().map(|q| &rd[*q as usize]).collect();
            let d = decide(&sub, &mult, a.alpha, 5.0, 1000)?;
            let Some(mut cs) = d.cands else { continue };
            if a.editing > 0 && !cs.is_empty() {
                let st = meta.get(name(g)).map(|m| m.strand.as_str()).with_context(|| format!("locus {} has no exon line", name(g)))?;
                let ag = ag_keys(&cs, &d.sites, |p| base_at(&fa, c, p), st == "-", a.change)?;
                let (folded, ed) = fold_edited(cs, &ag, a.editing);
                cs = folded;
                edited.extend(ed.iter().map(|(x, n, m)| format!("{}\t{ci}\t{c}\t{}\t{st}\t{n}\t{m}\n", name(g), d.sites[*x as usize].pos + 1)));
            }
            for x in cs.iter().filter(|x| x.reads.len() >= a.min_seq_reads) {
                let mut reads: Vec<Vec<u8>> = x.reads.iter().map(|q| rd.get_index(iso[ch][*q as usize] as usize).unwrap().0.clone()).collect();
                reads.sort_unstable();
                let join = |on: bool, none: &str| {
                    let v: Vec<String> = x.pat.iter().filter(|e| e.1 || !on).map(|e| d.sites[e.0 as usize].to_string()).collect();
                    if v.is_empty() { none.to_string() } else { v.join(",") }
                };
                let line = format!("{}\t{ci}\t{}\t{}\t{}\t{}\t{}\t{}\n", name(g), sub.len(), reads.len(), join(true, "reference"), join(false, "."), x.p.map_or("NA".to_string(), |p| py_g(p, 3)), reads.iter().map(|q| text(q)).collect::<Result<Vec<_>>>()?.join(","));
                seqs.push(Seq { iso: ci, reads, pat: x.pat.clone(), line });
            }
        }
        Ok((g, seqs, edited))
    };
    let (mut seen, mut prim, mut res): (BTreeSet<&str>, HashMap<u32, Vec<Vec<u8>>>, Vec<(u32, Vec<Seq>, Vec<String>)>) = Default::default();
    for (c, _) in contigs_of(a.bam)? {
        // one contig at a time (a locus lies on one contig): only where the loci have exons, not the whole contig
        let Some(st) = tg.loci.gex.get(&c) else { continue };
        let wins = exon_windows(st.values().flat_map(|v| v.0.iter().map(|x| (x.0, x.1))).collect(), 10000);
        let parts = pool.install(|| wins.par_iter().map(|w| window(&c, *w)).collect::<Result<Vec<_>>>())?;
        let mut reads: HashMap<u32, IndexMap<Vec<u8>, ReadRec>> = HashMap::new();
        for (g, q, rr, primary) in parts.into_iter().flatten() {
            if primary {
                prim.entry(g).or_default().push(q.clone());
            }
            let rd = reads.entry(g).or_default();
            if rd.get(&q).is_none_or(|old| rr.qlen > old.qlen) {
                rd.insert(q, rr);
            }
        }
        seen.extend(reads.keys().map(|g| name(*g)));
        let loci: Vec<(&u32, &IndexMap<Vec<u8>, ReadRec>)> = reads.iter().filter(|x| x.1.len() >= a.min_seq_reads).collect();
        res.extend(pool.install(|| loci.par_iter().map(|(g, rd)| one_locus(**g, rd, &c)).collect::<Result<Vec<_>>>())?);
    }
    res.sort_by(|x, y| name(x.0).cmp(name(y.0))); // the order of the serial pass: loci by name, isoforms, sequences as decided
    let mut cands: Vec<((u32, usize), Vec<&[u8]>)> = Vec::new();
    let (mut cells, mut pats): (HashMap<u32, BTreeSet<usize>>, HashMap<(u32, usize), Vec<&Pat>>) = Default::default();
    let (mut dump, mut edited) = (String::from("locus\tisoform\tisoform_reads\treads\talleles\tsites_covered\tp\tread_names\n"), String::from("locus\tisoform\tchrom\tsite\tstrand\treads_with_G\treads_of_the_other_form\n"));
    for (g, seqs, ed) in &res {
        for s in seqs {
            cands.push(((*g, s.iso), s.reads.iter().map(Vec::as_slice).collect()));
            cells.entry(*g).or_default().insert(s.iso);
            pats.entry((*g, s.iso)).or_default().push(&s.pat);
            dump += &s.line;
        }
        ed.iter().for_each(|l| edited += l);
    }
    if let Some(d) = a.dump {
        std::fs::write(d, dump).with_context(|| format!("write {d}"))?;
    }
    if a.editing > 0 {
        std::fs::write(format!("{}.editing.tsv", a.out), edited).with_context(|| format!("write {}.editing.tsv", a.out))?;
    }
    let n = count_classes(&cands, |c| c.0);
    // a group = loci joined by exactly tied reads; a locus with no tie is its own group
    let grp: HashMap<u32, u32> = tg.groups.iter().flat_map(|(k, v)| v.0.iter().map(move |g| (*g, *k))).collect();
    let id: HashMap<&str, u32> = tg.loci.names.iter().enumerate().map(|(i, n)| (n.as_str(), i as u32)).collect();
    let mut out: BTreeMap<&str, Vec<u32>> = BTreeMap::new();
    for g in &seen {
        out.entry(grp.get(&id[*g]).map_or(*g, |k| name(*k))).or_default().push(id[*g]);
    }
    let (mut flagged, mut table) = (0, format!("group\tloci\tn_loci\tslots\tsequences\tflag\tprimaries\tper_locus{}\n", if a.names { "\tprimary_names" } else { "" }));
    for (k, ls) in &out {
        let nl = tg.groups.get(&id[*k]).map_or(ls.len(), |v| v.0.len());
        let mut per: Vec<(u32, usize, usize, usize)> = Vec::new();
        for g in ls {
            for ci in cells.get(g).into_iter().flatten() {
                let (s, m) = n[&(*g, *ci)];
                per.push((*g, *ci, if a.conflicts { max_conflict(&pats[&(*g, *ci)]) } else { s }, m));
            }
        }
        // sequences and slots of the class with the largest excess (the first of equals)
        let (mut s, mut sl) = (0usize, 2usize);
        for (i, x) in per.iter().enumerate() {
            let key = |s: usize, sl: usize| (s as i64 - sl as i64, s);
            if i == 0 || key(x.2, 2 * x.3) > key(s, sl) {
                (s, sl) = (x.2, 2 * x.3);
            }
        }
        let f = (s > sl) as usize;
        flagged += f;
        let cell: Vec<String> = per.iter().map(|x| format!("{}:{}:{}", name(x.0), x.1, x.2)).collect();
        let prims = || ls.iter().flat_map(|g| prim.get(g).into_iter().flatten());
        write!(table, "{k}\t{}\t{nl}\t{sl}\t{s}\t{f}\t{}\t{}", ls.iter().map(|g| name(*g)).collect::<Vec<_>>().join(","), prims().count(), if cell.is_empty() { ".".to_string() } else { cell.join(",") })?;
        if a.names {
            write!(table, "\t{}", prims().map(|q| text(q)).collect::<Result<Vec<_>>>()?.join(","))?;
        }
        table.push('\n');
    }
    rustle::put_file(a.out, &table)?;
    println!("locus_sequences: {} groups, {flagged} with more sequences than two per locus -> {}", out.len(), a.out);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn classes_conflicts_and_windows_follow_the_script() {
        // the cases of tools/locus_sequences.py --selftest
        let p = |v: &[(u32, bool)]| v.to_vec();
        let (h1, h2) = (p(&[(1, true), (2, false)]), p(&[(1, false), (2, true)]));
        assert_eq!(max_conflict(&[&h1, &h2, &p(&[(2, false), (3, true)]), &p(&[(2, true), (3, false)])]), 2); // each allele seen through two isoforms
        assert_eq!((max_conflict(&[&h1, &h2, &p(&[(1, true), (2, true)])]), max_conflict(&[&h1, &h2, &p(&[(3, true)])]), max_conflict(&[])), (3, 2, 0));
        let r = |v: &[&'static str]| v.iter().map(|x| x.as_bytes()).collect::<Vec<&[u8]>>();
        let c = count_classes(&[(("A", 1), r(&["a1", "a2", "a3"])), (("A", 1), r(&["a1", "a2", "a3", "x"])), (("A", 1), r(&["h1", "h2", "h3", "h4"])), (("B", 1), r(&["h1", "h2", "h3"])), (("B", 1), r(&["b1", "b2", "b3"])), (("C", 2), r(&["c1", "c2", "c3"]))], |c| c.0);
        assert_eq!((c[&("A", 1)], c[&("B", 1)], c[&("C", 2)]), ((3, 2), (3, 2), (1, 1))); // A and B share the hidden sequence: one class of 3
        assert_eq!(exon_windows(vec![(101, 200), (150, 300), (20001, 20100)], 100), vec![(0, 100, 300), (300, 20000, 20100)]);
    }
}
