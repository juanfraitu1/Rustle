//! Stage `exonmap` (register 1595): the exon columns of each family and a graph view of them.
//!   annot_utils exon-map [--threads N] FAM_PREFIX OUT_PREFIX      reads FAM_PREFIX.clusters.tsv, .loci.gff3, .loci.gated.paf
//!   annot_utils exon-map-gfa FAM_PREFIX OUT_PREFIX.columns.tsv OUTDIR
//! Member = a clusters.tsv node CONTIG:START-END (= the PAF name). Two exons match when, through the pair's record with
//! the highest share (ties: the earlier PAF line), the projection of one overlaps the other by >= 50% of both lengths
//! (the rule of `family::exon_share`, here with the matched pairs kept). A column = exons joined by matches.
//! Members are numbered in name order, so a (member, exon) pair sorts as its (name, exon) does.
use anyhow::{bail, Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::io::Write;

type Iv = (i64, i64);
type Seg = (i64, i64, i64, i64);
type Node = (usize, usize);
type Pairs = Vec<(Node, Node)>;

/// aligned blocks (q0, t0, n) of a CIGAR in locus coordinates; on the minus strand the query runs backwards from `qe`
fn blocks(cg: &str, qs: i64, qe: i64, ts: i64, minus: bool) -> Vec<(i64, i64, i64)> {
    let (mut out, mut q, mut t, mut n) = (Vec::new(), if minus { qe } else { qs }, ts, 0i64);
    for c in cg.bytes() {
        if c.is_ascii_digit() {
            n = n * 10 + (c - b'0') as i64;
            continue;
        }
        match c {
            b'M' | b'=' | b'X' => {
                out.push((if minus { q - n } else { q }, t, n));
                q += if minus { -n } else { n };
                t += n;
            }
            b'I' => q += if minus { -n } else { n },
            b'D' | b'N' => t += n,
            _ => {}
        }
        n = 0;
    }
    out
}

/// segments (src0, src1, dst at src0, direction), sorted; `from_q`: the query is the source
fn seg_map(bl: &[(i64, i64, i64)], minus: bool, from_q: bool) -> Vec<Seg> {
    let mut v: Vec<Seg> = bl
        .iter()
        .map(|&(q0, t0, n)| {
            let (s, d) = if from_q { (q0, t0) } else { (t0, q0) };
            if minus { (s, s + n, d + n - 1, -1) } else { (s, s + n, d, 1) }
        })
        .collect();
    v.sort();
    v
}

/// destination intervals that the aligned bases of source [a, b) map to
fn project(segs: &[Seg], a: i64, b: i64) -> Vec<Iv> {
    let i0 = segs.partition_point(|s| s.0 < a).saturating_sub(1);
    let mut out = Vec::new();
    for &(s0, s1, d0, dr) in segs[i0..].iter().take_while(|s| s.0 < b) {
        let (x, y) = (a.max(s0), b.min(s1));
        if x < y {
            let (u, v) = (d0 + dr * (x - s0), d0 + dr * (y - 1 - s0));
            out.push((u.min(v), u.max(v) + 1));
        }
    }
    out
}

fn inter(ivs: &[Iv], c: i64, d: i64) -> i64 {
    ivs.iter().map(|&(x, y)| (y.min(d) - x.max(c)).max(0)).sum()
}

/// (share, matched (exon of a, exon of b), exons of a / of b with any aligned base on an exon of the other locus).
/// The source of the projection is the member with fewer exons (ties: the smaller exonic length, then the query).
fn matches(ea: &[Iv], eb: &[Iv], cg: &str, qs: i64, qe: i64, ts: i64, minus: bool) -> (f64, Vec<(usize, usize)>, Vec<usize>, Vec<usize>) {
    let bl = blocks(cg, qs, qe, ts, minus);
    let (sq, st) = (seg_map(&bl, minus, true), seg_map(&bl, minus, false));
    let len = |x: &[Iv]| x.iter().map(|&(a, b)| b - a).sum::<i64>();
    let a_src = (ea.len(), len(ea)) <= (eb.len(), len(eb));
    let (src, dst, segs) = if a_src { (ea, eb, &sq) } else { (eb, ea, &st) };
    let (mut pairs, mut shared) = (Vec::new(), 0usize);
    for (i, &(a, b)) in src.iter().enumerate() {
        let (pr, before) = (project(segs, a, b), pairs.len());
        for (j, &(c, d)) in dst.iter().enumerate() {
            let ov = inter(&pr, c, d);
            if 2 * ov >= b - a && 2 * ov >= d - c {
                pairs.push(if a_src { (i, j) } else { (j, i) });
            }
        }
        shared += (pairs.len() > before) as usize;
    }
    let any = |x: &[Iv], y: &[Iv], s: &[Seg]| -> Vec<usize> {
        (0..x.len()).filter(|&i| { let p = project(s, x[i].0, x[i].1); y.iter().any(|&(c, d)| inter(&p, c, d) > 0) }).collect()
    };
    (shared as f64 / src.len() as f64, pairs, any(ea, eb, &sq), any(eb, ea, &st))
}

/// the first non-empty value of `KEY=value` up to `;` in a GFF3 attribute column
fn tag<'a>(s: &'a str, key: &str) -> Result<&'a str> {
    s.match_indices(key)
        .map(|(p, _)| { let v = &s[p + key.len()..]; &v[..v.find(';').unwrap_or(v.len())] })
        .find(|v| !v.is_empty())
        .with_context(|| format!("no {key} in {s:?}"))
}

/// PREFIX.loci.gff3: locus name CONTIG:START-END -> (strand, sorted exons, 0-based half-open); loci without exons left out
fn read_loci(gff: &str) -> Result<HashMap<String, (String, Vec<Iv>)>> {
    let text = std::fs::read_to_string(gff).with_context(|| gff.to_string())?;
    let (mut loci, mut ex): (IndexMap<&str, (String, &str)>, HashMap<&str, Vec<Iv>>) = Default::default();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        if f[2] == "gene" {
            loci.insert(tag(f[8], "ID=")?, (format!("{}:{}-{}", f[0], f[3], f[4]), f[6]));
        } else if f[2] == "exon" {
            ex.entry(tag(f[8], "Parent=")?).or_default().push((rustle::int(f[3])? - 1, rustle::int(f[4])?));
        }
    }
    let mut out = HashMap::new();
    for (gid, (name, strand)) in loci {
        if let Some(mut e) = ex.remove(gid) {
            e.sort();
            out.insert(name, (strand.to_string(), e));
        }
    }
    Ok(out)
}

/// the columns of a header line -> their positions
fn header<'a>(line: &'a str, path: &str, want: &[&str]) -> Result<HashMap<&'a str, usize>> {
    let h: HashMap<&str, usize> = line.split('\t').enumerate().map(|(i, c)| (c, i)).collect();
    match want.iter().find(|c| !h.contains_key(*c)) {
        Some(c) => bail!("{path}: no column {c}"),
        None => Ok(h),
    }
}

/// 0-based start of a locus name CONTIG:START-END
fn offset(name: &str) -> Result<i64> {
    let s = name.rsplit(':').next().unwrap_or("").split('-').next().unwrap_or("");
    Ok(rustle::int(s).with_context(|| format!("locus name {name:?}"))? - 1)
}

/// One family. `mem`: its members as the table lists them; `best`: (a, b), a < b -> the matched exons of the pair's record.
/// -> the columns in order of their first exon (members in table order), open paths a - b - c with a record a - c, and
/// how many of those the a - c record closes.
fn build(mem: &[usize], rel: &[Vec<Iv>], best: &HashMap<(usize, usize), Pairs>) -> (Vec<Vec<Node>>, usize, usize) {
    let mut ix: HashMap<Node, usize> = HashMap::new();
    for &k in mem {
        for i in 0..rel[k].len() {
            let n = ix.len();
            ix.entry((k, i)).or_insert(n);
        }
    }
    let mut p: Vec<usize> = (0..ix.len()).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    let mut uniq = mem.to_vec();
    uniq.sort();
    uniq.dedup();
    let (mut adj, mut m): (HashMap<Node, BTreeSet<Node>>, HashMap<(usize, usize), HashSet<(Node, Node)>>) = Default::default();
    for (a, &x) in uniq.iter().enumerate() {
        for &y in &uniq[a + 1..] {
            let Some(pp) = best.get(&(x, y)) else { continue };
            m.insert((x, y), pp.iter().copied().collect());
            for &(u, v) in pp {
                let (ru, rv) = (find(&mut p, ix[&u]), find(&mut p, ix[&v]));
                p[ru] = rv;
                adj.entry(u).or_default().insert(v);
                adj.entry(v).or_default().insert(u);
            }
        }
    }
    let mut g: IndexMap<usize, Vec<Node>> = IndexMap::new();
    for &k in mem {
        for i in 0..rel[k].len() {
            g.entry(find(&mut p, ix[&(k, i)])).or_default().push((k, i));
        }
    }
    let (mut tri_n, mut tri_c) = (0, 0);
    for (b, nb) in &adj {
        let nb: Vec<Node> = nb.iter().copied().collect();
        for (a, &u) in nb.iter().enumerate() {
            for &w in &nb[a + 1..] {
                if u.0 == w.0 || u.0 == b.0 || w.0 == b.0 {
                    continue;
                }
                if let Some(s) = m.get(&(u.0, w.0)) {   // sorted neighbours: u.0 < w.0
                    tri_n += 1;
                    tri_c += s.contains(&(u, w)) as usize;
                }
            }
        }
    }
    (g.into_values().map(|mut v| { v.sort(); v }).collect(), tri_n, tri_c)
}

const CLASSES: [&str; 3] = ["core", "accessory", "private"];

fn classify(col: &[Node], nmem: usize) -> usize {
    let loci = col.iter().map(|n| n.0).collect::<HashSet<_>>().len();
    if loci == 1 { 2 } else if loci == nmem { 0 } else { 1 }
}

fn f4(x: f64) -> String {
    if x.is_nan() { "nan".to_string() } else { format!("{x:.4}") }
}

pub fn exon_map(prefix: &str, out: &str, threads: usize) -> Result<()> {
    let path = format!("{prefix}.clusters.tsv");
    let text = std::fs::read_to_string(&path).with_context(|| path.clone())?;
    let mut lines = text.lines();
    let h = header(lines.next().unwrap_or(""), &path, &["cluster_id", "chrom", "start", "end"])?;
    let (mut fam_of, mut members): (HashMap<String, &str>, IndexMap<&str, Vec<String>>) = Default::default();
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        let get = |c: &str| f.get(h[c]).copied().with_context(|| format!("{path}: short row {l:?}"));
        let (k, fam) = (format!("{}:{}-{}", get("chrom")?, get("start")?, get("end")?), get("cluster_id")?);
        fam_of.insert(k.clone(), fam);
        members.entry(fam).or_default().push(k);
    }
    let mut names: Vec<&String> = fam_of.keys().collect();
    names.sort();
    let id: HashMap<&str, usize> = names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
    let loci = read_loci(&format!("{prefix}.loci.gff3"))?;
    let (mut off, mut rel) = (Vec::new(), Vec::new());
    for n in &names {
        let o = offset(n)?;
        let (_, ex) = loci.get(*n).with_context(|| format!("member {n} has no exons in {prefix}.loci.gff3"))?;
        off.push(o);
        rel.push(ex.iter().map(|&(a, b)| (a - o, b - o)).collect::<Vec<Iv>>());   // sorted: one shift for all
    }

    let path = format!("{prefix}.loci.gated.paf");
    let paf = std::fs::read_to_string(&path).with_context(|| path.clone())?;
    let recs: Vec<(usize, &str)> = paf
        .lines()
        .enumerate()
        .filter(|(_, l)| {
            let mut f = l.split('\t');
            let (a, b) = (f.next().unwrap_or(""), f.nth(4).unwrap_or(""));
            a != b && fam_of.get(a).is_some_and(|x| fam_of.get(b) == Some(x))
        })
        .collect();
    let score = |&(idx, l): &(usize, &str)| -> Result<Option<(usize, usize, usize, f64, Vec<(usize, usize)>, Vec<usize>, Vec<usize>)>> {
        let f: Vec<&str> = l.split('\t').collect();
        let Some(cg) = f.iter().skip(12).find_map(|x| x.strip_prefix("cg:Z:")).filter(|c| !c.is_empty()) else { return Ok(None) };
        let (a, b) = (id[f[0]], id[f[5]]);
        let (sh, pairs, aa, ab) = matches(&rel[a], &rel[b], cg, rustle::int(f[2])?, rustle::int(f[3])?, rustle::int(f[7])?, f[4] != "+");
        Ok(Some((idx, a, b, sh, pairs, aa, ab)))
    };
    let scored = rayon::ThreadPoolBuilder::new().num_threads(threads).build()?.install(|| recs.par_iter().map(score).collect::<Result<Vec<_>>>())?;
    let (mut best, mut core_any): (HashMap<(usize, usize), (f64, Pairs)>, HashSet<Node>) = Default::default();
    for (_, a, b, sh, pairs, aa, ab) in scored.into_iter().flatten() {
        core_any.extend(aa.into_iter().map(|i| (a, i)).chain(ab.into_iter().map(|j| (b, j))));
        let key = (a.min(b), a.max(b));
        // PAF order: only a higher share replaces, so the earlier line wins a tie
        if best.get(&key).is_none_or(|x| sh > x.0) {
            best.insert(key, (sh, pairs.into_iter().map(|(i, j)| if a < b { ((a, i), (b, j)) } else { ((b, j), (a, i)) }).collect()));
        }
    }
    let best: HashMap<(usize, usize), Pairs> = best.into_iter().map(|(k, v)| (k, v.1)).collect();

    let (mut cls_n, mut ex_n, mut coll, mut nonpriv, mut agree) = ([0usize; 3], [0usize; 3], 0usize, 0usize, [[0usize; 2]; 2]);
    let (mut tri_n, mut tri_c, mut ci) = (0, 0, 0usize);
    let mut per_fam: IndexMap<&str, [usize; 3]> = IndexMap::new();
    let mut w = std::io::BufWriter::new(std::fs::File::create(format!("{out}.columns.tsv"))?);
    writeln!(w, "family\tmembers\tcolumn\tclass\tn_loci\tn_exons\tcollision\tlen_ratio\texons")?;
    for (fam, mem) in &members {
        let mem_ids: Vec<usize> = mem.iter().map(|k| id[k.as_str()]).collect();
        let (cols, n, c) = build(&mem_ids, &rel, &best);
        tri_n += n;
        tri_c += c;
        let pf = per_fam.entry(*fam).or_default();
        for col in cols {
            let c = classify(&col, mem.len());
            cls_n[c] += 1;
            ex_n[c] += col.len();
            pf[c] += 1;
            let mut per_locus: HashMap<usize, usize> = HashMap::new();
            col.iter().for_each(|n| *per_locus.entry(n.0).or_default() += 1);
            let hit = c != 2 && per_locus.values().any(|&x| x > 1);
            nonpriv += (c != 2) as usize;
            coll += hit as usize;
            col.iter().for_each(|n| agree[core_any.contains(n) as usize][(c != 2) as usize] += 1);
            let lens = col.iter().map(|&(k, i)| rel[k][i].1 - rel[k][i].0);
            let (lo, hi) = (lens.clone().min().unwrap_or(0), lens.max().unwrap_or(0));
            let ex: Vec<String> = col.iter().map(|&(k, i)| format!("{}#{i}:{}-{}", names[k], off[k] + rel[k][i].0, off[k] + rel[k][i].1)).collect();
            writeln!(w, "{fam}\t{}\tC{ci}\t{}\t{}\t{}\t{}\t{:.2}\t{}", mem.len(), CLASSES[c], per_locus.len(), col.len(), hit as u8, hi as f64 / lo.max(1) as f64, ex.join(","))?;
            ci += 1;
        }
    }
    w.flush()?;
    let mut fams: Vec<(&str, usize)> = members.iter().map(|(f, m)| (*f, m.len())).collect();
    fams.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(b.0)));
    let mut w = std::io::BufWriter::new(std::fs::File::create(format!("{out}.map.tsv"))?);
    writeln!(w, "family\tmembers\tcore\taccessory\tprivate")?;
    for (f, n) in &fams {
        let p = per_fam[f];
        writeln!(w, "{f}\t{n}\t{}\t{}\t{}", p[0], p[1], p[2])?;
    }
    w.flush()?;
    let ratio = |a: usize, b: usize| if b == 0 { f64::NAN } else { a as f64 / b as f64 };
    let (coll_rate, clos) = (ratio(coll, nonpriv), ratio(tri_c, tri_n));
    let mut s = format!("families\t{}\nmembers\t{}\nsame_family_records\t{}\npairs_with_record\t{}\n", members.len(), fam_of.len(), recs.len(), best.len());
    for c in 0..3 {
        s += &format!("columns_{0}\t{1}\nexons_{0}\t{2}\n", CLASSES[c], cls_n[c], ex_n[c]);
    }
    s += &format!("families_without_core\t{}\ncollision\t{coll}/{nonpriv}\t{}\ntriangles\t{tri_c}/{tri_n}\t{}\n", per_fam.values().filter(|p| p[0] == 0).count(), f4(coll_rate), f4(clos));
    s += &format!("containercore_in_nonprivate\t{}/{}\ncontaineraccessory_in_private\t{}/{}\n", agree[1][1], agree[1][1] + agree[1][0], agree[0][0], agree[0][0] + agree[0][1]);
    for (lab, lo, hi) in [("2", 2, 2), ("3-5", 3, 5), (">=6", 6, usize::MAX)] {
        let fs: Vec<&str> = fams.iter().filter(|x| lo <= x.1 && x.1 <= hi).map(|x| x.0).collect();
        let sum = |c: usize| fs.iter().map(|f| per_fam[f][c]).sum::<usize>();
        s += &format!("size_{lab}\tfamilies {}\tcore {}\taccessory {}\tprivate {}\n", fs.len(), sum(0), sum(1), sum(2));
    }
    s += &if tri_n < 1000 {
        format!("verdict\tSTOP (triangles {tri_n} < 1000)\n")
    } else {
        format!("verdict\t{} (collision {} <= 0.10, closure {} >= 0.80)\n", if coll_rate <= 0.10 && clos >= 0.80 { "PASS" } else { "FAIL" }, f4(coll_rate), f4(clos))
    };
    std::fs::write(format!("{out}.summary.tsv"), &s)?;
    print!("{s}");
    Ok(())
}

/// One family's graph: rows = (column, class, n_loci, exons) of its columns.tsv rows -> (GFA lines, Bandage colour lines).
/// A segment is a whole column (no sequence, LN = median exon length); a member's path visits its exons 5' to 3'.
fn gfa_lines(fam: &str, rows: &[[&str; 4]], strand: &dyn Fn(&str) -> Option<bool>) -> Result<(Vec<String>, Vec<String>)> {
    // the header keeps the wording of the Python version it replaced, so the files stay byte-identical
    let mut g = vec!["H\tVN:Z:1.0".to_string(), format!("# graph view of families family {fam}, built by exonmap.py from the families stage output; not used to define families")];
    let (mut cols, mut walk): (Vec<String>, IndexMap<&str, Vec<(i64, &str)>>) = (vec!["Name,Colour".to_string()], IndexMap::new());
    for &[col, class, n_loci, exons] in rows {
        let mut lens = Vec::new();
        for e in exons.split(',') {
            let bad = || format!("exon {e:?} of column {col}");
            let (k, rest) = e.split_once('#').with_context(bad)?;
            let (i, span) = rest.split_once(':').with_context(bad)?;
            let (a, b) = span.split_once('-').with_context(bad)?;
            lens.push(rustle::int(b)? - rustle::int(a)?);
            walk.entry(k).or_default().push((rustle::int(i)?, col));
        }
        lens.sort();
        g.push(format!("S\t{col}\t*\tLN:i:{}\tCL:Z:{class}\tNC:i:{n_loci}", lens[lens.len() / 2]));
        let colour = match class { "core" => "#1f77b4", "accessory" => "#9ecae1", "private" => "#ff7f0e", _ => bail!("column {col}: class {class:?}") };
        cols.push(format!("{col},{colour}"));
    }
    walk.sort_keys();
    let (mut links, mut paths) = (BTreeSet::new(), Vec::new());
    for (k, v) in &mut walk {
        v.sort();
        if strand(k).with_context(|| format!("member {k} is not in the loci"))? {
            v.reverse();
        }
        links.extend(v.windows(2).map(|x| (x[0].1, x[1].1)));
        paths.push(format!("P\t{k}\t{}\t*", v.iter().map(|x| format!("{}+", x.1)).collect::<Vec<_>>().join(",")));
    }
    g.extend(links.iter().map(|(a, b)| format!("L\t{a}\t+\t{b}\t+\t0M")));
    g.extend(paths);
    Ok((g, cols))
}

pub fn exon_map_gfa(prefix: &str, columns: &str, outdir: &str) -> Result<()> {
    let loci = read_loci(&format!("{prefix}.loci.gff3"))?;
    let text = std::fs::read_to_string(columns).with_context(|| columns.to_string())?;
    let mut lines = text.lines();
    let h = header(lines.next().unwrap_or(""), columns, &["family", "column", "class", "n_loci", "exons"])?;
    let mut fams: IndexMap<&str, Vec<[&str; 4]>> = IndexMap::new();
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        let get = |c: &str| f.get(h[c]).copied().with_context(|| format!("{columns}: short row {l:?}"));
        fams.entry(get("family")?).or_default().push([get("column")?, get("class")?, get("n_loci")?, get("exons")?]);
    }
    std::fs::create_dir_all(outdir)?;
    for (fam, rows) in &fams {
        let (g, c) = gfa_lines(fam, rows, &|k| loci.get(k).map(|x| x.0 == "-"))?;
        std::fs::write(format!("{outdir}/{fam}.gfa"), g.join("\n") + "\n")?;
        std::fs::write(format!("{outdir}/{fam}.colours.csv"), c.join("\n") + "\n")?;
    }
    println!("gfa: {} families -> {outdir}", fams.len());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    // the cases of the selftest of the Python version (tools/exonmap.py, removed 2026-12-14)
    #[test]
    fn exons_match_through_the_record() {
        let ea = [(0, 100), (200, 300), (400, 500)];
        let (sh, pairs, aa, ab) = matches(&ea, &ea, "500M", 0, 500, 0, false);
        assert_eq!((sh, pairs, aa, ab), (1.0, vec![(0, 0), (1, 1), (2, 2)], vec![0, 1, 2], vec![0, 1, 2]));
        // b lacks the middle exon: the 2-exon b is the source, a's middle exon stays unmatched
        let (sh, pairs, aa, _) = matches(&ea, &[(0, 100), (400, 500)], "500M", 0, 500, 0, false);
        assert_eq!((sh, pairs, aa), (1.0, vec![(0, 0), (2, 1)], vec![0, 2]));
        // minus strand: the query runs backwards, a's first exon lands on b's last
        assert_eq!(matches(&ea, &ea, "500M", 0, 500, 0, true).1, vec![(0, 2), (1, 1), (2, 0)]);
        // an insertion in the query inside its second exon: both exons still match
        let (sh, pairs, ..) = matches(&[(0, 100), (200, 310)], &[(0, 100), (200, 300)], "250M10I50M", 0, 310, 0, false);
        assert_eq!((sh, pairs), (1.0, vec![(0, 0), (1, 1)]));
    }

    #[test]
    fn columns_collisions_and_triangles() {
        let rel = vec![vec![(0, 1)], vec![(0, 1)], vec![(0, 1), (2, 3)]];   // A, B, C
        let mut best: HashMap<(usize, usize), Pairs> = [((0, 1), vec![((0, 0), (1, 0))]), ((1, 2), vec![((1, 0), (2, 0))]), ((0, 2), vec![((0, 0), (2, 0))])].into();
        let (cols, n, c) = build(&[0, 1, 2], &rel, &best);
        let mut cls: Vec<usize> = cols.iter().map(|x| classify(x, 3)).collect();
        cls.sort();
        assert_eq!((cls, n, c), (vec![0, 2], 3, 3));
        assert_eq!(cols, vec![vec![(0, 0), (1, 0), (2, 0)], vec![(2, 1)]]);
        // the A - C record matches another exon: open paths, and two exons of C in one column
        best.insert((0, 2), vec![((0, 0), (2, 1))]);
        let (cols, n, c) = build(&[0, 1, 2], &rel, &best);
        assert!(c < n && cols == vec![vec![(0, 0), (1, 0), (2, 0), (2, 1)]]);
    }

    #[test]
    fn graph_view_walks_a_minus_member_from_its_last_exon() {
        let rows = [["C0", "private", "1", "c:1-9#0:0-3"], ["C1", "core", "2", "c:1-9#1:5-9,c:20-40#1:30-40"], ["C2", "private", "1", "c:20-40#0:20-25"]];
        let (g, c) = gfa_lines("F", &rows, &|k| Some(k == "c:20-40")).unwrap();
        for want in ["S\tC1\t*\tLN:i:10\tCL:Z:core\tNC:i:2", "P\tc:1-9\tC0+,C1+\t*", "P\tc:20-40\tC1+,C2+\t*", "L\tC0\t+\tC1\t+\t0M", "L\tC1\t+\tC2\t+\t0M"] {
            assert!(g.iter().any(|l| l == want), "{want}: {g:?}");
        }
        assert_eq!(c[2], "C1,#1f77b4");
        assert!(gfa_lines("F", &rows, &|_| None).is_err());
    }

    #[test]
    fn tables_and_graphs_from_files() {
        let d = std::env::temp_dir().join(format!("exon_map_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let p = d.join("f").display().to_string();
        std::fs::write(format!("{p}.clusters.tsv"), "cluster_id\tsize\tchrom\tstart\tend\nM0\t2\tc\t1\t500\nM0\t2\tc\t1001\t1500\n").unwrap();
        let gene = |id: &str, s: i64, st: &str, ex: &[(i64, i64)]| {
            format!("c\tx\tgene\t{s}\t{}\t.\t{st}\t.\tID={id};x=1\n", s + 499) + &ex.iter().map(|(a, b)| format!("c\tx\texon\t{}\t{}\t.\t{st}\t.\tParent={id}\n", s + a, s + b - 1)).collect::<String>()
        };
        std::fs::write(format!("{p}.loci.gff3"), gene("g1", 1, "+", &[(0, 100), (200, 300), (400, 500)]) + &gene("g2", 1001, "-", &[(0, 100), (400, 500)])).unwrap();
        // two records of the pair: the second has the same share and does not replace the first
        std::fs::write(format!("{p}.loci.gated.paf"), "c:1-500\t500\t0\t500\t+\tc:1001-1500\t500\t0\t500\t500\t500\t60\tcg:Z:500M\nc:1001-1500\t500\t0\t500\t+\tc:1-500\t500\t0\t500\t500\t500\t60\tNM:i:0\tcg:Z:500M\nc:1-500\t500\t0\t500\t+\tc:1-500\t500\t0\t500\t500\t500\t60\tcg:Z:500M\n").unwrap();
        exon_map(&p, &format!("{p}.out"), 2).unwrap();
        assert_eq!(
            std::fs::read_to_string(format!("{p}.out.columns.tsv")).unwrap(),
            "family\tmembers\tcolumn\tclass\tn_loci\tn_exons\tcollision\tlen_ratio\texons\n\
             M0\t2\tC0\tcore\t2\t2\t0\t1.00\tc:1-500#0:0-100,c:1001-1500#0:1000-1100\n\
             M0\t2\tC1\tprivate\t1\t1\t0\t1.00\tc:1-500#1:200-300\n\
             M0\t2\tC2\tcore\t2\t2\t0\t1.00\tc:1-500#2:400-500,c:1001-1500#1:1400-1500\n"
        );
        assert_eq!(std::fs::read_to_string(format!("{p}.out.map.tsv")).unwrap(), "family\tmembers\tcore\taccessory\tprivate\nM0\t2\t2\t0\t1\n");
        let s = std::fs::read_to_string(format!("{p}.out.summary.tsv")).unwrap();
        assert!(s.contains("same_family_records\t2\npairs_with_record\t1\n") && s.contains("collision\t0/2\t0.0000\ntriangles\t0/0\tnan\n") && s.ends_with("verdict\tSTOP (triangles 0 < 1000)\n"), "{s}");
        exon_map_gfa(&p, &format!("{p}.out.columns.tsv"), &format!("{p}.gfa")).unwrap();
        let g = std::fs::read_to_string(format!("{p}.gfa/M0.gfa")).unwrap();
        assert!(g.contains("P\tc:1-500\tC0+,C1+,C2+\t*\n") && g.contains("P\tc:1001-1500\tC2+,C0+\t*\n"), "{g}");
    }
}
