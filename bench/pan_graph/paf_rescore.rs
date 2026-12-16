// Register 2448 Amendment 3: count the real matches inside a graph-induced PAF record (bench/pan_graph/graph_paf.py).
// graph_paf writes M for shared graph nodes and X for the stretches between them; at seqwish -k > 0 those stretches hold
// matching runs shorter than k that seqwish did not merge. This pass compares the bases (FASTA of the paths), splits
// every M / X into = and X, and rewrites column 10 (matches) and the cg:Z: tag, as minimap2 counts them.
//   paf_rescore SEQS.fa < IN.paf > OUT.paf
use std::collections::HashMap;
use std::io::{BufRead, BufWriter, Write};
fn comp(b: u8) -> u8 { match b.to_ascii_uppercase() { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', x => x } }
fn main() {
    let fa = std::env::args().nth(1).expect("usage: paf_rescore SEQS.fa < IN.paf > OUT.paf");
    let mut seq: HashMap<String, Vec<u8>> = HashMap::new();
    let (mut name, mut cur) = (String::new(), Vec::new());
    for l in std::io::BufReader::new(std::fs::File::open(&fa).expect("FASTA")).lines() {
        let l = l.unwrap();
        if let Some(n) = l.strip_prefix('>') {
            if !name.is_empty() { seq.insert(std::mem::take(&mut name), std::mem::take(&mut cur)); }
            name = n.split_whitespace().next().unwrap().to_string();
        } else { cur.extend(l.trim_end().bytes().map(|b| b.to_ascii_uppercase())); }
    }
    if !name.is_empty() { seq.insert(name, cur); }
    let mut out = BufWriter::new(std::io::stdout().lock());
    for l in std::io::stdin().lock().lines() {
        let l = l.unwrap();
        let f: Vec<&str> = l.split('\t').collect();
        let cg = f.iter().find_map(|x| x.strip_prefix("cg:Z:")).expect("record without cg:Z:");
        let (q, t) = (&seq[f[0]], &seq[f[5]]);
        let minus = f[4] == "-";
        let (qs, qe, ts): (i64, i64, i64) = (f[2].parse().unwrap(), f[3].parse().unwrap(), f[7].parse().unwrap());
        let (mut qp, mut tp) = (if minus { qe - 1 } else { qs }, ts); // query walks backwards on '-'
        let mut ops: Vec<(u64, u8)> = Vec::new();
        let push = |op: u8, ops: &mut Vec<(u64, u8)>| match ops.last_mut() { Some(x) if x.1 == op => x.0 += 1, _ => ops.push((1, op)) };
        let (mut nm, mut n) = (0u64, 0u64);
        for c in cg.bytes() {
            if c.is_ascii_digit() { n = n * 10 + (c - b'0') as u64; continue; }
            match c {
                b'M' | b'X' | b'=' => for _ in 0..n {
                    let qb = if minus { comp(q[qp as usize]) } else { q[qp as usize] };
                    let eq = qb == t[tp as usize];
                    nm += eq as u64; push(if eq { b'=' } else { b'X' }, &mut ops);
                    qp += if minus { -1 } else { 1 }; tp += 1;
                },
                b'I' => { qp += if minus { -(n as i64) } else { n as i64 }; ops.push((n, b'I')); }
                b'D' => { tp += n as i64; ops.push((n, b'D')); }
                _ => panic!("unknown CIGAR op {}", c as char),
            }
            n = 0;
        }
        let cig: String = ops.iter().map(|(n, o)| format!("{n}{}", *o as char)).collect();
        let mut g: Vec<String> = f.iter().map(|s| s.to_string()).collect();
        g[9] = nm.to_string();
        for x in g.iter_mut().skip(12) { if x.starts_with("cg:Z:") { *x = format!("cg:Z:{cig}"); } }
        writeln!(out, "{}", g.join("\t")).unwrap();
    }
}
