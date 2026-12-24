//! `xlift pan-union | pan-table` (register row 2538): the junction table of six ape assemblies on one genome's coordinates.
//! union: human chains + the ape chains lifted whole to the human genome (reads summed, `from`). table: per junction of the union
//! and species used (`shared` | `dropped` of `xlift compare`), unused (`lacks`), no_site, not_judged (`not_judged` | `weak` |
//! `shifted` | `moved`), unplaced (not lifted); class core (used in six) | shared (2-5) | single | none. Summary: round trip of each
//! species' own junctions (P1), agreement of species pairs on variable junctions (P2), share of junctions with 2-4 users on an
//! internal branch of the ape tree against the 720 relabellings (P3). One library per species, so `unused` and `not_judged` are
//! that library's depth; the anchor species dominates `single`.
//! shortcut: the six tags and the tree are fixed; make them arguments when another panel is studied.

use rustle::guide::chain as introns;
use super::{g, int, pm, read_gtf, Chain, Iv, Tsv};
use anyhow::{bail, Context, Result};
use indexmap::IndexMap;
use rustle::{put_file, quoted, read_text};
use std::collections::{BTreeMap, HashMap};

const SP: [&str; 6] = ["HSA", "PTR", "PPA", "GGO", "PPY", "PAB"];
const EDGES: [u8; 3] = [0b000110, 0b000111, 0b110000]; // internal branches of (((PTR,PPA),HSA),GGO),(PPY,PAB), bit = index in SP
const ALL: u8 = 0b111111;
const STATES: [&str; 5] = ["unplaced", "used", "unused", "no_site", "not_judged"];

fn tag(s: &str) -> Result<(usize, &str)> {
    let (t, p) = s.split_once('=').with_context(|| format!("{s}: TAG=PREFIX expected"))?;
    Ok((SP.iter().position(|x| *x == t).with_context(|| format!("pan_junctions: tags are {}", SP.join(" ")))?, p))
}

fn names(mask: u8) -> Vec<&'static str> {
    (0..6).filter(|i| mask >> i & 1 == 1).map(|i| SP[i]).collect()
}

/// Python's format(v, '.3f')
fn f3(v: f64) -> String {
    if v.is_nan() { "nan".into() } else { format!("{v:.3}") }
}

fn on_tree(s: u8) -> bool {
    EDGES.contains(&s) || EDGES.contains(&(ALL ^ s))
}

/// a lift's estimate with its reads: (contig, strand, introns) -> (exons of the first transcript, summed source reads)
fn estimate_reads(prefix: &str) -> Result<IndexMap<Chain, (Vec<Iv>, f64)>> {
    let lt = Tsv::read(&format!("{prefix}.lift.tsv"))?;
    let mut ok = std::collections::HashSet::new();
    for r in &lt.rows {
        if lt.get(r, "chain_kept")? == "1" && lt.get(r, "exons")? != "1" && int(lt.get(r, "sites_target")?)? == int(lt.get(r, "exons")?)? - 1 {
            ok.insert(lt.get(r, "transcript")?);
        }
    }
    let mut c: IndexMap<Chain, (Vec<Iv>, f64)> = IndexMap::new();
    for (t, x) in read_gtf(&format!("{prefix}.lifted.gtf"))? {
        if ok.contains(t.as_str()) && pm(&x.strand) {
            c.entry((x.c, x.strand, introns(&x.ex))).or_insert((x.ex, 0.0)).1 += x.reads;
        }
    }
    Ok(c)
}

pub fn union(out: &str, hsa: &str, lifts: &[String]) -> Result<()> {
    let lifts = lifts.iter().map(|s| tag(s)).collect::<Result<Vec<_>>>()?;
    let mut c: BTreeMap<Chain, (Vec<Iv>, f64, u8)> = BTreeMap::new();
    for (_, x) in read_gtf(hsa)? {
        if x.ex.len() > 1 && pm(&x.strand) {
            let r = c.entry((x.c, x.strand, introns(&x.ex))).or_insert((x.ex, 0.0, 0));
            r.1 += x.reads;
            r.2 |= 1;
        }
    }
    for (t, p) in lifts {
        for (k, (ex, reads)) in estimate_reads(p)? {
            let r = c.entry(k).or_insert((ex, 0.0, 0));
            r.1 += reads;
            r.2 |= 1 << t;
        }
    }
    let mut text = String::new();
    let mut n: BTreeMap<u32, usize> = BTreeMap::new();
    for (j, (k, (ex, reads, tags))) in c.iter().enumerate() {
        let a = format!("gene_id \"PAN_{0}\"; transcript_id \"PAN_{0}\";", j + 1);
        text += &format!("{}\tpan\ttranscript\t{}\t{}\t.\t{}\t.\t{a} reads \"{}\"; from \"{}\";\n", k.0, ex[0].0 + 1, ex[ex.len() - 1].1, k.1, g(*reads), names(*tags).join(","));
        for (s, e) in ex {
            text += &format!("{}\tpan\texon\t{}\t{e}\t.\t{}\t.\t{a}\n", k.0, s + 1, k.1);
        }
        *n.entry(tags.count_ones()).or_default() += 1;
    }
    put_file(out, &text)?;
    println!("union chains {} by number of species [{}]", c.len(), n.iter().map(|(k, v)| format!("({k}, {v})")).collect::<Vec<_>>().join(", "));
    Ok(())
}

type Junction = (String, String, i64, i64);

/// src: junction -> species whose own assembly contributed it (bits); st: junction -> state per species (index in STATES)
fn bars(src: &BTreeMap<Junction, u8>, st: &BTreeMap<Junction, [u8; 6]>) {
    let (mut tot, mut ok, mut low) = (0usize, 0usize, 1.0f64);
    for t in 0..6 {
        let d: Vec<&Junction> = src.iter().filter(|(_, m)| *m >> t & 1 == 1).map(|(j, _)| j).collect();
        let k = d.iter().filter(|j| st[**j][t] == 1).count();
        tot += d.len();
        ok += k;
        if !d.is_empty() {
            low = low.min(k as f64 / d.len() as f64);
            println!("  P1 {}: {k} / {} = {}", SP[t], d.len(), f3(k as f64 / d.len() as f64));
        }
    }
    let p1 = tot > 0 && ok as f64 / tot as f64 >= 0.90 && low >= 0.85;
    println!("P1 round trip pooled {ok} / {tot} = {} (bar 0.90, every species 0.85) {}", f3(ok as f64 / tot.max(1) as f64), if p1 { "HOLDS" } else { "FAILS" });
    // per junction: species judged (used | unused | no_site) and species that use it, as bits
    let b: Vec<(u8, u8)> = st.values().map(|v| (0..6).fold((0, 0), |(jd, u), t| (jd | u8::from((1..=3).contains(&v[t])) << t, u | u8::from(v[t] == 1) << t))).collect();
    let var: Vec<(u8, u8)> = b.iter().copied().filter(|(jd, u)| jd & !u != 0).collect();
    let (mut sis, mut rest) = (Vec::new(), Vec::new());
    for x in 0..6 {
        for y in x + 1..6 {
            let both = 1u8 << x | 1 << y;
            let d: Vec<u8> = var.iter().filter(|(jd, _)| jd & both == both).map(|(_, u)| u & both).collect();
            let a = if d.is_empty() { f64::NAN } else { d.iter().filter(|u| **u == 0 || **u == both).count() as f64 / d.len() as f64 };
            println!("  P2 {}-{}: {} on {}", SP[x], SP[y], f3(a), d.len());
            if (x, y) == (1, 2) || (x, y) == (4, 5) { sis.push(a) } else { rest.push(a) }
        }
    }
    let m = rest.iter().sum::<f64>() / rest.len() as f64;
    println!("P2 sisters {} / {} v other pairs mean {} (bar + 0.05) {}", f3(sis[0]), f3(sis[1]), f3(m), if sis.iter().all(|s| *s >= m + 0.05) { "HOLDS" } else { "FAILS" });
    let mut cnt: HashMap<u8, usize> = HashMap::new();
    for (_, u) in b.iter().filter(|(jd, u)| *jd == ALL && (2..=4).contains(&u.count_ones())) {
        *cnt.entry(*u).or_default() += 1;
    }
    let n: usize = cnt.values().sum();
    let obs = if n == 0 { f64::NAN } else { cnt.iter().filter(|(s, _)| on_tree(**s)).map(|(_, c)| *c).sum::<usize>() as f64 / n as f64 };
    let mut acc = 0usize; // over the 720 relabellings of the species
    let mut p = [0usize, 1, 2, 3, 4, 5];
    fn perms(p: &mut [usize; 6], i: usize, f: &mut dyn FnMut(&[usize; 6])) {
        if i == 6 {
            return f(p);
        }
        for j in i..6 {
            p.swap(i, j);
            perms(p, i + 1, f);
            p.swap(i, j);
        }
    }
    perms(&mut p, 0, &mut |p| acc += cnt.iter().filter(|(s, _)| on_tree((0..6).filter(|t| **s >> t & 1 == 1).fold(0, |m, t| m | 1 << p[t]))).map(|(_, c)| *c).sum::<usize>());
    let base = if n == 0 { f64::NAN } else { acc as f64 / 720.0 / n as f64 };
    let verdict = if n < 100 { "not judged" } else if obs >= 2.0 * base { "HOLDS" } else { "FAILS" };
    println!("P3 tree: {} of {n} junctions (judged in six, 2-4 users) on an internal branch v relabelled {} (bar 2 x) {verdict}", f3(obs), f3(base));
    for e in EDGES {
        let mut nm = names(e);
        nm.sort();
        println!("  branch {}: users exactly these {}, users exactly the others {}", nm.join("+"), cnt.get(&e).unwrap_or(&0), cnt.get(&(ALL ^ e)).unwrap_or(&0));
    }
}

pub fn table(union_gtf: &str, cmps: &[String]) -> Result<()> {
    let cmps = cmps.iter().map(|s| tag(s)).collect::<Result<Vec<_>>>()?;
    let mut src: BTreeMap<Junction, u8> = BTreeMap::new();
    let (mut cur, mut prev) = (0u8, None);
    for l in read_text(union_gtf)?.split_terminator('\n') {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 {
            bail!("{union_gtf}: a line with fewer than 9 columns");
        }
        if f[2] == "transcript" {
            let from = quoted(f[8], "from \"").with_context(|| format!("{union_gtf}: transcript line without from"))?;
            cur = from.split(',').filter_map(|t| SP.iter().position(|x| *x == t)).fold(0, |m, i| m | 1 << i);
            prev = None;
        } else if f[2] == "exon" {
            if let Some(p) = prev {
                *src.entry((f[0].to_string(), f[6].to_string(), p, int(f[3])? - 1)).or_default() |= cur;
            }
            prev = Some(int(f[4])?);
        }
    }
    let mut st: BTreeMap<Junction, [u8; 6]> = src.keys().map(|j| (j.clone(), [0; 6])).collect();
    for (t, p) in cmps {
        let x = Tsv::read(&format!("{p}.xcmp.junctions.tsv"))?;
        for r in &x.rows {
            let j = (x.get(r, "a_contig")?.to_string(), x.get(r, "a_strand")?.to_string(), int(x.get(r, "a_start")?)?, int(x.get(r, "a_end")?)?);
            let s = match x.get(r, "status")? {
                "shared" | "dropped" => 1,
                "lacks" => 2,
                "no_site" => 3,
                "not_judged" | "weak" | "shifted" | "moved" => 4,
                o => bail!("{}: status {o}", x.path),
            };
            if let Some(v) = st.get_mut(&j) {
                v[t] = s;
            }
        }
    }
    let mut text = format!("contig\tstrand\tstart\tend\tassembled_in\t{}\tusers\tjudged\tclass\n", SP.join("\t"));
    let (mut klass, mut single): (BTreeMap<(&str, usize), usize>, BTreeMap<(&str, &str), usize>) = Default::default();
    for (j, v) in &st {
        let u = v.iter().filter(|s| **s == 1).count();
        let jd = v.iter().filter(|s| (1..=3).contains(*s)).count();
        let k = if u == 6 { "core" } else if u >= 2 { "shared" } else if u == 1 { "single" } else { "none" };
        *klass.entry((k, jd)).or_default() += 1;
        if u == 1 && jd == 6 {
            *single.entry((SP[v.iter().position(|s| *s == 1).unwrap()], if v.contains(&3) { "sequence" } else { "usage" })).or_default() += 1;
        }
        text += &format!("{}\t{}\t{}\t{}\t{}\t{}\t{u}\t{jd}\t{k}\n", j.0, j.1, j.2, j.3, names(src[j]).join(","), v.iter().map(|s| STATES[*s as usize]).collect::<Vec<_>>().join("\t"));
    }
    put_file("pan.junctions.tsv", &text)?;
    println!("junctions {}", st.len());
    println!("class x species judged: [{}]", klass.iter().map(|((k, jd), n)| format!("(('{k}', {jd}), {n})")).collect::<Vec<_>>().join(", "));
    println!("single-species junctions judged in all six, sequence (no site somewhere) v usage: [{}]", single.iter().map(|((t, k), n)| format!("(('{t}', '{k}'), {n})")).collect::<Vec<_>>().join(", "));
    bars(&src, &st);
    Ok(())
}
