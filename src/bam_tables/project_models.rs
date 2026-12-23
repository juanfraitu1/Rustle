//! `bam_tables project-models`: tools/project_models.py in Rust (register 2570), same bytes: each family's multi-exon
//! transcript models projected onto its other members, every projected chain tiered by the reads at the target. The
//! script stays the readable reference. minimap2 and samtools run through /bin/sh with the script's own command lines
//! (six families at a time; `cat fam/*.sam` fixes the order of aln.sam, as there).
use super::placed::{fetch, name, tag, Tsv};
use anyhow::{anyhow, ensure, Context, Result};
use indexmap::IndexMap;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use rustle::{cigar_ops, create, read_text};
use std::collections::BTreeSet;
use std::io::{BufRead, Write};
use std::path::Path;

type Iv = (i64, i64);

struct Tx {
    chrom: String,
    strand: String,
    exons: Vec<Iv>,
    introns: Vec<Iv>,
}

/// dict(re.findall(r'(\S+) "([^"]*)"', attrs)).get(key): the LAST `key "value"` whose key is a whole run of non-blanks
fn attr<'a>(s: &'a str, key: &str) -> Option<&'a str> {
    let (b, mut i, mut out) = (s.as_bytes(), 0, None);
    while i < b.len() {
        if b[i].is_ascii_whitespace() {
            i += 1;
            continue;
        }
        let j = i + b[i..].iter().take_while(|c| !c.is_ascii_whitespace()).count();
        match (b.get(j), b.get(j + 1), s.get(j + 2..).and_then(|r| r.find('"'))) {
            (Some(b' '), Some(b'"'), Some(n)) => {
                if &s[i..j] == key {
                    out = Some(&s[j + 2..j + 2 + n]);
                }
                i = j + 3 + n;
            }
            _ => i = j,
        }
    }
    out
}

fn read_gtf(path: &str) -> Result<IndexMap<String, Tx>> {
    let (mut ex, mut meta): (IndexMap<String, Vec<Iv>>, FxHashMap<String, (String, String)>) = Default::default();
    for l in read_text(path)?.split('\n') {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || (f[2] != "exon" && f[2] != "transcript") {
            continue;
        }
        let t = attr(f[8], "transcript_id").with_context(|| format!("no transcript_id: {l}"))?;
        if f[2] == "exon" {
            ex.entry(t.to_string()).or_default().push((rustle::int(f[3])? - 1, rustle::int(f[4])?));
        } else {
            if let Some(r) = attr(f[8], "reads") {
                r.trim().parse::<i64>().with_context(|| format!("reads is not a whole number: {l}"))?;
            }
            meta.insert(t.to_string(), (f[0].to_string(), f[6].to_string()));
        }
    }
    let mut tx = IndexMap::new();
    for (t, mut e) in ex {
        e.sort();
        let (c, s) = meta.get(&t).with_context(|| format!("transcript {t} has exon lines and no transcript line"))?.clone();
        tx.insert(t, Tx { chrom: c, strand: s, introns: rustle::introns_of(&e).collect(), exons: e });
    }
    Ok(tx)
}

struct Member {
    idx: String,
    chrom: String,
    start: i64,
    end: i64,
    strand: String,
    reads: i64,
    tx: Vec<usize>,
    chains: FxHashSet<Vec<Iv>>,
}

struct Template {
    fam: usize,
    tid: usize,
    copy: String,
    len: usize,
}

struct Target {
    fam: usize,
    m: usize, // member of the family
    off: i64,
    len: i64,
}

struct Aln {
    rev: bool,
    pos: i64,
    cigar: String,
    nm: i64,
}

struct Row {
    exons: Vec<Iv>,
    tn: usize,
    gn: usize,
    cov: f64,
    ident: f64,
    ok: usize,
    introns: Vec<Iv>,
}

/// A, C, G, T complemented, the rest kept, reversed (the script's translate + [::-1])
fn rc(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', o => *o }).collect()
}

fn sh(cmd: &str) -> Result<()> {
    ensure!(std::process::Command::new("/bin/sh").args(["-c", cmd]).status().with_context(|| format!("run {cmd}"))?.success(), "command failed: {cmd}");
    Ok(())
}

fn digits(s: &str) -> bool { !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit()) }

pub struct Opt<'a> {
    pub targets: Option<&'a str>,
    pub threads: usize,
    pub min_cov: f64,
    pub min_id: f64,
    pub as_table: &'a str,
}

pub fn project_models(gtf: &str, copies_tsv: &str, fasta: &str, bam: &str, out: &str, opt: &Opt) -> Result<()> {
    std::fs::create_dir_all(out)?;
    let aln = format!("{out}/aln.sam");
    let reuse = std::env::var("PROJECT_REUSE_ALN").is_ok_and(|v| !v.is_empty()) && Path::new(&aln).exists(); // profiling: skip the alignment
    if Path::new(&aln).exists() && !reuse {
        std::fs::remove_file(&aln)?;
    }
    let targets_ok: Option<FxHashSet<&str>> = opt.targets.filter(|t| !t.is_empty()).map(|t| t.split(',').collect());
    let on_target = |c: &str| targets_ok.as_ref().is_none_or(|t| t.contains(c));
    let tx = read_gtf(gtf)?;
    let ct = Tsv::read(copies_tsv)?;
    let k = |n: &str| ct.col(n);
    let (kf, ki, kc, ks, ke, kst, kn) = (k("family_id")?, k("copy_idx")?, k("chrom")?, k("locus_start")?, k("locus_end")?, k("strand")?, k("n_reads")?);
    k("gene_id")?;
    let mut fams: IndexMap<String, Vec<Member>> = IndexMap::new();
    for r in &ct.rows {
        fams.entry(r[kf].clone()).or_default().push(Member { idx: r[ki].clone(), chrom: r[kc].clone(), start: rustle::int(&r[ks])?, end: rustle::int(&r[ke])?, strand: r[kst].clone(), reads: rustle::int(&r[kn])?, tx: Vec::new(), chains: FxHashSet::default() });
    }
    fams.retain(|_, m| m.len() >= 2 && (targets_ok.is_none() || m.iter().any(|c| on_target(&c.chrom))));
    // transcripts at each copy: same strand, overlapping the locus span
    let mut by_cs: FxHashMap<(&str, &str), Vec<usize>> = FxHashMap::default();
    for (i, v) in tx.values().enumerate() {
        by_cs.entry((&v.chrom, &v.strand)).or_default().push(i);
    }
    for m in fams.values_mut().flatten() {
        m.tx = by_cs.get(&(m.chrom.as_str(), m.strand.as_str())).into_iter().flatten().copied().filter(|&t| tx[t].exons[0].0 < m.end && m.start < tx[t].exons.last().unwrap().1).collect();
        m.chains = m.tx.iter().map(|&t| tx[t].introns.clone()).filter(|c| !c.is_empty()).collect();
    }
    let fa = rustle::genome::IndexedFasta::open(fasta).with_context(|| format!("open {fasta}"))?;
    let get = |c: &str, a: i64, b: i64| fa.fetch(c, a, b).map(|s| s.to_ascii_uppercase()).ok_or_else(|| anyhow!("{fasta} has no contig {c}"));
    // templates: unique multi-exon chains per family, spliced sequence in transcript orientation
    let (mut tmeta, mut tseq, mut tfam): (Vec<Template>, Vec<Vec<u8>>, Vec<Vec<usize>>) = (Vec::new(), Vec::new(), vec![Vec::new(); fams.len()]);
    let mut w = create(&format!("{out}/templates.fa"))?;
    for (f, ms) in fams.values().enumerate() {
        let mut seen: FxHashSet<&Vec<Iv>> = FxHashSet::default();
        for m in ms {
            for &t in &m.tx {
                let v = &tx[t];
                if v.introns.is_empty() || !seen.insert(&v.introns) {
                    continue;
                }
                let mut s = Vec::new();
                for &(a, b) in &v.exons {
                    s.extend(get(&v.chrom, a, b)?);
                }
                if v.strand == "-" {
                    s = rc(&s);
                }
                w.write_all(format!(">T{}\n", tmeta.len()).as_bytes())?;
                w.write_all(&s)?;
                w.write_all(b"\n")?;
                tfam[f].push(tmeta.len());
                tmeta.push(Template { fam: f, tid: t, copy: m.idx.clone(), len: s.len() });
                tseq.push(s);
            }
        }
    }
    w.flush()?;
    // targets: every member on a target contig, padded; one minimap2 run PER FAMILY (templates v that family's targets only)
    std::fs::create_dir_all(format!("{out}/fam"))?;
    let (mut gmeta, mut jobs): (Vec<Target>, Vec<String>) = (Vec::new(), Vec::new());
    let mut order: Vec<usize> = (0..fams.len()).collect();
    order.sort_by_key(|&f| std::cmp::Reverse(fams[f].len())); // stable: biggest first
    for f in order {
        let (fname, ms) = fams.get_index(f).unwrap();
        let tg: Vec<usize> = (0..ms.len()).filter(|&i| on_target(&ms[i].chrom)).collect();
        if tfam[f].is_empty() || tg.is_empty() {
            continue;
        }
        let mut w = create(&format!("{out}/fam/{fname}.targets.fa"))?;
        for &i in &tg {
            let m = &ms[i];
            let n = fa.contig_length(&m.chrom).with_context(|| format!("{fasta} has no contig {}", m.chrom))? as i64;
            let (s0, e0) = ((m.start - 5000).max(0), n.min(m.end + 5000));
            w.write_all(format!(">G{}\n", gmeta.len()).as_bytes())?;
            w.write_all(&get(&m.chrom, s0, e0)?)?;
            w.write_all(b"\n")?;
            gmeta.push(Target { fam: f, m: i, off: s0, len: e0 - s0 });
        }
        w.flush()?;
        let mut w = create(&format!("{out}/fam/{fname}.templates.fa"))?;
        for &n in &tfam[f] {
            w.write_all(format!(">T{n}\n").as_bytes())?;
            w.write_all(&tseq[n])?;
            w.write_all(b"\n")?;
        }
        w.flush()?;
        jobs.push(format!("minimap2 -ax splice:hq -uf --eqx -N {} -p 0.1 --secondary=yes -f 2000 -t {} {out}/fam/{fname}.targets.fa {out}/fam/{fname}.templates.fa 2>> {out}/fam/{fname}.mm2.log | grep -v '^@' > {out}/fam/{fname}.sam", tg.len().max(2), (opt.threads / 6).max(1)));
    }
    drop(tseq);
    if !reuse {
        rustle::pool(6)?.install(|| jobs.par_iter().try_for_each(|c| sh(c)))?;
        sh(&format!("cat {out}/fam/*.sam > {out}/aln.sam && cat {out}/fam/*.mm2.log > {out}/mm2.log"))?;
    }
    let mut w = create(&format!("{out}/targets.fa"))?;
    for f in fams.keys() {
        if let Ok(t) = std::fs::read(format!("{out}/fam/{f}.targets.fa")) {
            w.write_all(&t)?;
        }
    }
    w.flush()?;
    drop(w);
    if !reuse {
        sh(&format!("samtools faidx {out}/targets.fa && (samtools dict {out}/targets.fa | grep -v '^@HD'; cat {out}/aln.sam) > {out}/aln.h.sam && mv {out}/aln.h.sam {out}/aln.sam"))?;
    }
    let member = |g: &Target| &fams[g.fam][g.m];
    // best alignment per (template, target) within the template's family
    let mut best: IndexMap<(usize, usize), (i64, Aln)> = IndexMap::new();
    let idx = |s: &str, p: char, n: usize| s.strip_prefix(p).and_then(|x| x.parse::<usize>().ok()).filter(|&i| i < n).ok_or_else(|| anyhow!("{aln}: {s} is no sequence of this run"));
    for l in rustle::open_text(&aln)?.lines() {
        let l = &l?;
        if l.is_empty() || l.starts_with('@') {
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() >= 11, "{aln}: a short line: {l}");
        let flag: u32 = f[1].parse()?;
        if flag & 0x804 != 0 {
            continue;
        }
        let (gn, tn) = (idx(f[2], 'G', gmeta.len())?, idx(f[0], 'T', tmeta.len())?);
        let (g, t) = (&gmeta[gn], &tmeta[tn]);
        if g.fam != t.fam || member(g).idx == t.copy {
            continue;
        }
        let tagv = |k: &str| f[11..].iter().find_map(|x| x.strip_prefix(k)).and_then(|v| v.parse::<i64>().ok()).ok_or_else(|| anyhow!("{aln}: no {k} on {l}"));
        let a = tagv("AS:i:")?;
        if best.get(&(tn, gn)).is_none_or(|b| a > b.0) {
            best.insert((tn, gn), (a, Aln { rev: flag & 16 != 0, pos: rustle::int(f[3])? - 1, cigar: f[5].to_string(), nm: tagv("NM:i:")? }));
        }
    }
    // molecules with > 1 record: name -> genome-wide best AS (the good pool's tie set)
    let (mut best_as, mut rival): (FxHashMap<String, i64>, FxHashSet<String>) = Default::default();
    for l in rustle::open_text(opt.as_table)?.lines() {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 3 && !f[0].starts_with('#') && digits(f[3]) && f[3].parse::<i64>()? > 1 && digits(f[1]) {
            let b: i64 = f[1].parse()?;
            best_as.insert(f[0].to_string(), b);
            if digits(f[2].trim_start_matches('-')) && f[2].parse::<i64>()? as f64 >= 0.98 * b as f64 {
                rival.insert(f[0].to_string());
            }
        }
    }
    let (mut concordant, mut informed): (BTreeSet<(&str, &str, Vec<Iv>)>, BTreeSet<(&str, i64, i64, &str)>) = Default::default();
    let (mut rows, mut cnt, mut motif_n, mut motif_ok): (Vec<Row>, IndexMap<&str, usize>, usize, usize) = (Vec::new(), IndexMap::new(), 0, 0);
    let mut want: FxHashMap<usize, FxHashSet<Vec<Iv>>> = FxHashMap::default();
    for (&(tn, gn), (_, a)) in &best {
        let (t, g) = (&tmeta[tn], &gmeta[gn]);
        let m = member(g);
        let ops = cigar_ops(&a.cigar, b"MIDNSHP=X");
        let qal: i64 = ops.iter().filter(|o| b"MI=X".contains(&o.1)).map(|o| o.0).sum();
        let (cov, ident) = (qal as f64 / t.len as f64, 1.0 - a.nm as f64 / qal.max(1) as f64);
        let strand = if a.rev { "-" } else { "+" };
        let mut skip = |k| *cnt.entry(k).or_default() += 1;
        if strand != m.strand {
            skip("wrong_strand");
            continue;
        }
        if cov < opt.min_cov {
            skip("low_cov");
            continue;
        }
        if ident < opt.min_id {
            skip("low_id");
            continue;
        }
        let (mut pos, mut es, mut exons) = (a.pos, a.pos, Vec::new());
        for &(n, op) in &ops {
            if op == b'N' {
                exons.push((es + g.off, pos + g.off));
                pos += n;
                es = pos;
            } else if b"MD=X".contains(&op) {
                pos += n;
            }
        }
        exons.push((es + g.off, pos + g.off));
        if exons.len() < 2 {
            skip("unspliced_at_target");
            continue;
        }
        if exons[0].0 < m.start - 5000 || exons.last().unwrap().1 > m.end + 5000 {
            skip("outside_locus");
            continue;
        }
        let introns: Vec<Iv> = rustle::introns_of(&exons).collect();
        informed.insert((&m.chrom, m.start, m.end, &m.strand)); // r1629: a sibling model projects onto this member
        if m.chains.contains(&introns) {
            skip("already");
            concordant.insert((&m.chrom, strand, introns));
            continue;
        }
        let mut ok = 0;
        for &(d, ac) in &introns {
            let (mut dn, mut acc) = (get(&m.chrom, d, d + 2)?, get(&m.chrom, ac - 2, ac)?);
            if strand == "-" {
                (dn, acc) = (rc(&acc), rc(&dn));
            }
            ok += matches!((&dn[..], &acc[..]), (b"GT", b"AG") | (b"GC", b"AG") | (b"AT", b"AC")) as usize;
        }
        motif_n += introns.len();
        motif_ok += ok;
        want.entry(gn).or_default().insert(introns.clone());
        rows.push(Row { exons, tn, gn, cov, ident, ok, introns });
    }
    let chain = |v: &[Iv]| v.iter().map(|(a, b)| format!("{a}-{b}")).collect::<Vec<_>>().join(",");
    std::fs::write(format!("{out}/concordant.tsv"), concordant.iter().map(|(c, s, i)| format!("{c}\t{s}\t{}\n", chain(i))).collect::<String>())?;
    std::fs::write(format!("{out}/informed.tsv"), informed.iter().map(|(c, a, b, s)| format!("{c}\t{a}\t{b}\t{s}\n")).collect::<String>())?;
    if std::env::var("PROJECT_NO_TIERS").is_ok_and(|v| !v.is_empty()) {
        return Ok(());
    }
    // tiers: one BAM pass per target copy, keeping only the projected chains. tied = a SECONDARY record with the exact
    // chain whose AS >= 0.98 x the molecule's genome-wide best
    let known: FxHashSet<String> = super::contigs_of(bam)?.into_iter().map(|c| c.0).collect();
    let none = FxHashSet::default();
    type Tier = (FxHashMap<Vec<Iv>, [usize; 3]>, usize);
    let tiers: Vec<Tier> = rustle::pool(opt.threads)?.install(|| {
        (0..gmeta.len()).into_par_iter().map(|gn| -> Result<Tier> {
            let (g, wanted) = (&gmeta[gn], want.get(&gn).unwrap_or(&none));
            let m = member(g);
            ensure!(known.contains(&m.chrom), "{bam} has no contig {}", m.chrom);
            let (mut d, mut t): (FxHashMap<Vec<Iv>, [usize; 3]>, usize) = Default::default();
            fetch(bam, &m.chrom, g.off, g.off + g.len, |r, x| {
                if x.skip() {
                    return Ok(());
                }
                let q = name(r);
                // a secondary counts when its AS >= 0.98 x the molecule's best
                let tied = || -> Result<bool> { Ok(best_as.get(&q).is_some_and(|b| *b != 0) && tag(r, b"AS")?.is_some_and(|s| s as f64 >= 0.98 * best_as[&q] as f64)) };
                if x.start < m.end && x.end > m.start && (!x.secondary() || tied()?) {
                    t += 1; // r1522 T: placements at the locus proper
                }
                if !x.spliced() {
                    return Ok(());
                }
                let c = x.chain();
                if !wanted.contains(&c) {
                    return Ok(());
                }
                if !x.secondary() {
                    let e = d.entry(c).or_default();
                    e[0] += 1;
                    e[2] += !rival.contains(&q) as usize; // r1627: a primary record of a molecule with no rival placement
                } else {
                    let e = d.entry(c).or_default();
                    e[1] += tied()? as usize;
                }
                Ok(())
            })?;
            Ok((d, t))
        }).collect::<Result<Vec<_>>>()
    })?;
    // every target, with its T (r1522 gate); all targets are visited so the arm-G base control can be cut
    let mut w = create(&format!("{out}/targets.tsv"))?;
    writeln!(w, "target\tfamily\tcopy\tchrom\tstart\tend\treads\tT\ttids")?;
    let fam_name = |f: usize| fams.get_index(f).unwrap().0;
    for (gn, g) in gmeta.iter().enumerate() {
        let m = member(g);
        writeln!(w, "G{gn}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", fam_name(g.fam), m.idx, m.chrom, m.start, m.end, m.reads, tiers[gn].1, m.tx.iter().map(|&t| tx.get_index(t).unwrap().0.as_str()).collect::<Vec<_>>().join(","))?;
    }
    w.flush()?;
    let mut gained: IndexMap<(usize, usize), BTreeSet<&str>> = IndexMap::new();
    let mut ws = Vec::new();
    for k in ["own", "tied", "none"] {
        ws.push(create(&format!("{out}/tier_{k}.gtf"))?);
    }
    let mut w = create(&format!("{out}/projected.gtf"))?;
    for (i, row) in rows.iter().enumerate() {
        let [n_pri, n_tied, n_clean] = tiers[row.gn].0.get(&row.introns).copied().unwrap_or_default();
        let ti = if n_pri > 0 { 0 } else if n_tied > 0 { 1 } else { 2 };
        let tier = ["own", "tied", "none"][ti];
        *cnt.entry(tier).or_default() += 1;
        let (g, t) = (&gmeta[row.gn], &tmeta[row.tn]);
        let m = member(g);
        if m.reads <= 2 {
            gained.entry((g.fam, g.m)).or_default().insert(tier);
        }
        let (c, s, f, mi) = (&m.chrom, &m.strand, fam_name(g.fam), &m.idx);
        let pid = format!("PJ{i}_{f}_{mi}");
        let mut lines = format!("{c}\tproject\ttranscript\t{}\t{}\t.\t{s}\t.\tgene_id \"{f}_{mi}\"; transcript_id \"{pid}\"; tier \"{tier}\"; template \"{}\"; from_copy \"{}\"; cov \"{:.3}\"; ident \"{:.3}\"; motif \"{}/{}\"; n_primary \"{n_pri}\"; n_tied \"{n_tied}\"; n_clean \"{n_clean}\";\n", row.exons[0].0 + 1, row.exons.last().unwrap().1, tx.get_index(t.tid).unwrap().0, t.copy, row.cov, row.ident, row.ok, row.introns.len());
        for (x, y) in &row.exons {
            lines += &format!("{c}\tproject\texon\t{}\t{y}\t.\t{s}\t.\tgene_id \"{f}_{mi}\"; transcript_id \"{pid}\";\n", x + 1);
        }
        w.write_all(lines.as_bytes())?;
        ws[ti].write_all(lines.as_bytes())?;
    }
    w.flush()?;
    for h in &mut ws {
        h.flush()?;
    }
    // base control: the arm's own transcripts at the target copies
    let tids: BTreeSet<&str> = gmeta.iter().flat_map(|g| member(g).tx.iter().map(|&t| tx.get_index(t).unwrap().0.as_str())).collect();
    std::fs::write(format!("{out}/base_tids.txt"), tids.iter().copied().collect::<Vec<_>>().join("\n") + "\n")?;
    let mut w = create(&format!("{out}/base.gtf"))?;
    for l in read_text(gtf)?.split_inclusive('\n') {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 8 && tids.contains(rustle::quoted(f[8], "transcript_id \"").with_context(|| format!("no transcript_id: {l}"))?) {
            w.write_all(l.as_bytes())?;
        }
    }
    w.flush()?;
    let low = fams.values().flatten().filter(|m| m.reads <= 2 && on_target(&m.chrom)).count();
    let has = |k: &str| gained.values().filter(|v| v.contains(k)).count();
    let summary = format!(
        "families {} templates {} targets {} pairs_aligned {}\nfilters: {{{}}}\nmotif canonical {motif_ok}/{motif_n} = {:.4} (bar >= 0.95)\nreach: low-read target copies (<= 2 reads) {low}, gaining >= 1 projected chain {} = {:.3} (bar >= 0.5); by tier own {} tied {} none-only {}\n",
        fams.len(), tmeta.len(), gmeta.len(), best.len(),
        cnt.iter().map(|(k, v)| format!("'{k}': {v}")).collect::<Vec<_>>().join(", "),
        motif_ok as f64 / motif_n.max(1) as f64,
        gained.len(), gained.len() as f64 / low.max(1) as f64, has("own"), has("tied"), gained.values().filter(|v| v.len() == 1 && v.contains("none")).count()
    );
    std::fs::write(format!("{out}/summary.txt"), &summary)?;
    println!("{summary}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn attributes_follow_the_scripts_regex_and_rc_keeps_other_letters() {
        let a = "gene_id \"G1\"; transcript_id \"T 1\"; ref_transcript_id \"X\"; reads \"7\"; transcript_id \"T2\";";
        assert_eq!(attr(a, "transcript_id"), Some("T2")); // the last one, and never the tail of another key
        assert_eq!(attr("ref_transcript_id \"X\";", "transcript_id"), None);
        assert_eq!(attr(a, "reads"), Some("7"));
        assert_eq!(attr("gene_id \"G1", "gene_id"), None);
        assert_eq!(rc(b"ACGTNR"), b"RNACGT");
        assert!(digits("12") && !digits("") && !digits("-1") && !digits("1.5"));
    }

    #[test]
    fn a_gtf_gives_sorted_exons_and_introns_in_file_order() {
        let p = std::env::temp_dir().join(format!("project_models_{}.gtf", std::process::id()));
        std::fs::write(&p, "c\tx\ttranscript\t1\t50\t.\t+\t.\tgene_id \"g\"; transcript_id \"b\"; reads \"3\";\nc\tx\texon\t41\t50\t.\t+\t.\tgene_id \"g\"; transcript_id \"b\";\nc\tx\texon\t1\t10\t.\t+\t.\tgene_id \"g\"; transcript_id \"b\";\nc\tx\ttranscript\t1\t9\t.\t-\t.\tgene_id \"g\"; transcript_id \"a\";\nc\tx\texon\t1\t9\t.\t-\t.\tgene_id \"g\"; transcript_id \"a\";\n").unwrap();
        let tx = read_gtf(p.to_str().unwrap()).unwrap();
        std::fs::remove_file(&p).unwrap();
        assert_eq!(tx.keys().collect::<Vec<_>>(), ["b", "a"]);
        assert_eq!((tx["b"].exons.clone(), tx["b"].introns.clone(), tx["a"].introns.len(), tx["a"].strand.as_str()), (vec![(0, 10), (40, 50)], vec![(10, 40)], 0, "-"));
    }
}
