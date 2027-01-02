//! Rustle — multi-copy gene-family analysis over long-read RNA (great-ape pan-transcriptomics).
//!
//! The project lives in the family-analysis modules: families family definition, copies copy assignment under
//! MAPQ-0 ambiguity, missing reference-absent / missing copies (detect and flag) — over `genome` plus two
//! small foundational modules (`types` for the deterministic hash aliases, `bam` for BAM opening and
//! CIGAR exon blocks). Every binary imports only these.
//!
//! The legacy StringTie assembler + network-flow stack (~50k lines, ~55 modules) was RETIRED on
//! 2026-07-14; see `docs/RETIREMENT_AND_MIGRATION.md`. Its residue was removed in three steps:
//! 2026-09-20 (StringTie-exact presets, the VG-HMM rescue cluster, the dropped ASJ objective's modules;
//! tag `retired-modules-2026-09-20`) and 2026-09-24 (the bundle/read types, `RunConfig`, the dead half
//! of `bam`, `util::constants`, and the `minimizers`/`bridge_detector`/`repeat_catalog` modules; tag
//! `notebook-2026-09-24`). Build new work in `family`.

pub mod bam;
/// BAM and FASTA files without samtools: sort, index, cut, merge.
pub mod bam_file;
/// The copies of a family aligned to each other (rustle copy-label, rustle group-counts).
pub mod copy_align;
pub mod genome;
/// Shares reads between the loci or transcripts they fit.
pub mod em;
pub mod end_artifacts;
pub mod guide;
/// Count-based cov / TPM on a GTF's transcript lines (copy_assign, rustle gtf-tpm; row 2499).
pub mod gtf_tpm;
pub mod sample_counts;
pub mod types;

pub mod family;

/// Copy phasing (bench/missing_graph/missing_port.py in Rust, 2026-10-24): reads of a family phased into haplotypes per copy, allele slots, copies the reference lacks, tied-read assignment.
pub mod copy_phasing;

/// Vendored sedef-rs (segmental duplications): `rustle sd-scan`, the driver's `sd` stage.
pub mod sedef;

// Re-export the family modules themselves so `crate::<module>` paths keep compiling.
pub use family::arms;
pub use family::bridge_regroup;
pub use family::candidates;
pub use family::copy_assign;
pub use family::denovo_pipeline;
pub use family::fam_from_gtf;
pub use family::family_hierarchy;
pub use family::family_detect;
pub use family::missing_copy;

// Re-export merged submodules at the crate root.
pub use family::arms::catalog_input;
pub use family::arms::collapse_enumerate;
pub use family::arms::copy_graph;
pub use family::arms::copy_split;
pub use family::arms::from_genome;
pub use family::arms::genome_projection;
pub use family::arms::linearize;
pub use family::arms::parcn;
pub use family::arms::readonly_copy_number;
pub use family::arms::run_cache;
pub use family::arms::seq_utils;
pub use family::arms::single_copy;
pub use family::arms::vg_realign;

pub use family::denovo_pipeline::denovo_assemble;

pub use family::fam_from_gtf::annotation_families;

pub use family::family_detect::mosaic;
pub use family::family_detect::read_conflict;

pub use family::candidates::absent_copy;

/// Backwards-compatible alias: the `candidate_copies` binary's library module.
pub use family::candidates as candidate_copies;

#[cfg(test)]
mod module_status_tests {
    //! Every module of `src/family.rs` declares what it is (the registry document was dropped 2026-12-21).
    //!
    //! ⚠⚠ **WHY THIS EXISTS.** A `//!` header is a CLAIM, and a reachability survey of all 53 modules
    //! (ledger §6dj) found **30 of them disagreeing with what their callers actually support** — several
    //! describing themselves in the present tense as live analysis stages while having ZERO production
    //! callers. Shipped docstrings have also carried findings that were later retracted. These tests
    //! cannot verify a header's prose, but they CAN force every module to declare what it is, and stop
    //! the registry drifting away from the module set.

    const TAGS: &[&str] = &[
        "SHIPPED-DEFAULT", // reachable with no env var and no non-default flag — this is the method
        "OPT-IN", // built and wired, behind a flag that defaults OFF — an arm, not the method
        "OTHER-BINARY", // live, but only from a binary other than gw_family_catalog / copy_assign
        "REFUTED", // implemented, MEASURED, and the measurement went against it — kept as an instrument
        "TEST-ONLY", // no non-test callers anywhere in src/ — dead in every shipped binary
        "INFRASTRUCTURE", // shared utility with no independent objective claim
        "AMBIGUOUS", // could not be determined — must not be the resting state of a module
    ];

    fn module_files() -> Vec<(String, String)> {
        // The family modules are inline in src/family.rs. Top-level modules start at column 0:
        // `pub mod X {`. We extract each block up to the next top-level module or EOF.
        let src = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/src/family.rs"))
            .expect("read src/family.rs");
        let mut out = Vec::new();
        let lines: Vec<&str> = src.lines().collect();
        let mut starts: Vec<usize> = Vec::new();
        for (i, line) in lines.iter().enumerate() {
            if line.starts_with("pub mod ") && line.trim().ends_with('{') {
                starts.push(i);
            }
        }
        for (k, &s) in starts.iter().enumerate() {
            let line = lines[s];
            let name = line["pub mod ".len()..line.trim().len() - 1]
                .trim()
                .split_whitespace()
                .next()
                .unwrap_or("");
            let end = starts.get(k + 1).copied().unwrap_or(lines.len());
            let body = &lines[s + 1..end.saturating_sub(1)]; // exclude closing `}`
            out.push((format!("{name}.rs"), body.join("\n")));
        }
        out.sort();
        out
    }

    /// Every module must say what it is. A new module cannot be added without declaring whether it
    /// ships, is an opt-in arm, or is not reachable at all.
    #[test]
    fn every_module_declares_a_status() {
        let mut missing = Vec::new();
        let mut bad = Vec::new();
        for (name, src) in module_files() {
            match src
                .lines()
                .find(|l| l.trim_start().starts_with("//! **STATUS:**"))
            {
                None => missing.push(name),
                Some(l) => {
                    let rest = l.trim_start().trim_start_matches("//! **STATUS:**").trim();
                    if !TAGS.iter().any(|t| rest.starts_with(t)) {
                        bad.push(format!("{name}: {rest}"));
                    }
                }
            }
        }
        assert!(
            missing.is_empty(),
            "these modules declare no `//! **STATUS:** <TAG>` line: {missing:#?}"
        );
        assert!(
            bad.is_empty(),
            "unknown status tag; allowed are {TAGS:?}: {bad:#?}"
        );
    }
}

/// Union-find root with path halving (the halving moves links only, never the root returned).
pub fn uf_find(p: &mut [usize], mut x: usize) -> usize {
    while p[x] != x {
        p[x] = p[p[x]];
        x = p[x];
    }
    x
}

/// Union-find join: `p[find(a)] = find(b)` when the roots differ.
pub fn uf_union(p: &mut [usize], a: usize, b: usize) {
    let (ra, rb) = (uf_find(p, a), uf_find(p, b));
    if ra != rb {
        p[ra] = rb;
    }
}

/// RFC 1321 digest; its byte order is the order of Python's hexdigest
pub fn md5(msg: &[u8]) -> [u8; 16] {
    const S: [u32; 16] = [7, 12, 17, 22, 5, 9, 14, 20, 4, 11, 16, 23, 6, 10, 15, 21];
    let k: [u32; 64] = std::array::from_fn(|i| ((i as f64 + 1.0).sin().abs() * 4294967296.0) as u32);
    let mut h: [u32; 4] = [0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476];
    let mut m = msg.to_vec();
    m.push(0x80);
    while m.len() % 64 != 56 {
        m.push(0);
    }
    m.extend_from_slice(&((msg.len() as u64) * 8).to_le_bytes());
    for chunk in m.chunks(64) {
        let w: [u32; 16] = std::array::from_fn(|i| u32::from_le_bytes([chunk[4 * i], chunk[4 * i + 1], chunk[4 * i + 2], chunk[4 * i + 3]]));
        let [mut a, mut b, mut c, mut d] = h;
        for i in 0..64 {
            let (f, g) = match i / 16 {
                0 => ((b & c) | (!b & d), i),
                1 => ((d & b) | (!d & c), (5 * i + 1) % 16),
                2 => (b ^ c ^ d, (3 * i + 5) % 16),
                _ => (c ^ (b | !d), (7 * i) % 16),
            };
            let x = a.wrapping_add(f).wrapping_add(k[i]).wrapping_add(w[g]);
            (a, d, c) = (d, c, b);
            b = b.wrapping_add(x.rotate_left(S[(i / 16) * 4 + i % 4]));
        }
        h = [h[0].wrapping_add(a), h[1].wrapping_add(b), h[2].wrapping_add(c), h[3].wrapping_add(d)];
    }
    let mut out = [0u8; 16];
    for (i, w) in h.iter().enumerate() {
        out[4 * i..4 * i + 4].copy_from_slice(&w.to_le_bytes());
    }
    out
}

/// A whole number of a table column, with the text in the error (the helper binaries' `int`).
pub fn int(s: &str) -> anyhow::Result<i64> {
    use anyhow::Context;
    s.trim().parse().with_context(|| format!("not a whole number: {s:?}"))
}

/// Python's format(v, '.Pg') (P >= 1, '.6g' = '%g'); Rust's exponent formatting rounds the exact value half to even, as
/// Python and C's printf do. -0.0 prints `-0`, as both do.
pub fn py_g(v: f64, p: usize) -> String {
    if v.is_nan() {
        return "nan".into();
    }
    if v.is_infinite() {
        return if v > 0.0 { "inf" } else { "-inf" }.into();
    }
    if v == 0.0 {
        return if v.is_sign_negative() { "-0" } else { "0" }.into();
    }
    let e = format!("{:.*e}", p - 1, v);
    let (mant, exp) = e.split_once('e').unwrap();
    let exp: i64 = exp.parse().unwrap();
    let strip = |s: &str| if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').to_string() } else { s.to_string() };
    if -4 <= exp && exp < p as i64 {
        strip(&format!("{:.*}", (p as i64 - 1 - exp) as usize, v))
    } else {
        format!("{}e{}{:02}", strip(mant), if exp < 0 { '-' } else { '+' }, exp.abs())
    }
}

/// re.findall(r'(\d+)([SET])', cigar): a digit run counts only when an operation of `set` follows it directly
pub fn cigar_ops(s: &str, set: &[u8]) -> Vec<(i64, u8)> {
    let (c, mut out, mut i) = (s.as_bytes(), Vec::new(), 0);
    while i < c.len() {
        if !c[i].is_ascii_digit() {
            i += 1;
            continue;
        }
        let j = i + c[i..].iter().take_while(|x| x.is_ascii_digit()).count();
        if j < c.len() && set.contains(&c[j]) {
            out.push((s[i..j].parse().unwrap_or(i64::MAX), c[j]));
            i = j + 1;
        } else {
            i = j;
        }
    }
    out
}

/// Python's `sum()` of floats (since 3.12: Neumaier's compensated sum).
pub fn py_sum(xs: impl IntoIterator<Item = f64>) -> f64 {
    let (mut f, mut c) = (0.0f64, 0.0f64);
    for x in xs {
        let t = f + x;
        c += if f.abs() >= x.abs() { (f - t) + x } else { (x - t) + f };
        f = t;
    }
    if c != 0.0 && c.is_finite() {
        f += c;
    }
    f
}

/// One or more ASCII digits and nothing else.
pub fn digits(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|c| c.is_ascii_digit())
}

/// The minimap2 to run: `$RUSTLE_MINIMAP2`, else the one on PATH.
pub fn minimap2() -> String {
    std::env::var("RUSTLE_MINIMAP2").unwrap_or_else(|_| "minimap2".into())
}

/// Shared bases of two sorted lists of disjoint half-open intervals.
pub fn shared_bases(a: &[(i64, i64)], b: &[(i64, i64)]) -> i64 {
    let (mut n, mut i, mut j) = (0, 0, 0);
    while i < a.len() && j < b.len() {
        n += (a[i].1.min(b[j].1) - a[i].0.max(b[j].0)).max(0);
        if a[i].1 < b[j].1 { i += 1 } else { j += 1 }
    }
    n
}

/// numpy's pairwise sum of a contiguous float64 array
pub fn psum(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        return a.iter().fold(0.0, |s, x| s + x);
    }
    if n <= 128 {
        let mut r = [a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]];
        let m = n - n % 8;
        for i in (8..m).step_by(8) {
            for j in 0..8 {
                r[j] += a[i + j];
            }
        }
        let mut s = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        for x in &a[m..] {
            s += x;
        }
        return s;
    }
    let mut h = n / 2;
    h -= h % 8;
    psum(&a[..h]) + psum(&a[h..])
}

/// A rayon pool of `threads` workers (at least one).
pub fn pool(threads: usize) -> anyhow::Result<rayon::ThreadPool> {
    Ok(rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build()?)
}

/// The introns of sorted exons: (end of one exon, start of the next), in the exons' own coordinates.
pub fn introns_of<T: Copy>(e: &[(T, T)]) -> impl Iterator<Item = (T, T)> + '_ {
    e.windows(2).map(|w| (w[0].1, w[1].0))
}

/// A folder that is removed, with everything in it, when this is dropped: on every way out, errors included.
pub struct TempFolder(pub std::path::PathBuf);

impl TempFolder {
    pub fn create(path: impl Into<std::path::PathBuf>) -> anyhow::Result<TempFolder> {
        let p = path.into();
        std::fs::create_dir_all(&p).map_err(|e| anyhow::anyhow!("create {}: {e}", p.display()))?;
        Ok(TempFolder(p))
    }
}

impl Drop for TempFolder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// A text file with Python's line ends (text mode turns `\r\n` and a lone `\r` into `\n`).
pub fn read_text(path: &str) -> anyhow::Result<String> {
    use anyhow::Context as _;
    let t = std::fs::read_to_string(path).with_context(|| format!("read {path}"))?;
    Ok(if t.contains('\r') { t.replace("\r\n", "\n").replace('\r', "\n") } else { t })
}

/// Intervals sorted and joined where they overlap or touch (`a <= last end`).
pub fn merge_ivs<T: Ord + Copy>(mut iv: Vec<(T, T)>) -> Vec<(T, T)> {
    iv.sort_unstable();
    let mut out: Vec<(T, T)> = Vec::with_capacity(iv.len());
    for (a, b) in iv {
        match out.last_mut() {
            Some(l) if a <= l.1 => l.1 = l.1.max(b),
            _ => out.push((a, b)),
        }
    }
    out
}

/// end_choice.supported (tools/end_choice.py): the most extended read end that max(2, a tenth of the reads) reach within
/// `w`; none such: the middle of the densest 2 w window. `up` = +1 when a larger coordinate is the more extended end.
pub fn supported_end(v: &[i64], up: i64, w: i64) -> i64 {
    let mut a = v.to_vec();
    a.sort_unstable();
    let n = a.len();
    let need = 2.max(n.div_ceil(10));
    let within = |x: i64| a.partition_point(|y| *y <= x + w) - a.partition_point(|y| *y < x - w);
    let hit = if up > 0 { a.iter().rev().find(|x| within(**x) >= need) } else { a.iter().find(|x| within(**x) >= need) };
    if let Some(x) = hit {
        return *x;
    }
    let right = |i: usize| a.partition_point(|y| *y <= a[i] + 2 * w);
    let best = (0..n).fold(0, |b, i| if (right(i) - i, up * a[i]) > (right(b) - b, up * a[b]) { i } else { b }); // the first of equals
    let win = &a[best..right(best)];
    win[win.len() / 2]
}

/// 0-based column of SEDEF's fracMatch (identity) in a table, from its first data row: 20 when that field is a fraction
/// (the published CHM13 / gorilla tables), else 21 (upstream SEDEF, tools/sedef/run_sedef.sh).
pub fn sedef_identity_column(row: &[&str]) -> usize {
    if row[20].contains('.') { 20 } else { 21 }
}

/// A text file, inflated when the name ends in `.gz`.
pub fn open_text(path: &str) -> anyhow::Result<Box<dyn std::io::BufRead>> {
    use anyhow::Context as _;
    use std::io::BufReader;
    let f = std::fs::File::open(path).with_context(|| format!("open {path}"))?;
    Ok(if path.ends_with(".gz") {
        Box::new(BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(f)))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, f))
    })
}

/// What `f` makes of the lines of a table (without `#` lines and empty ones), in file order; read in blocks of 64 MB, whose lines are
/// parsed side by side. For the score table of a BAM: 0.1 to 4 GB, one line per molecule.
pub fn table_lines<T: Send>(path: &str, f: impl Fn(&str) -> anyhow::Result<Option<T>> + Sync) -> anyhow::Result<Vec<T>> {
    use anyhow::Context as _;
    use rayon::prelude::*;
    use std::io::{BufRead, Read};
    let (mut r, mut out, mut block) = (open_text(path)?, Vec::new(), Vec::new());
    loop {
        block.clear();
        if r.by_ref().take(64 << 20).read_to_end(&mut block).with_context(|| format!("read {path}"))? == 0 {
            return Ok(out);
        }
        r.read_until(b'\n', &mut block)?;
        let text = std::str::from_utf8(&block).with_context(|| format!("{path} is not text"))?;
        out.extend(text.par_lines().filter(|l| !l.is_empty() && !l.starts_with('#')).filter_map(|l| f(l).transpose()).collect::<anyhow::Result<Vec<T>>>()?);
    }
}

/// Shared bases of two places (contig, start, end) as a share of the longer one.
pub fn reciprocal_overlap(a: (&str, u64, u64), b: (&str, u64, u64)) -> f64 {
    let (lo, hi) = (a.1.max(b.1), a.2.min(b.2));
    if a.0 != b.0 || hi <= lo {
        return 0.0;
    }
    let ov = (hi - lo) as f64;
    (ov / (a.2 - a.1).max(1) as f64).min(ov / (b.2 - b.1).max(1) as f64)
}

/// SplitMix64: the same test sequences in every run.
#[cfg(test)]
pub(crate) mod test_rng {
    pub struct SplitMix64(pub u64);
    impl SplitMix64 {
        pub fn next_u64(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
    }
    pub fn rand_seq(n: usize, seed: u64) -> Vec<u8> {
        let mut rng = SplitMix64(seed);
        (0..n).map(|_| b"ACGT"[(rng.next_u64() % 4) as usize]).collect()
    }
}

/// Bytes of memory a new process can take now (MemAvailable); usize::MAX when the system does not say.
pub fn free_memory() -> usize {
    let t = std::fs::read_to_string("/proc/meminfo").unwrap_or_default();
    t.lines().find_map(|l| l.strip_prefix("MemAvailable:")?.trim().strip_suffix(" kB")?.parse::<usize>().ok()).map_or(usize::MAX, |kb| kb * 1024)
}

/// A buffered new file, the path in the error.
pub fn create(path: &str) -> anyhow::Result<std::io::BufWriter<std::fs::File>> {
    use anyhow::Context as _;
    Ok(std::io::BufWriter::new(std::fs::File::create(path).with_context(|| format!("create {path}"))?))
}

/// Can `made` be used again: it is there and no older than any of the files it was made from (one that is missing does not count).
pub fn up_to_date(made: &str, from: &[&str]) -> bool {
    let time = |p: &str| std::fs::metadata(p).and_then(|m| m.modified()).ok();
    time(made).is_some_and(|t| from.iter().filter_map(|p| time(p)).all(|x| x <= t))
}

/// A whole file, through a temporary name beside it.
pub fn put_file(path: &str, text: &str) -> anyhow::Result<()> {
    use anyhow::Context as _;
    let tmp = format!("{path}.tmp");
    std::fs::write(&tmp, text).with_context(|| format!("write {tmp}"))?;
    std::fs::rename(&tmp, path).with_context(|| format!("rename {tmp} to {path}"))
}

/// The value of `key "..."` in a GTF attribute column: the FIRST occurrence of `key "` (the same substring rule as
/// `mcl_families::gtf_loci` and the scripts' `re.search(k + ' "([^"]*)"')`), up to the next `"`; may be empty.
pub fn gtf_attr<'a>(s: &'a str, key: &str) -> Option<&'a str> {
    let pat = format!("{key} \"");
    let i = s.find(&pat)? + pat.len();
    let j = s[i..].find('"')? + i;
    Some(&s[i..j])
}

/// The attributes of a GTF or GFF3 line: (is it GTF, the pairs in file order). GTF: every `KEY "VALUE"`.
pub fn attr_pairs(s: &str) -> (bool, Vec<(&str, &str)>) {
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
    (false, s.trim().split(';').filter_map(|x| x.split_once('=')).map(|(k, v)| (k.trim_start(), v)).collect())
}

/// The value of the last `key` of [`attr_pairs`].
pub fn last_attr<'a>(a: &[(&'a str, &'a str)], key: &str) -> Option<&'a str> {
    a.iter().rev().find(|(k, _)| *k == key).map(|(_, v)| *v)
}

/// The first non-empty value of the GTF attribute `key`, never the tail of another name (`reads` in `matched_reads`).
pub fn whole_attr<'a>(s: &'a str, key: &str) -> Option<&'a str> {
    let pat = format!("{key} \"");
    let mut at = 0;
    while let Some(p) = s[at..].find(&pat) {
        let a = at + p + pat.len();
        let n = s[a..].find('"')?;
        if n > 0 && !s[..at + p].ends_with(|c: char| c.is_alphanumeric() || c == '_') {
            return Some(&s[a..a + n]);
        }
        at += p + 1;
    }
    None
}

/// The first non-empty VALUE of `KEY "VALUE"` in a GTF attribute column (re.search(r'KEY "([^"]+)"')); `key` ends with the
/// opening quote.
pub fn quoted<'a>(s: &'a str, key: &str) -> Option<&'a str> {
    let mut from = 0;
    while let Some(p) = s[from..].find(key) {
        let v = from + p + key.len();
        match s[v..].find('"') {
            Some(n) if n > 0 => return Some(&s[v..v + n]),
            Some(_) => from += p + 1,
            None => return None,
        }
    }
    None
}

/// An environment setting that is unset (or empty) gives `None`; one that is set must parse, or the run stops with a message
/// naming it. Audit 2026-11-19: `.parse().ok()` let a typo (`0,98`, `1e-3 `, `3_000_000`) silently become the default, so an
/// experiment arm could be recorded as "no effect" when it never ran. Surrounding whitespace is ignored.
pub fn env_opt<T: std::str::FromStr>(key: &str) -> Option<T> {
    match std::env::var(key) {
        Ok(v) if !v.trim().is_empty() => match v.trim().parse() {
            Ok(x) => Some(x),
            Err(_) => panic!("{key}={v:?} is not a valid value (unset it for the default)"),
        },
        _ => None,
    }
}

/// [`env_opt`] with a default for an unset variable.
pub fn env_parse<T: std::str::FromStr>(key: &str, default: T) -> T {
    env_opt(key).unwrap_or(default)
}

/// An on/off setting: unset, empty or `0` = off, `1` = on; anything else stops the run (audit 2026-12-07: `=true` used to
/// read as off without a word, because only the exact string `1` counted).
pub fn env_on(key: &str) -> bool {
    match std::env::var(key) {
        Ok(v) => match v.trim() {
            "" | "0" => false,
            "1" => true,
            _ => panic!("{key}={v:?} must be 0 or 1"),
        },
        Err(_) => false,
    }
}

/// `step_on` of tools/rustle_pipeline.sh, for the steps the program decides itself: a word in RUSTLE_OFF turns the step off, in
/// RUSTLE_ON on; off wins. The driver refuses unknown words.
pub fn step_on(word: &str, default: bool) -> bool {
    step_of(word, default, &std::env::var("RUSTLE_OFF").unwrap_or_default(), &std::env::var("RUSTLE_ON").unwrap_or_default())
}

fn step_of(word: &str, default: bool, off: &str, on: &str) -> bool {
    let has = |l: &str| l.split([',', ' ']).any(|w| w == word);
    !has(off) && (default || has(on))
}

/// The older, laxer on/off rule of the experiment knobs: any value but empty or exactly `0` is on (so `true`, ` 0` and
/// `no` are on, where [`env_on`] stops the run); unset or not UTF-8 = off.
pub fn env_set(name: &str) -> bool {
    std::env::var(name).is_ok_and(|v| v != "0" && !v.is_empty())
}

/// (psi, exon_map) Aligned blocks (q0, t0, n); on the minus strand the query runs backwards from `qe`.
pub fn cigar_blocks(cg: &str, qs: i64, qe: i64, ts: i64, plus: bool) -> Vec<(i64, i64, i64)> {
    let (mut out, mut q, mut t, mut n, mut digits) = (Vec::new(), if plus { qs } else { qe }, ts, 0i64, false);
    let dir = if plus { 1 } else { -1 };
    for c in cg.bytes() {
        if c.is_ascii_digit() {
            (n, digits) = (n * 10 + (c - b'0') as i64, true);
            continue;
        }
        match c {
            b'M' | b'=' | b'X' if digits => {
                out.push((if plus { q } else { q - n }, t, n));
                q += dir * n;
                t += n;
            }
            b'I' if digits => q += dir * n,
            b'D' | b'N' if digits => t += n,
            _ => {}
        }
        (n, digits) = (0, false);
    }
    out
}

/// Aligned segments (src0, src1, dst at src0, direction), sorted; `from_q`: the query is the source
pub fn seg_map(blocks: &[(i64, i64, i64)], plus: bool, from_q: bool) -> Vec<(i64, i64, i64, i64)> {
    let mut out: Vec<(i64, i64, i64, i64)> = blocks
        .iter()
        .map(|&(q0, t0, n)| {
            let (s, d) = if from_q { (q0, t0) } else { (t0, q0) };
            if plus { (s, s + n, d, 1) } else { (s, s + n, d + n - 1, -1) }
        })
        .collect();
    out.sort_unstable();
    out
}

#[cfg(test)]
mod shared_helper_tests {
    #[test]
    fn a_file_older_than_its_source_is_not_up_to_date() {
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str| d.path().join(n).to_str().unwrap().to_string();
        let at = |n: &str, s: u64| std::fs::File::create(p(n)).unwrap().set_modified(std::time::UNIX_EPOCH + std::time::Duration::from_secs(s)).unwrap();
        at("made", 10);
        at("old", 9);
        at("new", 11);
        let ok = |from: &[&str]| super::up_to_date(&p("made"), &from.iter().map(|f| p(f)).collect::<Vec<_>>().iter().map(String::as_str).collect::<Vec<_>>());
        assert!(ok(&["old"]) && ok(&["old", "missing"]) && !ok(&["old", "new"]) && !super::up_to_date(&p("missing"), &[]));
    }

    #[test]
    fn table_lines_keep_the_order_and_the_first_error() {
        let d = tempfile::tempdir().unwrap();
        let p = d.path().join("t.tsv").to_string_lossy().into_owned();
        std::fs::write(&p, format!("#head\n{}\n\nlast", (0..5000).map(|i| i.to_string()).collect::<Vec<_>>().join("\n"))).unwrap();
        let got = super::table_lines(&p, |l| Ok((l == "last" || super::int(l)? % 2 == 1).then(|| l.to_string()))).unwrap();
        assert_eq!((got.len(), got[1].as_str(), got[2500].as_str()), (2501, "3", "last"));
        assert!(super::table_lines(&p, |l| super::int(l).map(Some)).is_err());
    }

    #[test]
    fn md5_is_md5() {
        assert_eq!(super::md5(b"").iter().map(|b| format!("{b:02x}")).collect::<String>(), "d41d8cd98f00b204e9800998ecf8427e");
    }

    #[test]
    fn a_step_word_is_matched_whole_and_off_wins() {
        assert!(crate::step_of("graph", true, "", "") && !crate::step_of("graph", false, "graph-sites", "graph-sites"));
        assert!(!crate::step_of("graph", true, "nmd, graph", "graph") && crate::step_of("graph", false, "", "nmd,graph"));
    }

    #[test]
    fn py_g_cigar_ops_and_introns_of_follow_their_originals() {
        use super::*;
        // Python's format(v, 'g') / '.3g'
        let g: Vec<String> = [0.0, -0.0, 1e-5, 123456.0, 1234567.0, 0.1 + 0.2, f64::NAN, f64::NEG_INFINITY].iter().map(|v| py_g(*v, 6)).collect();
        assert_eq!(g, ["0", "-0", "1e-05", "123456", "1.23457e+06", "0.3", "nan", "-inf"]);
        assert_eq!((py_g(0.125, 2), py_g(125.0, 2)), ("0.12".into(), "1.2e+02".into()));
        // re.findall(r'(\d+)([=XID])', s): a number counts only when one of the set follows it
        assert_eq!(cigar_ops("5S10=2X3I4D7N", b"=XID"), [(10, b'='), (2, b'X'), (3, b'I'), (4, b'D')]);
        assert_eq!(cigar_ops("12a3=", b"="), [(3, b'=')]);
        assert_eq!(introns_of(&[(1, 10), (20, 30), (40, 50)]).collect::<Vec<_>>(), [(10, 20), (30, 40)]);
    }
}

#[cfg(test)]
mod env_parse_tests {
    // each test uses its own variable names: tests run in parallel threads of one process
    #[test]
    fn unset_or_empty_is_the_default_and_a_set_value_must_parse() {
        std::env::remove_var("RUSTLE_TEST_ENVP_A");
        assert_eq!(super::env_parse("RUSTLE_TEST_ENVP_A", 7usize), 7);
        std::env::set_var("RUSTLE_TEST_ENVP_A", "  ");
        assert_eq!(super::env_parse("RUSTLE_TEST_ENVP_A", 7usize), 7);
        std::env::set_var("RUSTLE_TEST_ENVP_A", " 12 ");
        assert_eq!(super::env_parse("RUSTLE_TEST_ENVP_A", 7usize), 12);
        std::env::set_var("RUSTLE_TEST_ENVP_B", "0,98");
        let r = std::panic::catch_unwind(|| super::env_parse("RUSTLE_TEST_ENVP_B", 0.5f64));
        assert!(r.is_err(), "a typo must stop the run, not become the default");
    }

    #[test]
    fn env_set_is_on_for_anything_but_unset_empty_or_0() {
        for (v, on) in [("", false), ("0", false), ("1", true), (" 0", true), ("true", true)] {
            std::env::set_var("RUSTLE_TEST_ENVSET", v);
            assert_eq!(super::env_set("RUSTLE_TEST_ENVSET"), on, "{v:?}");
        }
        std::env::remove_var("RUSTLE_TEST_ENVSET");
        assert!(!super::env_set("RUSTLE_TEST_ENVSET"));
    }

    #[test]
    fn attributes_of_both_formats() {
        let (gtf, a) = super::attr_pairs("gene_id \"g\"; gene_name \"A; B\"; level 2; tag \"x\"; tag \"y\"; empty \"\";");
        let get = |k: &str| super::last_attr(&a, k);
        assert!(gtf);
        assert_eq!((get("gene_name"), get("tag"), get("empty"), get("level")), (Some("A; B"), Some("y"), Some(""), None));
        let (gtf, a) = super::attr_pairs("ID=gene-A; Name=A;Dbxref=GeneID:1,HGNC:HGNC:5;");
        assert!(!gtf);
        assert_eq!((super::last_attr(&a, "Name"), super::last_attr(&a, "Dbxref")), (Some("A"), Some("GeneID:1,HGNC:HGNC:5")));
        let s = "ref_gene_id \"R\"; gene_id \"\"; gene_id \"A; B\"";
        assert_eq!((super::whole_attr(s, "gene_id"), super::whole_attr(s, "id")), (Some("A; B"), None));
    }

    #[test]
    fn the_cache_key_changes_when_a_file_named_by_a_setting_changes() {
        use crate::run_cache::env_fingerprint;
        let dir = std::env::temp_dir().join(format!("rustle_envfp_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = dir.join("w.bed");
        std::fs::write(&f, "chr1\t0\t10\n").unwrap();
        std::env::set_var("RUSTLE_TEST_ENVFP_FILE", &f);
        let k1 = env_fingerprint(&[]);
        std::fs::write(&f, "chr1\t0\t10\nchr2\t0\t10\n").unwrap();
        let k2 = env_fingerprint(&[]);
        std::env::remove_var("RUSTLE_TEST_ENVFP_FILE");
        let _ = std::fs::remove_dir_all(&dir);
        let line = |k: &str| k.lines().filter(|l| l.contains("RUSTLE_TEST_ENVFP_FILE")).collect::<Vec<_>>().join("\n");
        assert_ne!(line(&k1), line(&k2), "an edited file must change the key");
        assert!(line(&k1).contains("envfile"), "{k1}");
    }
}

