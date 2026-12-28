//! BAM and FASTA files without samtools: sort, index, cut, merge, FASTQ (audit 2026-12-26). Records are handled as the bytes they
//! have in the file; `b` below is always one record WITH its four bytes of length. A BAM is written together with its index.
use anyhow::{bail, ensure, Context, Result};
use noodles_bgzf::writer::CompressionLevel;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Write};
use std::os::unix::fs::FileExt as _;

/// The empty block that ends every BGZF file: without it the file was cut off (a copy that stopped, a full disk).
const EOF_MARK: [u8; 28] = [0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0];
/// no record reaches this window (in [`ContigIndex::first`])
const NONE: u64 = u64::MAX;

fn i32_at(b: &[u8], i: usize) -> i32 {
    i32::from_le_bytes(b[i..i + 4].try_into().unwrap())
}

pub fn flag(b: &[u8]) -> u16 {
    u16::from_le_bytes([b[18], b[19]])
}

/// The read's name, without the final NUL.
pub fn name(b: &[u8]) -> &[u8] {
    &b[36..(35 + b[12] as usize).max(36)]
}

/// Where a record lies: contig number (-1 = none), start, end (0-based, half-open; one base for a record without aligned bases).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Place {
    pub tid: i32,
    pub beg: i64,
    pub end: i64,
    pub mapped: bool,
}

pub fn place(b: &[u8]) -> Place {
    let (tid, beg, mapped) = (i32_at(b, 4), i32_at(b, 8) as i64, flag(b) & 4 == 0);
    let cigar = 36 + b[12] as usize;
    let n = if mapped { u16::from_le_bytes([b[16], b[17]]) as usize } else { 0 };
    let len: i64 = b[cigar..cigar + 4 * n].chunks_exact(4).map(|c| u32::from_le_bytes(c.try_into().unwrap())).filter(|c| matches!(c & 15, 0 | 2 | 3 | 7 | 8)).map(|c| (c >> 4) as i64).sum();
    Place { tid, beg, end: beg + len.max(1), mapped }
}

/// samtools' coordinate order: contig (none last), start, forward strand first; equal ones keep the order they came in.
fn key(b: &[u8]) -> u64 {
    ((i32_at(b, 4) as u32 as u64) << 32) | ((((i32_at(b, 8) + 1) as u32) << 1) as u64) | (flag(b) >> 4 & 1) as u64
}

/// A BAM read record by record.
pub struct Raw {
    r: noodles_bgzf::MultithreadedReader<File>,
    path: String,
    /// the text of the header
    pub text: Vec<u8>,
    pub contigs: Vec<(String, i64)>,
}

impl Raw {
    pub fn open(path: &str, threads: usize) -> Result<Raw> {
        let f = File::open(path).with_context(|| format!("open {path}"))?;
        let mut r = noodles_bgzf::MultithreadedReader::with_worker_count(std::num::NonZeroUsize::new(threads.max(1)).unwrap(), f);
        let mut take = |n: usize| -> Result<Vec<u8>> {
            let mut b = vec![0; n];
            r.read_exact(&mut b).with_context(|| format!("{path}: the header ends early"))?;
            Ok(b)
        };
        ensure!(take(4)? == b"BAM\x01", "{path} is not a BAM");
        let mut end = [0; EOF_MARK.len()];
        let f = File::open(path)?;
        f.read_exact_at(&mut end, f.metadata()?.len().saturating_sub(EOF_MARK.len() as u64))?;
        ensure!(end == EOF_MARK, "{path} is truncated: its end marker is missing");
        let n = i32_at(&take(4)?, 0) as usize;
        let mut text = take(n)?;
        while text.last() == Some(&0) {
            text.pop();
        }
        let mut contigs = Vec::new();
        for _ in 0..i32_at(&take(4)?, 0) {
            let n = i32_at(&take(4)?, 0) as usize;
            let name = take(n)?;
            contigs.push((String::from_utf8_lossy(&name[..n.saturating_sub(1)]).into_owned(), i32_at(&take(4)?, 0) as i64));
        }
        Ok(Raw { r, path: path.into(), text, contigs })
    }

    /// The next record into `b`; false at the end of the file.
    pub fn next(&mut self, b: &mut Vec<u8>) -> Result<bool> {
        next_record(&mut self.r, &self.path, b)
    }

    fn at(&self) -> u64 {
        self.r.virtual_position().into()
    }
}

fn next_record(r: &mut impl BufRead, path: &str, b: &mut Vec<u8>) -> Result<bool> {
    if r.fill_buf().with_context(|| format!("read {path}"))?.is_empty() {
        return Ok(false);
    }
    b.resize(4, 0);
    r.read_exact(b).with_context(|| format!("{path} is truncated"))?;
    let n = i32_at(b, 0);
    ensure!(n >= 32, "{path}: a record of {n} bytes");
    b.resize(4 + n as usize, 0);
    r.read_exact(&mut b[4..]).with_context(|| format!("{path} is truncated"))?;
    Ok(true)
}

#[derive(Default)]
struct ContigIndex {
    bins: rustc_hash::FxHashMap<u32, Vec<(u64, u64)>>,
    /// per 16 kb window the first record that reaches it, or NONE
    first: Vec<u64>,
    span: Option<(u64, u64)>,
    mapped: u64,
    unmapped: u64,
}

/// A `.bai`, filled record by record in file order.
#[derive(Default)]
pub struct Index {
    /// the contigs that hold a record, by number: a piece of a draft genome's file touches a few of 100,000
    contigs: Vec<(usize, ContigIndex)>,
    no_place: u64,
    last: (i32, i64),
}

impl Index {
    /// a record at the virtual offsets `from`..`to`
    pub fn add(&mut self, p: Place, from: u64, to: u64) -> Result<()> {
        if p.tid < 0 {
            self.no_place += 1;
            self.last = (i32::MAX, 0);
            return Ok(());
        }
        ensure!((p.tid, p.beg.max(0)) >= self.last, "the records are not in coordinate order");
        ensure!(p.end <= 1 << 29, "a record ends at {}: a .bai holds contigs of up to 512 Mb", p.end);
        self.last = (p.tid, p.beg.max(0));
        let c = self.contig(p.tid as usize);
        let (beg, end) = (p.beg.max(0) as u64, p.end.max(1) as u64 - 1);
        // the smallest bin that holds the record (SAM specification, 5.3)
        let bin = [(14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)].iter().find(|x| beg >> x.0 == end >> x.0).map_or(0, |x| x.1 + (beg >> x.0) as u32);
        push_chunk(c.bins.entry(bin).or_default(), (from, to));
        if p.mapped {
            c.mapped += 1;
            let (a, z) = ((beg >> 14) as usize, (end >> 14) as usize);
            if c.first.len() <= z {
                c.first.resize(z + 1, NONE);
            }
            c.first[a..=z].iter_mut().filter(|x| **x == NONE).for_each(|x| *x = from);
        } else {
            c.unmapped += 1;
        }
        c.span = Some((c.span.map_or(from, |s| s.0), to));
        Ok(())
    }

    /// contig `t`, which is the last one or a new one behind it
    fn contig(&mut self, t: usize) -> &mut ContigIndex {
        if self.contigs.last().is_none_or(|c| c.0 != t) {
            self.contigs.push((t, ContigIndex::default()));
        }
        &mut self.contigs.last_mut().unwrap().1
    }

    /// The records of `o` follow; its offsets count from byte `at` of the file.
    pub fn append(&mut self, o: Index, at: u64) {
        let up = |x: u64| x + (at << 16);
        for (t, n) in o.contigs {
            let c = self.contig(t);
            for (bin, chunks) in n.bins {
                let to = c.bins.entry(bin).or_default();
                chunks.into_iter().for_each(|(a, z)| push_chunk(to, (up(a), up(z))));
            }
            if c.first.len() < n.first.len() {
                c.first.resize(n.first.len(), NONE);
            }
            c.first.iter_mut().zip(n.first).filter(|(x, y)| **x == NONE && *y != NONE).for_each(|(x, y)| *x = up(y));
            if let Some((a, z)) = n.span {
                c.span = Some((c.span.map_or(up(a), |s| s.0), up(z)));
            }
            c.mapped += n.mapped;
            c.unmapped += n.unmapped;
        }
        self.no_place += o.no_place;
    }

    /// Writes the index of a BAM with `n` contigs, through a temporary name.
    pub fn write(self, path: &str, n: usize) -> Result<()> {
        ensure!(self.contigs.last().is_none_or(|c| c.0 < n), "{path}: a record on contig {:?} of {n}", self.contigs.last().map(|c| c.0 + 1));
        let mut some = self.contigs.into_iter().peekable();
        let tmp = format!("{path}.tmp");
        let mut w = crate::create(&tmp)?;
        w.write_all(b"BAI\x01")?;
        w.write_all(&(n as u32).to_le_bytes())?;
        for t in 0..n {
            let mut c = some.next_if(|c| c.0 == t).map(|c| c.1).unwrap_or_default();
            let mut bins: Vec<(u32, Vec<(u64, u64)>)> = c.bins.into_iter().collect();
            bins.sort_unstable_by_key(|x| x.0);
            if let Some(s) = c.span {
                bins.push((37450, vec![s, (c.mapped, c.unmapped)])); // the counts, where samtools idxstats has them
            }
            w.write_all(&(bins.len() as u32).to_le_bytes())?;
            for (b, chunks) in bins {
                w.write_all(&b.to_le_bytes())?;
                w.write_all(&(chunks.len() as u32).to_le_bytes())?;
                for (a, z) in chunks {
                    w.write_all(&a.to_le_bytes())?;
                    w.write_all(&z.to_le_bytes())?;
                }
            }
            // a window without a record takes the next one's offset, as htslib does
            for i in (1..c.first.len()).rev() {
                if c.first[i - 1] == NONE {
                    c.first[i - 1] = c.first[i];
                }
            }
            w.write_all(&(c.first.len() as u32).to_le_bytes())?;
            for x in c.first {
                w.write_all(&x.to_le_bytes())?;
            }
        }
        w.write_all(&self.no_place.to_le_bytes())?;
        w.into_inner()?;
        std::fs::rename(&tmp, path).with_context(|| format!("rename {tmp}"))
    }
}

fn push_chunk(v: &mut Vec<(u64, u64)>, (a, z): (u64, u64)) {
    match v.last_mut() {
        Some(l) if a >> 16 <= l.1 >> 16 => l.1 = z,
        _ => v.push((a, z)),
    }
}

/// Writes `path`.bai.
pub fn index(path: &str, threads: usize) -> Result<()> {
    let mut r = Raw::open(path, threads)?;
    let (mut x, mut b) = (Index::default(), Vec::new());
    loop {
        let from = r.at();
        if !r.next(&mut b)? {
            break;
        }
        x.add(place(&b), from, r.at()).with_context(|| format!("index {path}: is it sorted by coordinate?"))?;
    }
    x.write(&format!("{path}.bai"), r.contigs.len())
}

/// One BGZF stream without the end marker.
fn squeeze(level: CompressionLevel, f: impl FnOnce(&mut noodles_bgzf::Writer<Vec<u8>>) -> Result<()>) -> Result<Vec<u8>> {
    let mut w = noodles_bgzf::writer::Builder::default().set_compression_level(level).build_from_writer(Vec::new());
    f(&mut w)?;
    let mut v = w.finish()?;
    v.truncate(v.len() - EOF_MARK.len());
    Ok(v)
}

/// Writes a BAM from records given in file order; compression runs on the rayon threads, a batch at a time.
pub struct Out {
    f: File,
    path: String,
    at: u64,
    n: usize,
    index: Index,
    batch: Vec<u8>,
    level: CompressionLevel,
}

impl Out {
    const BATCH: usize = 64 << 20;

    /// `text` = the header's lines
    pub fn create(path: &str, text: &[u8], contigs: &[(String, i64)], level: CompressionLevel) -> Result<Out> {
        let mut f = File::create(path).with_context(|| format!("create {path}"))?;
        let head = squeeze(level, |w| {
            w.write_all(b"BAM\x01")?;
            w.write_all(&(text.len() as u32).to_le_bytes())?;
            w.write_all(text)?;
            w.write_all(&(contigs.len() as u32).to_le_bytes())?;
            for (c, len) in contigs {
                w.write_all(&(c.len() as u32 + 1).to_le_bytes())?;
                w.write_all(c.as_bytes())?;
                w.write_all(&[0])?;
                w.write_all(&(*len as u32).to_le_bytes())?;
            }
            Ok(())
        })?;
        f.write_all(&head)?;
        Ok(Out { f, path: path.into(), at: head.len() as u64, n: contigs.len(), index: Index::default(), batch: Vec::new(), level })
    }

    pub fn push(&mut self, b: &[u8]) -> Result<()> {
        self.batch.extend_from_slice(b);
        if self.batch.len() >= Self::BATCH { self.flush() } else { Ok(()) }
    }

    fn flush(&mut self) -> Result<()> {
        let b = std::mem::take(&mut self.batch);
        let (mut recs, mut left) = (Vec::new(), &b[..]);
        while !left.is_empty() {
            let (rec, rest) = left.split_at(4 + i32_at(left, 0) as usize);
            recs.push(rec);
            left = rest;
        }
        self.put(&recs)?;
        self.batch = b;
        self.batch.clear();
        Ok(())
    }

    /// Records in file order, compressed in pieces of about 1 MB side by side. After `push`, `flush` comes first.
    fn put(&mut self, recs: &[&[u8]]) -> Result<()> {
        let (mut cuts, mut size) = (vec![0], 0);
        for (i, r) in recs.iter().enumerate() {
            size += r.len();
            if size >= 1 << 20 || i + 1 == recs.len() {
                cuts.push(i + 1);
                size = 0;
            }
        }
        let level = self.level;
        let parts: Vec<(Vec<u8>, Index)> = cuts
            .par_windows(2)
            .map(|c| {
                let mut x = Index::default();
                let v = squeeze(level, |w| {
                    recs[c[0]..c[1]].iter().try_for_each(|rec| {
                        let from = u64::from(w.virtual_position());
                        w.write_all(rec)?;
                        x.add(place(rec), from, w.virtual_position().into())
                    })
                })?;
                Ok((v, x))
            })
            .collect::<Result<_>>()?;
        for (v, x) in parts {
            self.f.write_all(&v).with_context(|| format!("write {}", self.path))?;
            self.index.append(x, self.at);
            self.at += v.len() as u64;
        }
        Ok(())
    }

    /// The end marker, and with `index` the `.bai` beside the file.
    pub fn finish(mut self, index: Option<&str>) -> Result<()> {
        self.flush()?;
        self.f.write_all(&EOF_MARK)?;
        index.map_or(Ok(()), |p| self.index.write(p, self.n))
    }
}

/// The SAM text of `input` (minimap2 -a) as a coordinate-sorted BAM with its index: `samtools sort` and `samtools index`. At most about
/// `mem` bytes of records are held; beyond that sorted pieces go to files beside `out`. Returns the primary alignments.
pub fn sort(input: impl Read, out: &str, mem: usize) -> Result<usize> {
    let mut input = BufReader::with_capacity(1 << 20, input);
    let mut head = Vec::new();
    while input.fill_buf()?.first() == Some(&b'@') {
        input.read_until(b'\n', &mut head)?;
    }
    let header = noodles_sam::io::Reader::new(&head[..]).read_header().context("the SAM header")?;
    let contigs: Vec<(String, i64)> = header.reference_sequences().iter().map(|(n, s)| (n.to_string(), usize::from(s.length()) as i64)).collect();
    ensure!(!contigs.is_empty(), "no @SQ line in the input: is it the output of minimap2 -a?");
    let text = coordinate_sorted(&String::from_utf8(head).context("the SAM header")?);
    let runs = crate::TempFolder::create(format!("{out}.sort.{}", std::process::id()))?;
    let run_name = |i: usize| runs.0.join(i.to_string()).to_string_lossy().into_owned();
    let (mut blobs, mut held, mut n_runs, mut primary): (Vec<Vec<u8>>, usize, usize, usize) = (Vec::new(), 0, 0, 0);
    let mut write = |blobs: &mut Vec<Vec<u8>>, path: &str, level, index: Option<&str>| -> Result<()> {
        let mut order: Vec<(u64, u32, u32)> = blobs
            .par_iter()
            .enumerate()
            .flat_map_iter(|(k, b)| {
                let mut i = 0;
                std::iter::from_fn(move || {
                    (i < b.len()).then(|| {
                        let at = i;
                        i += 4 + i32_at(b, i) as usize;
                        (key(&b[at..]), k as u32, at as u32)
                    })
                })
            })
            .collect();
        order.par_sort_unstable(); // equal keys: the order they came in
        let mut w = Out::create(path, text.as_bytes(), &contigs, level)?;
        for some in order.chunks(1 << 16) {
            let rec = |x: &(u64, u32, u32)| {
                let b = &blobs[x.1 as usize][x.2 as usize..];
                &b[..4 + i32_at(b, 0) as usize]
            };
            let recs: Vec<&[u8]> = some.par_iter().map(rec).collect();
            primary += recs.par_iter().filter(|b| flag(b) & 0x904 == 0).count();
            w.put(&recs)?;
        }
        blobs.clear();
        w.finish(index)
    };
    let (mut chunk, mut rest) = (Vec::new(), Vec::new());
    loop {
        chunk.append(&mut rest);
        let n = input.by_ref().take(64 << 20).read_to_end(&mut chunk)?;
        if n > 0 {
            let Some(cut) = chunk.iter().rposition(|c| *c == b'\n') else { rest.append(&mut chunk); continue };
            rest.extend_from_slice(&chunk[cut + 1..]);
            chunk.truncate(cut + 1);
        }
        let mut lines: Vec<&[u8]> = Vec::new(); // pieces of whole lines, about 1 MB each
        let mut left = &chunk[..];
        while !left.is_empty() {
            let from = left.len().min(1 << 20) - 1;
            let end = left[from..].iter().position(|c| *c == b'\n').map_or(left.len(), |i| from + i + 1);
            let (a, b) = left.split_at(end);
            lines.push(a);
            left = b;
        }
        let new: Vec<Vec<u8>> = lines.par_iter().map(|l| to_bam(l, &header)).collect::<Result<_>>()?;
        held += new.iter().map(|b| b.len()).sum::<usize>();
        blobs.extend(new);
        chunk.clear();
        if n == 0 {
            break;
        }
        if held >= mem {
            write(&mut blobs, &run_name(n_runs), CompressionLevel::FAST, None)?;
            (n_runs, held) = (n_runs + 1, 0);
        }
    }
    let bai = format!("{out}.bai");
    if n_runs == 0 {
        write(&mut blobs, out, CompressionLevel::default(), Some(&bai))?;
        return Ok(primary);
    }
    if !blobs.is_empty() {
        write(&mut blobs, &run_name(n_runs), CompressionLevel::FAST, None)?;
        n_runs += 1;
    }
    merge(&(0..n_runs).map(run_name).collect::<Vec<_>>(), text.as_bytes(), out)?;
    Ok(primary)
}

/// the header text with SO:coordinate on its @HD line
fn coordinate_sorted(head: &str) -> String {
    let (hd, rest) = if head.starts_with("@HD") { head.split_once('\n').unwrap_or((head, "")) } else { ("@HD\tVN:1.6", head) };
    let keep: Vec<&str> = hd.split('\t').filter(|f| !["SO:", "GO:", "SS:"].iter().any(|t| f.starts_with(t))).collect();
    format!("{}\tSO:coordinate\n{rest}", keep.join("\t"))
}

/// whole SAM lines -> BAM records, one after the other
fn to_bam(lines: &[u8], header: &noodles_sam::Header) -> Result<Vec<u8>> {
    use noodles_sam::alignment::io::Write as _;
    // direct-RNA reads may be written with U, which the encoder would store as N; samtools stores T
    let mut t = std::borrow::Cow::Borrowed(lines);
    if lines.split(|c| *c == b'\n').any(|l| l.split(|c| *c == b'\t').nth(9).is_some_and(|s| s.iter().any(|c| matches!(c, b'U' | b'u')))) {
        let mut tabs = 0;
        for c in t.to_mut() {
            match *c {
                b'\n' => tabs = 0,
                b'\t' => tabs += 1,
                b'U' | b'u' if tabs == 9 => *c = b'T',
                _ => {}
            }
        }
    }
    let lines = &t[..];
    let mut r = noodles_sam::io::Reader::new(lines);
    let mut w = noodles_bam::io::Writer::from(Vec::with_capacity(lines.len()));
    let mut rec = noodles_sam::Record::default();
    while r.read_record(&mut rec).context("a SAM line")? > 0 {
        w.write_alignment_record(header, &rec).with_context(|| format!("the SAM record of {}", rec.name().map(|n| n.to_string()).unwrap_or_default()))?;
    }
    let mut v = w.into_inner();
    v.shrink_to_fit(); // held until the sort: the room for the text is twice what the records take
    Ok(v)
}

/// Sorted BAMs with the same contigs into one, with its index; at equal places the earlier file's records come first.
pub fn merge(files: &[String], text: &[u8], out: &str) -> Result<()> {
    let workers = (rayon::current_num_threads() / files.len().max(1)).clamp(1, 4);
    let mut from: Vec<(Raw, Vec<u8>)> = files.iter().map(|f| Ok((Raw::open(f, workers)?, Vec::new()))).collect::<Result<_>>()?;
    let contigs = from.first().context("no BAM to merge")?.0.contigs.clone();
    let mut heap = std::collections::BinaryHeap::new();
    for (i, (r, b)) in from.iter_mut().enumerate() {
        ensure!(r.contigs == contigs, "{} and {} have other contigs", files[i], files[0]);
        if r.next(b)? {
            heap.push(std::cmp::Reverse((key(b), i)));
        }
    }
    let mut w = Out::create(out, text, &contigs, CompressionLevel::default())?;
    while let Some(mut top) = heap.peek_mut() {
        let i = top.0 .1;
        let (r, b) = &mut from[i];
        w.push(b)?;
        if r.next(b)? {
            top.0 .0 = key(b);
        } else {
            std::collections::binary_heap::PeekMut::pop(top);
        }
    }
    w.finish(Some(&format!("{out}.bai")))
}

/// Header lines of several BAMs over the same contigs: the first file's, then the @RG, @PG and @CO lines only later ones have.
/// An ID stands once: a later file's @PG with a taken one becomes ID.2, ID.3, ... (samples mapped one by one: same program, other
/// command line), a later @RG with a taken one is left out (its reads keep the ID).
pub fn joined_header(files: &[String]) -> Result<String> {
    let mut out = String::new();
    let mut seen = std::collections::HashSet::new();
    let mut ids = std::collections::HashSet::new();
    for (i, f) in files.iter().enumerate() {
        let mut renamed = std::collections::HashMap::<String, String>::new();
        for l in String::from_utf8_lossy(&Raw::open(f, 1)?.text).lines() {
            if !(i == 0 || ["@RG", "@PG", "@CO"].iter().any(|t| l.starts_with(t))) || !seen.insert(l.to_string()) {
                continue;
            }
            let mut l = l.to_string();
            if let Some(id) = l.split('\t').find_map(|f| f.strip_prefix("ID:")).filter(|_| l.starts_with("@RG") || l.starts_with("@PG")).map(String::from) {
                let kind = l[..3].to_string();
                if !ids.insert((kind.clone(), id.clone())) {
                    if kind == "@RG" {
                        continue;
                    }
                    let new = (i + 1..).map(|n| format!("{id}.{n}")).find(|n| ids.insert((kind.clone(), n.clone()))).unwrap();
                    renamed.insert(id, new);
                }
                if kind == "@PG" {
                    let field = |f: &str| match f.split_at_checked(3) {
                        Some((t @ ("ID:" | "PP:"), v)) => format!("{t}{}", renamed.get(v).map_or(v, |n| n)),
                        _ => f.to_string(),
                    };
                    l = l.split('\t').map(field).collect::<Vec<_>>().join("\t");
                }
            }
            out += &l;
            out.push('\n');
        }
    }
    Ok(coordinate_sorted(&out))
}

/// The records of `bam` that lie on a region of `bed` (each once), have a name of `names` and none of the flags `exclude`, in file
/// order -> `out` and its index. `None` = no such condition. Returns the records written.
pub fn select(bam: &str, out: &str, bed: Option<&[(String, i64, i64)]>, names: Option<&std::collections::HashSet<Vec<u8>>>, exclude: u16, threads: usize) -> Result<usize> {
    let mut r = Raw::open(bam, threads)?;
    let mut n = 0;
    let mut w = Out::create(out, &r.text.clone(), &r.contigs.clone(), CompressionLevel::default())?;
    let mut put = |b: &[u8]| -> Result<()> {
        if flag(b) & exclude == 0 && names.is_none_or(|s| s.contains(name(b))) {
            n += 1;
            w.push(b)?;
        }
        Ok(())
    };
    let Some(bed) = bed else {
        let mut b = Vec::new();
        while r.next(&mut b)? {
            put(&b)?;
        }
        w.finish(Some(&format!("{out}.bai")))?;
        return Ok(n);
    };
    let mut by: rustc_hash::FxHashMap<&str, Vec<(i64, i64)>> = Default::default();
    for (c, a, z) in bed.iter().filter(|x| x.1 < x.2) {
        by.entry(c).or_default().push((*a, *z));
    }
    let mut one = noodles_bgzf::Reader::new(BufReader::with_capacity(1 << 17, File::open(bam)?)); // short reads at many places: one thread
    let mut b = Vec::new();
    for (tid, (c, _)) in r.contigs.iter().enumerate() {
        let ivs = crate::merge_ivs(by.remove(c.as_str()).unwrap_or_default());
        let mut done = i64::MIN; // end of the region before: a record that starts before it was written there, or ends before `a`
        for (a, z) in ivs {
            let Some(at) = crate::bam::offset_before(bam, tid, a.max(0) as u64)? else { continue };
            one.seek(at)?;
            while next_record(&mut one, bam, &mut b)? {
                let p = place(&b);
                if p.tid != tid as i32 || p.beg >= z {
                    break;
                }
                if p.end > a && p.beg >= done {
                    put(&b)?;
                }
            }
            done = z;
        }
    }
    w.finish(Some(&format!("{out}.bai")))?;
    Ok(n)
}

/// The name of every record.
pub fn record_names(bam: &str, threads: usize, w: &mut impl Write) -> Result<()> {
    let (mut r, mut b) = (Raw::open(bam, threads)?, Vec::new());
    while r.next(&mut b)? {
        w.write_all(name(&b))?;
        w.write_all(b"\n")?;
    }
    Ok(())
}

/// The reads of `bam`, each from its primary record, as FASTQ as sequenced (a reverse alignment turned back), or their names.
pub fn fastq(bam: &str, names: bool, threads: usize, w: &mut impl Write) -> Result<()> {
    let mut r = Raw::open(bam, threads)?;
    let (mut b, mut seq, mut qual) = (Vec::new(), Vec::new(), Vec::new());
    while r.next(&mut b)? {
        if flag(&b) & 0x900 != 0 {
            continue;
        }
        if names {
            w.write_all(name(&b))?;
            w.write_all(b"\n")?;
            continue;
        }
        let n = i32_at(&b, 20) as usize;
        let at = 36 + b[12] as usize + 4 * u16::from_le_bytes([b[16], b[17]]) as usize;
        let q = at + n.div_ceil(2);
        seq.clear();
        seq.extend((0..n).map(|i| b"=ACMGRSVTWYHKDBN"[(b[at + i / 2] >> (4 * (1 - i % 2)) & 15) as usize]));
        qual.clear();
        // no quality in the file: 1, samtools' default
        qual.extend(b[q..q + n].iter().map(|x| if *x == 255 { b'"' } else { (x + 33).min(126) }));
        if flag(&b) & 16 != 0 {
            seq = crate::seq_utils::revcomp_keep_case(&seq);
            qual.reverse();
        }
        w.write_all(b"@")?;
        w.write_all(name(&b))?;
        for x in [&b"\n"[..], &seq, b"\n+\n", &qual, b"\n"] {
            w.write_all(x)?;
        }
    }
    Ok(())
}

/// (place in the file, place in the text) of every block of a bgzip file, from the blocks' headers: what a `.gzi` holds.
fn bgzip_blocks(path: &str) -> Result<Vec<(u64, u64)>> {
    let f = File::open(path).with_context(|| format!("open {path}"))?;
    let (len, mut at, mut text, mut out) = (f.metadata()?.len(), 0, 0, Vec::new());
    while at < len {
        let mut h = [0; 18];
        f.read_exact_at(&mut h, at).with_context(|| format!("{path} is truncated"))?;
        ensure!(h[..4] == [0x1f, 0x8b, 8, 4] && h[12..14] == *b"BC", "{path} is gzip, not bgzip: decompress it, or compress it with bgzip");
        let next = at + u16::from_le_bytes([h[16], h[17]]) as u64 + 1;
        let mut n = [0; 4];
        f.read_exact_at(&mut n, next - 4).with_context(|| format!("{path} is truncated"))?;
        out.push((at, text));
        text += u32::from_le_bytes(n) as u64;
        at = next;
    }
    Ok(out)
}

/// Writes `path`.fai (`samtools faidx`); of a bgzip file too.
pub fn fasta_index(path: &str) -> Result<()> {
    let f = File::open(path).with_context(|| format!("open {path}"))?;
    let mut r: Box<dyn BufRead> = if path.ends_with(".gz") {
        bgzip_blocks(path)?; // refuses plain gzip
        Box::new(noodles_bgzf::MultithreadedReader::with_worker_count(std::num::NonZeroUsize::new(crate::bam::bgzf_workers()).unwrap(), f))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, f))
    };
    let (mut out, mut line, mut at) = (String::new(), Vec::new(), 0u64);
    // name, bases, offset, bases and bytes per line; whether a line shorter than those before has been seen
    let mut cur: Option<(String, u64, u64, u64, u64)> = None;
    let mut last_line = false;
    let mut seen = std::collections::HashSet::new();
    loop {
        line.clear();
        let n = r.read_until(b'\n', &mut line)? as u64;
        at += n;
        if n == 0 || line[0] == b'>' {
            if let Some((c, bases, from, per, width)) = cur.take() {
                out += &format!("{c}\t{bases}\t{from}\t{per}\t{width}\n");
            }
            if n == 0 {
                break;
            }
            let c = String::from_utf8_lossy(&line[1..]).split_whitespace().next().unwrap_or("").to_string();
            ensure!(seen.insert(c.clone()), "{path}: two sequences are named {c}");
            (cur, last_line) = (Some((c, 0, at, 0, 0)), false);
            continue;
        }
        let bases = line.trim_ascii_end().len() as u64;
        let Some((c, len, _, per, width)) = &mut cur else { bail!("{path} is not a FASTA: it does not start with `>`") };
        ensure!(!last_line || bases == 0, "{path}: the lines of {c} differ in length: rewrite it with lines of one length");
        if *width == 0 {
            (*per, *width) = (bases, n);
        } else {
            ensure!(bases <= *per, "{path}: the lines of {c} differ in length: rewrite it with lines of one length");
        }
        last_line = bases < *per || n != *width;
        *len += bases;
    }
    ensure!(!out.is_empty(), "{path} holds no sequence");
    crate::put_file(&format!("{path}.fai"), &out)
}

/// Sequences of a FASTA, plain or bgzip, as they are written there; a region is a contig or `contig:first-last` (1-based). A missing index is made.
pub fn fasta_regions(path: &str, regions: &[String]) -> Result<Vec<Vec<u8>>> {
    if !std::path::Path::new(&format!("{path}.fai")).exists() {
        fasta_index(path)?;
    }
    // region -> contig, first base, end; `len` = the contig's length
    let parse = |r: &str, len: &dyn Fn(&str) -> Option<u64>| -> Option<(String, i64, i64)> {
        if let Some(n) = len(r) {
            return Some((r.into(), 0, n as i64));
        }
        let (c, x) = r.rsplit_once(':')?;
        let (a, z) = x.split_once('-')?;
        Some((c.into(), a.parse::<i64>().ok()? - 1, z.parse().ok()?))
    };
    if !path.ends_with(".gz") {
        let fa = crate::genome::IndexedFasta::open(path).with_context(|| format!("open {path}"))?;
        return regions.iter().map(|r| parse(r, &|c| fa.contig_length(c)).and_then(|(c, a, z)| fa.fetch(&c, a, z)).with_context(|| format!("{path} has no {r}"))).collect();
    }
    let text = std::fs::read_to_string(format!("{path}.fai"))?;
    let mut fai: std::collections::HashMap<&str, [u64; 4]> = Default::default(); // bases, offset, bases and bytes per line
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        ensure!(f.len() >= 5, "{path}.fai: a short line: {l}");
        fai.insert(f[0], [f[1].parse()?, f[2].parse()?, f[3].parse()?, f[4].parse()?]);
    }
    let blocks = bgzip_blocks(path)?;
    let mut r = noodles_bgzf::Reader::new(File::open(path)?);
    regions
        .iter()
        .map(|g| {
            let (c, a, z) = parse(g, &|c| fai.get(c).map(|x| x[0])).with_context(|| format!("{path} has no {g}"))?;
            let [len, from, per, width] = *fai.get(c.as_str()).with_context(|| format!("{path} has no {c}"))?;
            let (a, z) = ((a.max(0) as u64).min(len), (z.max(0) as u64).min(len));
            if a >= z {
                return Ok(Vec::new());
            }
            let byte = |p: u64| from + p / per * width + p % per;
            r.seek_by_uncompressed_position(&blocks, byte(a))?;
            let mut s = vec![0; (byte(z - 1) + 1 - byte(a)) as usize];
            r.read_exact(&mut s).with_context(|| format!("{path} ends inside {g}"))?;
            s.retain(|b| !b.is_ascii_whitespace());
            Ok(s)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAM: &str = "@HD\tVN:1.6\tSO:unsorted\tGO:query\n@SQ\tSN:a\tLN:100000\n@SQ\tSN:empty\tLN:50\n@SQ\tSN:b\tLN:90000\n@PG\tID:m\n";

    fn sam() -> String {
        let mut s = SAM.to_string();
        for i in 0..400u32 {
            let (c, pos, fl) = (["b", "a"][(i % 2) as usize], 1 + (i * 7919) % 60000, [0, 16, 256, 2064][(i % 4) as usize]);
            s += &format!("r{i}\t{fl}\t{c}\t{pos}\t60\t5=20000N3=1I1X\t*\t0\t0\tACGTTGCANA\tABCDEFGHIJ\tms:i:{}\tde:f:0.01\n", i * 300);
        }
        s + "u1\t4\t*\t0\t0\t*\t*\t0\t0\tAACG\t*\nr0\t0\tb\t1\t0\t10=\t*\t0\t0\t*\t*\n"
    }

    fn all(p: &str) -> (Vec<Vec<u8>>, String) {
        let mut r = Raw::open(p, 1).unwrap();
        let (mut v, mut b) = (Vec::new(), Vec::new());
        while r.next(&mut b).unwrap() {
            v.push(b.clone());
        }
        (v, String::from_utf8(r.text.clone()).unwrap())
    }

    #[test]
    fn sorted_in_memory_and_through_files_is_the_same_and_the_index_finds_every_record() {
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str| d.path().join(n).to_string_lossy().into_owned();
        assert_eq!(sort(sam().as_bytes(), &p("m.bam"), 1 << 30).unwrap(), 201);
        assert_eq!(sort(sam().as_bytes(), &p("f.bam"), 1).unwrap(), 201);
        let (m, text) = all(&p("m.bam"));
        assert_eq!((m.len(), &text[..26]), (402, "@HD\tVN:1.6\tSO:coordinate\n@"));
        assert_eq!(all(&p("f.bam")).0, m);
        assert!(m.windows(2).all(|w| key(&w[0]) <= key(&w[1])) && name(&m[401]) == b"u1");
        // two equal places (r0, twice at b:1): the order of the input
        let at_b1: Vec<&[u8]> = m.iter().filter(|b| (place(b).tid, place(b).beg) == (2, 0)).map(|b| name(b)).collect();
        assert_eq!((at_b1.len(), at_b1[0], b"r0".as_slice()), (2, b"r0".as_slice(), at_b1[1]));
        // the index written with the file and the one made from it afterwards give the same answers
        let with = std::fs::read(p("m.bam.bai")).unwrap();
        index(&p("m.bam"), 2).unwrap();
        assert_eq!(std::fs::read(p("m.bam.bai")).unwrap(), with);
        let counts: Vec<Option<u64>> = crate::bam::contig_record_counts(&p("m.bam")).unwrap().into_iter().map(|x| x.1).collect();
        assert_eq!(counts, [Some(200), Some(0), Some(201)]);
        // a copy that stopped half way
        std::fs::write(p("cut.bam"), &std::fs::read(p("m.bam")).unwrap()[..3000]).unwrap();
        assert!(index(&p("cut.bam"), 1).unwrap_err().to_string().contains("truncated"));
        for (a, z) in [(0, 1), (20000, 20001), (59999, 80010), (89000, 90000)] {
            let want: Vec<&Vec<u8>> = m.iter().filter(|b| { let q = place(b); q.tid == 0 && q.beg < z && q.end > a }).collect();
            select(&p("m.bam"), &p("s.bam"), Some(&[("a".into(), a, z)]), None, 0, 1).unwrap();
            assert_eq!(all(&p("s.bam")).0.iter().collect::<Vec<_>>(), want, "a:{a}-{z}");
        }
    }

    #[test]
    fn select_writes_a_record_once_and_merge_joins() {
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str| d.path().join(n).to_string_lossy().into_owned();
        sort(sam().as_bytes(), &p("m.bam"), 1 << 30).unwrap();
        let bed = [("a".to_string(), 100, 200), ("a".into(), 5000, 30000), ("a".into(), 29000, 100000), ("a".into(), 0, 100), ("zz".into(), 1, 2)];
        let n = select(&p("m.bam"), &p("s.bam"), Some(&bed), None, 0x900, 1).unwrap();
        let (got, _) = all(&p("s.bam"));
        let want: Vec<Vec<u8>> = all(&p("m.bam")).0.into_iter().filter(|b| { let q = place(b); q.tid == 0 && flag(b) & 0x900 == 0 && (q.beg < 200 || q.end > 5000) }).collect();
        assert_eq!((n, &got), (want.len(), &want));
        let names = std::collections::HashSet::from([b"r0".to_vec(), b"u1".to_vec()]);
        assert_eq!(select(&p("m.bam"), &p("n.bam"), None, Some(&names), 0, 1).unwrap(), 3);
        let files = [p("n.bam"), p("m.bam")];
        merge(&files, joined_header(&files).unwrap().as_bytes(), &p("j.bam")).unwrap();
        let (j, text) = all(&p("j.bam"));
        assert_eq!((j.len(), text.matches("@PG").count()), (405, 1));
        assert!(j.windows(2).all(|w| key(&w[0]) <= key(&w[1])));
    }

    /// Samples mapped one by one: the same programs with other command lines.
    #[test]
    fn a_joined_header_names_a_program_once() {
        let d = tempfile::tempdir().unwrap();
        let files: Vec<String> = (0..3).map(|i| d.path().join(format!("{i}.bam")).to_string_lossy().into_owned()).collect();
        for (i, f) in files.iter().enumerate() {
            sort(format!("{SAM}@PG\tID:sort\tPP:m\tCL:{i}\n@PG\tID:view\tPP:sort\tCL:v{i}\n@RG\tID:g\tSM:s{i}\n").as_bytes(), f, 1 << 30).unwrap();
        }
        let h = joined_header(&files).unwrap();
        let lines: Vec<&str> = h.lines().filter(|l| l.starts_with("@PG") || l.starts_with("@RG")).collect();
        assert_eq!(lines, ["@PG\tID:m", "@PG\tID:sort\tPP:m\tCL:0", "@PG\tID:view\tPP:sort\tCL:v0", "@RG\tID:g\tSM:s0",
            "@PG\tID:sort.2\tPP:m\tCL:1", "@PG\tID:view.2\tPP:sort.2\tCL:v1", "@PG\tID:sort.3\tPP:m\tCL:2", "@PG\tID:view.3\tPP:sort.3\tCL:v2"]);
        merge(&files, h.as_bytes(), &d.path().join("j.bam").to_string_lossy()).unwrap();
        crate::bam::contig_record_counts(&d.path().join("j.bam").to_string_lossy()).unwrap(); // the strict reader takes it
    }

    #[test]
    fn fastq_turns_reverse_reads_back() {
        let d = tempfile::tempdir().unwrap();
        let p = d.path().join("m.bam").to_string_lossy().into_owned();
        sort(format!("{SAM}x\t16\ta\t5\t60\t5=\t*\t0\t0\tACGUN\tABCDE\ny\t4\t*\t0\t0\t*\t*\t0\t0\tAAC\t*\nx\t272\ta\t9\t0\t5=\t*\t0\t0\t*\t*\n").as_bytes(), &p, 1 << 30).unwrap();
        let mut w = Vec::new();
        fastq(&p, false, 1, &mut w).unwrap();
        assert_eq!(String::from_utf8(w).unwrap(), "@x\nNACGT\n+\nEDCBA\n@y\nAAC\n+\n\"\"\"\n");
        // the names of the reads (x once), and of the records (x also where only its secondary lies)
        let (mut one, mut all) = (Vec::new(), Vec::new());
        fastq(&p, true, 1, &mut one).unwrap();
        record_names(&p, 1, &mut all).unwrap();
        assert_eq!((&one[..], &all[..]), (&b"x\ny\n"[..], &b"x\nx\ny\n"[..]));
    }

    #[test]
    fn fasta_index_and_its_refusals() {
        let d = tempfile::tempdir().unwrap();
        let p = d.path().join("g.fa").to_string_lossy().into_owned();
        std::fs::write(&p, ">a x\nACGT\nACGT\nAc\n>e\n>b\nGG").unwrap();
        fasta_index(&p).unwrap();
        assert_eq!(std::fs::read_to_string(format!("{p}.fai")).unwrap(), "a\t10\t5\t4\t5\ne\t0\t21\t0\t0\nb\t2\t24\t2\t2\n");
        assert_eq!(fasta_regions(&p, &["a:4-10".into(), "b".into()]).unwrap(), [b"TACGTAc".to_vec(), b"GG".to_vec()]);
        assert!(fasta_regions(&p, &["c:1-2".into()]).is_err());
        // the same text as bgzip, in many blocks
        let mut text = std::fs::read(&p).unwrap();
        text.extend_from_slice(b"\n>long\n");
        let seq = crate::test_rng::rand_seq(200_000, 3);
        seq.chunks(60).for_each(|l| { text.extend_from_slice(l); text.push(b'\n') });
        let z = format!("{p}.gz");
        let mut w = noodles_bgzf::Writer::new(File::create(&z).unwrap());
        w.write_all(&text).unwrap();
        w.finish().unwrap();
        let got = fasta_regions(&z, &["a:4-10".into(), "long".into(), "long:65270-131099".into(), "e".into()]).unwrap();
        assert_eq!(got, [b"TACGTAc".to_vec(), seq.clone(), seq[65269..131099].to_vec(), vec![]]);
        let mut e = flate2::write::GzEncoder::new(File::create(&z).unwrap(), flate2::Compression::fast());
        e.write_all(&text).unwrap();
        e.finish().unwrap();
        assert!(fasta_index(&z).unwrap_err().to_string().contains("not bgzip"));
        for bad in [">a\nAC\nACGT\n", ">a\nACGT\nAC\nACGT\n", "ACGT\n", "", ">a\nA\n>a\nC\n"] {
            std::fs::write(&p, bad).unwrap();
            assert!(fasta_index(&p).is_err(), "{bad:?}");
        }
    }

    /// 12 MB of reads in 600 kb: the windows are contiguous, more than the one that 8 Mb steps give, and each read starts in one of them
    #[test]
    fn a_deep_place_is_cut_into_windows() {
        let d = tempfile::tempdir().unwrap();
        let p = d.path().join("d.bam").to_string_lossy().into_owned();
        let mut rng = crate::test_rng::SplitMix64(1);
        let mut s = "@SQ\tSN:c\tLN:9000000\n@SQ\tSN:e\tLN:20\n".to_string();
        for i in 0..1200u64 {
            let qual: String = (0..8000).map(|_| (33 + rng.next_u64() % 60) as u8 as char).collect();
            s += &format!("r{i}\t0\tc\t{}\t60\t8000M\t*\t0\t0\t{}\t{qual}\n", 1 + i * 500, String::from_utf8(crate::test_rng::rand_seq(8000, i)).unwrap());
        }
        sort(s.as_bytes(), &p, 1 << 30).unwrap();
        let w = crate::bam::windows(&p, "c", 9_000_000, 8_000_000);
        assert!(w.len() > 4 && w[0].0 == 0 && w[w.len() - 1].1 == 9_000_000 && w.windows(2).all(|x| x[0].1 == x[1].0), "{w:?}");
        let mut n = 0;
        for (a, z) in w {
            crate::bam::each_record(&p, "c", a, z, |_, start| { assert!((a..z).contains(&(start as u64))); n += 1; Ok(()) }).unwrap();
        }
        assert_eq!((n, crate::bam::windows(&p, "e", 20, 8_000_000)), (1200, vec![(0, 20)]));
    }
}
