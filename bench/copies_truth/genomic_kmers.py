#!/usr/bin/env python3
"""Register 2042: are the non-reference sequences the haplotype assemblies do not explain present in the individual's
genomic HiFi reads? Each substitution of a sequence becomes a 31-mer of the reference with the sequence's substitutions
in that window written in (alt), two decoys (the site set to each other base) and the reference base (ref).

    genomic_kmers.py prep RUN_DIR SEQ_TSV MAT.sam PAT.sam BAM GENOME OUT   classes + k-mers (OUT/kmers.tsv, OUT/patterns.txt)
    genomic_kmers.py prep-own (same arguments as prep)                     register 2048: windows from the sequence's own reads
    genomic_kmers.py count OUT HITS... --asm FASTA...                     reads per k-mer (HITS = grep -F output lines)
    genomic_kmers.py score OUT                                             the table and the claims
    genomic_kmers.py selftest
"""
import sys, os, re, csv, collections
import numpy as np
csv.field_size_limit(sys.maxsize)
K = 31; HALF = K // 2; PRESENT = 3
CLASSES = ('in the DNA at the best hit', 'NOT at the best hit, explained by ONE lower-scoring place',
           'NOT at the best hit, partly explained (0.2-0.8 of reads)', 'NOT at the best hit, explained nowhere')
COMP = str.maketrans('ACGT', 'TGCA')
rc = lambda s: s.translate(COMP)[::-1]


def hits(sam):
    """row 1931's explain.py, unchanged: per read [(cost, {query offset: base matches})] on one haplotype"""
    out = collections.defaultdict(list)
    for l in open(sam):
        if l[0] == '@': continue
        f = l.split('\t'); fl = int(f[1])
        if fl & 4 or fl & 2048: continue
        ops = re.findall(r'(\d+)([MIDNSHP=X])', f[5]); nm = int(re.search(r'\tNM:i:(\d+)', l).group(1))
        c = nm + sum(int(n) for n, o in ops if o in 'SH'); L = sum(int(n) for n, o in ops if o in 'SHI=XM'); st = {}; qp = 0
        for n, o in ops:
            n = int(n)
            if o in '=X':
                for i in range(n): q = qp + i; st[L - 1 - q if fl & 16 else q] = (o == '=')
                qp += n
            elif o in 'SHI': qp += n
        out[f[0]].append((c, st))
    return out


def exons(gtf):
    ex = collections.defaultdict(list); loc = {}; strand = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon':
            g = re.search(r'gene_id "([^"]+)"', f[8]).group(1); ex[g].append((int(f[3]), int(f[4]))); loc[g] = f[0]; strand[g] = f[6]
    return ex, loc, strand


def classify(run, seq_tsv, mat, pat, bam):
    """row 1931's rule (explain.py) per sequence: [(row, class)]"""
    import pysam
    H = hits(mat)
    for q, v in hits(pat).items(): H[q] += v
    ex, loc, _ = exons(run + '/g.multicopy.gtf')
    rows = [r for r in csv.DictReader(open(seq_tsv), delimiter='\t') if int(r['reads']) >= 3 and r['alleles'] != 'reference']
    B = pysam.AlignmentFile(bam); out = []
    for r in rows:
        L1 = r['read_at']
        if L1 not in ex: continue
        sites = {p - 1 for p, _ in subs(r['alleles'])}
        if not sites: continue
        want = set(r['read_names'].split(',')); c = loc[L1]; a = min(x for x, _ in ex[L1]); b = max(y for _, y in ex[L1]); vp = {}
        for rec in B.fetch(c, a - 1, b):
            q = rec.query_name
            if q not in want or rec.is_supplementary or q in vp: continue
            Lr = rec.infer_read_length(); vp[q] = [Lr - 1 - qp if rec.is_reverse else qp for qp, rp in rec.get_aligned_pairs(matches_only=True) if rp in sites]
        best_ok = one_ok = n = 0
        for q, pos in vp.items():
            if not pos or q not in H: continue
            n += 1; hs = H[q]; bc = min(h[0] for h in hs)
            share = lambda h: sum(1 for p in pos if h[1].get(p) is True) / len(pos)
            if max(share(h) for h in hs if h[0] == bc) >= 0.8: best_ok += 1
            if any(share(h) >= 0.8 for h in hs): one_ok += 1
        if not n: continue
        k = CLASSES[0] if best_ok >= 0.8 * n else CLASSES[1] if one_ok >= 0.8 * n else CLASSES[2] if one_ok >= 0.2 * n else CLASSES[3]
        out.append((r, k))
    return out


def subs(alleles):
    """[(1-based position, alternative base)] of the substitutions"""
    return [(int(m.group(1)), m.group(2)) for x in alleles.split(',') for m in [re.match(r'(\d+)S([ACGT])$', x)] if m]


def others(alleles):
    """1-based positions of the non-substitution alleles (indels)"""
    return [int(m.group(1)) for x in alleles.split(',') for m in [re.match(r'(\d+)[^S\d]', x)] if m]


def windows(ref_window, start, site, alt, sub_all, indel_pos):
    """ref_window = reference bases [start, start + K), 1-based start; returns {kind: k-mer} or None.
    The sequence's other substitutions inside the window are written in; an indel inside the window = not scorable."""
    end = start + K - 1
    if any(start <= p <= end for p in indel_pos): return None
    w = list(ref_window.upper())
    if 'N' in w: return None
    for p, a in sub_all:
        if start <= p <= end and p != site: w[p - start] = a
    ref = w[site - start]
    if ref == alt: return None
    out = {}
    for kind, b in [('alt', alt), ('ref', ref)] + [(f'decoy{i}', d) for i, d in enumerate(x for x in 'ACGT' if x not in (ref, alt))]:
        w[site - start] = b; out[kind] = ''.join(w)
    return out


def prep(run, seq_tsv, mat, pat, bam, genome, od):
    import pysam
    cl = classify(run, seq_tsv, mat, pat, bam); n = collections.Counter(k for _, k in cl)
    print('classes', {k: n[k] for k in CLASSES})
    assert [n[k] for k in CLASSES] == [418, 58, 74, 98], ('row 1933 HG002 classes not reproduced', n)
    ex, loc, strand = exons(run + '/g.multicopy.gtf'); fa = pysam.FastaFile(genome)
    skip = collections.Counter(); pats = set()
    with open(od + '/kmers.tsv', 'w') as o:
        o.write('seq\tclass\tread_at\tstrand\tsite\tref\talt\tkind\tkmer\n')
        for i, (r, k) in enumerate(cl):
            L1 = r['read_at']; sa = subs(r['alleles']); ind = others(r['alleles'])
            for p, a in sa:
                s0 = p - HALF
                if not any(x <= s0 and s0 + K - 1 <= y for x, y in ex[L1]): skip['window leaves the exon'] += 1; continue
                w = windows(fa.fetch(loc[L1], s0 - 1, s0 - 1 + K), s0, p, a, sa, ind)
                if w is None: skip['indel or N in the window, or alt = ref'] += 1; continue
                for kind, km in w.items():
                    o.write(f"{i}\t{k}\t{L1}\t{strand[L1]}\t{p}\t{w['ref'][HALF]}\t{a}\t{kind}\t{km}\n"); pats.add(km); pats.add(rc(km))
    with open(od + '/patterns.txt', 'w') as o:
        for p in sorted(pats): o.write(p + '\n')
    print('k-mers', len(pats) // 2, 'skipped sites', dict(skip))


def read_window(ref_window, s0, variants, blocks, introns=()):
    """one read's bases over reference [s0, s0 + K) (0-based), or None when the window leaves the read's aligned span,
    crosses one of its introns or holds one of its insertions or deletions. variants = the sequence test's (pos0, kind,
    alt) set of the read. Blocks are split at every =/X operation, so the span and the introns decide, not one block."""
    e0 = s0 + K
    if not blocks or s0 < blocks[0][0] or e0 > blocks[-1][1] or any(a < e0 and b > s0 for a, b in introns): return None
    w = list(ref_window.upper())
    for p, kind, alt in variants:
        if kind == 'S':
            if s0 <= p < e0: w[p - s0] = alt
        elif kind == 'I' and s0 < p < e0: return None                   # inserted before p: inside the window
        elif kind == 'D' and p < e0 and p + int(alt) > s0: return None
    return ''.join(w)


def own_kmer(ref_window, s0, reads):
    """the majority read window: (k-mer, reads agreeing, reads covering) or None (fewer than 2 agree or not half)"""
    got = collections.Counter(w for v, bl, it in reads for w in [read_window(ref_window, s0, v, bl, it)] if w is not None)
    if not got: return None
    km, n = got.most_common(1)[0]; tot = sum(got.values())
    return (km, n, tot) if n >= 2 and n * 2 >= tot and 'N' not in km else None


def prep_own(run, seq_tsv, mat, pat, bam, genome, od):
    """register 2048: as prep, but each window is the majority of the sequence's own reads (the individual's context)"""
    import pysam, pickle
    cl = classify(run, seq_tsv, mat, pat, bam); n = collections.Counter(k for _, k in cl)
    print('classes', {k: n[k] for k in CLASSES})
    assert [n[k] for k in CLASSES] == [418, 58, 74, 98], ('row 1933 HG002 classes not reproduced', n)
    with open(run + '/g.copies.sequences.cache', 'rb') as fh: units = pickle.load(fh)['units']
    U = {(k, rep): reads for k, _, rep, reads, _ in units}
    _, loc, strand = exons(run + '/g.multicopy.gtf'); fa = pysam.FastaFile(genome)
    skip = collections.Counter(); pats = set()
    with open(od + '/kmers.tsv', 'w') as o:
        o.write('seq\tclass\tread_at\tstrand\tsite\tref\talt\tkind\tkmer\tagree\tcover\n')
        for i, (r, k) in enumerate(cl):
            L1 = r['read_at']; reads_all = U.get((r['group'], L1))
            if reads_all is None: skip['sequence without its cache unit'] += 1; continue
            rs = [(reads_all[q][0], reads_all[q][1], reads_all[q][2]) for q in r['read_names'].split(',') if q in reads_all]
            for p, a in subs(r['alleles']):
                s0 = p - 1 - HALF; rw = fa.fetch(loc[L1], s0, s0 + K)
                got = own_kmer(rw, s0, rs)
                if got is None: skip['no majority window (junction, indel or disagreement)'] += 1; continue
                km, agree, cover = got
                if km[HALF] != a: skip['majority window lacks the alt base'] += 1; continue
                ref = rw[HALF].upper()
                if ref == a: skip['alt = ref'] += 1; continue
                w = list(km)
                for kind, b in [('alt', a), ('ref', ref)] + [(f'decoy{j}', d) for j, d in enumerate(x for x in 'ACGT' if x not in (ref, a))]:
                    w[HALF] = b; x = ''.join(w)
                    o.write(f"{i}\t{k}\t{L1}\t{strand[L1]}\t{p}\t{ref}\t{a}\t{kind}\t{x}\t{agree}\t{cover}\n"); pats.add(x); pats.add(rc(x))
    with open(od + '/patterns.txt', 'w') as o:
        for x in sorted(pats): o.write(x + '\n')
    print('k-mers', len(pats) // 2, 'skipped sites', dict(skip))


CODE = np.full(256, 4, np.uint8)
for i, c in enumerate(b'ACGT'): CODE[c] = i


def kmer_ints(seq_bytes):
    """all K-mers of a sequence as uint64 (2 bits per base); k-mers holding a non-ACGT base are dropped"""
    c = CODE[np.frombuffer(seq_bytes, np.uint8)]
    if c.size < K: return np.empty(0, np.uint64)
    bad = np.convolve((c == 4).astype(np.int32), np.ones(K, np.int32), 'valid') > 0
    v = np.zeros(c.size - K + 1, np.uint64); c64 = (c & 3).astype(np.uint64)
    for j in range(K): v = (v << np.uint64(2)) | c64[j:j + v.size]
    return v[~bad]


def enc(s): return int(kmer_ints(s.encode())[0])


_Q = {}; _KEYS = None


def _scan(lines):
    """reads (lines) holding each query k-mer, either strand"""
    c = collections.Counter()
    for l in lines:
        if l.strip(b'ACGTN'): continue                      # a quality line, never a sequence
        v = kmer_ints(l)
        for x in {_Q[int(h)] for h in np.unique(v[np.isin(v, _KEYS)])}: c[x] += 1
    return c


def _chunks(files, n=2000):
    buf = []
    for f in files:
        for l in open(f, 'rb'):
            buf.append(l.rstrip(b'\n'))
            if len(buf) == n: yield buf; buf = []
    if buf: yield buf


def _contig_pieces(f):
    import gzip
    op = gzip.open if f.endswith('.gz') else open; buf = []
    def flush():
        s = b''.join(buf)
        for a in range(0, len(s), 20_000_000): yield [s[a:a + 20_000_000 + K - 1]]
    for l in op(f, 'rb'):
        if l[:1] == b'>':
            if buf: yield from flush()
            buf = []
        else: buf.append(l.strip().upper())
    if buf: yield from flush()


def count(od, hit_files, asm, threads=int(os.environ.get('THREADS', '8'))):
    global _KEYS
    import multiprocessing as mp
    rows = list(csv.DictReader(open(od + '/kmers.tsv'), delimiter='\t'))
    for r in rows:
        for s in (r['kmer'], rc(r['kmer'])): _Q[enc(s)] = r['kmer']
    _KEYS = np.array(sorted(_Q), np.uint64); reads = collections.Counter(); inasm = collections.Counter()
    with mp.Pool(threads) as pool:                         # fork: workers see _Q and _KEYS
        for c in pool.imap_unordered(_scan, _chunks(hit_files), chunksize=1): reads.update(c)
        for f in asm:
            for c in pool.imap_unordered(_scan, _contig_pieces(f), chunksize=1):
                for km in c: inasm[(km, os.path.basename(f))] += c[km]
    with open(od + '/counts.tsv', 'w') as o:
        o.write('kmer\treads\tin_assemblies\n')
        for km in sorted({r['kmer'] for r in rows}):
            o.write(f"{km}\t{reads[km]}\t{','.join(sorted(a for (k2, a) in inasm if k2 == km))}\n")
    print('k-mers with >= 1 read', sum(1 for v in reads.values() if v), 'in an assembly', len({k for k, _ in inasm}))


def score(od):
    cnt = {r['kmer']: (int(r['reads']), r['in_assemblies']) for r in csv.DictReader(open(od + '/counts.tsv'), delimiter='\t')}
    site = collections.defaultdict(dict); meta = {}
    for r in csv.DictReader(open(od + '/kmers.tsv'), delimiter='\t'):
        site[(r['seq'], r['site'])][r['kind']] = cnt[r['kmer']]; meta[(r['seq'], r['site'])] = r
    seqs = collections.defaultdict(list)
    for key, d in site.items(): seqs[key[0]].append((key, d))
    st = collections.defaultdict(collections.Counter); per = []
    COMPL = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
    for s, sites in seqs.items():
        m = meta[sites[0][0]]; k = m['class']; n = len(sites)
        alt = sum(d['alt'][0] >= PRESENT for _, d in sites)
        asm = sum(d['alt'][0] >= PRESENT and bool(d['alt'][1]) for _, d in sites)
        dec = sum((d['decoy0'][0] >= PRESENT) + (d['decoy1'][0] >= PRESENT) for _, d in sites) / 2
        refc = [d['ref'][0] for _, d in sites]
        # editing-like: every site A>G on the transcript strand, >= 2 sites (row 2011's class)
        ag = n >= 2 and all((meta[x]['ref'], meta[x]['alt']) == (('A', 'G') if m['strand'] != '-' else ('T', 'C')) for x, _ in sites)
        cls = 'in DNA reads' if alt >= 0.8 * n else 'not in DNA reads' if alt <= 0.2 * n else 'partly'
        st[k]['sequences'] += 1; st[k][cls] += 1; st[k]['sites'] += n; st[k]['alt present'] += alt; st[k]['decoy present'] += dec
        st[k]['alt present and in an assembly'] += asm
        if ag: st[k]['editing-like (all A>G, >= 2 sites)'] += 1; st[k][f'editing-like, {cls}'] += 1
        per.append((s, k, m['read_at'], n, alt, asm, dec, int(np.median(refc)), ag, cls))
    with open(od + '/sequences.tsv', 'w') as o:
        o.write('seq\tclass\tread_at\tsites\talt_present\talt_present_in_assembly\tdecoy_present\tref_reads_median\tediting_like\tverdict\n')
        for x in per: o.write('\t'.join(map(str, x)) + '\n')
    for k in CLASSES:
        s = st[k]; print(f'\n## {k}')
        for x, v in s.items(): print(f'{x}\t{v:g}')
        if s['sites']: print(f"alt rate {s['alt present'] / s['sites']:.3f}, decoy rate {s['decoy present'] / s['sites']:.3f}")
    a, z = st[CLASSES[0]], st[CLASSES[3]]
    g0 = a['in DNA reads'] / a['sequences']; g1 = a['decoy present'] / a['sites']
    f = z['in DNA reads'] / z['sequences']
    print(f"\nG0 confirmed sequences in DNA reads {a['in DNA reads']} of {a['sequences']} ({g0:.3f}), bar 0.90: {'HOLDS' if g0 >= 0.9 else 'FAILS (no verdict)'}")
    print(f"G1 decoy rate over confirmed sites {g1:.3f}, bar <= 0.10: {'HOLDS' if g1 <= 0.1 else 'FAILS (no verdict)'}")
    print(f"F unexplained sequences in DNA reads {z['in DNA reads']} of {z['sequences']} ({f:.3f}): "
          + ('MOSTLY REAL DNA (>= 0.5)' if f >= 0.5 else 'MOSTLY NOT IN THE DNA (<= 0.2)' if f <= 0.2 else 'MIXED (0.2-0.5)'))
    zr = z['alt present'] / z['sites'] if z['sites'] else 0; zd = z['decoy present'] / z['sites'] if z['sites'] else 0
    print(f"unexplained sites: alt {zr:.3f} v decoy {zd:.3f}")


def selftest():
    # window 1..31, site 16 (centre), another substitution at 20, an indel outside
    ref = 'A' * 15 + 'C' + 'A' * 15
    w = windows(ref, 1, 16, 'T', [(16, 'T'), (20, 'G')], [40])
    assert w['alt'][15] == 'T' and w['alt'][19] == 'G' and w['ref'][15] == 'C' and w['ref'][19] == 'G', w
    assert {w['decoy0'][15], w['decoy1'][15]} == {'A', 'G'}
    assert windows(ref, 1, 16, 'T', [(16, 'T')], [10]) is None
    assert subs('100SA,200IAC,300DG,5SC') == [(100, 'A'), (5, 'C')] and others('100SA,200IAC,300DG') == [200, 300]
    s = 'ACGT' * 10; v = kmer_ints(s.encode())
    assert v.size == len(s) - K + 1 and int(v[0]) == enc(s[:K]) and int(v[1]) == enc(s[1:K + 1])
    assert kmer_ints(('A' * 40 + 'N' + 'A' * 40).encode()).size == 2 * (40 - K + 1)
    assert rc('AACG') == 'CGTT'
    # own-context window: a read with an extra difference at 20 (0-based) and one with a deletion in the window
    ref = 'A' * 31; v1 = {(15, 'S', 'C'), (20, 'S', 'G')}; v2 = {(15, 'S', 'C'), (25, 'D', 2)}
    assert read_window(ref, 0, v1, [(0, 100)])[20] == 'G' and read_window(ref, 0, v2, [(0, 100)]) is None
    assert read_window(ref, 0, v1, [(0, 15), (15, 16), (16, 99)])[15] == 'C'               # blocks split at a mismatch
    assert read_window(ref, 0, v1, [(0, 20), (40, 100)], [(20, 40)]) is None and read_window(ref, 5, v1, [(10, 99)]) is None
    assert read_window(ref, 0, {(31, 'I', 'T')}, [(0, 99)]) == ref
    km = own_kmer(ref, 0, [(v1, [(0, 99)], ()), (v1, [(0, 99)], ()), ({(15, 'S', 'C')}, [(0, 99)], ())])
    assert km[0][20] == 'G' and km[1:] == (2, 3) and own_kmer(ref, 0, [(v1, [(0, 99)], ())]) is None
    print('selftest ok')


if __name__ == '__main__':
    a = sys.argv
    if a[1] == 'prep': prep(*a[2:9])
    elif a[1] == 'prep-own': prep_own(*a[2:9])
    elif a[1] == 'count':
        i = a.index('--asm'); count(a[2], a[3:i], a[i + 1:])
    elif a[1] == 'score': score(a[2])
    else: selftest()
