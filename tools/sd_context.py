#!/usr/bin/env python3
"""SD context of each gene family (row 2480; rules of row 2461 = Roar `r_sddiag_2026-12-16`, Amendments 2 (SD rows as the
alignment source, C3: 0.865 / 0.873 agreement with nucmer) and 5-7 (tandem_array as a fill-in label, KEPT)). A label, the families
are unchanged. Stage `sdcontext`, default in `all` when the genome has a SEDEF BED (RUSTLE_SD_CONTEXT=0 off). Long-unit arrays: row 2489.

usage: sd_context.py PREFIX FASTA SEDEF_BED [REPEATS_BED] [--report PREFIX.copies.families.tsv] [--threads N]
       sd_context.py --selftest
Reads PREFIX.fam.loci.gff3 (loci and exons) and PREFIX.fam.clusters.tsv (families). Per family, up to 60 member pairs in md5 order
of "a|b"; per pair (A = the locus with more exons): both loci +- 50 kb (neighbours split at the midpoint), repeats of REPEATS_BED
set to N, alignments = the blocks of the SEDEF rows with one side in each window, then the diagonal class:
  long (a 0-5 kb flank covered >= 50 %) -> sd_borne; gene / exon / partial -> own_diagonal; none, or A with < 200 unmasked exon
  bases -> no_unique_match; tandem_array (fill-in) where the rows give none and both loci sit in a tandem array (15-mer share
  >= 0.23 in 12 kb centred on the locus, repeats not masked), then the same test in 100 kb (long-unit arrays: rDNA ~43 kb, TSPY
  ~20 kb units; row 2489, adopted by the user 2026-12-18); overlapping loci or a locus > 500 kb: skipped.
Family label = the label of >= half of its judged pairs, else mixed; NA without a judged pair.
Writes PREFIX.fam.sd_context.tsv; with --report, adds the column sd_context to that table (written atomically).
--from-table PREFIX --report R: only the column, from the labels of an existing PREFIX.fam.sd_context.tsv.
Known limits: the 100 kb test failed one pre-registered bar (row 2489: bonobo TSPY, copies spread over ~13 Mb of chrY,
reads mixed) and row 2488's check on ENC_b1 rDNA (phase-blind check, 0.72); adopted by the user anyway. Pairs left `none`
still often share sequence the SEDEF rows do not cover (apes, no repeat BED).
The pipeline runs `annot_utils sd-context` (src/sd_context.rs, same bytes, 2026-12-18); this script is the readable reference.
"""
import sys, os, re, hashlib, itertools, collections, bisect
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import numpy as np

F, NEAR, DIAG_TOL, GAP = 50000, 5000, 1000, 10000     # flank cut, flank zone that decides long, diagonal tolerance, chain gap
PAIRS, SAT_W, SAT_K, SAT_OCC, SAT_T, LONG_W = 60, 12000, 15, 3, 0.23, 100000
LABEL = dict(long='sd_borne', gene='own_diagonal', exon='own_diagonal', partial='own_diagonal', none='no_unique_match',
             skip_te='no_unique_match', satellite='tandem_array')
KINDS = ('sd_borne', 'own_diagonal', 'tandem_array', 'no_unique_match')


def cover(n, ivs):
    m = np.zeros(n, bool)
    for s, e in ivs: m[max(0, s):max(0, e)] = True
    return m


def frac(cov, ok, s, e, need=200):
    s, e = max(0, s), max(0, e); d = int(ok[s:e].sum())
    return None if d < need else float((cov[s:e] & ok[s:e]).sum()) / d


def measure(sa, sb, ga, gb, exons, al):
    """sa, sb: windows (repeats N); ga, gb: locus in each window; exons: of A, window coords; al: [(a1, a2, b1, b2, rev, idy)]"""
    ov = lambda x1, x2, g: x1 < g[1] and x2 > g[0]
    gene = [x for x in al if ov(x[0], x[1], ga) and ov(x[2], x[3], gb)]
    if not gene: return 'none'
    rev = sum(x[1] - x[0] for x in gene if x[4]) > sum(x[1] - x[0] for x in gene if not x[4])
    Lb = len(sb)
    flip = (lambda x: (x[0], x[1], Lb - x[3], Lb - x[2], x[4], x[5])) if rev else (lambda x: x)
    al = [flip(x) for x in al if x[4] == rev]; gene = sorted(flip(x) for x in gene if x[4] == rev); chain = list(gene)
    for side in (-1, 1):            # continue the outermost gene alignment's diagonal into each flank
        cur = min(gene) if side < 0 else max(gene, key=lambda x: x[1])
        for x in sorted((x for x in al if x not in gene), key=lambda x: -x[1] if side < 0 else x[0]):
            gap = cur[0] - x[1] if side < 0 else x[0] - cur[1]
            beyond = x[0] < cur[0] if side < 0 else x[1] > cur[1]
            if beyond and gap <= GAP and abs((x[2] - x[0]) - (cur[2] - cur[0])) <= DIAG_TOL: chain.append(x); cur = x
    okA = np.frombuffer(sa.upper().encode(), 'S1') != b'N'
    cA = cover(len(sa), [(x[0], x[1]) for x in chain])
    ex = cover(len(sa), exons); ing = cover(len(sa), [ga])
    de = int((ex & okA).sum()); di = int((ing & ~ex & okA).sum())
    e = float((cA & ex & okA).sum()) / de if de >= 50 else 0
    i = float((cA & ing & ~ex & okA).sum()) / di if di >= 200 else None
    if max(frac(cA, okA, ga[0] - NEAR, ga[0]) or 0, frac(cA, okA, ga[1], ga[1] + NEAR) or 0) >= 0.5: return 'long'
    if (i is not None and i >= 0.5) or (i is None and e >= 0.5): return 'gene'
    if e >= 0.3 and (i or 0) < 0.2: return 'exon'
    return 'partial'


def cigar_blocks(s1, e1, s2, e2, rev, cigar, bridge=50):
    """Aligned blocks of one SD row, genome coordinates; CIGAR M+D = side 1, M+I = side 2, side 2 walked from its end when rev"""
    out, a, b, cur = [], s1, 0, None
    for n, op in re.findall(r'(\d+)([MIDX=])', cigar):
        n = int(n)
        if op in 'M=X':
            if cur is None: cur = [a, a + n, b, b + n]
            else: cur[1], cur[3] = a + n, b + n
            a += n; b += n
        else:
            if n >= bridge and cur is not None: out.append(cur); cur = None
            if op == 'D': a += n
            else: b += n
    if cur is not None: out.append(cur)
    return [(x[0], x[1], e2 - x[3], e2 - x[2]) if rev else (x[0], x[1], s2 + x[2], s2 + x[3]) for x in out]


def clip(blk, rev, wa, wb):
    a1, a2, b1, b2 = blk
    for _ in range(2):
        d = wa[0] - a1
        if d > 0: a1 += d; b1, b2 = (b1, b2 - d) if rev else (b1 + d, b2)
        d = a2 - wa[1]
        if d > 0: a2 -= d; b1, b2 = (b1 + d, b2) if rev else (b1, b2 - d)
        d = wb[0] - b1
        if d > 0: b1 += d; a1, a2 = (a1, a2 - d) if rev else (a1 + d, a2)
        d = b2 - wb[1]
        if d > 0: b2 -= d; a1, a2 = (a1 + d, a2) if rev else (a1, a2 - d)
    return (a1, a2, b1, b2) if a2 > a1 and b2 > b1 else None


CIGAR = re.compile(r'(\d+[MID=X])+$')


def load_rows(path):
    co, ex = collections.defaultdict(list), collections.defaultdict(list); cig = idc = None
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if not f[0] or f[0][0] == '#' or len(f) < 33: continue
        if cig is None:   # as tools/sdcore.py: CIGAR col 33 (CHM13, gorilla) or 34 (HG002 build, own run_sedef.sh); fracMatch col 21 or 22
            cig = next((i for i in (32, 33) if i < len(f) and CIGAR.match(f[i])), None); idc = 20 if cig == 32 else 21
            if cig is None: sys.exit(f'sd_context: {path} has no CIGAR column (33 or 34); use a native SEDEF final.bed')
        k = (f[0], f[3]); co[k].append((int(f[1]), int(f[2]), int(f[4]), int(f[5]))); ex[k].append((f[8] != f[9], f[cig], 100 * float(f[idc])))
    return {k: (np.array(v), ex[k]) for k, v in co.items()}


def bed_alns(rows, A, wa, B, wb):
    al = set()
    for sw, (X, wx, Y, wy) in enumerate(((A, wa, B, wb), (B, wb, A, wa))):
        m = rows.get((X['chrom'], Y['chrom']))
        if m is None: continue
        c, ex = m
        for i in np.nonzero((c[:, 0] < wx[1]) & (c[:, 1] > wx[0]) & (c[:, 2] < wy[1]) & (c[:, 3] > wy[0]))[0]:
            rev, cg, idy = ex[i]
            for blk in cigar_blocks(*(int(v) for v in c[i]), rev, cg):
                if sw: blk = (blk[2], blk[3], blk[0], blk[1])
                x = clip(blk, rev, wa, wb)
                if x: al.add((x[0] - wa[0], x[1] - wa[0], x[2] - wb[0], x[3] - wb[0], rev, idy))
    return sorted(al)


CODE = np.full(256, 4, np.uint8); CODE[[65, 67, 71, 84]] = [0, 1, 2, 3]


def kmer_share(seq):
    """share of 15-mer positions (no N) whose 15-mer occurs >= 3 times in seq"""
    c = CODE[np.frombuffer(seq.upper().encode(), np.uint8)].astype(np.int64)
    if len(c) < SAT_K + 1: return 0.0
    bad = np.convolve(c == 4, np.ones(SAT_K, int), 'valid') > 0
    h = np.zeros(len(c) - SAT_K + 1, np.int64)
    for i in range(SAT_K): h = h * 4 + (c[i:len(c) - SAT_K + 1 + i] & 3)
    h = h[~bad]
    if not len(h): return 0.0
    _, inv, cnt = np.unique(h, return_inverse=True, return_counts=True)
    return float((cnt[inv] >= SAT_OCC).mean())


# ---------- per run ----------
_st = {}


def merged_bed(path):
    """{contig: int64 [n, 2] of merged [start, end)}, as the loop in `load` makes it, read with NumPy (speed 2026-12-18: the
    loop took 6 s on the 4.6 M lines of CHM13's repeats); None when a line is not plain `contig TAB digits TAB digits`"""
    b = np.fromfile(path, np.uint8)
    if not len(b): return {}
    if b[-1] != 10: b = np.append(b, np.uint8(10))
    end = np.flatnonzero(b == 10); start = np.r_[0, end[:-1] + 1]
    keep = (end > start) & (b[start] != 35)          # empty lines and '#' lines are skipped
    start, end = start[keep], end[keep]; tab = np.r_[np.flatnonzero(b == 9), len(b)]
    k = np.searchsorted(tab, start); t1 = tab[k]; t2 = tab[np.minimum(k + 1, len(tab) - 1)]
    if (t2 >= end).any(): return None                # fewer than three fields: the loop skips it, rare enough to leave to it
    t3 = np.minimum(tab[np.minimum(k + 2, len(tab) - 1)], end)
    def num(lo, hi):
        n = hi - lo
        if not len(n) or n.min() < 1 or n.max() > 18: return None
        v = np.zeros(len(n), np.int64)
        for j in range(int(n.max())):
            m = j < n; d = b[np.minimum(lo + j, len(b) - 1)].astype(np.int64) - 48
            if ((d < 0) | (d > 9))[m].any(): return None
            v = np.where(m, v * 10 + d, v)
        return v
    s, e = num(t1 + 1, t2), num(t2 + 1, t3)
    if s is None or e is None or (e < s).any(): return None
    w = int((t1 - start).max()); M = np.zeros((len(start), max(w, 1)), np.uint8)
    for j in range(w):
        m = j < t1 - start; M[m, j] = b[start[m] + j]
    cut = np.r_[0, np.flatnonzero((M[1:] != M[:-1]).any(1)) + 1, len(start)]
    rows = collections.defaultdict(list)
    for x, y in zip(cut[:-1], cut[1:]): rows[bytes(M[x][M[x] != 0]).decode()].append(np.arange(x, y))
    out = {}
    for c, ix in rows.items():
        ix = np.concatenate(ix); o = np.lexsort((e[ix], s[ix])); cs, ce = s[ix][o], e[ix][o]
        new = np.r_[True, cs[1:] > np.maximum.accumulate(ce)[:-1]]; at = np.flatnonzero(new)
        out[c] = np.stack([cs[at], np.maximum.reduceat(ce, at)], 1)
    return out


def load(sedef, reps):
    _st['rows'] = load_rows(sedef); te = collections.defaultdict(list)
    fast = merged_bed(reps) if reps else None
    if fast is not None: _st['te'] = fast; return
    if reps:
        for l in open(reps):
            f = l.split('\t', 3)
            if len(f) >= 3 and not f[0].startswith('#'): te[f[0]].append((int(f[1]), int(f[2])))
    _st['te'] = {}
    for c, v in te.items():
        v.sort(); m = [list(v[0])]
        for s, e in v[1:]:
            if s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
            else: m.append([s, e])
        _st['te'][c] = np.array(m)


def init(fasta):
    import pysam
    _st['fa'] = pysam.FastaFile(fasta)


def window(g, lo, hi):
    s = bytearray(_st['fa'].fetch(g['chrom'], lo, hi).upper().encode()); t = _st['te'].get(g['chrom'])
    if t is not None:   # merged in init, so ends are sorted too
        for ts, te_ in t[np.searchsorted(t[:, 1], lo):np.searchsorted(t[:, 0], hi)]:
            a, b = max(0, ts - lo), min(len(s), max(0, te_ - lo))
            if b > a: s[a:b] = b'N' * (b - a)
    return s.decode()


def windows(A, B):
    L = _st['fa'].get_reference_length
    wa = [max(0, A['s'] - F), min(L(A['chrom']), A['e'] + F)]; wb = [max(0, B['s'] - F), min(L(B['chrom']), B['e'] + F)]
    if A['chrom'] == B['chrom'] and wa[0] < wb[1] and wb[0] < wa[1]:
        if A['s'] < B['e'] and B['s'] < A['e']: return None
        lo, hi = (A, B) if A['s'] < B['s'] else (B, A); mid = (lo['e'] + hi['s']) // 2
        (wa if lo is A else wb)[1] = mid; (wb if lo is A else wa)[0] = mid
    return wa, wb


def in_array(g, W=SAT_W):
    k = (g['chrom'], g['s'], g['e'], W)
    if k not in _st.setdefault('sat', {}):
        L = _st['fa'].get_reference_length(g['chrom']); m = (g['s'] + g['e']) // 2; a = max(0, min(m - W // 2, L - W))
        _st['sat'][k] = kmer_share(_st['fa'].fetch(g['chrom'], a, a + W)) >= SAT_T
    return _st['sat'][k]


def pair_class(job):
    A, B = job
    if len(B['exons']) > len(A['exons']): A, B = B, A
    w = windows(A, B)
    if w is None or max(A['e'] - A['s'], B['e'] - B['s']) > 500000: return 'skip'
    wa, wb = w; sa, sb = window(A, *wa), window(B, *wb)
    ex = [(s - wa[0], e - wa[0]) for s, e in A['exons']]
    if int((cover(len(sa), ex) & (np.frombuffer(sa.encode(), 'S1') != b'N')).sum()) < 200: return 'skip_te'
    c = measure(sa, sb, (A['s'] - wa[0], A['e'] - wa[0]), (B['s'] - wb[0], B['e'] - wb[0]), ex, bed_alns(_st['rows'], A, wa, B, wb))
    if c != 'none': return c
    if in_array(A) and in_array(B): return 'satellite'
    return 'satellite' if in_array(A, LONG_W) and in_array(B, LONG_W) else c   # long-unit arrays (row 2489)


def family_label(classes):
    v = [LABEL[c] for c in classes if c != 'skip']
    if not v: return 'NA', collections.Counter()
    c = collections.Counter(v); top = c.most_common(1)[0]
    return (top[0] if top[1] / len(v) >= 0.5 else 'mixed'), c


def members(pre):
    """families -> [locus dicts] (as Roar fam_bed.py: a cluster row joins the locus it overlaps most)"""
    info, exons, loci = {}, collections.defaultdict(list), collections.defaultdict(list)
    for l in open(pre + '.fam.loci.gff3'):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9: continue
        if f[2] == 'gene':
            g = f[8].split('Name=')[1].split(';')[0]; info[g] = dict(name=g, chrom=f[0], s=int(f[3]) - 1, e=int(f[4])); loci[f[0]].append((int(f[3]), int(f[4]), g))
        elif f[2] == 'exon':
            exons[f[8].split('gene=')[1].split(';')[0]].append((int(f[3]) - 1, int(f[4])))
    for g, d in info.items(): d['exons'] = sorted(exons[g])
    fam = collections.defaultdict(set)
    for i, l in enumerate(open(pre + '.fam.clusters.tsv')):
        f = l.rstrip('\n').split('\t')
        if not i: continue
        c, s, e = f[5], int(f[6]), int(f[7])
        best = max(loci[c], key=lambda x: min(e, x[1]) - max(s, x[0] - 1), default=None)
        if best and min(e, best[1]) - max(s, best[0] - 1) > 0: fam[f[0]].add(best[2])
    return {k: [info[g] for g in sorted(v)] for k, v in fam.items()}


def run(pre, fasta, sedef, reps, report, threads):
    fams = members(pre); jobs, owner = [], []
    for k, m in fams.items():
        ps = sorted(itertools.combinations(m, 2), key=lambda p: hashlib.md5(f"{p[0]['name']}|{p[1]['name']}".encode()).hexdigest())[:PAIRS]
        jobs += ps; owner += [k] * len(ps)
    # speed 2026-12-18: the tables are read once here and the forked workers share them (each worker parsed them: 18 s on CHM13)
    load(sedef, reps); import pysam   # pysam: imported before the fork, not in each worker
    with ProcessPoolExecutor(threads, mp_context=multiprocessing.get_context('fork'), initializer=init, initargs=(fasta,)) as ex:
        cls = list(ex.map(pair_class, jobs, chunksize=16))
    by = collections.defaultdict(list)
    for k, c in zip(owner, cls): by[k].append(c)
    out, lab = pre + '.fam.sd_context.tsv', {}
    with open(out + '.tmp', 'w') as fh:
        print('family_id', 'members', 'pairs', 'judged', *KINDS, 'sd_context', sep='\t', file=fh)
        for k in sorted(fams, key=lambda x: (-len(fams[x]), x)):
            lab[k], c = family_label(by[k]); j = sum(c.values())
            print(k, len(fams[k]), len(by[k]), j, *(f'{c[x] / j:.2f}' if j else 'NA' for x in KINDS), lab[k], sep='\t', file=fh)
    os.replace(out + '.tmp', out)
    if report: add_column(report, lab)
    n = collections.Counter(lab.values())
    print(f'sd_context: {len(fams)} families, {len(jobs)} pairs -> {out}; families by label: {dict(n)}')


def add_column(report, lab):
    rows = [r.split('\t') for r in open(report).read().split('\n')]
    assert rows[0][0] == 'family_id', f'{report}: no family_id header'
    j = rows[0].index('sd_context') if 'sd_context' in rows[0] else None     # a rerun replaces its own column
    if j is not None: rows = [r[:j] + r[j + 1:] if len(r) > j else r for r in rows]
    new = ['\t'.join(rows[0] + ['sd_context'])] + ['\t'.join(r + [lab.get(r[0], 'NA')]) if r != [''] else '' for r in rows[1:]]
    with open(report + '.tmp', 'w') as fh: fh.write('\n'.join(new))
    os.replace(report + '.tmp', report)


def from_table(pre, report):
    """--from-table: the labels of an existing PREFIX.fam.sd_context.tsv (a run before the report existed) into the report"""
    rows = [l.rstrip('\n').split('\t') for l in open(pre + '.fam.sd_context.tsv')]
    assert rows[0][0] == 'family_id' and rows[0][-1] == 'sd_context', f'{pre}.fam.sd_context.tsv: unexpected header'
    add_column(report, {r[0]: r[-1] for r in rows[1:]})
    print(f'sd_context: {len(rows) - 1} families, labels of {pre}.fam.sd_context.tsv -> column sd_context of {report}')


def selftest():
    rng = np.random.default_rng(7); unit = ''.join(rng.choice(list('ACGT'), 20000))
    assert kmer_share(unit[:SAT_W]) < SAT_T <= kmer_share((unit * 5)[:LONG_W])   # a 20 kb-unit array: only the 100 kb window sees it
    import tempfile
    base = ['c1', '100', '400', 'c2', '1000', '1300', 'S', '1', '+', '+', '300', '300', 'm=1;g=1'] + ['0'] * 7
    for extra in ([], ['7']):   # the CIGAR / identity columns of both SEDEF layouts
        row = base[:13] + extra + base[13:20] + ['0.95'] + ['0'] * 11 + ['300M', '0.95']
        with tempfile.NamedTemporaryFile('w', suffix='.bed', delete=False) as fh: fh.write('\t'.join(row) + '\n')
        r = load_rows(fh.name); os.unlink(fh.name)
        assert r[('c1', 'c2')][1] == [(False, '300M', 95.0)], (extra, r)
    import random
    rnd = random.Random(1); seq = lambda n: ''.join(rnd.choice('ACGT') for _ in range(n))
    mut = lambda s: ''.join(c if rnd.random() > 0.03 else rnd.choice('ACGT') for c in s)
    a = seq(60000); ga = (20000, 30000); exons = [(20000, 20600), (24000, 24500), (29300, 30000)]
    # one SD row holding the gene and its flanks -> long; gene only -> gene; exon blocks -> exon; nothing -> none
    rows = {('x', 'y'): (np.array([[12000, 38000, 5000, 31000]]), [(False, '26000M', 97.0)])}
    al = bed_alns(rows, dict(chrom='x'), (0, 60000), dict(chrom='y'), (0, 36000))
    assert measure(a, seq(36000), ga, (13000, 23000), exons, al) == 'long'
    al = bed_alns({('x', 'y'): (np.array([[20000, 30000, 20000, 30000]]), [(False, '10000M', 97.0)])}, dict(chrom='x'), (0, 60000), dict(chrom='y'), (0, 50000))
    assert measure(a, seq(50000), ga, (20000, 30000), exons, al) == 'gene'
    al = [(s, e, 20000 + o, 20000 + o + e - s, False, 97.0) for (s, e), o in zip(exons, (0, 600, 1100))]
    assert measure(a, seq(41800), ga, (20000, 21800), exons, al) == 'exon'
    assert measure(a, seq(40000), ga, (10000, 20000), exons, []) == 'none'
    # the swapped row (B's chrom first) gives the same blocks; reverse rows walk side 2 from its end
    al2 = bed_alns({('y', 'x'): (np.array([[5000, 31000, 12000, 38000]]), [(False, '26000M', 97.0)])}, dict(chrom='x'), (0, 60000), dict(chrom='y'), (0, 36000))
    assert al2 == bed_alns(rows, dict(chrom='x'), (0, 60000), dict(chrom='y'), (0, 36000))
    assert cigar_blocks(1000, 1600, 5000, 5310, False, '100M300D100M10I100M') == [(1000, 1100, 5000, 5100), (1400, 1600, 5100, 5310)]
    assert cigar_blocks(1000, 1600, 5000, 5310, True, '100M300D100M10I100M') == [(1000, 1100, 5210, 5310), (1400, 1600, 5000, 5210)]
    assert clip((1000, 1100, 5000, 5100), False, (1050, 2000), (0, 5080)) == (1050, 1080, 5050, 5080)
    assert clip((1000, 1100, 5000, 5100), False, (2000, 3000), (0, 9000)) is None
    # tandem array: 70 copies of a 171 bp unit pass the 15-mer share, random sequence does not
    u = seq(171); assert kmer_share(''.join(mut(u) for _ in range(70))) >= SAT_T and kmer_share(seq(SAT_W)) < 0.02
    # family label: majority of judged pairs; skips do not count; a split is mixed
    assert family_label(['long', 'long', 'none', 'skip'])[0] == 'sd_borne'
    assert family_label(['long', 'gene', 'none', 'satellite'])[0] == 'mixed'
    assert family_label(['skip_te', 'none', 'long'])[0] == 'no_unique_match' and family_label(['skip'])[0] == 'NA'
    assert family_label(['satellite', 'satellite', 'long'])[0] == 'tandem_array'
    # repeat masking of a window: intervals reaching in from the left and right are cut at the window
    class FakeFa:
        def fetch(self, c, x, y): return 'a' * (y - x)
    _st.update(fa=FakeFa(), te={'x': np.array([[5, 10], [20, 30]])})
    assert window(dict(chrom='x'), 8, 25) == 'NN' + 'A' * 10 + 'NNNNN'
    import tempfile as _t   # the NumPy reader of the repeats = the loop, on unsorted, nested, touching and interleaved rows
    rr = random.Random(3); lines = ['# header', 'chrB\t5\t9', '']
    for _ in range(3000):
        c = rr.choice(['chr1', 'chrB', 'chrUn_x']); a0 = rr.randrange(0, 5000); lines.append(f'{c}\t{a0}\t{a0 + rr.randrange(0, 60)}' + rr.choice(['', '\tname\t0\t+']))
    with _t.NamedTemporaryFile('w', suffix='.bed', delete=False) as fh: fh.write('\n'.join(lines))
    fast = merged_bed(fh.name); te = collections.defaultdict(list)
    for l in open(fh.name):
        f = l.split('\t', 3)
        if len(f) >= 3 and not f[0].startswith('#'): te[f[0]].append((int(f[1]), int(f[2])))
    for c, v in te.items():
        v.sort(); m = [list(v[0])]
        for s0, e0 in v[1:]:
            if s0 <= m[-1][1]: m[-1][1] = max(m[-1][1], e0)
            else: m.append([s0, e0])
        assert np.array_equal(fast[c], np.array(m)) and fast[c].dtype == np.array(m).dtype, c
    assert set(fast) == set(te); os.unlink(fh.name)
    print('selftest ok')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest(); sys.exit()
    rep = a[a.index('--report') + 1] if '--report' in a else None
    th = int(a[a.index('--threads') + 1]) if '--threads' in a else 4
    pos = [x for i, x in enumerate(a) if not x.startswith('--') and (i == 0 or a[i - 1] not in ('--report', '--threads'))]
    if '--from-table' in a and rep and pos: from_table(pos[0], rep); sys.exit()
    if len(pos) < 3: sys.exit(__doc__)
    run(pos[0], pos[1], pos[2], pos[3] if len(pos) > 3 else None, rep, th)
