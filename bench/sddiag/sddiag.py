#!/usr/bin/env python3
"""Diagonal shape of related gene pairs in a self-alignment (nucmer). See PREREG.md.
usage: sddiag.py --selftest | sddiag.py run OUT.tsv [N_PER_CLASS] | sddiag.py plot GENE_A GENE_B OUT.png
"""
import sys, os, re, subprocess, tempfile, hashlib, collections, random
import numpy as np

AF = os.environ.get('AF_DIR', '/scratch/jxi21/fritz_2026-12-15/ws/r_annotfam_2026-12-16')
FA = os.environ.get('FA', '/storage/group/kdm16/default/jxi21/fritz/data/chm13/chm13v2.0.fa')
TE = os.environ.get('AF_TE_BED', '/scratch/jxi21/fritz_2026-12-15/ws/genomes/rmsk/hs1.te_simple.bed')
SEDEF = os.environ.get('SEDEF', FA + '.sedef.bed')
MUM = os.environ.get('MUMMER_BIN', '/scratch/jxi21/fritz_2026-12-15/pixi_cache/cached-envs-v0/mummer4-343afd36fa2906b1/bin')
F = 50000          # flank cut around each gene
NEAR = 5000        # flank zone that decides `long`
DIAG_TOL, GAP = 1000, 10000


LIMIT, SAT_LIMIT, SAT_T, SAT_W = int(os.environ.get('NUCMER_TIMEOUT', 600)), int(os.environ.get('SAT_LIMIT', 5)), 0.23, 12000
_st = {}


def in_array(fa, g):
    """Locus sits in a tandem array: 15-mer share of the fixed 12 kb unmasked window centred on it (PREREG Amendment 7)."""
    from satkind import share
    L = fa.get_reference_length(g['chrom']); a = max(0, min((g['s'] + g['e']) // 2 - SAT_W // 2, L - SAT_W))
    return share(fa.fetch(g['chrom'], a, a + SAT_W)) >= SAT_T


def nucmer(sa, sb):
    """[(a1, a2, b1, b2, rev, idy)] 0-based half-open, b1 < b2."""
    with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR')) as d:
        for n, s in (('a', sa), ('b', sb)):
            open(f'{d}/{n}.fa', 'w').write(f'>{n}\n{s}\n')
        subprocess.run([f'{MUM}/nucmer', '--maxmatch', '-l', '12', '-c', '30', '-t', '1', '-p', f'{d}/o', f'{d}/a.fa', f'{d}/b.fa'],
                       check=True, capture_output=True, timeout=_st.get('limit', LIMIT))   # shortcut: a pair slower than this (s) is dropped (logged; a `skip_timeout` row with KEEP_SKIPS)
        out = subprocess.run([f'{MUM}/show-coords', '-T', '-H', f'{d}/o.delta'], check=True, capture_output=True, text=True).stdout
    al = []
    for l in out.splitlines():
        f = l.split('\t')
        a1, a2, b1, b2 = (int(x) for x in f[:4])
        al.append((a1 - 1, a2, min(b1, b2) - 1, max(b1, b2), b1 > b2, float(f[6])))
    return al


MM2 = os.environ.get('MM2_BIN', '/scratch/jxi21/fritz_2026-12-15/Rustle/.pixi/envs/graph/bin/minimap2')
MM2_ARGS = dict(mm2=['-x', 'asm20', '-P'], mm2s=['-k', '12', '-w', '4', '-n', '2', '-m', '20', '-s', '30', '-P'])   # -P: every chain, as --maxmatch


def mm2(sa, sb):
    """ENGINE=mm2 | mm2s: the same tuples as nucmer(), from minimap2 (a = target, b = query)."""
    with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR')) as d:
        for n, s in (('a', sa), ('b', sb)):
            open(f'{d}/{n}.fa', 'w').write(f'>{n}\n{s}\n')
        out = subprocess.run([MM2, '-c', '-t', '1', *MM2_ARGS[ENGINE], f'{d}/a.fa', f'{d}/b.fa'], check=True, capture_output=True, text=True,
                             timeout=_st.get('limit', LIMIT)).stdout
    al = []
    for l in out.splitlines():
        f = l.split('\t')
        tag = dict(x.split(':', 2)[::2] for x in f[12:])
        rev, idy = f[4] == '-', 100 * (1 - float(tag['de']))      # gap-compressed, so a bridged intron does not count against identity
        # minimap2 bridges introns inside one alignment; cut at indels >= 50 bp so a retrocopy stays a staircase
        al += [(a1, a2, b1, b2, rev, idy) for a1, a2, b1, b2 in cigar_blocks(int(f[7]), int(f[8]), int(f[2]), int(f[3]), rev, tag['cg'])]
    return al


ENGINE = os.environ.get('ENGINE', 'nucmer')
align = nucmer if ENGINE == 'nucmer' else mm2


def cover(n, ivs):
    m = np.zeros(n, bool)
    for s, e in ivs:
        m[max(0, s):max(0, e)] = True
    return m


def frac(cov, ok, s, e, need=200):
    """Share of usable (unmasked) bases in [s, e) that are covered; None when too few usable bases."""
    s, e = max(0, s), max(0, e)
    d = int(ok[s:e].sum())
    return None if d < need else float((cov[s:e] & ok[s:e]).sum()) / d


def measure(sa, sb, ga, gb, exons, al=None):
    """sa, sb: window sequences (repeats already N). ga, gb: gene interval in each window. exons: of A, window coords."""
    al = align(sa, sb) if al is None else al
    r = dict(cls='none', exon=None, intron=None, fl=None, fr=None, bl=None, br=None, diag=0, idy=None, rev=None, n_aln=0)
    ov = lambda x1, x2, g: x1 < g[1] and x2 > g[0]
    gene = [x for x in al if ov(x[0], x[1], ga) and ov(x[2], x[3], gb)]
    if not gene:
        return r
    rev = sum(x[1] - x[0] for x in gene if x[4]) > sum(x[1] - x[0] for x in gene if not x[4])
    Lb = len(sb)
    flip = (lambda x: (x[0], x[1], Lb - x[3], Lb - x[2], x[4], x[5])) if rev else (lambda x: x)
    al = [flip(x) for x in al if x[4] == rev]
    gene = [flip(x) for x in gene if x[4] == rev]
    gene.sort()
    chain = list(gene)
    # continue the diagonal of the outermost gene alignment into each flank
    for side in (-1, 1):
        cur = min(gene) if side < 0 else max(gene, key=lambda x: x[1])
        rest = sorted((x for x in al if x not in gene), key=lambda x: -x[1] if side < 0 else x[0])
        for x in rest:
            gap = cur[0] - x[1] if side < 0 else x[0] - cur[1]
            beyond = x[0] < cur[0] if side < 0 else x[1] > cur[1]
            if beyond and gap <= GAP and abs((x[2] - x[0]) - (cur[2] - cur[0])) <= DIAG_TOL:
                chain.append(x); cur = x
    okA = np.frombuffer(sa.upper().encode(), 'S1') != b'N'
    okB = np.frombuffer(sb.upper().encode(), 'S1') != b'N'
    cA = cover(len(sa), [(x[0], x[1]) for x in chain])
    cB = cover(Lb, [(x[2], x[3]) for x in chain])
    if rev:                     # back to B's own coordinates
        cB = cB[::-1]
    ex = cover(len(sa), exons)
    ingene = cover(len(sa), [ga])
    de = int((ex & okA).sum()); di = int((ingene & ~ex & okA).sum())
    r['exon'] = float((cA & ex & okA).sum()) / de if de >= 50 else None
    r['intron'] = float((cA & ingene & ~ex & okA).sum()) / di if di >= 200 else None
    r['fl'], r['fr'] = frac(cA, okA, ga[0] - NEAR, ga[0]), frac(cA, okA, ga[1], ga[1] + NEAR)
    r['bl'], r['br'] = frac(cB, okB, gb[0] - NEAR, gb[0]), frac(cB, okB, gb[1], gb[1] + NEAR)
    r['diag'] = max(x[1] for x in chain) - min(x[0] for x in chain)
    w = sum(x[1] - x[0] for x in gene)
    r['idy'] = sum((x[1] - x[0]) * x[5] for x in gene) / w
    r['rev'], r['n_aln'] = int(rev), len(gene)
    e, i = r['exon'] or 0, r['intron']
    if max(r['fl'] or 0, r['fr'] or 0) >= 0.5:
        r['cls'] = 'long'
    elif (i is not None and i >= 0.5) or (i is None and e >= 0.5):
        r['cls'] = 'gene'
    elif e >= 0.3 and (i or 0) < 0.2:
        r['cls'] = 'exon'
    else:
        r['cls'] = 'partial'
    return r


def selftest():
    rnd = random.Random(1)
    seq = lambda n: ''.join(rnd.choice('ACGT') for _ in range(n))
    a = seq(60000); ga = (20000, 30000); exons = [(20000, 20600), (24000, 24500), (29300, 30000)]
    mut = lambda s: ''.join(c if rnd.random() > 0.03 else rnd.choice('ACGT') for c in s)
    # whole region with flanks copied -> long
    b = seq(5000) + mut(a[12000:38000]) + seq(5000)
    r = measure(a, b, ga, (13000, 23000), exons); assert r['cls'] == 'long', r
    # reverse-strand copy, same answer
    comp = str.maketrans('ACGT', 'TGCA'); rc = b.translate(comp)[::-1]
    r = measure(a, rc, ga, (len(b) - 23000, len(b) - 13000), exons); assert r['cls'] == 'long' and r['rev'] == 1, r
    # gene only -> gene
    b = seq(20000) + mut(a[20000:30000]) + seq(20000)
    r = measure(a, b, ga, (20000, 30000), exons); assert r['cls'] == 'gene' and r['fl'] < 0.1, r
    # exons only, spliced together -> exon (retrocopy staircase)
    b = seq(20000) + mut(''.join(a[s:e] for s, e in exons)) + seq(20000)
    r = measure(a, b, ga, (20000, 21800), exons); assert r['cls'] == 'exon' and r['exon'] > 0.8, r
    # nothing
    r = measure(a, seq(40000), ga, (10000, 20000), exons); assert r['cls'] == 'none', r
    # SD row -> blocks: 100M 300D 100M 10I 100M ; side 1 = 600 bp, side 2 = 310 bp
    assert cigar_blocks(1000, 1600, 5000, 5310, False, '100M300D100M10I100M') == [(1000, 1100, 5000, 5100), (1400, 1600, 5100, 5310)]
    assert cigar_blocks(1000, 1600, 5000, 5310, True, '100M300D100M10I100M') == [(1000, 1100, 5210, 5310), (1400, 1600, 5000, 5210)]
    assert clip((1000, 1100, 5000, 5100), False, (1050, 2000), (0, 5080)) == (1050, 1080, 5050, 5080)
    assert clip((1000, 1100, 5000, 5100), True, (1050, 2000), (0, 9000)) == (1050, 1100, 5000, 5050)
    assert clip((1000, 1100, 5000, 5100), False, (2000, 3000), (0, 9000)) is None
    # the same flanked copy, given as one SD row instead of nucmer output -> long
    _st['rows'] = {('x', 'y'): (np.array([[12000, 38000, 5000, 31000]]), [(False, '26000M', 97.0)])}
    al = bed_alns(dict(chrom='x'), (0, 60000), dict(chrom='y'), (0, 36000)); del _st['rows']
    r = measure(a, seq(36000), ga, (13000, 23000), exons, al=al); assert r['cls'] == 'long', r
    # tandem-array gate: a 300 bp unit repeated is an array, random sequence is not
    class Fa:
        def __init__(self, s): self.s = s
        def get_reference_length(self, c): return len(self.s)
        def fetch(self, c, a, b): return self.s[a:b]
    g = dict(chrom='x', s=9000, e=11000)
    assert in_array(Fa(seq(4000) + mut(seq(300) * 40) + seq(4000)), g) and not in_array(Fa(seq(20000)), g)
    print('selftest ok')


# ---------- data ----------
def load():
    genes = {}
    for i, l in enumerate(open(f'{AF}/genes.tsv')):
        f = l.rstrip('\n').split('\t')
        if i:
            genes[f[0]] = dict(bt=f[2], gbt=f[3], chrom=f[6], s=int(f[7]) - 1, e=int(f[8]), strand=f[9])
    exons = collections.defaultdict(list)
    for l in open(f'{AF}/annot.full.gtf'):
        f = l.split('\t')
        if f[2] == 'exon':
            exons[f[8].split('"')[1]].append((int(f[3]) - 1, int(f[4])))
    return genes, exons


def pick(genes, n):
    by = collections.defaultdict(list)
    for i, l in enumerate(open(f'{AF}/relations.tsv')):
        a, b, rel = l.rstrip('\n').split('\t')
        if not i or a not in genes or b not in genes:
            continue
        if rel == 'pseudogene_of':
            g = [genes[x]['gbt'] for x in (a, b) if genes[x]['bt'] == 'pseudogene']
            rel = {'processed_pseudogene': 'pg_processed', 'unprocessed_pseudogene': 'pg_unprocessed'}.get(g[0] if g else '')
        elif rel == 'seq_related':
            rel = 'seq_lnc' if 'lncRNA' in (genes[a]['bt'], genes[b]['bt']) else None
        elif rel not in ('copy_of', 'paralog_recent', 'paralog_older', 'fam'):
            rel = None
        if rel:
            by[rel].append((hashlib.md5(f'{a}|{b}'.encode()).hexdigest(), a, b))
    return {k: [(a, b) for _, a, b in sorted(v)[:n * 2]] for k, v in by.items()}   # spare pairs for the skipped ones


def setup():
    import pysam
    _st['fa'] = pysam.FastaFile(FA)
    te = collections.defaultdict(list)
    for l in open(TE):
        f = l.split('\t', 3); te[f[0]].append((int(f[1]), int(f[2])))
    _st['te'] = {c: np.array(sorted(v)) for c, v in te.items()}
    sd = collections.defaultdict(list)
    for l in open(SEDEF):
        f = l.split('\t', 6)
        if f[0][0] != '#':
            sd[(f[0], f[3])].append((int(f[1]), int(f[2]), int(f[4]), int(f[5])))
    _st['sd'] = {k: np.array(v) for k, v in sd.items()}
    if os.environ.get('SRC_BED'):          # diagonals from SD rows instead of nucmer
        _st['rows'] = load_rows(os.environ['SRC_BED'])


def window(g, lo, hi):
    """Sequence of [lo, hi) on g's chromosome, repeats set to N."""
    raw = _st['fa'].fetch(g['chrom'], lo, hi).encode()
    if os.environ.get('SOFTMASK') and not os.environ.get('NOMASK'):      # SOFTMASK=1: the genome's own lowercase is the repeat mask (no repeat file)
        raw = raw.translate(bytes.maketrans(b'acgtn', b'NNNNN'))
    s = bytearray(raw.upper())
    t = _st['te'].get(g['chrom'])
    if t is not None and not os.environ.get('NOMASK'):      # NOMASK=1: post-hoc arm, repeats left in
        for ts, te_ in t[np.searchsorted(t[:, 1], lo):np.searchsorted(t[:, 0], hi)]:
            s[max(0, ts - lo):max(0, te_ - lo)] = b'N' * (max(0, te_ - lo) - max(0, ts - lo))
    return s.decode()


def sedef_joined(a, b):
    for (x, y) in ((a, b), (b, a)):
        m = _st['sd'].get((x['chrom'], y['chrom']))
        if m is not None and ((m[:, 0] < x['e']) & (m[:, 1] > x['s']) & (m[:, 2] < y['e']) & (m[:, 3] > y['s'])).any():
            return 1
    return 0


def windows(genes, a, b):
    A, B = genes[a], genes[b]
    L = _st['fa'].get_reference_length
    wa = [max(0, A['s'] - F), min(L(A['chrom']), A['e'] + F)]
    wb = [max(0, B['s'] - F), min(L(B['chrom']), B['e'] + F)]
    if A['chrom'] == B['chrom'] and wa[0] < wb[1] and wb[0] < wa[1]:      # neighbours: split at the midpoint
        if A['s'] < B['e'] and B['s'] < A['e']:
            return None
        lo, hi = (A, B) if A['s'] < B['s'] else (B, A)
        mid = (lo['e'] + hi['s']) // 2
        (wa if lo is A else wb)[1] = mid; (wb if lo is A else wa)[0] = mid
    return wa, wb


# ---------- SD rows as the alignment source (PREREG Amendment 2, A) ----------
def cigar_blocks(s1, e1, s2, e2, rev, cigar, bridge=50):
    """Aligned blocks of one SD row, genome coordinates: [(a1, a2, b1, b2)]. CIGAR: M+D = side 1, M+I = side 2;
    side 2 is walked from its end when rev. Indels shorter than `bridge` stay inside a block."""
    out, a, b, cur = [], s1, 0, None
    for n, op in re.findall(r'(\d+)([MIDX=])', cigar):
        n = int(n)
        if op in 'M=X':
            if cur is None:
                cur = [a, a + n, b, b + n]
            else:
                cur[1], cur[3] = a + n, b + n
            a += n; b += n
        else:
            if n >= bridge and cur is not None:
                out.append(cur); cur = None
            if op == 'D': a += n
            else: b += n
    if cur is not None:
        out.append(cur)
    return [(x[0], x[1], e2 - x[3], e2 - x[2]) if rev else (x[0], x[1], s2 + x[2], s2 + x[3]) for x in out]


def clip(blk, rev, wa, wb):
    """Block cut to the two windows along its diagonal; None when nothing is left."""
    a1, a2, b1, b2 = blk
    for _ in range(2):                                   # a cut on one axis can push the other past its window
        d = wa[0] - a1
        if d > 0: a1 += d; b1, b2 = (b1, b2 - d) if rev else (b1 + d, b2)
        d = a2 - wa[1]
        if d > 0: a2 -= d; b1, b2 = (b1 + d, b2) if rev else (b1, b2 - d)
        d = wb[0] - b1
        if d > 0: b1 += d; a1, a2 = (a1, a2 - d) if rev else (a1 + d, a2)
        d = b2 - wb[1]
        if d > 0: b2 -= d; a1, a2 = (a1 + d, a2) if rev else (a1, a2 - d)
    return (a1, a2, b1, b2) if a2 > a1 and b2 > b1 else None


def load_rows(path):
    """{(chrom1, chrom2): (coords N x 4, [(rev, cigar, identity %)])}"""
    co, ex = collections.defaultdict(list), collections.defaultdict(list)
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if f[0][0] == '#' or len(f) < 33:
            continue
        k = (f[0], f[3]); co[k].append((int(f[1]), int(f[2]), int(f[4]), int(f[5])))
        ex[k].append((f[8] != f[9], f[32], 100 * float(f[20])))
    return {k: (np.array(v), ex[k]) for k, v in co.items()}


def row_hits(A, wa, B, wb):
    """Rows with one side in window wa of A and the other in wb of B: [(row key, swapped, coords, extra)]."""
    out = []
    for sw, (X, wx, Y, wy) in enumerate(((A, wa, B, wb), (B, wb, A, wa))):
        k = (X['chrom'], Y['chrom']); m = _st['rows'].get(k)
        if m is None:
            continue
        c, ex = m
        for i in np.nonzero((c[:, 0] < wx[1]) & (c[:, 1] > wx[0]) & (c[:, 2] < wy[1]) & (c[:, 3] > wy[0]))[0]:
            out.append(((k, int(i)), sw, tuple(int(v) for v in c[i]), ex[i]))
    return out


def bed_alns(A, wa, B, wb):
    """The nucmer() list, made from SD rows; window coordinates."""
    al = set()
    for _, sw, (s1, e1, s2, e2), (rev, cg, idy) in row_hits(A, wa, B, wb):
        for blk in cigar_blocks(s1, e1, s2, e2, rev, cg):
            if sw:
                blk = (blk[2], blk[3], blk[0], blk[1])
            c = clip(blk, rev, wa, wb)
            if c:
                al.add((c[0] - wa[0], c[1] - wa[0], c[2] - wb[0], c[3] - wb[0], rev, idy))
    return sorted(al)


def skip(rel, a, b, why):
    """Unusable pair: dropped, or (KEEP_SKIPS=1, family runs) written as a row of its own class."""
    return dict(dict.fromkeys(COLS), rel=rel, a=a, b=b, cls=why) if os.environ.get('KEEP_SKIPS') else None


def one(job):
    if _st.get('pid') != os.getpid():      # a forked worker must not share the parent's file offset
        import pysam; _st.update(pid=os.getpid(), fa=pysam.FastaFile(FA))
    rel, a, b = job
    genes, exons = _st['genes'], _st['exons']
    if len(exons[b]) > len(exons[a]):
        a, b = b, a
    A, B = genes[a], genes[b]
    w = windows(genes, a, b)
    if w is None or max(A['e'] - A['s'], B['e'] - B['s']) > 500000:
        return skip(rel, a, b, 'skip_overlap')
    wa, wb = w
    sa, sb = window(A, *wa), window(B, *wb)
    ex = [(s - wa[0], e - wa[0]) for s, e in exons[a]]
    okA = np.frombuffer(sa.encode(), 'S1') != b'N'
    if int((cover(len(sa), ex) & okA).sum()) < 200:
        return skip(rel, a, b, 'skip_te')
    # SAT_LIMIT: both loci in a tandem array -> the aligner gets a short limit (PREREG Amendment 9)
    _st['limit'] = SAT_LIMIT if SAT_LIMIT and in_array(_st['fa'], A) and in_array(_st['fa'], B) else LIMIT
    try:
        r = measure(sa, sb, (A['s'] - wa[0], A['e'] - wa[0]), (B['s'] - wb[0], B['e'] - wb[0]), ex,
                    al=bed_alns(A, wa, B, wb) if 'rows' in _st else None)
    except subprocess.TimeoutExpired:
        print('TIMEOUT', rel, a, b, flush=True); return skip(rel, a, b, 'skip_timeout')
    r.update(rel=rel, a=a, b=b, span_a=A['e'] - A['s'], span_b=B['e'] - B['s'], n_exon_a=len(exons[a]),
             same_chr=int(A['chrom'] == B['chrom']), sedef=sedef_joined(A, B))
    return r


COLS = 'rel a b cls sedef exon intron fl fr bl br diag idy rev n_aln span_a span_b n_exon_a same_chr'.split()


def run(out, n):
    import multiprocessing as mp
    genes, exons = load(); setup(); _st.update(genes=genes, exons=exons)   # workers inherit by fork
    jobs = [(rel, a, b) for rel, ps in pick(genes, n).items() for a, b in ps]
    kept = collections.Counter()
    with mp.Pool(int(os.environ.get('SLURM_CPUS_PER_TASK', 8))) as p, open(out, 'w') as fh:
        print(*COLS, sep='\t', file=fh)
        for r in p.imap(one, jobs, chunksize=4):          # imap keeps md5 order, so "first n usable" is defined
            if r and kept[r['rel']] < n:
                kept[r['rel']] += 1
                print(*('' if r[c] is None else (f'{r[c]:.3f}' if isinstance(r[c], float) else r[c]) for c in COLS), sep='\t', file=fh, flush=True)
    print(dict(kept))


def plot(a, b, out):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    genes, exons = load(); setup()
    if len(exons[b]) > len(exons[a]):
        a, b = b, a
    A, B = genes[a], genes[b]; wa, wb = windows(genes, a, b)
    sa, sb = window(A, *wa), window(B, *wb)
    fig, ax = plt.subplots(figsize=(6, 6))
    for x in nucmer(sa, sb):
        ax.plot([x[0], x[1]], [x[3], x[2]] if x[4] else [x[2], x[3]], color='C3' if x[4] else 'C0', lw=1.5)
    ax.axvspan(A['s'] - wa[0], A['e'] - wa[0], color='0.85', zorder=0); ax.axhspan(B['s'] - wb[0], B['e'] - wb[0], color='0.85', zorder=0)
    for s, e in exons[a]:
        ax.axvspan(s - wa[0], e - wa[0], color='0.6', zorder=0)
    ax.set_xlim(0, len(sa)); ax.set_ylim(0, len(sb))
    ax.set_xlabel(f'{a}  {A["chrom"]}:{wa[0]:,} + bp'); ax.set_ylabel(f'{b}  {B["chrom"]}:{wb[0]:,} + bp')
    fig.tight_layout(); fig.savefig(out, dpi=130)


if __name__ == '__main__':
    if sys.argv[1] == '--selftest':
        selftest()
    elif sys.argv[1] == 'run':
        run(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 600)
    elif sys.argv[1] == 'plot':
        plot(*sys.argv[2:5])
