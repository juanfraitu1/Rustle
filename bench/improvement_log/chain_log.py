#!/usr/bin/env python3
"""chain_log.py SETS.tsv SET OUTDIR [PROCESSES]   |   chain_log.py --selftest
One row per intron chain that is true, that any tool reports, or that Rustle made and dropped -> OUTDIR/SET.chains.tsv.gz; simulated sets also get one row per
simulated transcript with where its reads went -> OUTDIR/SET.reads.tsv.gz. Columns and sources: HOWTO.txt. Needs samtools on PATH."""
import bisect, collections, gzip, multiprocessing as mp, os, re, subprocess, sys

SHIFT = 10                                       # a new intron this close to a true one at both ends = a shifted junction
CIG, MS, TS = re.compile(r'(\d+)([MIDNSHP=X])'), re.compile(r'\tms:i:(-?\d+)'), re.compile(r'\tts:A:([+-])')
CANON = {'GTAG', 'GCAG', 'ATAC'}
COMP = str.maketrans('ACGTN', 'TGCAN')

def op(p): return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)
def introns(ex): return tuple((a[1], b[0]) for a, b in zip(ex, ex[1:]) if b[0] > a[1])

def gtf(path, keep='-'):
    """{transcript: (contig, strand, gene, exons 0-based half-open)}"""
    T = {}
    for l in op(path):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon' or (keep != '-' and not f[0].startswith(keep)): continue
        t = re.search(r'transcript_id "([^"]+)"', f[8])[1]; g = re.search(r'gene_id "([^"]+)"', f[8])
        T.setdefault((f[0], t), (f[0], f[6], g[1] if g else t, []))[3].append((int(f[3]) - 1, int(f[4])))
    for v in T.values(): v[3].sort()
    return {t: v for (_, t), v in T.items()} if len({t for _, t in T}) == len(T) else {f'{t}@{c}': v for (c, t), v in T.items()}

def chains(path, keep='-'):
    """{contig: {(strand, introns)}}"""
    D = collections.defaultdict(set)
    for c, s, _, ex in gtf(path, keep).values():
        ch = introns(ex)
        if ch: D[c].add((s, ch))
    return D

def dropped(run, keep):
    """{contig: {(strand, introns): rule}}: what happened to every chain the Rustle run RUN made but did not report"""
    D = collections.defaultdict(dict)
    p = run + '.polish_reasons.tsv'
    if os.path.exists(p):
        for l in list(open(p))[1:]:
            _, c, s, ex, _, rule = l.rstrip('\n').split('\t')
            ch = introns([(int(a) - 1, int(b)) for a, b in (x.split('-') for x in ex.split(','))])
            if ch: D[c].setdefault((s, ch), rule)
    if os.path.exists(run + '.oneread.gtf'):
        for c, S in chains(run + '.oneread.gtf', keep).items():
            for k in S: D[c].setdefault(k, 'one_read')
    for c, S in chains(run + '.gtf', keep).items():
        for k in S: D[c][k] = 'after_polishing'                 # in x.gtf, not in x.final.gtf: chain score or a later filter
    return D

def aligned(pos, cigar):
    """(end, introns) of one alignment, 0-based"""
    p, ch = pos, []
    for n, o in CIG.findall(cigar):
        if o in 'M=XDN':
            if o == 'N': ch.append((p, p + int(n)))
            p += int(n)
    return p, tuple(ch)

class Truth:
    """classes of a reported chain that is not true, against the reference chains of one contig"""
    def __init__(s, ref):
        s.ref = ref; s.by = collections.defaultdict(list); s.left = {'+': [], '-': []}
        for i, (st, ch) in enumerate(ref):
            for x in ch: s.by[st, x].append(i)
        for st, x in s.by:
            if st in s.left: s.left[st].append(x)
        for v in s.left.values(): v.sort()
    def near(s, st, x):
        L = s.left.get(st, []); i = bisect.bisect_left(L, (x[0] - SHIFT, 0))
        while i < len(L) and L[i][0] <= x[0] + SHIFT:
            if abs(L[i][1] - x[1]) <= SHIFT: return L[i]
            i += 1
    def kind(s, st, ch):
        known = [x for x in ch if (st, x) in s.by]
        if not known:
            if any(s.near(st, x) for x in ch): return 'shifted_junction'
            o = '-' if st == '+' else '+'
            return 'other_strand' if any((o, x) in s.by for x in ch) else 'no_true_intron'
        if len(known) < len(ch):
            fixed = [x if (st, x) in s.by else s.near(st, x) for x in ch]
            return 'shifted_junction' if all(fixed) else 'new_intron'
        for i in set.intersection(*(set(s.by[st, x]) for x in ch)):
            r = s.ref[i][1]; j = r.index(ch[0])
            if r[j:j + len(ch)] == ch: return 'incomplete'      # a run of a true chain: one or both ends missing
        return 'intron_kept' if set.intersection(*(set(s.by[st, x]) for x in ch)) else 'new_combination'

def contig(job):
    """everything about one contig: (chain rows, per-transcript read counts, misplaced primaries, secondaries at the true place)"""
    c, C = job; G = C['tools']; truth = C['truth'].get(c, {}); ref = C['ref'].get(c, {})
    want = set(truth); [want.update(v.get(c, ())) for v in (*G.values(), *C['drop'].values())]
    n = collections.defaultdict(lambda: [0] * 5); sup = collections.Counter(); own = collections.Counter(); reads = collections.defaultdict(lambda: [0] * 4)
    lost, there = [], {}; name2tx = C['reads']; place = C['place']
    p = subprocess.Popen(['samtools', 'view', '-F', '0x804', C['bam'], c], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for l in p.stdout:
        f = l.split('\t', 6); flag, pos, q = int(f[1]), int(f[3]) - 1, int(f[4]); end, ch = aligned(pos, f[5]); sec = flag & 256
        if ch:
            t = TS.search(l); st = '-' if bool(flag & 16) != bool(t and t[1] == '-') else '+'
            if not sec: sup.update((st, x) for x in ch)
            k = (st, ch)
            if k in want: r = n[k]; r[3 if sec else 0] += 1; r[1] += not sec and q == 0; r[2] += not sec and 0 < q < 20
        if name2tx is not None:
            tx = f[0].split('.')[0] if name2tx else f[0].split('_', 4)[4]; v = place.get(tx)
            if v is None: continue
            m = MS.search(l); m = int(m[1]) if m else 0
            right = v[0] == c and min(end, v[2]) - max(pos, v[1]) > 0.5 * (end - pos)
            if sec:
                if right: there[f[0]] = max(m, there.get(f[0], -1 << 30))
            else:
                r = reads[tx]
                if right: r[0] += 1; r[1] += q == 0; r[2] += bool(ch) and (st, ch) == v[3]
                else: lost.append((f[0], tx, m))
                if ch and k in want and (not right or k != v[3]): own[k] += 1     # reads of another transcript that look exactly like this one
    if p.wait(): raise SystemExit(f'samtools view failed on {c}')
    seq = subprocess.run(['samtools', 'faidx', C['fasta'], c], capture_output=True, text=True, check=True).stdout.split('\n', 1)[1].replace('\n', '').upper() if want else ''
    T = Truth(list(ref)); rows = []
    for k in want:
        st, ch = k; mot = [seq[a:a + 2] + seq[b - 2:b] for a, b in ch]
        if st == '-': mot = [m.translate(COMP)[::-1] for m in mot]
        r = n.get(k, [0] * 5); true = k in truth
        cls = 'true' if true else 'annotated_not_simulated' if k in ref else T.kind(*k)
        g = truth[k] if true else ref.get(k) or next((ref[T.ref[T.by[st, x][0]]] for x in ch if (st, x) in T.by), ('-', '-', '-'))
        iv = [sup[st, x] for x in ch]
        why = []
        for v in ('primary', 'secondary'):
            if f'Rustle.{v}' in G: why.append('reported' if k in G[f'Rustle.{v}'].get(c, ()) else C['drop'][v].get(c, {}).get(k) or
                ('noncanonical_intron' if not set(mot) <= CANON else 'intron_without_read' if not min(iv) else 'no_exact_primary_read' if not r[0] else 'one_exact_read' if r[0] == 1 else 'never_assembled'))
            else: why.append('-')
        rows.append([c, st, ','.join(f'{a}-{b}' for a, b in ch), len(ch), cls, g[1], g[0], g[2], r[0], r[1], r[2], r[3], own[k] if name2tx is not None else '-',
                     min(iv), sum(m not in CANON for m in mot), *(int(k in v.get(c, ())) for v in G.values()), *why])
    return rows, dict(reads), lost, there

def main(sets, name, out, procs):
    S = {r[0]: r for r in (l.rstrip('\n').split('\t') for l in op(sets) if l.strip() and l[0] != '#')}
    _, kind, bam, fa, ref, expr, keep, prim, seco, tools = S[name]
    R = gtf(ref, keep); planted = None; place = {}; count = {}
    if kind == 'sim_id': count = {a: int(b) for a, b in (l.split('\t') for l in open(expr))}; planted = {t: t for t in R}
    if kind == 'sim_row':
        rows = [l.split('\t') for l in open(expr)][1:]; planted = {r[0]: f't{i}' for i, r in enumerate(rows)}; count = {f't{i}': int(r[3]) for i, r in enumerate(rows)}
    refc, truth = collections.defaultdict(dict), collections.defaultdict(dict)
    for t, (c, s, g, ex) in R.items():
        ch = introns(ex); x = planted.get(t) if planted is not None else None
        if x: place[x] = (c, ex[0][0], ex[-1][1], (s, ch), t, g)
        if not ch: continue
        info = (t, g, count.get(x, 0) if planted is not None else '-')
        if (s, ch) not in refc[c]: refc[c][s, ch] = info
        if planted is None: truth[c].setdefault((s, ch), info)
        elif x: o = truth[c].get((s, ch)); truth[c][s, ch] = info if not o else (o[0], o[1], o[2] + info[2])
    G = {}
    for kv in tools.split(','):
        k, p = kv.split('=', 1)
        if not os.path.getsize(p): raise SystemExit(f'empty {p}')
        G[k] = chains(p, keep)
    drop = {v: dropped(r, keep) for v, r in (('primary', prim), ('secondary', seco)) if r != '-'}
    C = dict(bam=bam, fasta=fa, ref=refc, truth=truth, tools=G, drop=drop, place=place, reads=None if planted is None else kind == 'sim_row')
    cs = [l.split('\t') for l in subprocess.run(['samtools', 'idxstats', bam], capture_output=True, text=True, check=True).stdout.splitlines()]
    cs = [c for c, _, m, _ in sorted(cs, key=lambda r: -int(r[2])) if int(m) and (keep == '-' or c.startswith(keep))]
    global JOB; JOB = C
    with mp.get_context('fork').Pool(procs) as pool: got = list(pool.imap_unordered(work, cs, 1))
    head = ['contig', 'strand', 'introns', 'n_introns', 'class', 'gene', 'transcript', 'simulated_reads', 'exact_primary', 'exact_primary_mapq0', 'exact_primary_mapq1_19',
            'exact_secondary', 'exact_from_other_transcript', 'reads_of_weakest_intron', 'noncanonical_introns', *G, 'Rustle_why.primary', 'Rustle_why.secondary']
    seen = 0
    with gzip.open(f'{out}/{name}.chains.tsv.gz.tmp', 'wt', 4) as o:
        o.write('\t'.join(head) + '\n')
        for r in sorted((r for g in got for r in g[0]), key=lambda r: r[:3]): o.write('\t'.join(map(str, r)) + '\n'); seen += r[4] == 'true'
        have = {c for c in cs}                                       # true chains on contigs without one read
        for c in truth:
            if c in have: continue
            for (s, ch), g in truth[c].items():
                seen += 1; o.write('\t'.join(map(str, [c, s, ','.join(f'{a}-{b}' for a, b in ch), len(ch), 'true', g[1], g[0], g[2], 0, 0, 0, 0, 0, 0, 0, *(int((s, ch) in v.get(c, ())) for v in G.values()), 'no_read_on_contig', 'no_read_on_contig'])) + '\n')
    assert seen == sum(map(len, truth.values())), 'a true chain is missing from the log'
    os.replace(f'{out}/{name}.chains.tsv.gz.tmp', f'{out}/{name}.chains.tsv.gz')
    if planted is None: return
    there = {}; N = collections.defaultdict(lambda: [0] * 8)
    for _, _, _, t in got:
        for r, m in t.items(): there[r] = max(m, there.get(r, -1 << 30))
    for _, rd, lost, _ in got:
        for t, v in rd.items(): N[t][0] += v[0]; N[t][1] += v[1]; N[t][2] += v[2]
        for r, t, m in lost: d = m - there[r] if r in there else None; N[t][7 if d is None else 3 if d <= 0 else 4 if d <= 10 else 5 if d <= 50 else 6] += 1
    with gzip.open(f'{out}/{name}.reads.tsv.gz.tmp', 'wt', 4) as o:
        o.write('transcript\tgene\tcontig\tstart\tend\tn_introns\tsimulated\tplaced_right\tplaced_right_mapq0\tplaced_right_exact\twrong_equal_score\twrong_1_10\twrong_11_50\twrong_over_50\twrong_true_place_absent\tnot_aligned\n')
        for x, k in count.items():
            if x not in place: continue
            c, a, b, (_, ch), t, g = place[x]; v = N[x]; o.write('\t'.join(map(str, [t, g, c, a, b, len(ch), k, *v, k - v[0] - sum(v[3:])])) + '\n')
    os.replace(f'{out}/{name}.reads.tsv.gz.tmp', f'{out}/{name}.reads.tsv.gz')

def work(c): return contig((c, JOB))

def selftest():
    t = Truth([('+', ((10, 20), (30, 40), (50, 60), (70, 80))), ('+', ((10, 20), (50, 60)))]); k = lambda *c, s='+': t.kind(s, c)
    assert aligned(5, '3S5=10N2X1I3D4=') == (29, ((10, 20),))
    assert k((30, 40), (50, 60)) == 'incomplete' and k((10, 20), (30, 40), (70, 80)) == 'intron_kept' and k((10, 20), (70, 80)) == 'intron_kept'
    assert k((10, 23), (30, 40)) == 'shifted_junction' and k((10, 20), (300, 400)) == 'new_intron' and k((300, 400)) == 'no_true_intron' and k((10, 20), s='-') == 'other_strand'
    t = Truth([('+', ((1, 2), (3, 4))), ('+', ((5, 6), (7, 8)))]); assert t.kind('+', ((1, 2), (5, 6))) == 'new_combination'
    print('ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    elif len(sys.argv) in (4, 5): main(*sys.argv[1:4], int(sys.argv[4]) if len(sys.argv) == 5 else os.cpu_count())
    else: sys.exit(__doc__)
