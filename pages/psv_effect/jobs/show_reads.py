#!/usr/bin/env python3
"""show_reads.py R2611_DIR BAM TRUTH GENOME OUT.json: real reads at both copies of every near-identical gene pair, with the bases at the PSVs.
Pairs: transcripts >= 0.99 identical. 'known' = pairs with >= 20 reads of known origin; 'same' = pairs without a PSV and with >= 20 tied reads.
A pair is left out when a read's base at the PSVs differs between its two alignments in over 5 % of cases.
Per pair up to 16 reads at random (seed 1). PSV = the two copies' exons aligned to each other (minimap2 asm20), a substitution.
Exons drawn: the annotated ones and every base aligned in at least a fifth of the pair's reads at that copy (the annotated SMN1 / SMN2 transcripts lack exon 7, which holds c.840).
votes: no exon model; read bases that match (=) at one alignment and mismatch (X) at the other, over the whole read. The haplotype panel covers annotated exons only. Positions along the transcript, 5' to 3'."""
import collections, csv, functools, json, random, re, subprocess, sys, tempfile, zlib
from multiprocessing import Pool
import numpy as np, pysam
D, BAM, TR, GEN, OUT = sys.argv[1:]; sys.path.insert(0, D)
import panel_psv as Q
T = Q.Table(f'{D}/table.tsv'); G = pysam.FastaFile(GEN); N = {r['gene']: r for r in csv.DictReader(open(f'{D}/genes.tsv'), delimiter='\t')}
P = {tuple(sorted((r['a'], r['b']))): r for r in csv.DictReader(open(f'{D}/pairs.tsv'), delimiter='\t') if float(r['identity']) >= .99}
truth = dict(l.rstrip('\n').split('\t')[:2] for l in open(TR)); RC = str.maketrans('ACGTN', 'TGCAN')
@functools.lru_cache(None)
def tx(g, ex): s = ''.join(G.fetch(T.g[g]['chrom'], a, b) for a, b in ex).upper(); return s if N[g]['strand'] == '+' else s[::-1].translate(RC)
def groups(part):
    cur, v, go = None, [], False
    for r in pysam.AlignmentFile(BAM, check_sq=False):
        if r.query_name != cur:
            if v: yield cur, v
            cur, v = r.query_name, []; go = zlib.crc32(cur.encode()) % PARTS == part
        if go and not r.is_supplementary and not r.is_unmapped: v.append(r)
    if v: yield cur, v
size = lambda b: sum(y - x for x, y in b); ov = lambda a, b: sum(max(0, min(y, v) - max(x, u)) for x, y in a for u, v in b)
def at(r, g, ex, n):
    """as-sequenced read position -> transcript position on gene g with exons ex (-1 = none)"""
    off = np.cumsum([0] + [b - a for a, b in ex]); c = Q.columns(r[0], r[1], r[2], n, dict(ex=ex, off=off)); return c if N[g]['strand'] == '+' else np.where(c < 0, -1, off[-1] - 1 - c)
def merged(bl):
    o = []
    for a, b in bl:
        if o and a - o[-1][1] < 20: o[-1][1] = b
        else: o.append([a, b])
    return o
def eq(r, n):
    """per read base as sequenced: 1 match, 0 mismatch, -1 not aligned"""
    v = np.full(n, -1); q = 0
    for op, k in r[0]:
        if op in (7, 8): v[q:q + k] = op == 7
        if op in (1, 4, 5, 7, 8): q += k
    return v[::-1] if r[2] else v
def reach(g, al):
    """exons of g as the reads show them: positions aligned in >= 1/5 of the reads, gaps under 20 bases closed"""
    lo, hi = T.g[g]['ex'][0][0] - 5000, T.g[g]['ex'][-1][1] + 5000; d = np.zeros(hi - lo + 1, int)
    for x in al:
        for a, b in merged(x[3]):
            a, b = max(a, lo), min(b, hi)
            if a < b: d[a - lo] += 1; d[b - lo] -= 1
    d = np.cumsum(d) >= max(3, len(al) / 5)
    for a, b in T.g[g]['ex']: d[a - lo:b - lo] = True
    k = np.flatnonzero(d); cut = np.flatnonzero(np.diff(k) >= 20)
    return tuple((int(a) + lo, int(b) + lo + 1) for a, b in zip(np.r_[k[:1], k[cut + 1]], np.r_[k[cut], k[-1:]]))
PARTS = 12
def scan(part):
    out = []
    for q, v in groups(part):
        p = next((r for r in v if not r.is_secondary), None)
        if p is None or p.query_sequence is None or len(v) < 2: continue
        bp = p.get_blocks(); A = T.gene(p.reference_name, bp); best = None; sp = size(bp)
        if A is None or A not in GP: continue
        for r in sorted((r for r in v if r is not p), key=lambda r: -r.get_tag('ms')):      # best scoring place apart from the primary's own, as in cpsv.py
            if r.reference_name == p.reference_name and r.reference_start < p.reference_end and p.reference_start < r.reference_end:
                br = r.get_blocks()
                if 2 * ov(br, bp) >= min(size(br), sp): continue
            best = r; break
        b = best and T.gene(best.reference_name, best.get_blocks())
        if not b or b == A or tuple(sorted((A, b))) not in P: continue
        K = lambda r: (r.get_tag('ms'), (r.cigartuples, r.reference_start, r.is_reverse, r.get_blocks()))
        out.append((tuple(sorted((A, b))), (q, p.get_forward_sequence(), A, {A: K(p), b: K(best)})))
    return out
GP = {g for k in P for g in k}; got = collections.defaultdict(list)
with Pool(PARTS) as pool:
    for o in pool.imap(scan, range(PARTS)):
        for k, r in o: got[k].append(r)
for v in got.values(): v.sort(key=lambda r: r[0])
def psvs(sa, sb):
    with tempfile.TemporaryDirectory() as d:
        for n, x in (('a', sa), ('b', sb)): open(f'{d}/{n}', 'w').write(f'>{n}\n{x}\n')
        l = subprocess.run(['minimap2', '-cx', 'asm20', '--cs', f'{d}/a', f'{d}/b'], capture_output=True, text=True, check=True).stdout.splitlines()
    F = []; o = []; ind = 0
    for f in sorted((x.split('\t') for x in l), key=lambda f: -int(f[9])):       # best chunk first, then those in the same order on both copies
        z = [int(f[i]) for i in (2, 3, 7, 8)]
        if f[4] == '+' and all((z[0] >= w[1] and z[2] >= w[3]) or (z[1] <= w[0] and z[3] <= w[2]) for w in F):
            F.append(z); q, t = z[0], z[2]
            for x in re.findall(r'(:\d+|\*[a-z][a-z]|[+-][a-z]+)', next(y[5:] for y in f[12:] if y.startswith('cs:Z:'))):
                if x[0] == ':': q += int(x[1:]); t += int(x[1:])
                elif x[0] == '*': o.append((t, q)); q += 1; t += 1
                elif x[0] == '+': q += len(x) - 1; ind += 1
                else: t += len(x) - 1; ind += 1
    return sorted(o), ind
def panel(g, ex, pos):
    """haplotypes of the panel (CHM13 included) with A, C, G, T at this transcript position, and without it; None outside the annotated exons"""
    d = T.g[g]; plus = N[g]['strand'] == '+'; c = collections.Counter(); r = tx(g, ex)[pos]; k = pos if plus else sum(b - a for a, b in ex) - 1 - pos
    for a, b in ex:
        if k < b - a: k += a; break
        k -= b - a
    f = next((int(o) + k - a for (a, b), o in zip(d['ex'], d['off']) if a <= k < b), None)
    if f is None: return None
    for n, sub, gap in zip(d['n'], d['sub'], d['gap']):
        if any(x <= f < y for x, y in gap): c['-'] += n; continue
        b = next(('ACGTN'[b] for p, b in sub if p == f), None); c[r if b is None else b if plus else b.translate(RC)] += n
    return [c[x] for x in 'ACGT-']
out = []; rnd = random.Random(1)
for (a, b), v in sorted(got.items(), key=lambda x: -len(x[1])):
    known = [r for r in v if truth.get(r[0]) in (a, b)]
    if len(known) < 20 and sum(r[3][a][0] == r[3][b][0] for r in v) < 20: continue
    votes = collections.Counter();
    for q, s, A, M in known:
        o = b if A == a else a; x, y = eq(M[A][1], len(s)), eq(M[o][1], len(s)); n = int(((x == 1) & (y == 0)).sum() - ((x == 0) & (y == 1)).sum())
        votes['ok' if A == truth[q] else 'wrong', 'for' if n > 0 else 'against' if n < 0 else 'even'] += 1
    X = {g: reach(g, [r[3][g][1] for r in v]) for g in (a, b)}; sa, sb = tx(a, X[a]), tx(b, X[b])
    w = []
    for q, s, A, M in v:
        m = {g: (M[g][0], at(M[g][1], g, X[g], len(s))) for g in (a, b)}; w.append((q, s, A, m, {g: {int(x): s[i] for i, x in enumerate(m[g][1]) if x >= 0} for g in m}))
    v = w; known = [r for r in v if truth.get(r[0]) in (a, b)]; tied = [r for r in v if r[3][a][0] == r[3][b][0]]; S, ind = psvs(sa, sb); kind = 'known' if len(known) >= 20 else 'same' if not S and len(tied) >= 20 else None
    if not kind: continue
    pool = known if kind == 'known' else v; pick = rnd.sample(pool, min(16, len(pool))); R = []; off = nx = 0
    base = lambda r, g, pos: r[4][g].get(pos, ' ')
    def side(r, g, ref):
        """aligned stretches on the transcript, and mismatches [position, base]"""
        c = r[3][g][1]; i = np.flatnonzero(c >= 0); p = np.sort(c[i]); k = np.flatnonzero(np.diff(p) > 1); st = [[int(x), int(y) + 1] for x, y in zip(np.r_[p[:1], p[k + 1]], np.r_[p[k], p[-1:]])]
        return st, [[int(c[j]), r[1][j]] for j in i if r[1][j] != ref[c[j]]]
    for r in v:                                                            # all reads: does the base read at copy a agree with the one at copy b?
        for x, y in S:
            p, q = base(r, a, x), base(r, b, y)
            if ' ' not in (p, q): nx += 1; off += p != q
    for r in sorted(pick, key=lambda r: (r[2] != a, truth.get(r[0], ''), r[0])):
        R.append({'p': int(r[2] == b), 't': {a: 0, b: 1}.get(truth.get(r[0])) if kind == 'known' else None, 'ms': [r[3][a][0], r[3][b][0]], 's': [side(r, a, sa), side(r, b, sb)],
                  'b': [''.join(base(r, a, x + k) if 0 <= x + k < len(sa) else ' ' for k in range(-4, 5)) for x, _ in S]})
    ex = lambda g: [int(y - x) for x, y in X[g]][::1 if N[g]['strand'] == '+' else -1]; flank = lambda s, x: ''.join(s[x + k] if 0 <= x + k < len(s) else ' ' for k in range(-4, 5))
    if nx and off > .05 * nx: print('left out:', N[a]['name'], N[b]['name'], f'the two alignments disagree on the read base at {off} of {nx} PSV positions'); continue
    out.append({'name': [N[a]['name'], N[b]['name']], 'where': [f"{N[g]['chrom']}:{X[g][0][0] + 1:,}-{X[g][-1][1]:,}" for g in (a, b)], 'ex': [ex(a), ex(b)], 'kind': kind, 'id': round(100 * float(P[a, b]['identity']), 2), 'indel': ind,
                'psv': [{'pos': [x, y], 'ref': [flank(sa, x), flank(sb, y)], 'hap': [panel(a, X[a], x), panel(b, X[b], y)]} for x, y in S], 'n': len(v), 'known': len(known), 'ok': sum(truth[r[0]] == r[2] for r in known), 'tied': len(tied),
                'votes': {f'{k[0]} {k[1]}': n for k, n in votes.items()}, 'reads': R})
    print(*out[-1]['name'], kind, 'id', out[-1]['id'], 'PSV', len(S), 'table', P[a, b]['psv'], 'indel', ind, 'reads', len(v), 'known', len(known), 'ok', out[-1]['ok'], 'tied', len(tied), out[-1]['votes'], 'base disagree', off, '/', nx, 'hold', P[a, b]['psv_hold'], flush=True)
json.dump(out, open(OUT, 'w'), separators=(',', ':'))
