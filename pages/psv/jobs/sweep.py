#!/usr/bin/env python3
"""Row 2600 (PREREG.md). sweep.py templates OUT.pkl | reads TPL.pkl RATE OUT.fa | score TPL.pkl IN.bam OUT.tsv [PART PARTS] | --selftest"""
import sys, os, gzip, json, pickle, collections, zlib
import numpy as np
sys.path.insert(0, os.environ.get('RUSTLE_REPO', '') + '/tools')   # psv_labels.py
from psv_labels import compact, votes
F = os.environ.get('PSV_FAMSIM', '')                              # jobs/env.sh
CHM = os.environ.get('CHM13_FA', '')
COMP = str.maketrans('ACGTN', 'TGCAN'); REPS = {'A': 3, 'B': 30, 'H': 15}

def templates(out):
    import pysam
    fa = {k: pysam.FastaFile(p) for k, p in (('ref', CHM), ('mat', F + '/haps/mat.fa.gz'), ('pat', F + '/haps/pat.fa.gz'))}
    def seq(g, c, st, ex):
        s = ''.join(fa[g].fetch(c, a, b) for a, b in ex).upper(); return s[::-1].translate(COMP) if st == '-' else s
    T = []                                   # (set, gene, name, hap, truth chrom, truth exons 0-based, sequence)
    tx, info = collections.defaultdict(list), {}
    for l in gzip.open(F + '/annot/chm13v2.0_CAT_Liftoff.slim.gff3.gz', 'rt'):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9: continue
        at = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
        if f[2] == 'transcript': info[at['ID']] = (at['Parent'], f[0], f[6], at.get('transcript_biotype', ''), at['Parent'])
        elif f[2] == 'exon': tx[at['Parent']].append((int(f[3]) - 1, int(f[4])))
    best = {}
    for t, (g, *_ ) in info.items():
        n = sum(b - a for a, b in tx[t])
        if n >= 200 and info[t][3] in ('protein_coding', 'lncRNA') and (g not in best or n > best[g][0]): best[g] = (n, t)
    kinds = collections.Counter()
    for g, (_, t) in best.items():
        _, c, st, bt, nm = info[t]; kinds[bt] += 1
        ex = sorted(tx[t]); T.append(('A', g, nm, 'ref', c, ex, seq('ref', c, st, ex)))
    print('biotypes', kinds.most_common(12))
    cps = {}
    for fm in json.load(open(F + '/fam.json'))['sets']['truth']:
        for c in fm['copies']: cps[c['gene_id']] = c
    ok = lambda c: sum(b - a for a, b in c['transcripts'][c['main']]) >= 200
    for g, c in cps.items():
        if ok(c): ex = sorted(map(tuple, c['transcripts'][c['main']])); T.append(('B', g, c['gene_name'], 'ref', c['chrom'], ex, seq('ref', c['chrom'], c['strand'], ex)))
    for l in list(open(F + '/counterparts.tsv'))[1:]:
        g, h, ctg, st, iso = l.rstrip('\n').split('\t'); c = cps[g]; iso = json.loads(iso)
        if ok(c) and c['main'] in iso: T.append(('H', g, c['gene_name'], h, c['chrom'], sorted(map(tuple, c['transcripts'][c['main']])), seq(h, ctg, st, sorted(iso[c['main']]))))
    pickle.dump(T, open(out, 'wb')); print('templates', collections.Counter(t[0] for t in T))

def draw(seq, rate, seed):
    """one read; the molecule and the error positions depend on the seed only, so a lower rate's errors are a subset"""
    r = np.random.default_rng(seed); n = len(seq); a = 0
    if r.random() >= 0.7 and n > 500: a = int(r.integers(0, n - 499))
    i, j = (int(x) for x in r.integers(0, 21, 2))
    s = seq[a + i:n - j] if n - a > 180 else seq[a:]
    u, k, b = r.random(len(s)), r.random(len(s)), r.integers(0, 4, len(s)); o, p = [], 0
    for x in np.flatnonzero(u < rate):
        o.append(s[p:x]); p = x + 1
        if k[x] < 0.4: o.append([y for y in 'ACGT' if y != s[x]][b[x] % 3])
        elif k[x] < 0.7: o.append(s[x] + 'ACGT'[b[x]])
    return ''.join(o) + s[p:]

def reads(tpl, rate, out, step=1):
    with open(out, 'w') as w:
        for i, t in list(enumerate(pickle.load(open(tpl, 'rb'))))[::step]:
            for k in range(REPS[t[0]]): w.write(f'>{i}.{k}\n{draw(t[6], rate, (2600, i, k))}\n')

def blocks(r):
    p, o = r.reference_start, []
    for op, n in r.cigartuples:
        if op in (0, 7, 8): o.append((p, p + n))
        if op in (0, 2, 3, 7, 8): p += n
    return o
def ov(A, B):
    i = j = t = 0
    while i < len(A) and j < len(B):
        t += max(0, min(A[i][1], B[j][1]) - max(A[i][0], B[j][0]))
        if A[i][1] < B[j][1]: i += 1
        else: j += 1
    return t
size = lambda A: sum(b - a for a, b in A)

def judge(recs, chrom, exons):
    """recs [(primary, ms, chrom, blocks, compact)] -> [lead or 'NA', primary right, n tied places, right place among primary + tied,
    votes equal at every tied place, best PSV margin over the primary, that place right, right place reported]; None = unmapped"""
    P = next((r for r in recs if r[0]), None)
    if P is None: return None
    right = lambda r: r[2] == chrom and ov(r[3], exons) >= 0.5 * size(r[3])
    O = sorted((r for r in recs if r is not P and not (r[2] == P[2] and ov(r[3], P[3]) >= 0.5 * min(size(r[3]), size(P[3])))), key=lambda r: -r[1])
    tied = [r for r in O if r[1] == P[1]]; best, bright, eq = 0, 0, 1
    near = [r for r in O if r[1] >= 0.9 * P[1]][:20]
    for r in near:
        v = collections.Counter(w for _, w, _ in votes({'P': P[4], 'R': r[4]})); m = v['R'] - v['P']
        if r[1] == P[1] and m: eq = 0
        if m > best: best, bright = m, int(right(r))
    pr = int(right(P))
    return [P[1] - O[0][1] if O else 'NA', pr, len(tied), int(pr or any(map(right, tied))), eq, best, bright, int(pr or any(map(right, O)))]

def score(tpl, bam, out, part='0', parts='1'):
    part, parts = int(part), int(parts)      # this process's share of the templates
    import pysam
    T = pickle.load(open(tpl, 'rb')); cur, recs = None, []; w = open(out, 'w')
    w.write('read\tset\tlead\tright\ttied\tin_tied\tvotes_equal\tpsv_margin\tpsv_right\treported\n')
    def flush():
        if cur is None: return
        t = T[int(cur.split('.')[0])]; j = judge(recs, t[4], t[5])
        w.write('\t'.join(map(str, [cur, t[0]] + (j or ['unmapped'] + [0] * 7))) + '\n')
    for r in pysam.AlignmentFile(bam, check_sq=False):
        if r.is_supplementary or int(r.query_name.split('.')[0]) % parts != part: continue
        if r.query_name != cur: flush(); cur, recs = r.query_name, []
        if not r.is_unmapped: recs.append((not r.is_secondary, r.get_tag(os.environ.get('PSV_TAG', 'ms')), r.reference_name, blocks(r), compact(r.cigartuples, r.reference_start, r.is_reverse, r.infer_read_length()) + (r.is_reverse,)))
    flush(); w.close()

def selftest():
    s = ''.join(np.random.default_rng(1).choice(list('ACGT'), 2000)); assert draw(s, 0, 5) in s and draw(s, .1, 5) == draw(s, .1, 5) != draw(s, .05, 5)
    d = [len(draw(s, .15, i)) for i in range(50)]; assert min(d) > 300
    rec = lambda p, ms, c, a, cig: (p, ms, c, [(a, a + 100)], compact(cig, a, False, 100) + (False,))
    P = rec(True, 95, 'c', 0, [(7, 40), (8, 1), (7, 59)]); R = rec(False, 95, 'c', 5000, [(7, 100)]); Z = rec(False, 80, 'd', 0, [(7, 90), (8, 1), (7, 9)])
    assert judge([P, R, Z], 'c', [(5000, 5100)]) == [0, 0, 1, 1, 0, 1, 1, 1]      # the vote at read position 40 moves it to R, the truth
    assert judge([R[:0] + (True,) + R[1:], (False, 90) + P[2:]], 'c', [(5000, 5100)]) == [5, 1, 0, 1, 1, 0, 0, 1]
    assert judge([P], 'x', [(0, 9)])[:2] == ['NA', 0] and judge([Z], 'c', []) is None
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == '--selftest': selftest()
    elif a[0] == 'templates': templates(a[1])
    elif a[0] == 'reads': reads(a[1], float(a[2]), a[3], int(a[4]) if len(a) > 4 else 1)
    elif a[0] == 'score': score(*a[1:])
