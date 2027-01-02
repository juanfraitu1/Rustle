#!/usr/bin/env python3
"""reach.py SET OUT.json [PROCS]: no assembler: which annotated spliced genes and transcripts do the reads show, with more and more of a read's alignments:
0 primary, 1 + ties (ms equal to the read's best), 2 + within 10 ms, 3 + every secondary in the BAM (minimap2 -N 50, chaining score >= 0.8 of the best).
transcript = reads (whole) whose introns are exactly its introns; gene = reads with at least one of its introns. Counted at >= 1 and >= 2 reads; Rustle's output beside it.
Simulated libraries with origin.tsv: an alignment is right when the read was made there; a gene / transcript is real when one of its reads was. `reach.py --selftest`"""
import collections, gzip, json, multiprocessing as mp, os, re, subprocess, sys
N = os.environ.get('TIES_RUN') or os.path.dirname(os.path.abspath(__file__)); TID, GID = re.compile(r'transcript_id "([^"]+)"'), re.compile(r'gene_id "([^"]+)"'); CIG = re.compile(r'(\d+)([MDN=X])'); MS = re.compile(r'\tms:i:(-?\d+)')
def introns(pos, cig):
    o = []; q = pos
    for n, k in CIG.findall(cig):
        n = int(n)
        if k == 'N': o.append((q, q + n))
        q += n
    return tuple(o), q
def gtf(p, keep):
    D = collections.defaultdict(list); G = {}
    with (gzip.open if p.endswith('.gz') else open)(p, 'rt') as h:
        for l in h:
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'exon' and (keep == '-' or f[0].startswith(keep)): t = TID.search(f[8])[1]; D[f[0], t].append((int(f[3]) - 1, int(f[4]))); g = GID.search(f[8]); G[f[0], t] = g[1] if g else t
    out = collections.defaultdict(dict)   # contig -> chain -> genes
    for (c, t), e in D.items():
        e.sort(); ch = tuple((a[1], b[0]) for a, b in zip(e, e[1:]) if b[0] > a[1] + 1)
        if ch: out[c].setdefault(ch, set()).add(G[c, t])
    return out
def tier(sec, ms, best): return 0 if not sec else 1 if ms >= best else 2 if ms >= best - 10 else 3
def part(ch, by): return any(any(r[i:i + len(ch)] == ch for i in range(len(r) - len(ch) + 1)) for r in by.get(ch[0], ()) if len(r) > len(ch))   # all its introns, in a row, inside a longer reported one
if sys.argv[1:] == ['--selftest']:
    assert introns(5, '3S10=1X2I4N3M2D') == (((16, 20),), 25); assert [tier(0, 1, 9), tier(1, 9, 9), tier(1, 0, 10), tier(1, 0, 11)] == [0, 1, 2, 3]; assert part((2, 3), {2: [(1, 2, 3)]}) and not part((2, 4), {2: [(1, 2, 3, 4)]}) and not part((2, 3), {2: [(2, 3)]}); print('ok'); sys.exit()
def work(a):
    c, lo, hi = a; ch = REF.get(c, {}); iv = IV.get(c, {}); T, G = collections.defaultdict(lambda: [0] * 8), collections.defaultdict(lambda: [0] * 8); A = [[0, 0] for _ in range(4)]; n = [0] * 4; H = []
    p = subprocess.Popen(['samtools', 'view', '-F', '0x804', BAM, f'{c}:{lo + 1}-{hi}'], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for l in p.stdout:
        f = l.split('\t', 11); pos = int(f[3]) - 1
        if not lo <= pos < hi: continue
        sec = int(f[1]) & 256; k = 0
        if sec: m = MS.search(f[11]) or MS.search('\t' + f[11]); k = tier(1, int(m[1]), BEST[f[0]])
        x, end = introns(pos, f[5]); n[k] += 1; ok = 0
        if ORG: q = ORG[f[0]]; ok = q[0] == c and q[1] < end and q[2] > pos; A[k][ok] += 1; H.append((f[0], k, ok)) if k or not ok else None
        if not x: continue
        if x in ch: t = T[x]; t[k] += 1; t[4 + k] += ok
        for g in set().union(*(iv[y] for y in x if y in iv)): t = G[g]; t[k] += 1; t[4 + k] += ok
    assert p.wait() == 0; return c, dict(T), dict(G), A, n, H
n, out = sys.argv[1:3]; P = int(sys.argv[3]) if len(sys.argv) > 3 else 72
_, kind, BAM, _, truth, keep, pri, own = next(l.rstrip('\n').split('|') for l in open(f'{N}/sets.txt') if l.startswith(n + '|'))
REF = gtf(os.path.dirname(truth) + '/ref.gtf' if kind == 'sim' else truth, keep); IV = {}
for c, D in REF.items():
    v = IV[c] = collections.defaultdict(set)
    for ch, g in D.items():
        for y in ch: v[y] |= g
BEST = {}
for l in subprocess.Popen(['awk', '-F\t', '!/^#/&&$4>1{print $1"\t"$7}', BAM + '.as_table.tsv'], stdout=subprocess.PIPE, text=True).stdout: q, m = l.split('\t'); BEST[q] = int(m)
ORG = {}; g = f'{N}/origin/{n[4:]}/origin.tsv'
if n.startswith('sim_'):
    for l in open(g): q, c, _, a, b = l.split('\t'); ORG[q] = (c, int(a), int(b))
W = 1_000_000; J = [(c, a, a + W) for c, z in ((l.split('\t')[0], int(l.split('\t')[1])) for l in subprocess.run(['samtools', 'idxstats', BAM], capture_output=True, text=True, check=True).stdout.splitlines() if l[0] != '*' and int(l.split('\t')[2])) for a in range(0, z, W)]
T, G = {}, {}; A = [[0, 0] for _ in range(4)]; nr = [0] * 4
HIT, NEAR = {}, collections.defaultdict(set); WRONG = set()   # read -> first step with its true place; steps at which it has other places; reads with a wrong primary
with mp.Pool(P) as pool:
    for c, t, g, a, m, h in pool.imap_unordered(work, J, 1):
        for D, d in ((T, t), (G, g)):
            for k, v in d.items(): k = (c, k); D[k] = [x + y for x, y in zip(D[k], v)] if k in D else v
        A = [[x + y for x, y in zip(u, v)] for u, v in zip(A, a)]; nr = [x + y for x, y in zip(nr, m)]
        for q, k, ok in h:
            if k: NEAR[q].add(k)
            else: WRONG.add(q)
            if ok: HIT[q] = min(HIT.get(q, 9), k)
R = dict(set=n, kind=kind, alignments=nr, annotated=dict(transcripts=sum(map(len, REF.values())), genes=len({(c, g) for c, D in REF.items() for v in D.values() for g in v})), right=A if ORG else None)
if ORG:
    f = collections.Counter(HIT.get(q) for q in WRONG); R['reads'] = dict(primaries=nr[0], right=nr[0] - len(WRONG), then=[f[1], f[2], f[3]], never=f[None])
    for nm, ks in (('tied', (1,)), ('near', (2,)), ('far', (3,))):   # reads by their closest other place
        Q = [q for q, v in NEAR.items() if min(v) in ks]; R['reads'][nm] = dict(reads=len(Q), primary_right=sum(q not in WRONG for q in Q), right_within=sum(q in WRONG and HIT.get(q) in ks for q in Q))
Ru = {a: gtf(p, keep) for a, p in (('primary', pri), ('ties', own))}
rep = {a: dict(transcripts={(c, ch) for c, D in X.items() for ch in D if ch in REF.get(c, {})}, genes={(c, g) for c, D in X.items() if c in IV for ch in D for y in ch if y in IV[c] for g in IV[c][y]}) for a, X in Ru.items()}
BY = {c: collections.defaultdict(list) for c in Ru['ties']}
for c, D in Ru['ties'].items():
    for r in D:
        for y in r: BY[c][y].append(r)
IN = {k for k in T if k not in rep['ties']['transcripts'] and k[0] in BY and part(k[1], BY[k[0]])}
R['inside'] = dict(two=sum(T[k][0] >= 2 for k in IN), by_reads=[sum(lo <= T[k][0] <= hi for k in IN) for lo, hi in ((1, 1), (2, 4), (5, 9), (10, 49), (50, 10 ** 9))])   # shown by primaries, not reported, but part of a longer reported one
for w, D in (('transcripts', T), ('genes', G)):
    r = R[w] = dict(rustle={a: len(rep[a][w]) for a in rep})
    BINS = ((1, 1), (2, 4), (5, 9), (10, 49), (50, 10 ** 9)); r['by_reads'] = {a: [[0, 0] for _ in BINS] for a in rep}   # shown by primaries, by their number: all, and those Rustle reports
    for k, v in D.items():
        for a in rep:
            for b, (lo, hi) in zip(r['by_reads'][a], BINS):
                if lo <= v[0] <= hi: b[0] += 1; b[1] += k in rep[a][w]
    for lim in (1, 2):
        at = {k: next((i for i in range(4) if sum(v[:i + 1]) >= lim), None) for k, v in D.items()}   # the first step at which it has enough reads
        real = lambda k, i: sum(D[k][4:5 + i]) > 0
        r[str(lim)] = dict(added=[sum(i == j for i in at.values()) for j in range(4)], added_real=[sum(i == j and real(k, i) for k, i in at.items()) for j in range(4)] if ORG else None,
                           rustle_has={a: [sum(i == j and k in rep[a][w] for k, i in at.items()) for j in range(4)] for a in rep}, below=sum(k not in at or at[k] is None for k in rep['ties'][w]))
if kind == 'sim' and ORG:   # annotated transcripts that reads were made from, and shown ones that none was
    X = {(c, ch) for c, D in gtf(truth, keep).items() for ch in D if ch in REF.get(c, {})}; at = {k: next((i for i in range(4) if sum(v[:i + 1])), None) for k, v in T.items()}; own_ = rep['ties']['transcripts']
    R['expressed'] = dict(n=len(X), shown=[sum(at.get(k) == j for k in X) for j in range(4)], rustle=[sum(at.get(k) == j and k in own_ for k in X) for j in range(4)], not_shown=sum(k not in at for k in X),
                          false=[sum(i == j and k not in X for k, i in at.items()) for j in range(4)], false_rustle=sum(k not in X for k in own_),
                          by_reads=[[sum(lo <= T.get(k, [0])[0] <= hi for k in X), sum(lo <= T.get(k, [0])[0] <= hi and k in own_ for k in X)] for lo, hi in ((0, 0),) + BINS])
json.dump(R, open(out + '.tmp', 'w')); os.replace(out + '.tmp', out); print(json.dumps(R))
