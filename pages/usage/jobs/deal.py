"""deal.py SETDIR SEED: truth.tsv + reads.fq + x.bam of sim.py -> three deals of the same molecules to six libraries (d0 d10 d30 = % of eligible genes that switch):
groups.tsv (read, library in each deal), lib/{d0,d10,d30}{A1..B3}.{bam,fastq}, deal.DEAL.tsv (transcript, gene, key, switch, molecules per library), genes.DEAL.tsv"""
import sys, csv, collections, multiprocessing as mp, numpy as np
D, seed = sys.argv[1], int(sys.argv[2]); L = ['A1', 'A2', 'A3', 'B1', 'B2', 'B3']; isB = np.array([0, 0, 0, 1, 1, 1], bool); MIN = 60
T = list(csv.DictReader(open(D + '/truth.tsv'), delimiter='\t')); n = np.array([int(t['reads']) for t in T]); G = collections.defaultdict(list)
for i, t in enumerate(T): G[t['gene']].append(i)
pair = {}
for g, I in G.items():
    J = sorted((i for i in I if T[i]['key'] != 'mono' and n[i] >= MIN), key=lambda i: (-n[i], i)); seen = set(); J = [i for i in J if not (T[i]['key'] in seen or seen.add(T[i]['key']))]
    if len(J) >= 2: pair[g] = J[:2]
def deal(pct):
    r = np.random.default_rng((seed, pct)); P = np.zeros((len(T), 6)); sw = {}; el = sorted(pair); r.shuffle(el); want = round(len(el) * pct / 100); order = el + sorted(set(G) - set(pair))
    for g in order:
        I = np.array(G[g]); de = np.exp(r.normal(0, np.log(2)) / 2 * np.where(isB, 1, -1)) if r.random() < .5 else np.ones(6)
        gene = de * np.exp(r.normal(0, .25, 6)); W = gene * np.exp(r.normal(0, .2, (len(I), 6)))
        if len(sw) < want and g in pair:
            a, b = (list(I).index(i) for i in pair[g]); a, b = (a, b) if r.random() < .5 else (b, a)
            for _ in range(30):
                f = r.uniform(2, 8); X = W.copy(); X[a, isB] *= f; X[b, ~isB] *= f; p = X / X.sum(1, keepdims=True); e = p * n[I][:, None]
                u = lambda m: e[:, m].sum(1) / e[:, m].sum(); d = (u(isB) - u(~isB))[[a, b]]
                if .15 <= abs(d).max() <= .6 and d[0] > .1 and d[1] < -.1: W = X; sw[g] = 1; break
        P[I] = W / W.sum(1, keepdims=True)
    return P, sw
def out(a):
    k, lib = a; import pysam
    b = pysam.AlignmentFile(D + '/x.bam', threads=4); O = [pysam.AlignmentFile(f'{D}/lib/{k}{l}.bam', 'wb', template=b, threads=2) for l in L]
    for x in b.fetch(until_eof=True):
        O[lib[x.query_name]].write(x)
    for o in O: o.close()
    for l in L: pysam.index(f'{D}/lib/{k}{l}.bam')
    F = [open(f'{D}/lib/{k}{l}.fastq', 'w') for l in L]
    with open(D + '/reads.fq') as f:
        for h in f: F[lib[h[1:].rstrip('\n')]].write(h + next(f) + next(f) + next(f))
    for o in F: o.close()
import os; os.makedirs(D + '/lib', exist_ok=True)
names = [h[1:].rstrip('\n') for i, h in enumerate(open(D + '/reads.fq')) if i % 4 == 0]; row = np.array([int(x[1:x.index('.')]) if x[0] == 't' else -1 for x in names]); A = {}
for pct in (0, 10, 30):
    P, sw = deal(pct); C = np.vstack([P, np.full(6, 1 / 6)]).cumsum(1); C[:, -1] = 1; u = np.random.default_rng((seed, pct, 1)).random(len(names)); lib = (u[:, None] > C[row]).sum(1); k = f'd{pct}'; A[k] = lib
    M = np.zeros((len(T), 6), int); np.add.at(M, (row[row >= 0], lib[row >= 0]), 1); assert M.sum() == (row >= 0).sum()
    with open(f'{D}/deal.{k}.tsv', 'w') as o:
        o.write('transcript\tgene\tkey\tswitch\t' + '\t'.join(L) + '\n')
        for i, t in enumerate(T): o.write(f"{t['transcript']}\t{t['gene']}\t{t['key']}\t{int(t['gene'] in sw)}\t" + '\t'.join(map(str, M[i])) + '\n')
    with open(f'{D}/genes.{k}.tsv', 'w') as o:
        o.write('gene\teligible\tswitch\n'); o.writelines(f'{g}\t{int(g in pair)}\t{int(g in sw)}\n' for g in G)
    print(k, 'genes', len(G), 'eligible', len(pair), 'switched', len(sw), 'library sizes', np.bincount(lib, minlength=6).tolist(), flush=True)
with open(D + '/groups.tsv', 'w') as o: o.writelines(f'{x}\t' + '\t'.join(k + L[A[k][i]] for k in A) + '\n' for i, x in enumerate(names))
open(D + '/libs', 'w').write(' '.join(k + l for k in A for l in L) + '\n')
with mp.Pool(3) as p: p.map(out, [(k, dict(zip(names, v.tolist()))) for k, v in A.items()])
