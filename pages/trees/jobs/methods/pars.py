#!/usr/bin/env python3
"""Maximum parsimony for 8 species: every one of the 10,395 unrooted trees scored (Fitch), on gene alignments.
usage: pars.py ALN_DIR CHOSEN.gtf OUT     -> OUT.summary.tsv, OUT.chrom.tsv, OUT.genes.tsv     pars.py selftest"""
import sys, glob, os, re, collections
from multiprocessing import Pool
import numpy as np
from scipy import sparse
T = ['HSA', 'PTR', 'PPA', 'GGO', 'PPY', 'PAB', 'SSY', 'MFA']   # MFA = root
TRUE = ('MFA', ('SSY', (('PPY', 'PAB'), ('GGO', ('HSA', ('PTR', 'PPA'))))))
LUT = np.full(256, 15, np.uint8); LUT[[65, 67, 71, 84]] = [1, 2, 4, 8]; LUT[[97, 99, 103, 116]] = [1, 2, 4, 8]   # anything else = unknown

def inserts(t, x):
    yield (t, x)
    if isinstance(t, tuple):
        for a in inserts(t[0], x): yield (a, t[1])
        for b in inserts(t[1], x): yield (t[0], b)
def all_trees():
    ts = [('HSA', 'PTR')]
    for x in T[2:-1]: ts = [u for t in ts for u in inserts(t, x)]
    return ts
def clades(t):
    out = set()
    def go(n):
        if isinstance(n, str): return frozenset([n])
        s = go(n[0]) | go(n[1]); out.add(s); return s
    go(t); return frozenset(c for c in out if 1 < len(c) < 7)
def fitch(t, P):
    """steps per pattern; P = taxa x patterns of base sets"""
    memo_s = np.zeros(P.shape[1], np.uint8)
    def go(n):
        if isinstance(n, str): return P[T.index(n)]
        a, b = go(n[0]), go(n[1]); i = a & b; e = i == 0
        memo_s[e] += 1
        return np.where(e, a | b, i)
    go((t, 'MFA')); return memo_s.copy()
def read(path):
    d, k = {}, None
    for l in open(path):
        if l[0] == '>': k = l[1:].split()[0]; d[k] = []
        else: d[k].append(l.strip())
    return {k: ''.join(v) for k, v in d.items()}
def gene(path):
    a = read(path); n = len(next(iter(a.values())))
    m = np.stack([LUT[np.frombuffer(a[t].encode(), np.uint8)] if t in a else np.full(n, 15, np.uint8) for t in T])
    inf = sum(((m == b).sum(0) >= 2).astype(int) for b in (1, 2, 4, 8)) >= 2      # parsimony-informative columns
    u, c = np.unique(m[:, inf], axis=1, return_counts=True)
    return os.path.basename(path)[:-4], len(a), n, [(bytes(u[:, i]), int(c[i])) for i in range(u.shape[1])]
def score_all(P): return np.stack([fitch(t, P) for t in TREES])
def _s(i): return fitch(TREES[i], PP)
def name(t): return t if isinstance(t, str) else '(' + ','.join(sorted(map(name, t))) + ')'

TREES = all_trees(); CL = [clades(t) for t in TREES]; TI = CL.index(clades(TRUE[1]))
if __name__ == '__main__' and sys.argv[1] == 'selftest':
    assert len(TREES) == 10395 == len(set(CL))
    # a column where human and chimp share a base needs one step on the accepted tree, two when orangutan and human share it
    P = np.array([[1, 1], [1, 2], [2, 2], [2, 2], [2, 1], [2, 2], [2, 2], [2, 2]], np.uint8)
    assert list(fitch(TREES[TI], P)) == [2, 2]
    P = np.array([[1], [1], [1], [2], [2], [2], [2], [2]], np.uint8); assert list(fitch(TREES[TI], P)) == [1]
    print('selftest ok'); sys.exit()
if __name__ == '__main__':
    d, gtf, out = sys.argv[1:4]
    chrom = {m.group(1): l.split('\t')[0] for l in open(gtf) if '\ttranscript\t' in l for m in [re.search('transcript_id "([^"]+)"', l)]}
    with Pool() as p: G = p.map(gene, sorted(glob.glob(d + '/*.aln')), chunksize=50)
    ix = {}; r, c, v = [], [], []
    for g, (_, _, _, pats) in enumerate(G):
        for b, n in pats: r.append(g); c.append(ix.setdefault(b, len(ix))); v.append(n)
    PP = np.array([list(b) for b in ix], np.uint8).T; X = sparse.csr_matrix((v, (r, c)), (len(G), len(ix)), dtype=np.float32)
    with Pool() as p: S = np.stack(p.map(_s, range(len(TREES)), chunksize=50))                                            # trees x patterns
    GS = np.asarray(X @ S.T.astype(np.float32))                                                                            # genes x trees
    o = open(out + '.summary.tsv', 'w'); w = lambda *a: print(*a, sep='\t', file=o)
    tot = GS.sum(0, dtype=np.float64); order = np.argsort(tot)
    w('genes', len(G)); w('informative_sites', int(X.sum())); w('patterns', len(ix)); w('accepted_rank', int((tot < tot[TI]).sum()) + 1)
    for k in order[:3]: w('tree', name(TREES[k]), int(tot[k]))
    rng = np.random.default_rng(1); W = rng.multinomial(len(G), np.full(len(G), 1 / len(G)), 1000).astype(np.float32)
    best = (W @ GS).argmin(1)
    for cl in sorted(CL[TI], key=len): w('gene_bootstrap_of_1000', '+'.join(sorted(cl)), sum(cl in CL[b] for b in best))
    # names shuffled inside each gene, macaque fixed: permute the rows of the patterns
    SX = collections.defaultdict(lambda: np.zeros(len(TREES)))
    chs = [f'chr{i}' for i in list(range(1, 23)) + ['X']]; byc = collections.defaultdict(list)
    for g, x in enumerate(G): byc[chrom[x[0]]].append(g)
    perm_of = {b: k for k, b in enumerate(CL)}
    def permuted(pm):   # tree index after renaming the species by pm
        return np.array([perm_of[frozenset(frozenset(pm[s] for s in c) for c in cl)] for cl in CL])
    perms = [dict(zip(T[:-1], rng.permutation(T[:-1]))) for _ in range(200)]; idx = [permuted(p) for p in perms]; pick = rng.integers(0, 200, len(G))
    with open(out + '.chrom.tsv', 'w') as f:
        print('chrom', 'genes', 'informative_sites', 'accepted_is_best', 'steps_best', 'steps_accepted', 'steps_second_or_best_other', 'shuffled_accepted_is_best', 'shuffled_best', sep='\t', file=f)
        for ch in chs:
            g = byc[ch]; s = GS[g].sum(0, dtype=np.float64); oth = np.delete(s, TI).min()
            sh = sum((GS[i][idx[pick[i]]].astype(np.float64) for i in g), np.zeros(len(TREES)))
            print(ch, len(g), int(X[g].sum()), int(s[TI] < oth), int(s.min()), int(s[TI]), int(oth), int(sh[TI] < np.delete(sh, TI).min()), name(TREES[sh.argmin()]), sep='\t', file=f)
    with open(out + '.genes.tsv', 'w') as f:
        print('gene', 'chrom', 'species', 'columns', 'informative_sites', 'trees_tied_best', 'accepted_among_best', sep='\t', file=f)
        for g, (n, k, L, _) in enumerate(G):
            m = GS[g].min(); print(n, chrom[n], k, L, int(X[g].sum()), int((GS[g] == m).sum()), int(GS[g][TI] == m), sep='\t', file=f)
