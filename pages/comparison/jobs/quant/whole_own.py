#!/usr/bin/env python3
"""whole_own.py SET (dme mmu dre sce): whole.py for the simulated libraries of pages/pseudocode/simulations: transcripts with at least 2 whole reads and how many of them
each tool finds, per view (p primary, m secondary, g partial annotation); env SETS of ../../../pseudocode/simulations/jobs, RUN = the runs shown on the page (IsoQuant with --polya_trimmed). Stops unless all transcripts together give the published counts.  -> stdout, one JSON line"""
import sys, os, json, collections, multiprocessing as mp
from whole import reads
from sim import gtf, chain, key
i = sys.argv[1]; R = os.environ['RUN']; TB = os.path.dirname(os.path.abspath(__file__)) + '/../../../pseudocode/simulations/tables'
tsv = lambda p: [l.rstrip('\n').split('\t') for l in open(p) if l.strip()]
bam, truth = next(l[1:4:2] for l in tsv(os.environ['SETS']) if l[0] == i); d = os.path.dirname(bam); assert bam == d + '/x.bam' and truth == d + '/truth.gtf'
G = gtf(truth); by = collections.defaultdict(dict); K = {}
for r, l in enumerate(tsv(d + '/truth.tsv')[1:]):
    if l[2] != 'mono': by[G[l[0]][0]][r] = chain(G[l[0]][3]); K[r] = l[2]
assert len(set(K.values())) == len(K); W = collections.Counter()
with mp.Pool() as P:
    for w, _ in P.imap_unordered(reads, [(d, c, T) for c, T in by.items()], 1): W.update(w)
S = {l[1]: l for l in tsv(f'{TB}/scores.end2.tsv') if l[0] == i and len(l) > 3}; assert int(S['Rustle'][6]) == len(K)
F = {l[0]: int(l[2]) for l in tsv(f'{TB}/fair/{i}.txt') if len(l) > 2}; M, U = f'{R}/multimap/{i}', f'{R}/guided/{i}'; first = lambda *p: next(x for x in p if os.path.exists(x))
fl, iq = first(M + '/fl.gtf', f'{R}/other/{i}/fl_dn.isoforms.gtf'), first(M + '/iq.gtf', f'{R}/other/{i}/iq_dn/x/x.transcript_models.gtf')
V = dict(p={'Rustle': (M + '/Rustle_pri.gtf', int(S['Rustle'][3])), 'StringTie': (M + '/StringTie.gtf', int(S['StringTie'][3])), 'FLAIR': (fl, int(S['FLAIR'][3])), 'IsoQuant': (iq, int(S['IsoQuant'][3]))},
         m={t: (f'{M}/{n}.gtf', F[n]) for t, n in (('Rustle', 'Rustle_def'), ('StringTie', 'StringTie'), ('FLAIR', 'FLAIR'), ('IsoQuant', 'IsoQuant'))})
if os.path.exists(p := f'{TB}/guided/{i}.classes.txt'):
    L = tsv(p); L = L[next(k for k, l in enumerate(L) if l[0] == 'arm') + 1:]; C = {l[0]: int(l[2]) + int(l[3]) for l in L}; V['g'] = {t: (f'{U}/sc.{t.lower()}.gtf', C['StringTie -G' if t == 'StringTie' else t + ' guided']) for t in ('Rustle', 'StringTie', 'FLAIR', 'IsoQuant')}
two = {k for r, k in K.items() if W[r] >= 2}; o = dict(all=len(K), n=len(two), found={})
for v, X in V.items():
    for t, (p, want) in X.items():
        E = {key(c, s, chain(e)) for c, s, g, e in gtf(p).values() if chain(e)}; got = len(E & set(K.values())); assert got == want, (i, v, t, p, got, want)
        o['found'].setdefault(v, {})[t] = len(E & two)
print(json.dumps({i: o}))
