#!/usr/bin/env python3
"""whole.py TAG...: planted spliced transcripts by their whole reads (simulated from the transcript, aligned with all its introns, each end within 10 bases)
and how many of them each tool finds, same counting as score.py sim TAG nomt (checked against ../../tables/quant/TAG.nomt.json)   -> out/whole.json
IQ_RERUN = folder of the IsoQuant runs with --polya_trimmed that the page shows (sim_TAG/{iq_dn,iq_sec}); without it: iqP, iqM"""
import sys, os, json, collections, subprocess, multiprocessing as mp
from sim import gtf, chain, key, CIG
from score import J, H, SET, models
IQ = os.environ.get('IQ_RERUN')
BIN = [('0', 0, 0), ('1', 1, 1), ('2_4', 2, 4), ('5', 5, 10**9)]
def reads(a):
    d, c, T = a; W = collections.Counter(); X = collections.Counter()
    p = subprocess.Popen(['samtools', 'view', '-F', '0x904', d + '/x.bam', c], stdout=subprocess.PIPE, text=True)
    for l in p.stdout:
        f = l.split('\t', 6)
        if f[0][0] != 't': continue      # noise: no transcript made it
        r = int(f[0][1:].split('.')[0]); ch = T.get(r)
        if ch is None: continue
        q = int(f[3]) - 1; o = []
        for n, k in CIG.findall(f[5]):
            n = int(n)
            if k == 'N': o.append((q, q + n))
            if k in 'M=XDN': q += n
        W[r] += len(o) == len(ch) and all(abs(x[0] - y[0]) <= 10 and abs(x[1] - y[1]) <= 10 for x, y in zip(o, ch)); X[r] += tuple(o) == ch
    assert p.wait() == 0; return W, X
def one(tag, P):
    ref, fa = next(os.path.expandvars(l.rstrip('\n')).split('\t')[3:1:-1] for l in open(H + '/samples.tsv') if l.startswith(tag + '\t')); d = f'{J}/run/{tag}'
    MT = {f[0] for f in (l.split('\t') for l in open(fa + '.fai')) if 14000 < int(f[1]) < 19000}; G = gtf(d + '/truth.gtf'); by = collections.defaultdict(dict); K = {}; n = {}
    for i, l in enumerate(list(open(d + '/truth.tsv'))[1:]):
        t, g, k, m = l.split('\t')[:4]
        if k != 'mono' and G[t][0] not in MT: by[G[t][0]][i] = chain(G[t][3]); K[i] = k; n[i] = int(m)
    W, X = collections.Counter(), collections.Counter()
    for w, x in P.imap_unordered(reads, [(d, c, T) for c, T in by.items()], 1): W.update(w); X.update(x)
    o = json.load(open(f'{H}/../../tables/quant/{tag}.nomt.json')); assert len(set(K.values())) == o['spliced'] == len(K)
    b = lambda r: next(s for s, lo, hi in BIN if lo <= W[r] <= hi); N = collections.Counter(map(b, K)); R = collections.Counter()
    for r in K: R[b(r)] += n[r]
    out = dict(n=N, reads=R, exact_differs=sum((X[r] > 0) != (W[r] > 0) for r in K), found={})
    for s in 'PM':
        for name, p, how in SET[s]:
            if name == 'Rustle': continue
            if name == 'IsoQuant' and IQ: D, p, how = f"{IQ}/sim_{tag}/{'iq_dn' if s == 'P' else 'iq_sec'}", p[4:], how[4:]
            else: D = d
            E = {key(c, st, chain(e)) for c, st, e, x in models(D, p, how)[0] if x > 0 and chain(e) and c not in MT}; F = collections.Counter(b(r) for r, k in K.items() if k in E)
            assert sum(F.values()) == o['settings'][s][name]['transcript']['quantified'], (tag, s, name, sum(F.values())); out['found'].setdefault(s, {})[name.replace(' counted', '')] = F
    print(tag, json.dumps(out), flush=True); return out
if __name__ == '__main__':
    with mp.Pool() as P: O = {t: one(t, P) for t in sys.argv[1:]}
    json.dump(O, open(f'{J}/out/whole.json', 'w'), indent=0)
