#!/usr/bin/env python3
"""gcheck.py REF PREFIX NAME=GTF ...: the guided view's score (guide_proto.py score, GUIDE_HIDE=tx) split by WHERE a chain outside the guide sits.
Classes of a chain that is not a guide chain: frag = contiguous run of one guide chain; ret = ordered subset of one; combo = only guide introns,
new combination; newintron = guide introns + at least one new intron; apart = no guide intron at all. Asked 2026-12-10: is 'outside the guide' sound? Called by score.sbatch (-> score/ID/gcheck.txt, read by build.py for the guided view)."""
import sys, re, gzip, hashlib, collections
op = lambda p: gzip.open(p, 'rt') if p.endswith('.gz') else open(p)
def load(path):
    T = {}
    for l in op(path):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        T.setdefault(re.search(r'transcript_id "([^"]*)"', f[8]).group(1), (f[0], f[6], []))[2].append((int(f[3]), int(f[4])))
    for v in T.values(): v[2].sort()
    return T
chain = lambda e: tuple((e[i][1], e[i + 1][0] - 1) for i in range(len(e) - 1))
hidden = lambda t: int(hashlib.md5(t.encode()).hexdigest()[-1], 16) < 5
cs = lambda T: {(c, s, chain(e)) for c, s, e in T.values() if len(e) > 1}
def klass(k, by):
    c, s, ch = k; n = sum((c, s, i) in by for i in ch)
    if n == 0: return 'apart'
    if n < len(ch): return 'newintron'
    out = 'combo'
    for g in by[(c, s, ch[0])]:
        j = g.index(ch[0])
        if g[j:j + len(ch)] == ch: return 'frag'
        it = iter(g[j:])
        if all(i in it for i in ch): out = 'ret'
    return out
_by = {('c', '+', i): [((1, 2), (3, 4), (5, 6))] for i in ((1, 2), (3, 4), (5, 6))}
assert [klass(('c', '+', x), _by) for x in (((3, 4), (5, 6)), ((1, 2), (5, 6)), ((1, 2), (9, 9)), ((8, 8), (9, 9)))] == ['frag', 'ret', 'newintron', 'apart']
if __name__ == '__main__':
    ref = load(sys.argv[1]); gui = cs(load(sys.argv[2] + '.guide.gtf'))
    dec = cs({k: v for k, v in load(sys.argv[2] + '.guide_decoy.gtf').items() if k.startswith('DECOY_')})   # as guide_proto.py score: a decoy chain is not counted outside the guide
    hid = {(c, s, chain(e)) for t, (c, s, e) in ref.items() if len(e) > 1 and hidden(t)} - gui
    by = collections.defaultdict(list)
    for c, s, ch in gui:
        for i in ch: by[(c, s, i)].append(ch)
    K = ('frag', 'ret', 'combo', 'newintron', 'apart'); memo = {}
    kl = lambda k: memo.setdefault(k, klass(k, by))
    hc = collections.Counter(kl(k) for k in hid)
    print('hidden', len(hid), *('%s=%d' % (x, hc[x]) for x in K), sep='\t')
    A = [(a.split('=', 1)[0], cs(load(a.split('=', 1)[1]))) for a in sys.argv[3:]]; un = collections.Counter(kl(k) for k in set().union(*(S for n, S in A)) & hid)
    print('union', sum(un.values()), *('%s=%d' % (x, un[x]) for x in K), sep='\t')   # hidden chains found by at least one of the runs below
    print('guided', len(set().union(*(S for n, S in A if n.endswith((' guided', ' -G')))) & (gui | hid)), sep='\t')   # RefSeq chains (guide or hidden) found by at least one guided run
    print('arm\tchains\tguide\thidden\tnonguide\tprec_out\tprec_all\t' + '\t'.join('%s:n/hid' % x for x in K))
    for n, S in A:
        ng = S - gui - dec; c = collections.Counter(kl(k) for k in ng); h = collections.Counter(kl(k) for k in ng & hid)
        print(n, len(S), len(S & gui), len(S & hid), len(ng), '%.3f' % (len(ng & hid) / max(1, len(ng))), '%.3f' % (len(S & (gui | hid)) / max(1, len(S))), *('%d/%d' % (c[x], h[x]) for x in K), sep='\t')
