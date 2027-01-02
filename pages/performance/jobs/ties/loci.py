#!/usr/bin/env python3
"""loci.py SET OUT.json: loci with primary alignments only and with exact ties (rules on). A locus = transcripts of one strand that overlap (chain-eval seeded-loci);
found = an exon of a reported transcript overlaps an exon of it on the same strand. Simulated libraries: the loci the reads were made from (>= 2 reads), by how many of
the reads are tied, where the primaries of tied reads went, and whether reads of a locus found only with ties were really made there. `loci.py --selftest`"""
import bisect, collections, gzip, json, os, re, subprocess, sys
N = os.environ.get('TIES_RUN') or os.path.dirname(os.path.abspath(__file__)); TID = re.compile(r'transcript_id "([^"]+)"')
def load(p, keep):
    D = collections.defaultdict(list)
    with (gzip.open if p.endswith('.gz') else open)(p, 'rt') as h:
        for l in h:
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'exon' and (keep == '-' or f[0].startswith(keep)): D[f[0], f[6], TID.search(f[8])[1]].append((int(f[3]) - 1, int(f[4])))
    return D
def cluster(D):
    by = collections.defaultdict(list); out = []
    for (c, s, t), e in D.items(): e.sort(); by[c, s].append((e[0][0], e[-1][1], t, e))
    for (c, s), T in by.items():
        T.sort(key=lambda x: x[:2]); end = -1
        for a, b, t, e in T:
            if a < end: L = out[-1]; L[3] = end = max(end, b); L[4].append(t); L[5] += e
            else: out.append([c, s, a, b, [t], list(e)]); end = b
    return out
class Exons:
    def __init__(self, D):
        by = collections.defaultdict(list); self.m = {}
        for (c, s, _), e in D.items(): by[c, s] += e
        for k, v in by.items():
            v.sort(); m = []
            for a, b in v:
                if m and a <= m[-1][1]: m[-1][1] = max(m[-1][1], b)
                else: m.append([a, b])
            self.m[k] = ([x[0] for x in m], [x[1] for x in m])
    def hit(self, c, s, ex):
        if (c, s) not in self.m: return False
        A, B = self.m[c, s]
        for a, b in ex:
            i = bisect.bisect_left(A, b) - 1
            if i >= 0 and B[i] > a: return True
        return False
if sys.argv[1:] == ['--selftest']:
    D = {('1', '+', 'a'): [(0, 10), (20, 30)], ('1', '+', 'b'): [(25, 40)], ('1', '-', 'c'): [(0, 5)], ('1', '+', 'd'): [(40, 50)]}; assert sorted(len(x[4]) for x in cluster(D)) == [1, 1, 2]
    E = Exons(D); assert E.hit('1', '+', [(9, 11)]) and not E.hit('1', '+', [(10, 20)]) and not E.hit('1', '-', [(5, 9)]); print('ok'); sys.exit()
n, out = sys.argv[1:]; _, kind, bam, _, truth, keep, pri, own = next(l.rstrip('\n').split('|') for l in open(f'{N}/sets.txt') if l.startswith(n + '|'))
Dp, Do = load(pri, keep), load(own, keep); Ep, Eo = Exons(Dp), Exons(Do); Lo, Lp = cluster(Do), cluster(Dp)
extra = [x for x in Lo if not Ep.hit(x[0], x[1], x[5])]
R = dict(set=n, kind=kind, loci_ties=len(Lo), loci_primary=len(Lp), also_primary=len(Lo) - len(extra), primary_only=sum(not Eo.hit(x[0], x[1], x[5]) for x in Lp))
if kind == 'sim':
    T = load(truth, keep); TL = cluster(T); at = {t: i for i, x in enumerate(TL) for t in x[4]}
    rows = [l.split('\t', 1)[0] for l in open(os.path.dirname(truth) + '/truth.tsv')][1:]; R['no_locus'] = sum(t not in at for t in rows)
    tot, tied, home, tiedhome = [[0] * len(TL) for _ in range(4)]
    for l in open(bam + '.as_table.tsv'):
        if l[0] != 't': continue
        f = l.split('\t'); i = at.get(rows[int(f[0][1:].split('.')[0])])
        if i is None: continue
        t = int(f[3]) > 1 and f[6] == f[7]; x = TL[i]; h = f[4] == x[0] and x[2] - 50 <= int(f[15]) - 1 < x[3]
        tot[i] += 1; tied[i] += t; home[i] += h; tiedhome[i] += t and h
    B = {k: collections.Counter() for k in ('none', 'some', 'every')}
    for i, x in enumerate(TL):
        if tot[i] < 2: continue
        b = B['none' if not tied[i] else 'every' if tied[i] == tot[i] else 'some']; p, o = Ep.hit(x[0], x[1], x[5]), Eo.hit(x[0], x[1], x[5])
        b['loci'] += 1; b['primary'] += p; b['ties'] += o; b['only_ties'] += o and not p; b['reads'] += tot[i]; b['tied_reads'] += tied[i]; b['tied_home'] += tiedhome[i]; b['home1'] += home[i] >= 1; b['home2'] += home[i] >= 2; m = not p and not o; b['neither'] += m; b['neither_under5'] += m and tot[i] < 5; b['neither_unspliced'] += m and all(len(T[x[0], x[1], t]) == 1 for t in x[4])
    R['expressed'] = B
    # a reported locus is real when a read that lies there was made there (origin.tsv: where every read was made, noise reads included)
    org = {}; g = f'{N}/origin/{n[4:]}/origin.tsv'
    if n.startswith('sim_') and os.path.exists(g):
        import random; rest = [x for x in Lo if Ep.hit(x[0], x[1], x[5])]; sets = {'extra': extra, 'primary_sample': random.Random(1).sample(rest, 400)}; reg = {}
        for k, L in sets.items(): reg[k] = [{l.split('\t', 1)[0] for l in subprocess.run(['samtools', 'view', '-F', '0x800', bam, f'{x[0]}:{x[2] + 1}-{x[3]}'], capture_output=True, text=True, check=True).stdout.split('\n') if l} for x in L]
        want = set().union(*(q for v in reg.values() for q in v))
        for l in open(g):
            q, c, s_, a, b = l.rstrip('\n').split('\t')
            if q in want: org[q] = (c, s_, int(a), int(b))
        for k, L in sets.items():
            X = collections.Counter(loci=len(L))
            for x, Q in zip(L, reg[k]):
                m = sum(1 for q in Q if org[q][0] == x[0] and org[q][1] == x[1] and org[q][2] < x[3] and org[q][3] > x[2]); X['made_there'] += m >= 1; X['made_there_2'] += m >= 2
            R[k] = X
json.dump(R, open(out, 'w')); print(json.dumps(R))
