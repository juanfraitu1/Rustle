#!/usr/bin/env python3
"""Class of the places of secondary_places.py that lie on no annotated gene: repeat, segmental duplication or unexplained (register 2539).

    places_repeats.py PLACES.tsv RMSK.bed SD.bed[,SD.bed] [SATELLITE.bed] > report      (writes PLACES.tsv -> *.repeats.tsv)

RMSK.bed: chrom start end name score strand CLASS ...; SD.bed: SEDEF pairs (columns 1-3 and 4-6). A place's span gets the first
class that covers >= 0.50 of it: satellite / tandem > small-RNA repeat class > interspersed > segmental duplication > unexplained.
Control = the same spans 1 Mb downstream."""
import sys, collections, bisect
BANDS = ((3, '0-3'), (10, '4-10'), (50, '11-50'), (200, '51-200'), (1 << 60, '>200'))
SAT = {'Satellite', 'Simple_repeat', 'Low_complexity'}; RNA = {'rRNA', 'tRNA', 'snRNA', 'scRNA', 'srpRNA'}; ORDER = ('satellite_tandem', 'small_rna_repeat', 'interspersed', 'segmental_duplication')

def band(g): return next(n for m, n in BANDS if g <= m)

class Cover:
    """merged intervals per chromosome with prefix sums: bases of [a, b) covered"""
    def __init__(self): self.raw = collections.defaultdict(list); self.m = {}
    def add(self, c, a, b): self.raw[c].append((a, b))
    def done(self):
        for c, v in self.raw.items():
            v.sort(); s = []; e = []
            for a, b in v:
                if s and a <= e[-1]: e[-1] = max(e[-1], b)
                else: s.append(a); e.append(b)
            p = [0]
            for a, b in zip(s, e): p.append(p[-1] + b - a)
            self.m[c] = (s, e, p)
        self.raw = None; return self
    def upto(self, c, x):
        s, e, p = self.m[c]; i = bisect.bisect_right(s, x)
        return p[i] - (max(0, e[i - 1] - x) if i else 0)
    def bases(self, c, a, b): return self.upto(c, b) - self.upto(c, a) if c in self.m else 0

def klass(T, c, a, b):
    f = {k: T[k].bases(c, a, b) / max(1, b - a) for k in ORDER}
    return next((k for k in ORDER if f[k] >= 0.5), 'unexplained'), f

def tracks(rmsk, sds, sat=None):                                # -> ({class: Cover}, {chrom: last repeat end})
    T = {k: Cover() for k in ORDER}; ends = collections.Counter()
    for l in open(rmsk):
        f = l.split('\t'); k = 'satellite_tandem' if f[6] in SAT else 'small_rna_repeat' if f[6] in RNA else 'interspersed'
        T[k].add(f[0], int(f[1]), int(f[2])); ends[f[0]] = max(ends[f[0]], int(f[2]))
    for p in sds.split(','):
        for l in open(p):
            f = l.split('\t')
            if l[0] != '#' and len(f) > 5 and f[1].isdigit(): T['segmental_duplication'].add(f[0], int(f[1]), int(f[2])); T['segmental_duplication'].add(f[3], int(f[4]), int(f[5]))
    for l in (open(sat) if sat else ()):
        f = l.split('\t'); T['satellite_tandem'].add(f[0], int(f[1]), int(f[2]))
    for k in T: T[k].done()
    return T, ends

def main(argv):
    places = argv[0]; T, ends = tracks(*argv[1:4])
    rows = [l.rstrip('\n').split('\t') for l in open(places)][1:]; un = [r for r in rows if r[9] == 'none']
    by = collections.defaultdict(list); ctl = collections.defaultdict(list)
    with open(places.replace('.places.tsv', '.repeats.tsv'), 'w') as w:
        w.write('chrom\tstart\tend\tband\tclass\t' + '\t'.join(ORDER) + '\tspliced\tother_primaries\n')
        for r in un:
            c, a, b = r[0], int(r[1]), int(r[2]); bd = band(float(r[4])); k, f = klass(T, c, a, b)
            w.write('\t'.join([c, r[1], r[2], bd, k] + [f'{f[x]:.3f}' for x in ORDER] + [r[7], r[12]]) + '\n')
            for g in (bd, '>50') if bd in ('51-200', '>200') else (bd,):
                by[g].append((k, f, int(r[7]), r[12]))
                if b + 1000000 <= ends[c]: ctl[g].append(klass(T, c, a + 1000000, b + 1000000)[0])
    sh = lambda a, b: f'{a / b:.3f}' if b else 'NA'
    print(f'## {places}: {len(rows)} places, {len(un)} on no annotated gene or pseudogene')
    print('band\tunannotated\t' + '\t'.join(ORDER) + '\tunexplained\tcontrol_repeat\tcontrol_unexplained\tplaces_repeat\tany_sd_half\tunexplained_transcribed_other\tunexplained_spliced2')
    for b in [n for _, n in BANDS] + ['>50']:
        v = by[b]; n = len(v); k = collections.Counter(x[0] for x in v); ck = collections.Counter(ctl[b]); rep = sum(k[x] for x in ORDER[:3])
        ot = 'NA' if v and v[0][3] == 'NA' else sh(sum(x[0] == 'unexplained' and int(x[3]) >= 3 for x in v), n)
        print('\t'.join([b, str(n)] + [sh(k[x], n) for x in ORDER] + [sh(k['unexplained'], n), sh(sum(ck[x] for x in ORDER[:3]), len(ctl[b])), sh(ck['unexplained'], len(ctl[b])),
                         sh(rep, n), sh(sum(x[1]['segmental_duplication'] >= 0.5 for x in v), n), ot, sh(sum(x[0] == 'unexplained' and x[2] >= 2 for x in v), n)]))

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        c = Cover(); c.add('a', 0, 10); c.add('a', 5, 20); c.add('a', 30, 40); c.done()
        assert c.bases('a', 0, 100) == 30 and c.bases('a', 15, 35) == 10 and c.bases('b', 0, 9) == 0 and c.bases('a', 20, 30) == 0 and band(51) == '51-200'
        print('places_repeats selftest ok')
    else: main(sys.argv[1:])
