#!/usr/bin/env python3
"""Re-pick the primary of a contested read from the clear reads at each of its places (register row 2329,
docs/PREREG_repick_primary_2026-12-10.md).

    repick_primary.py score LABEL=SET_DIR/SCENARIO ...   planted sets (layout as planted_primary_truth.py); prints tables
    repick_primary.py bam IN.bam OUT.bam [A|J|A0|J0|L]          every read keeps ONE alignment, written as its primary
    repick_primary.py moves LABEL=SET_DIR/SCENARIO=MOVES.tsv ...   planted sets: the moves of `seedrule_bam.py --repick` against the planted copy
    repick_primary.py --selftest

CLEAR read      a primary with no alignment at another place within 10 ms of it
CONTESTED read  a primary with an alignment at another place whose ms is >= the primary's - 3 (the seeding window);
                candidates = the primary and those alignments; another place = other contig or start > 5 kb away
abundance       arm A: clear reads sharing an aligned base with the candidate; arm J: those that also carry every intron
                of the candidate (a candidate without introns: as A)
choice          the largest (abundance + 0.5) x exp(-gap), gap = ms below the best candidate; equal -> the primary stays
arms V, LV      (amendment 4) the distinguishing bases: evidence = reads that CARRY a place (psv_labels.private), LV = those + arm L's clear reads;
                the read's own bases must fit the target; see pick_psv
arm L           (amendment 3) as A0, but only a read whose primary's place has no clear read moves, to a place that has
arms A0 / J0     (amendment 1) as A / J, but the primary stays when any alignment of the read has an ms tag above it
No strand test. Supplementary records are left as they are."""
import sys, os, math, collections
BIN, WINDOW, FAR = 50_000, 3, 5000
CLEAR = int(os.environ.get('REPICK_CLEAR', '10'))      # amendment 2: REPICK_CLEAR=3 = every read not contested is clear
ARMS = ('A', 'J', 'A0', 'J0', 'L', 'V', 'LV')

def parts(r):
    """pysam record -> (exons [(s, e)], introns frozenset((s, e))): the alignment cut at its N operations"""
    ex, intr, p = [], [], r.reference_start; s = p
    for op, n in r.cigartuples:
        if op == 3: ex.append((s, p)); intr.append((p, p + n)); p += n; s = p
        elif op in (0, 2, 7, 8): p += n
    ex.append((s, p))
    return ex, frozenset(intr)

class Index:
    """clear reads by the 50 kb bins their exons touch"""
    def __init__(self): self.bins = collections.defaultdict(list); self.reads = []
    def add(self, chrom, ex, intr):
        i = len(self.reads); self.reads.append((ex, intr))
        for b in {b for s, e in ex for b in range(s // BIN, (e - 1) // BIN + 1)}: self.bins[(chrom, b)].append(i)
    def count(self, chrom, ex, intr, need_introns=False):
        ids = {i for s, e in ex for b in range(s // BIN, (e - 1) // BIN + 1) for i in self.bins.get((chrom, b), ())}
        n = 0
        for i in ids:
            cex, cin = self.reads[i]
            if need_introns and not intr <= cin: continue
            n += any(s < e2 and s2 < e for s, e in ex for s2, e2 in cex)
        return n

def choose(cands):
    """cands [(is_primary, ms, abundance)] -> index of the choice"""
    top = max(c[1] for c in cands); w = [(c[2] + 0.5) * math.exp(-(top - c[1])) for c in cands]
    p = next(i for i, c in enumerate(cands) if c[0]); b = max(range(len(cands)), key=lambda i: w[i])
    return b if w[b] > w[p] * (1 + 1e-9) else p

def info(ab):
    """what the clear reads say about a contested read (description, added after the development run): ab = abundance of
    the primary's place, then of the other candidates"""
    return 'no clear read at any place' if not max(ab) else 'clear reads at the primary only' if not max(ab[1:]) else 'clear reads at another place only' if not ab[0] else 'clear reads at both'

def psv(r):
    """pysam record -> (= runs, X positions, reverse): what psv_labels.private reads (amendment 4)"""
    import os, sys; sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))  # the module lives in tools/
    import psv_labels as PL
    return (*PL.compact(r.cigartuples, r.reference_start, r.is_reverse, r.infer_read_length()), r.is_reverse)

def carried(psvs):
    """the records' psv() of one read -> the index of the record the read CARRIES (it alone has the fewest mismatches where they differ), or None"""
    import psv_labels as PL
    best, _ = PL.private(dict(enumerate(psvs))); return best[0] if len(best) == 1 else None

def pick_psv(ms, psvs, n, above):
    """arms V / LV (amendment 4; registered as P / LP, renamed: P is the primary in the tables): candidates' ms and psv(), primary first; n = evidence reads per candidate; above = an alignment has
    a higher ms than the primary -> index of the choice"""
    import psv_labels as PL
    if above or n[0]: return 0
    best, _ = PL.private(dict(enumerate(psvs)))
    ok = [i for i in best if i and n[i] >= 2] if best != [0] else []
    return max(ok, key=lambda i: (n[i] + 0.5) * math.exp(ms[i] - ms[0])) if ok else 0

def other_place(a, b): return a[1] != b[1] or abs(a[2] - b[2]) > FAR

def load(bam):
    """-> {read: [(ms, chrom, start, end, is_primary, exons, introns, psv)]}  shortcut: the whole BAM in memory, fine for planted
    sets; a real sample needs a streaming pass over the score table first"""
    import pysam
    R = collections.defaultdict(list)
    for r in pysam.AlignmentFile(bam):
        if r.is_unmapped or r.is_supplementary: continue
        R[r.query_name].append((r.get_tag('ms'), r.reference_name, r.reference_start, r.reference_end, not r.is_secondary) + parts(r) + (psv(r),))
    return R

def decide(R):
    """-> (index of clear reads, {read: (candidates, lead, {arm: chosen candidate}, arm A's abundance per candidate)})"""
    idx = Index(); pidx = Index(); cont = {}
    for q, recs in R.items():
        P = next((r for r in recs if r[4]), None)
        if P is None: continue
        riv = [r for r in recs if r is not P and other_place(r, P)]
        if not any(r[0] >= P[0] - CLEAR for r in riv): idx.add(P[1], P[5], P[6])
        band = [r for r in [P] + riv if r[0] >= max(x[0] for x in recs) - 10]      # amendment 4: the read carries one of its places
        i = carried([r[7] for r in band]) if len(band) > 1 else None
        if i is not None: pidx.add(band[i][1], band[i][5], band[i][6])
        if any(r[0] >= P[0] - WINDOW for r in riv): cont[q] = ([P] + [r for r in riv if r[0] >= P[0] - WINDOW], P[0] - max(r[0] for r in riv), any(r[0] > P[0] for r in recs))
    out = {}
    for q, (cs, lead, above) in cont.items():
        ab = {arm: [idx.count(c[1], c[5], c[6], arm == 'J') for c in cs] for arm in 'AJ'}
        ch = {arm: cs[choose([(c[4], c[0], n) for c, n in zip(cs, ab[arm])])] for arm in 'AJ'}
        for arm in 'AJ': ch[arm + '0'] = cs[0] if above else ch[arm]
        ch['L'] = ch['A0'] if info(ab['A']) == 'clear reads at another place only' else cs[0]      # amendment 3
        np_ = [pidx.count(c[1], c[5], c[6]) for c in cs]
        ch['V'] = cs[pick_psv([c[0] for c in cs], [c[7] for c in cs], np_, above)]
        ch['LV'] = cs[pick_psv([c[0] for c in cs], [c[7] for c in cs], [a + b for a, b in zip(np_, ab['A'])], above)]
        out[q] = (cs, lead, ch, ab['A'])
    return idx, out

def score(labels):
    """per label: contested reads, right at the unit for P / A / J, fixed and broken; pooled by scenario and overall"""
    T = collections.defaultdict(collections.Counter)
    for lab in labels:
        name, path = lab.split('=', 1); d, sc = path.rstrip('/').rsplit('/', 1)
        span, unit, members = {}, {}, collections.defaultdict(list)
        for l in list(open(d + '/plant/units.tsv'))[1:]:
            f = l.rstrip('\n').split('\t'); span[f[1]] = (f[5], int(f[6]) - 1, int(f[7])); unit[f[1]] = f[3]; members[f[3]].append(f[1])
        truth = dict(l.split('\t')[:2] for l in open(f'{d}/plant/{sc}.truth.tsv'))
        idx, dec = decide(load(f'{path}/x.bam'))
        for q, (cs, lead, ch, ab) in dec.items():
            cp = truth.get(q)
            if cp not in span: continue
            ok = lambda r: any(c == r[1] and s < r[3] and r[2] < e for c, s, e in (span[m] for m in members[unit[cp]]))
            band = '< 0' if lead < 0 else '0' if lead == 0 else '1-3'; p = ok(cs[0])
            for key in ((sc, band), (sc, 'all'), ('all', band), ('all', 'all'), ('~' + sc, info(ab)), ('~all', info(ab))):      # ~ rows: by what the clear reads say
                t = T[key]; t['n'] += 1; t['P'] += p
                for arm in ARMS:
                    a = ok(ch[arm]); t[arm] += a; t[arm + ' moved'] += ch[arm] is not cs[0]; t[arm + ' fixed'] += a and not p; t[arm + ' broken'] += p and not a
        print(f'# {name}: clear reads {len(idx.reads)}, contested {len(dec)}', file=sys.stderr)
    print('scenario\tlead\treads\tP right\t' + '\t'.join(f'{a} right\t{a} moved\t{a} fixed\t{a} broken' for a in ARMS))
    for key in sorted(T):
        t = T[key]; n = max(1, t['n'])
        print(f"{key[0]}\t{key[1]}\t{t['n']}\t{t['P'] / n:.3f}\t" + '\t'.join(f"{t[a] / n:.3f}\t{t[a + ' moved']}\t{t[a + ' fixed']}\t{t[a + ' broken']}" for a in ARMS))
    for sc in sorted({k[0] for k in T if k[0][0] != '~'}):
        t = T[(sc, 'all')]; n = max(1, t['n'])
        for a in ARMS:
            print(f"# {sc} arm {a}: right {t[a] / n:.3f} against the primary {t['P'] / n:.3f} (A1 bar +0.05 -> {'HOLDS' if t[a] / n >= t['P'] / n + 0.05 else 'FAILS'}; A3 bar -0.01 -> {'HOLDS' if t[a] / n >= t['P'] / n - 0.01 else 'FAILS'}); "
                  f"fixed {t[a + ' fixed']} v broken {t[a + ' broken']} (A2 -> {'HOLDS' if t[a + ' fixed'] >= 20 and t[a + ' fixed'] >= 2 * t[a + ' broken'] else 'FAILS'})")

def moves(labels):
    """the re-placed reads of seedrule_bam.py --repick (OUT.bam.repick.tsv) against the planted unit: fixed, broken, both right, both wrong"""
    import pysam
    T = collections.Counter()
    for lab in labels:
        name, path, tsv = lab.split('=', 2); d, sc = path.rstrip('/').rsplit('/', 1)
        span, unit, members = {}, {}, collections.defaultdict(list)
        for l in list(open(d + '/plant/units.tsv'))[1:]:
            f = l.rstrip('\n').split('\t'); span[f[1]] = (f[5], int(f[6]) - 1, int(f[7])); unit[f[1]] = f[3]; members[f[3]].append(f[1])
        truth = dict(l.split('\t')[:2] for l in open(f'{d}/plant/{sc}.truth.tsv'))
        mv = {f[0]: (f[1], int(f[2]), int(f[3])) for f in (l.split('\t') for l in list(open(tsv))[1:])}
        for r in pysam.AlignmentFile(f'{path}/x.bam'):
            cp = truth.get(r.query_name)
            if r.is_secondary or r.is_supplementary or r.query_name not in mv or cp not in span: continue
            ok = lambda c, s, e: any(c == c2 and s < e2 and s2 < e for c2, s2, e2 in (span[m] for m in members[unit[cp]]))
            p, a = ok(r.reference_name, r.reference_start, r.reference_end), ok(*mv[r.query_name])
            for k in (sc, 'all'): T[(k, 'moved')] += 1; T[(k, 'fixed')] += a and not p; T[(k, 'broken')] += p and not a
    for k in sorted({k for k, _ in T}): print(f"# moves {k}: moved {T[(k, 'moved')]}, fixed {T[(k, 'fixed')]}, broken {T[(k, 'broken')]}")

def write_bam(src, dst, arm):
    import pysam
    _, dec = decide(load(src)); keep = {q: (v[2][arm][1], v[2][arm][2], v[2][arm][3]) for q, v in dec.items()}; n = m = 0
    with pysam.AlignmentFile(src) as I, pysam.AlignmentFile(dst, 'wb', template=I) as O:
        for r in I:
            if r.is_unmapped: continue
            if not r.is_supplementary:
                k = keep.get(r.query_name)
                if k is None:
                    if r.is_secondary: continue
                elif (r.reference_name, r.reference_start, r.reference_end) != k: continue
                else:
                    keep[r.query_name] = ()      # two records of a read at the very same span: the first is written
                    m += r.is_secondary; r.is_secondary = False
            O.write(r); n += 1
    pysam.index(dst)
    print(f'repick_primary: arm {arm}: {len(dec)} contested reads, {m} moved off minimap2\'s primary; {n} records -> {dst}')

def selftest():
    class Rec:
        def __init__(s, start, cig): s.reference_start, s.cigartuples = start, cig
    assert parts(Rec(100, [(7, 50), (3, 1000), (7, 30), (2, 2), (8, 1), (1, 3), (7, 10)])) == ([(100, 150), (1150, 1193)], frozenset({(150, 1150)}))
    assert choose([(True, 50, 0), (False, 50, 0)]) == 0                    # nothing known: the primary stays
    assert choose([(True, 50, 0), (False, 50, 3)]) == 1                    # exact tie, clear reads at the other place only
    assert choose([(True, 50, 5), (False, 50, 5)]) == 0                    # equal: the primary stays
    assert choose([(True, 50, 1), (False, 47, 20)]) == 0                   # 3 ms behind needs 20-fold (e^3)
    assert choose([(True, 50, 0), (False, 47, 20)]) == 1
    assert choose([(False, 52, 0), (True, 50, 30)]) == 1 and choose([(False, 52, 4), (True, 50, 3)]) == 0   # a secondary 2 ms above the primary: the primary needs e^2-fold
    ix = Index(); ix.add('c', [(100, 200), (300, 400)], frozenset({(200, 300)})); ix.add('c', [(100, 400)], frozenset())
    assert ix.count('c', [(150, 200), (300, 350)], frozenset({(200, 300)})) == 2 and ix.count('c', [(150, 200), (300, 350)], frozenset({(200, 300)}), True) == 1
    assert ix.count('c', [(200, 300)], frozenset()) == 1 and ix.count('d', [(100, 200)], frozenset()) == 0 and ix.count('c', [(60_000, 60_100)], frozenset()) == 0
    E = ([(0, 100, 0)], {}, False); X = ([(0, 10, 0), (11, 100, 11)], {10: 10}, False)      # amendment 4: no mismatch; one at read base 10
    assert carried([E, X]) == 0 and carried([X, E]) == 1 and carried([E, E]) is None
    assert pick_psv([50, 50], [E, E], [0, 2], False) == 1 and pick_psv([50, 50], [E, E], [0, 1], False) == 0      # two carrying reads move it, one does not
    assert pick_psv([50, 50], [E, X], [0, 5], False) == 0 and pick_psv([50, 50], [X, E], [0, 5], False) == 1      # its own bases: it carries the primary / the other
    assert pick_psv([50, 50], [E, E], [1, 5], False) == 0 and pick_psv([50, 50], [E, E], [0, 5], True) == 0      # evidence at the primary; a higher ms elsewhere
    assert pick_psv([50, 50, 50], [X, X, E], [0, 9, 2], False) == 2                                                # never to a place it lacks
    R = {'clearA': [(90, 'c', 100, 400, True, [(100, 400)], frozenset(), E)],
         'tied': [(50, 'd', 100, 300, True, [(100, 300)], frozenset(), E), (50, 'c', 150, 350, False, [(150, 350)], frozenset(), E)],
         'far': [(80, 'e', 100, 300, True, [(100, 300)], frozenset(), E), (60, 'c', 150, 350, False, [(150, 350)], frozenset(), E)]}
    idx, dec = decide(R); assert len(idx.reads) == 2 and set(dec) == {'tied'} and dec['tied'][1] == 0 and dec['tied'][2]['A'][1] == 'c' and dec['tied'][3] == [0, 1]
    R['low'] = [(50, 'd', 100, 300, True, [(100, 300)], frozenset(), E), (52, 'c', 150, 350, False, [(150, 350)], frozenset(), E)]
    d2 = decide(R)[1]['low']; assert d2[1] == -2 and d2[2]['A'][1] == 'c' and d2[2]['A0'][1] == 'd' and decide(R)[1]['tied'][2]['A0'][1] == 'c' and decide(R)[1]['tied'][2]['L'][1] == 'c' and d2[2]['L'][1] == 'd'
    assert [info(x) for x in ([0, 0], [2, 0], [0, 3], [1, 1])] == ['no clear read at any place', 'clear reads at the primary only', 'clear reads at another place only', 'clear reads at both']
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a and a[0] == 'score' and len(a) > 1: score(a[1:])
    elif a and a[0] == 'moves' and len(a) > 1: moves(a[1:])
    elif a and a[0] == 'bam' and len(a) in (3, 4) and a[3:] in ([], *([x] for x in ARMS)): write_bam(a[1], a[2], a[3] if len(a) == 4 else 'A')
    else: sys.exit(__doc__)
