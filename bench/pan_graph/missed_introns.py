#!/usr/bin/env python3
"""Registers 2288 / 2289. (2288) A ledger of every truth intron of a copy that carrying through the family graph from
the nearest copy does not find: one cause each, the first that applies in a fixed order. (2289) One fix: carry from
every expressed copy at DNA identity >= 0.95 to the target, not from the nearest alone. Reads the built folders of
registers 2277 / 2282 and edits none.

    missed_introns.py run PANEL_DIR hidden|silent [MISSED.tsv]
    missed_introns.py --selftest                     (pixi `graph` env, as silent_copies.py)

hidden: PANEL_DIR of register 2277; targets = copies with a curated truth, their own transcripts and another spliced
copy (the 342 / 202 of registers 2277 / 2283); truth = the introns of the target's own assembled transcripts.
silent: PANEL_DIR of register 2282; targets = loci G* with another spliced copy (the 83 / 93); truth = testis introns.
Source = the graph's nearest spliced copy; carried = `Graph.carry_all` of its junctions, as register 2277.
"Maps onto": an intron (x, y) of copy c is mapped through one plus-strand record of the locus-to-locus alignment
(loci.paf, either direction): last exon base x-1 and first exon base y must lie in aligned columns; it maps onto the
truth intron (a, b) when both mapped ends are within TOL = 10 bases of a and b.
Causes, first that applies:
  1 the target shares no graph base with any other spliced copy (no source copy in its graph);
  2 no other spliced copy has an intron that maps onto it (nothing to carry in this sample);
  3 another spliced copy has one, the nearest has none;
  4 the nearest has one, and for each such intron an end has no identical base on the target in the graph;
  5 both ends of one are in the graph and the carry rule returns nothing for every such intron;
  6 a junction carried from the nearest lies within 10 bases of it at both ends;
  7 other.
Fix (2289): `fix` = carried from the nearest and from every other spliced copy with identity >= 0.95 to the target
(`silent_copies.identities`). Beside it: `only >= 0.95` (the nearest too must pass) and `every copy` (no cut)."""
import sys, os, csv, bisect, collections, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import os, sys; sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))  # the module lives in tools/
import graph_compare as C, silent_copies as SC
TOL, CUT = 10, 0.95
CAUSES = ('1 no source copy in the graph', '2 no expressed copy has it (nothing to carry)', '3 another copy has it, the nearest does not', '4 an end has no identical base in the graph',
          '5 both ends in the graph, the carry rule rejects it', '6 carried within 10 bases', '7 other')
ARMS = ('graph (nearest copy)', 'fix (nearest + every copy >= 0.95)', 'only >= 0.95', 'every copy')

def records(paf):                                               # -> {(a, b): [aligned blocks (start on a, start on b, length), sorted]} per plus-strand record, both directions
    R = collections.defaultdict(list)
    for l in open(paf):
        f = l.rstrip('\n').split('\t')
        if len(f) < 12 or f[4] != '+' or f[0] == f[5]: continue
        cg = next((x[5:] for x in f[12:] if x.startswith('cg:Z:')), None)
        if not cg: continue
        qi, ti, B = int(f[2]), int(f[7]), []; n = ''
        for ch in cg:
            if ch.isdigit(): n += ch; continue
            k = int(n); n = ''
            if ch in 'M=X': B.append((qi, ti, k))
            if ch in 'M=XIS': qi += k
            if ch in 'M=XDN': ti += k
        R[f[0], f[5]].append(B); R[f[5], f[0]].append(sorted((t, q, k) for q, t, k in B))
    return R

def at(B, p):                                                   # position on a -> position on b through one record, or None
    i = bisect.bisect_right(B, (p, float('inf'), 0)) - 1
    return B[i][1] + p - B[i][0] if i >= 0 and p < B[i][0] + B[i][2] else None

def mapped(R, G, c, t):                                         # -> {intron on t: [introns of c mapped to it]}
    M = collections.defaultdict(list)
    for B in R.get((c, t), ()):
        for x, y in G.own[c]:
            u, v = at(B, x - 1), at(B, y)
            if u is not None and v is not None and u + 1 < v: M[u + 1, v].append((x, y))
    return M
near = lambda i, j: abs(i[0] - j[0]) <= TOL and abs(i[1] - j[1]) <= TOL

def ends(G, e, t):                                              # the two ends of a junction on copy t, as `Graph.carry_all` reads them
    return (G.where_end(t, e[0], 1), G.where_end(t, e[1], -1)) if G.near else (G.where(t, e[0]), G.where(t, e[1]))

def target(G, R, ident, t, T):                                  # -> {arm: introns}, {missed truth intron: cause number}, copies >= 0.95 beside the nearest
    pool = [o for o in G.spliced if o != t]; sa = G.nearest(t); car = {c: {i for e in G.junc[c] for i in G.carry_all(e, t)} for c in pool}
    idn = {c: ident.get(frozenset((c, t)), (0,))[0] for c in pool}; hi = [c for c in pool if idn[c] >= CUT]; extra = [c for c in hi if c != sa]
    U = lambda cs: set().union(*(car[c] for c in cs)) if cs else set()
    P = dict(zip(ARMS, (car[sa], car[sa] | U(extra), U(hi), U(pool)))); M = {c: mapped(R, G, c, t) for c in pool}; why = {}
    for i in T - P[ARMS[0]]:
        has = {c: [x for j, X in M[c].items() if near(i, j) for x in X] for c in pool}
        if not any(G.share(t, o) > 0 for o in pool): k = 1
        elif not any(has.values()): k = 2
        elif not has[sa]: k = 3
        else:
            E = [ends(G, G.key[sa, x], t) for x in has[sa] if (sa, x) in G.key]; both = [x for x, (D, A) in zip([x for x in has[sa] if (sa, x) in G.key], E) if D and A]
            k = 4 if not both else 5 if not any(G.carry_all(G.key[sa, x], t) for x in both) else 6 if any(near(i, j) for j in car[sa]) else 7
        why[i] = k
    return P, why, len(extra)

def run(pdir, kind, out=None, show=True):
    assert kind in ('hidden', 'silent'); cut = collections.Counter(); led = collections.Counter(); got = collections.Counter(); byn = collections.Counter(); rows = []
    fams = sorted({r['family'] for r in csv.DictReader(open(os.path.join(pdir, 'panel.tsv')), delimiter='\t')})
    for fam in fams:
        d = os.path.join(pdir, fam)
        if not os.path.exists(os.path.join(d, 'spliced.gfa')): continue
        G = C.Graph(d); truth = SC.read_truth(d); own = C.gtf_tx(os.path.join(d, 'tx.gtf')); R = records(os.path.join(d, 'loci.paf')); ident = SC.identities(d)
        for t in G.copies:
            if t not in truth or not [o for o in G.spliced if o != t] or (t not in G.spliced if kind == 'hidden' else not t.startswith('HSA.G')): continue
            T = C.introns(own.get(t, {}))[0] if kind == 'hidden' else truth[t][0]; P, why, n = target(G, R, ident, t, T); nb = min(n, 3)
            cut['targets'] += 1; cut['truth'] += len(T)
            for a, I in P.items(): cut[a, 'placed'] += len(I); cut[a, 'hit'] += len(I & T); byn[nb, a, 'placed'] += len(I); byn[nb, a, 'hit'] += len(I & T)
            byn[nb, 'targets'] += 1; byn[nb, 'truth'] += len(T)
            for i, k in why.items():
                led[k] += 1; got[k] += i in P[ARMS[1]]; rows.append((fam, t, i[0], i[1], k, int(i in P[ARMS[1]]), int(i in P[ARMS[3]])))
    if out:
        with open(out, 'w') as f:
            f.write('family\ttarget\tstart\tend\tcause\tfound_by_fix\tfound_by_every_copy\n'); f.writelines('\t'.join(map(str, r)) + '\n' for r in rows)
    if show:
        f = lambda a, b: f'{a / b:.3f}' if b else 'NA'; miss = sum(led.values()); g = ARMS[0]
        print(f"== {pdir} ({kind}): targets {cut['targets']}, truth introns {cut['truth']}, carried from the nearest copy {cut[g, 'hit']}, missed {miss}")
        print('cause\tmissed introns\tshare of the missed\tshare of the truth\tof them found by the fix')
        for k, name in enumerate(CAUSES, 1): print(name, led[k], f(led[k], miss), f(led[k], cut['truth']), got[k], sep='\t')
        a1 = sum(led[k] for k in range(1, 7)) / max(miss, 1)
        print(f"A1: causes 1-6 cover {a1:.3f} of the missed introns (needs >= 0.95): {'HOLDS' if a1 >= 0.95 else 'FAILS'}")
        print(f"recall no rule could pass from this sample's expressed copies (1 - causes 1 and 2): {1 - (led[1] + led[2]) / max(cut['truth'], 1):.3f}; without cause 1 alone: {1 - led[1] / max(cut['truth'], 1):.3f}")
        print('\narm\tin truth/placed\tprecision\trecall')
        for a in ARMS: print(a, f"{cut[a, 'hit']}/{cut[a, 'placed']}", f(cut[a, 'hit'], cut[a, 'placed']), f(cut[a, 'hit'], cut['truth']), sep='\t')
        p = lambda a: cut[a, 'hit'] / max(cut[a, 'placed'], 1); r = lambda a: cut[a, 'hit'] / max(cut['truth'], 1); x = ARMS[1]
        print(f"F ({kind}): fix recall {r(x) - r(g):+.3f} against the nearest-copy graph (needs >= +0.05), precision {p(x) - p(g):+.3f} (needs >= -0.02): {'HOLDS' if r(x) >= r(g) + 0.05 and p(x) >= p(g) - 0.02 else 'FAILS'}")
        print('\ncopies >= 0.95 beside the nearest\ttargets\ttruth introns\tgraph precision / recall\tfix precision / recall')
        for nb in range(4):
            print(f"{nb}{' or more' if nb == 3 else ''}", byn[nb, 'targets'], byn[nb, 'truth'], *(f"{f(byn[nb, a, 'hit'], byn[nb, a, 'placed'])} / {f(byn[nb, a, 'hit'], byn[nb, 'truth'])}" for a in ARMS[:2]), sep='\t')
    return cut, led, got

def selftest():
    B = [(0, 100, 10), (20, 130, 5)]; assert (at(B, 0), at(B, 9), at(B, 10), at(B, 22), at(B, 25), at([], 3)) == (100, 109, None, 132, None, None)
    with tempfile.TemporaryDirectory() as w:
        open(w + '/p.paf', 'w').write('q\t50\t2\t22\t+\tt\t60\t5\t27\t18\t22\t60\tcg:Z:10M2D8M2I\n')
        R = records(w + '/p.paf'); assert R['q', 't'] == [[(2, 5, 10), (12, 17, 8)]] and R['t', 'q'] == [[(5, 2, 10), (17, 12, 8)]], dict(R)
    assert near((100, 200), (110, 190)) and not near((100, 200), (111, 200))
    import random, resplice as RS, testis_truth as TT; rnd = random.Random(3); Rn = lambda k: ''.join(rnd.choice('ACGT') for _ in range(k)); N = RS.N
    codons = [c for c, a in N.CODE.items() if a != '*']; cds = 'ATG' + ''.join(rnd.choice(codons) for _ in range(140)) + 'TAA'; intron = 'GT' + Rn(400) + 'AG'; five, three = Rn(40), Rn(60)
    def copy(rate, lead):                                       # as testis_truth's self-test: one intron kept in every copy
        mut = lambda s: ''.join(rnd.choice('ACGT') if rnd.random() < rate else x for x in s)
        s = Rn(lead) + mut(five + cds[:199]) + 'GT' + mut(intron[2:-2]) + 'AG' + mut(cds[199:] + three)
        return s, [(lead, lead + 239), (lead + 239 + len(intron), len(s))], (lead + 239, lead + 239 + len(intron))
    (A, exA, inA), (Bq, exB, inB), (Cc, exC, inC) = copy(0, 0), copy(0.01, 30), copy(0.01, 55)
    with tempfile.TemporaryDirectory() as w:
        d = os.path.join(w, 'fam'); SC.finish(d, {'HSA.L1': (A, {'t1': exA}), 'HSA.L2': (Bq, {'t2': exB}), 'HSA.G1': (Cc, {})}, {'HSA.G1': ({inC, (5, 30), (inC[0] + 4, inC[1])}, False)}, 2)
        open(w + '/panel.tsv', 'w').write(TT.HEAD + 'fam\tG1\tc\t+\t1\t2\tgenome\t0\t1\t0\t\n')
        G = C.Graph(d); Rr = records(d + '/loci.paf'); assert inC in mapped(Rr, G, 'HSA.L1', 'HSA.G1'), mapped(Rr, G, 'HSA.L1', 'HSA.G1')
        P, why, n = target(G, Rr, SC.identities(d), 'HSA.G1', {inC, (5, 30), (inC[0] + 4, inC[1])})
        assert P[ARMS[0]] == {inC} == P[ARMS[1]] == P[ARMS[3]] and n == 1 and why == {(5, 30): 2, (inC[0] + 4, inC[1]): 6}, (P, why, n)
        cut, led, got = run(w, 'silent', w + '/m.tsv', show=False); assert (cut['targets'], cut['truth'], cut[ARMS[0], 'hit'], dict(led)) == (1, 3, 1, {2: 1, 6: 1}) and len(open(w + '/m.tsv').readlines()) == 3
        import io, contextlib; buf = io.StringIO()
        with contextlib.redirect_stdout(buf): run(w, 'silent')
        o = buf.getvalue(); assert 'A1: causes 1-6 cover 1.000' in o and 'recall no rule could pass from this sample\'s expressed copies (1 - causes 1 and 2): 0.667' in o and 'F (silent): fix recall +0.000' in o, o
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif len(a) in (3, 4) and a[0] == 'run': run(*a[1:])
    else: sys.exit(__doc__)
