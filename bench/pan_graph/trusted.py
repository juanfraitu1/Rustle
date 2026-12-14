#!/usr/bin/env python3
"""Registers 2286 / 2287. When can a junction carried through a family graph to a copy the sample does not express
be trusted? One rule from features that need no truth, fixed before any number; folders of register 2282 are read,
none is edited.

    trusted.py mouse FAM.copies.tsv TISSUE.gtf TESTIS.gtf GENOME.fa OUT_DIR [THREADS]   (selection + ceiling, no graph)
    trusted.py score OUT_DIR CELL.gtf [CEILING]      (after `silent_copies.py build GENOME CELL.gtf OUT_DIR FAMILY` per family)
    trusted.py --selftest                            (pixi `graph` env, as silent_copies.py)

A junction carried from the source (the graph's nearest spliced copy, register 2277) to a target is `trusted` when
  (i)   the best DNA alignment of source and target has identity >= 0.95 (`silent_copies.identities`: per pair the
        plus-strand minimap2 record with most matching bases, matching bases / alignment length);
  (ii)  both splice sites on the target are canonical (GT or GC ... AG, `Graph.canonical`);
  (iii) at least two expressed (spliced) copies of the family have a junction that the graph carries to this same
        intron on the target, or it is carried from the source's most expressed isoform (its spliced isoform with the
        highest `cov` in CELL.gtf, ties by name).
Else `untrusted`. No truth and no second sample enters the label.
mouse: the selection of registers 2278 / 2282 on a sample's own family table, no annotation: families of 2-40 loci on
a strand, no locus over 100 kb, one spliced locus or more; every locus window aligned to the genome
(`minimap2 -x asm20 -N 100 -p 0.3`); then `testis_truth.places` unchanged (a place covering half of a locus, no locus
of the copy table, at most 100 kb, no spliced transcript of the tissue, a spliced transcript of the testis sample
inside it; truth = the testis introns) and `testis_truth.ceiling`.
score: targets = loci G* of OUT_DIR; truths: testis, curated, testis or curated (every target; a target without a
curated model has its testis introns). With CEILING the mouse bars R2 / R3 are printed, without it the human bar R1."""
import sys, os, re, csv, collections, subprocess, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import os, sys; sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))  # the module lives in tools/
import graph_compare as C, silent_copies as SC, sample_graphs as S, testis_truth as TT
CUT = 0.95
ARMS = ('graph', 'trusted', 'untrusted', '(i) identity >= 0.95', '(ii) canonical sites', '(iii) two copies or top isoform', '(iii) two copies', '(iii) top isoform', '(i) and (iii)')

def rule(identity, canonical, copies, top):                     # the label, from features alone
    return identity is not None and identity >= CUT and canonical and (copies >= 2 or top)

def mouse(fam, gtf, testis, genome, out, threads=16):
    asm = S.assembly(gtf); F = collections.defaultdict(list); why = collections.Counter(); base = os.path.join(out, 'base'); os.makedirs(base, exist_ok=True)
    for r in csv.DictReader(open(fam), delimiter='\t'):
        c, st, a, b = r['chrom'], r['strand'], int(r['locus_start']) - 1, int(r['locus_end'])
        F[r['family_id']].append((c, st, a, b, sum(len(x) > 1 for x in SC.tx_of(asm, c, st, a, b).values()) if st in '+-' else 0))
    fai = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(genome + '.fai')}; q = os.path.join(base, 'loci.query.fa')
    with open(os.path.join(base, 'panel.tsv'), 'w') as w, open(os.path.join(base, 'truth.tsv'), 'w') as tw, open(q, 'w') as qf:
        w.write(TT.HEAD); tw.write('family\tlocus\tstart\tend\n')
        for f, L in sorted(F.items()):
            bad = ('size' if not 2 <= len(L) <= SC.MAXLOCI else 'strand' if any(x[1] not in '+-' for x in L) else 'span' if any(x[3] - x[2] > SC.MAXSPAN for x in L) else '' if any(x[4] for x in L) else 'no spliced locus')
            why[bad or 'taken'] += 1
            if bad: continue
            for i, (c, st, a, b, n) in enumerate(L):
                w.write(f"{f}\tL{i + 1}\t{c}\t{st}\t{a}\t{b}\t{'spliced' if n else 'silent'}\t{n}\t0\t0\t\n"); qf.write(f'>{f}|L{i + 1}\n{SC.window(genome, fai, c, st, a, b)[0]}\n')
    with open(os.path.join(base, 'loci.genome.paf'), 'w') as f: subprocess.run(['minimap2', '-x', 'asm20', '-N', '100', '-p', '0.3', '-t', str(threads), genome, q], stdout=f, stderr=subprocess.DEVNULL, check=True)
    print(f'families of the table: {dict(why)}'); TT.places(base, base, fam, gtf, testis, os.devnull, out); TT.ceiling(base, gtf, testis)

def cov_of(gtf):                                                # -> {transcript: cov}
    R = {}
    for l in open(gtf):
        if '\ttranscript\t' in l:
            t = re.search(r'transcript_id "([^"]+)"', l); c = re.search(r' cov "([^"]+)"', l)
            if t and c: R[t.group(1)] = float(c.group(1))
    return R

def features(G, d, cov, t):                                     # -> {arm: introns on copy t}; every arm is a subset of the graph arm
    sa = G.nearest(t)
    if sa is None: return {a: set() for a in ARMS}
    U = {c: {i for e in G.junc[c] for i in G.carry_all(e, t)} for c in G.spliced if c != t}; g = U[sa]
    ident = SC.identities(d).get(frozenset((sa, t)), (None,))[0]; tx = C.gtf_tx(os.path.join(d, 'tx.gtf')).get(sa, {})
    best = max((k for k, x in tx.items() if len(x) > 1), key=lambda k: (cov.get(k.split('|', 1)[-1], 0), k), default=None)
    top = {i for e in C.introns({best: tx[best]})[0] if (sa, e) in G.key for i in G.carry_all(G.key[sa, e], t)} if best else set()   # G.key: (copy, intron) -> graph junction
    n = {i: sum(i in u for u in U.values()) for i in g}; one = g if ident is not None and ident >= CUT else set(); two = {i for i in g if G.canonical(t, i)}
    tr = {i for i in g if rule(ident, i in two, n[i], i in top)}
    return dict(zip(ARMS, (g, tr, g - tr, one, two, {i for i in g if n[i] >= 2 or i in top}, {i for i in g if n[i] >= 2}, g & top, {i for i in one if n[i] >= 2 or i in top})))

def score(out, gtf, ceiling=None, show=True):
    cut = collections.Counter(); sites = collections.Counter(); rows = collections.defaultdict(dict); cur = collections.defaultdict(set); cov = cov_of(gtf); n = collections.Counter()
    for r in csv.DictReader(open(os.path.join(out, 'panel.tsv')), delimiter='\t'): rows[r['family']]['HSA.' + r['locus']] = r
    for r in csv.DictReader(open(os.path.join(out, 'curated.tsv')), delimiter='\t'): cur[r['family'], 'HSA.' + r['locus']].add((int(r['start']), int(r['end'])))
    for fam in sorted(rows):
        d = os.path.join(out, fam)
        if not os.path.exists(os.path.join(d, 'spliced.gfa')): n['families not built'] += 1; continue
        G = C.Graph(d); truth = SC.read_truth(d)
        for t in G.copies:
            if not t.startswith('HSA.G') or t not in truth: continue
            if not [o for o in G.spliced if o != t]: n['targets without a spliced copy beside them (left out)'] += 1; continue
            r = rows[fam][t]; wa = max(0, int(r['start']) - SC.PAD); wb = wa + len(G.seq[t]); T = truth[t][0]; P = features(G, d, cov, t)
            Cu = {(s - wa, e - wa) if r['strand'] == '+' else (wb - e, wb - s) for s, e in cur[fam, t]}
            for tn, X in (('testis', T), ('testis or curated', T | Cu)) + ((('curated', Cu),) if Cu else ()):
                for a, I in P.items(): cut[tn, a, 'targets'] += 1; cut[tn, a, 'truth'] += len(X); cut[tn, a, 'placed'] += len(I); cut[tn, a, 'hit'] += len(I & X)
                for a in ('graph', 'trusted', '(i) and (iii)'):
                    for i in P[a] - X: sites[tn, a, 'intact' if G.canonical(t, i) else 'broken'] += 1
    if show:
        f = lambda a, b: f'{a / b:.3f}' if b else 'NA'; print(dict(n))
        for tn in ('testis', 'testis or curated', 'curated'):
            k = lambda a, x: cut[tn, a, x]
            if not k('graph', 'targets'): continue
            print(f"\n== truth: {tn}; targets {k('graph', 'targets')}, truth introns {k('graph', 'truth')}\narm\tin truth/placed\tprecision\tshare of the graph's correct junctions")
            for a in ARMS: print(a, f"{k(a, 'hit')}/{k(a, 'placed')}", f(k(a, 'hit'), k(a, 'placed')), f(k(a, 'hit'), k('graph', 'hit')), sep='\t')
            for a in ('graph', 'trusted', '(i) and (iii)'): print(f"wrong junctions of `{a}`: both sites canonical on the target (possible, not used) {sites[tn, a, 'intact']}, a site broken {sites[tn, a, 'broken']}")
            p = lambda a: k(a, 'hit') / max(k(a, 'placed'), 1); hold = k('trusted', 'hit') / max(k('graph', 'hit'), 1); few = '' if k('graph', 'targets') >= 50 else ' (under 50 targets: description)'
            if ceiling is None and tn == 'testis or curated':
                print(f"R1{few}: trusted precision {p('trusted'):.3f} (needs >= 0.60), holds {hold:.3f} of the graph's correct junctions (needs >= 0.50): {'HOLDS' if p('trusted') >= 0.60 and hold >= 0.50 else 'FAILS'}")
            if ceiling is not None and tn == 'testis':
                print(f"R2{few}: trusted precision {p('trusted'):.3f} (needs >= ceiling {ceiling:.3f} - 0.15 = {ceiling - 0.15:.3f}), holds {hold:.3f} (needs >= 0.50): {'HOLDS' if p('trusted') >= ceiling - 0.15 and hold >= 0.50 else 'FAILS'}")
                print(f"R3{few}: untrusted precision {p('untrusted'):.3f} (needs <= the graph's {p('graph'):.3f} - 0.10 = {p('graph') - 0.10:.3f}): {'HOLDS' if k('untrusted', 'placed') and p('untrusted') <= p('graph') - 0.10 else 'FAILS'}")
    return cut, sites

def selftest():
    assert rule(0.95, True, 2, False) and rule(0.99, True, 1, True) and not rule(0.949, True, 5, True) and not rule(0.99, False, 5, True) and not rule(0.99, True, 1, False) and not rule(None, True, 2, True)
    import random, resplice as RS; rnd = random.Random(3); R = lambda k: ''.join(rnd.choice('ACGT') for _ in range(k)); N = RS.N
    codons = [c for c, a in N.CODE.items() if a != '*']; cds = 'ATG' + ''.join(rnd.choice(codons) for _ in range(140)) + 'TAA'; intron = 'GT' + R(400) + 'AG'; five, three = R(40), R(60)
    def copy(rate, lead):                                       # as testis_truth's self-test: one intron kept in every copy
        mut = lambda s: ''.join(rnd.choice('ACGT') if rnd.random() < rate else x for x in s)
        s = R(lead) + mut(five + cds[:199]) + 'GT' + mut(intron[2:-2]) + 'AG' + mut(cds[199:] + three)
        return s, [(lead, lead + 239), (lead + 239 + len(intron), len(s))], (lead + 239, lead + 239 + len(intron))
    (A, exA, inA), (B, exB, inB), (Cc, exC, inC) = copy(0, 0), copy(0.02, 30), copy(0.03, 55)
    with tempfile.TemporaryDirectory() as w:
        d = os.path.join(w, 'fam'); SC.finish(d, {'HSA.L1': (A, {'t1': exA}), 'HSA.L2': (B, {'t2': exB}), 'HSA.G1': (Cc, {})}, {'HSA.G1': ({inC}, False)}, 2)
        open(w + '/panel.tsv', 'w').write(TT.HEAD + ''.join(f'fam\t{k}\tc\t+\t10000\t{10000 + len(s) - 2 * SC.PAD}\t{cl}\t{n}\t1\t0\t\n' for k, s, cl, n in (('L1', A, 'spliced', 1), ('L2', B, 'spliced', 1), ('G1', Cc, 'genome', 0))))
        open(w + '/curated.tsv', 'w').write('family\tlocus\tstart\tend\n'); open(w + '/x.gtf', 'w').write('c\tr\ttranscript\t1\t2\t.\t+\t.\ttranscript_id "t1"; cov "3.5";\n')
        assert cov_of(w + '/x.gtf') == {'t1': 3.5}
        G = C.Graph(d); P = features(G, d, {'t1': 3.5}, 'HSA.G1'); assert P['graph'] == {inC} == P['trusted'] == P['(iii) two copies'] == P['(iii) top isoform'] and not P['untrusted'], P
        cut, sites = score(w, w + '/x.gtf', show=False); assert (cut['testis', 'trusted', 'hit'], cut['testis', 'graph', 'placed'], cut['testis or curated', 'untrusted', 'placed'], sum(sites.values())) == (1, 1, 0, 0), dict(cut)
        import io, contextlib; buf = io.StringIO()
        with contextlib.redirect_stdout(buf): score(w, w + '/x.gtf'); score(w, w + '/x.gtf', 0.8)
        o = buf.getvalue(); assert 'R1 (under 50 targets: description): trusted precision 1.000' in o and 'R2 (under 50' in o and 'R3 (under 50' in o and o.count('HOLDS') == 2, o
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif len(a) in (6, 7) and a[0] == 'mouse': mouse(*a[1:6], *(int(x) for x in a[6:]))
    elif len(a) in (3, 4) and a[0] == 'score': score(a[1], a[2], float(a[3]) if len(a) > 3 else None)
    else: sys.exit(__doc__)
