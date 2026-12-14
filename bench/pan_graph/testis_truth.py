#!/usr/bin/env python3
"""Registers 2282 / 2283. (2282) Copies a cell line does not express, judged by a tissue that expresses them: the
places of `silent_copies.py genome` with the curated-model condition replaced by "a second sample (testis) has a
spliced transcript there"; truth = that sample's introns. (2283) Agreement between routes as a label on a junction
carried through the family graph. Reads the folders of registers 2277 / 2278 and edits none.

    testis_truth.py places PANEL_DIR R2278_DIR FAM.copies.tsv CELL.gtf TESTIS.gtf ANNOTATION.gff OUT_DIR [SEEN]
    testis_truth.py ceiling PANEL_DIR CELL.gtf TESTIS.gtf
    testis_truth.py score OUT_DIR [R2278_PANEL.tsv]            (after `silent_copies.py build GENOME CELL.gtf OUT_DIR FAMILY` per family)
    testis_truth.py label PANEL_DIR WRONG.tsv [NAME=ASSEMBLY.gtf ...]
    testis_truth.py --selftest                                 (pixi `graph` env, as silent_copies.py)

places: the alignments of R2278_DIR/loci.genome.paf (every locus of PANEL_DIR's families against the genome) and the
conditions of `silent_copies.py genome`, in its order: one alignment covers half of the locus aligned; no locus of the
whole copy table on its strand; at most 100 kb; no spliced transcript of the cell line in its window; a spliced
transcript of the testis sample inside its window (in place of "a curated intron"); no gene or place of SEEN.
OUT_DIR gets a panel of the same form (the family's loci + the places as loci G*), truth.tsv = the testis sample's
introns there, curated.tsv = the curated introns there (not required, may be none).
ceiling: per expressed (spliced) locus of PANEL_DIR, the share of the cell line's own introns that the testis sample
also has in the same window: what a perfect set of cell-line introns would score against the testis truth.
score: targets = loci G* with another spliced copy; source = the graph's nearest spliced copy, as register 2277. Arms:
graph (junctions carried by position), iso_dna, iso_protein (the source's assembled isoforms, `resplice.py`), and the
label on the carried junctions: confirmed = the isoform DNA or protein route from the same source places the same
intron, alone = neither does. Truths: testis, curated (targets with one), their union.
label: the same label on PANEL_DIR's hidden-transcript copies; truths: assembled = the introns of the target's own
transcripts (read by no arm), curated. WRONG.tsv = the confirmed junctions outside the assembled truth, with their
genome place and whether each named assembly has that intron."""
import sys, os, re, csv, gzip, hashlib, collections, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import os, sys; sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))  # the module lives in tools/
import graph_compare as C, silent_copies as SC, sample_graphs as S
HEAD = 'family\tlocus\tchrom\tstrand\tstart\tend\tclass\tspliced_transcripts\ttruth_introns\tcoding\tgenes\n'
chain = lambda ex: {(p[1], q[0]) for p, q in zip(ex, ex[1:])}

def pick(paf_lines, st_of, table, asm, tes, cur, names, reg):   # -> {family: [place]}, reasons; the conditions in the order of silent_copies.genome_copies
    hits = collections.defaultdict(list); why = collections.Counter(); add = collections.defaultdict(list)
    for l in paf_lines:
        c = l.split('\t'); qlen, qs, qe, ts, te = int(c[1]), int(c[2]), int(c[3]), int(c[7]), int(c[8])
        if qe - qs < 0.5 * qlen: continue
        st = st_of[c[0]] if c[4] == '+' else '+-'[st_of[c[0]] == '+']
        if table.hits(c[5], st, ts, te): why['a locus of the copy table'] += 1; continue
        hits[c[0].split('|')[0], c[5], st].append((ts, te))
    for (f, c, st), iv in sorted(hits.items()):
        for a, b in SC.merged(iv):
            I, coding, genes = SC.truth_of(cur, c, st, a, b); T = {i for x in SC.tx_of(tes, c, st, a, b).values() for i in chain(x)}
            bad = ('over 100 kb' if b - a > SC.MAXSPAN else 'has a spliced transcript of the cell line' if any(len(x) > 1 for x in SC.tx_of(asm, c, st, a, b).values()) else
                   'no spliced transcript of the testis sample' if not T else 'seen' if genes & names or reg.hits(c, st, a, b) else '')
            why[bad or 'target'] += 1
            if not bad: add[f].append(dict(c=c, st=st, a=a, b=b, truth=T, curated=I, coding=coding, genes=genes))
    return add, why

def places(pdir, rdir, fam, gtf, testis, gff, out, seen=None):
    rows = list(csv.DictReader(open(os.path.join(pdir, 'panel.tsv')), delimiter='\t')); lines = [l.split() for l in open(seen)] if seen else []
    names = {l[0] for l in lines if len(l) == 1}; reg = S.Index((l[0], st, int(l[1]), int(l[2]), 1) for l in lines if len(l) == 3 for st in '+-')
    table = S.Index((r['chrom'], r['strand'], int(r['locus_start']) - 1, int(r['locus_end']), 1) for r in csv.DictReader(open(fam), delimiter='\t') if r['strand'] in '+-')
    st_of = {f"{r['family']}|{r['locus']}": r['strand'] for r in rows}
    add, why = pick(open(os.path.join(rdir, 'loci.genome.paf')), st_of, table, S.assembly(gtf), S.assembly(testis), SC.curated(gff), names, reg)
    old = collections.defaultdict(list); T = collections.defaultdict(list); n = collections.Counter(); os.makedirs(out, exist_ok=True)
    for r in rows: old[r['family']].append(r)
    for r in csv.DictReader(open(os.path.join(pdir, 'truth.tsv')), delimiter='\t'): T[r['family']].append(r)
    with open(os.path.join(out, 'panel.tsv'), 'w') as w, open(os.path.join(out, 'truth.tsv'), 'w') as tw, open(os.path.join(out, 'curated.tsv'), 'w') as cw:
        w.write(HEAD); tw.write('family\tlocus\tstart\tend\n'); cw.write('family\tlocus\tstart\tend\n')
        for f, L in sorted(add.items()):
            if len(old[f]) + len(L) > SC.MAXLOCI: n['families over 40 loci, left out'] += 1; continue
            n['families'] += 1; n['targets'] += len(L); n['targets with a curated intron'] += sum(bool(x['curated']) for x in L); n['testis introns'] += sum(len(x['truth']) for x in L)
            for r in old[f]: w.write('\t'.join(r[k] for k in HEAD.strip().split('\t')) + '\n')
            for r in T[f]: tw.write(f"{f}\t{r['locus']}\t{r['start']}\t{r['end']}\n")
            for i, x in enumerate(L):
                w.write(f"{f}\tG{i + 1}\t{x['c']}\t{x['st']}\t{x['a']}\t{x['b']}\tgenome\t0\t{len(x['truth'])}\t{int(x['coding'])}\t{','.join(sorted(g for g in x['genes'] if g))}\n")
                for p, q in sorted(x['truth']): tw.write(f'{f}\tG{i + 1}\t{p}\t{q}\n')
                for p, q in sorted(x['curated']): cw.write(f'{f}\tG{i + 1}\t{p}\t{q}\n')
    print(f'places: {dict(why)}; {dict(n)}')

def ceiling(pdir, gtf, testis):
    asm, tes = S.assembly(gtf), S.assembly(testis); n = collections.Counter()
    for r in csv.DictReader(open(os.path.join(pdir, 'panel.tsv')), delimiter='\t'):
        if r['class'] != 'spliced': continue
        c, st, a, b = r['chrom'], r['strand'], int(r['start']), int(r['end'])
        own = {i for x in SC.tx_of(asm, c, st, a, b).values() for i in chain(x)}; other = {i for x in SC.tx_of(tes, c, st, a, b).values() for i in chain(x)}
        for k in ['all expressed loci'] + (['loci where the testis sample has a spliced transcript'] if other else []):
            n[k, 'loci'] += 1; n[k, 'introns'] += len(own); n[k, 'shared'] += len(own & other); n[k, 'testis'] += len(other)
    print('expressed loci of the panel\tloci\tcell-line introns\talso in the testis sample\tshare (ceiling of precision)\ttestis introns\tshare the cell line has (ceiling of recall)')
    for k in ('all expressed loci', 'loci where the testis sample has a spliced transcript'):
        print(k, n[k, 'loci'], n[k, 'introns'], n[k, 'shared'], f"{n[k, 'shared'] / max(n[k, 'introns'], 1):.3f}", n[k, 'testis'], f"{n[k, 'shared'] / max(n[k, 'testis'], 1):.3f}", sep='\t')

def arms(G, iso, t):                                            # -> source, {arm: introns placed on copy t}
    sa = G.nearest(t); g = {i for e in G.junc[sa] for i in G.carry_all(e, t)}; d, p = iso[t, sa]['dna'], iso[t, sa]['protein']
    return sa, {'graph': g, 'iso_dna': d, 'iso_protein': p, 'confirmed': g & (d | p), 'alone': g - (d | p), 'confirmed by DNA': g & d, 'confirmed by protein': g & p,
                'confirmed by both': g & d & p, 'graph or iso_dna': g | d, 'graph and iso_dna': g & d}
ARMS = ('graph', 'iso_dna', 'iso_protein', 'confirmed', 'alone', 'confirmed by DNA', 'confirmed by protein', 'confirmed by both', 'graph or iso_dna', 'graph and iso_dna')

def family(d):                                                  # -> graph, truth, isoform routes {(target, source): {route: introns}}
    iso = collections.defaultdict(lambda: {'dna': set(), 'protein': set()})
    for l in list(gzip.open(os.path.join(d, 'resplice.tsv.gz'), 'rt'))[1:]:
        s, k, t, route, m, I = l.rstrip('\n').split('\t'); iso[t, s][route] |= {tuple(map(int, x.split('-'))) for x in I.split(',') if x}
    return C.Graph(d), SC.read_truth(d), iso

def report(cut, groups, truths, bars=None):
    f = lambda a, b: f'{a / b:.3f}' if b else 'NA'
    for g in groups:
        for tn in truths:
            if not cut[g, tn, 'graph', 'targets']: continue
            print(f"\n== {g}; truth: {tn}; targets {cut[g, tn, 'graph', 'targets']}, truth introns {cut[g, tn, 'graph', 'truth']}\narm\tin truth/placed\tprecision\trecall\tshare of the graph's correct junctions")
            for a in ARMS:
                k = (g, tn, a); print(a, f"{cut[k + ('hit',)]}/{cut[k + ('placed',)]}", f(cut[k + ('hit',)], cut[k + ('placed',)]), f(cut[k + ('hit',)], cut[k + ('truth',)]),
                                      f(cut[k + ('hit',)], cut[g, tn, 'graph', 'hit']) if a in ('confirmed', 'alone', 'confirmed by DNA', 'confirmed by protein', 'confirmed by both') else '', sep='\t')
            if bars: bars(g, tn, lambda a: cut[g, tn, a, 'hit'] / max(cut[g, tn, a, 'placed'], 1), lambda a: cut[g, tn, a, 'hit'])

def label_bars(g, tn, prec, hit):
    pg = prec('graph'); l1 = prec('confirmed') >= pg + 0.10 and hit('confirmed') >= 0.60 * hit('graph'); l2 = prec('alone') <= pg - 0.15
    print(f"L1 ({tn} truth): confirmed precision {prec('confirmed') - pg:+.3f} against the graph (needs >= +0.10), holds {hit('confirmed') / max(hit('graph'), 1):.3f} of its correct junctions (needs >= 0.60): {'HOLDS' if l1 else 'FAILS'}")
    print(f"L2 ({tn} truth): alone precision {prec('alone') - pg:+.3f} against the graph (needs <= -0.15): {'HOLDS' if l2 else 'FAILS'}")

def count(cut, key, P, T):
    for a, I in P.items(): cut[key + (a, 'targets')] += 1; cut[key + (a, 'truth')] += len(T); cut[key + (a, 'placed')] += len(I); cut[key + (a, 'hit')] += len(I & T)

def score(out, r2278=None, show=True):
    cut = collections.Counter(); n = collections.Counter(); rows = collections.defaultdict(dict); cur = collections.defaultdict(set)
    for r in csv.DictReader(open(os.path.join(out, 'panel.tsv')), delimiter='\t'): rows[r['family']]['HSA.' + r['locus']] = r
    for r in csv.DictReader(open(os.path.join(out, 'curated.tsv')), delimiter='\t'): cur[r['family'], 'HSA.' + r['locus']].add((int(r['start']), int(r['end'])))
    inr = {r['family'] for r in csv.DictReader(open(r2278), delimiter='\t')} if r2278 else set()
    for fam in sorted(rows):
        d = os.path.join(out, fam)
        if not os.path.exists(os.path.join(d, 'resplice.tsv.gz')): n['families not built'] += 1; continue
        G, truth, iso = family(d)
        for t in G.copies:
            if not t.startswith('HSA.G') or t not in truth: continue
            if not [o for o in G.spliced if o != t]: n['targets without a spliced copy beside them (left out)'] += 1; continue
            r = rows[fam][t]; wa = max(0, int(r['start']) - SC.PAD); wb = wa + len(G.seq[t]); T = truth[t][0]; sa, P = arms(G, iso, t)
            Cu = {(s - wa, e - wa) if r['strand'] == '+' else (wb - e, wb - s) for s, e in cur[fam, t]}
            for g in ['all targets', 'family of the panel of row 2278' if fam in inr else 'family outside the panel of row 2278', 'target with a curated intron' if Cu else 'target without a curated model']:
                count(cut, (g, 'testis'), P, T)
                if Cu: count(cut, (g, 'curated'), P, Cu); count(cut, (g, 'testis or curated'), P, T | Cu)
    if show:
        print(dict(n))
        def bar(g, tn, prec, hit):
            if tn == 'testis': print(f"T1 ({g}): carried junctions, precision against the testis truth {prec('graph'):.3f} (needs >= 0.60): {'HOLDS' if prec('graph') >= 0.60 else 'FAILS'}")
            label_bars(g, tn, prec, hit)
        report(cut, ['all targets', 'family of the panel of row 2278', 'family outside the panel of row 2278', 'target with a curated intron', 'target without a curated model'], ['testis', 'curated', 'testis or curated'], bar)
    return cut, n

def has(idx, c, st, a, b):                                      # does an assembly have the intron (a, b) on (c, st)?
    return any((a, b) in chain(x) for _, _, (_, x) in idx.hits(c, st, a, b))

def label(pdir, wrong=None, others=(), show=True):
    cut = collections.Counter(); bad = []; rows = collections.defaultdict(dict)
    for r in csv.DictReader(open(os.path.join(pdir, 'panel.tsv')), delimiter='\t'): rows[r['family']]['HSA.' + r['locus']] = r
    for fam in sorted(rows):
        d = os.path.join(pdir, fam)
        if not os.path.exists(os.path.join(d, 'resplice.tsv.gz')): continue
        G, truth, iso = family(d); own = C.gtf_tx(os.path.join(d, 'tx.gtf'))
        for t in G.copies:
            if t not in truth or t not in G.spliced or not [o for o in G.spliced if o != t]: continue
            T2 = C.introns(own.get(t, {}))[0]; T1 = truth[t][0]; sa, P = arms(G, iso, t)
            count(cut, ('hidden-transcript copies', 'assembled'), P, T2); count(cut, ('hidden-transcript copies', 'curated'), P, T1); count(cut, ('hidden-transcript copies', 'assembled or curated'), P, T1 | T2)
            for i in sorted(P['confirmed'] - T2):
                near = min((abs(i[0] - a) + abs(i[1] - b) for a, b in T2), default=-1)
                bad.append((fam, t, sa, i, 'DNA+protein' if i in P['confirmed by both'] else 'DNA' if i in P['confirmed by DNA'] else 'protein', int(G.canonical(t, i)), int(i in T1), near))
    if wrong:
        idx = [(x.split('=')[0], S.assembly(x.split('=', 1)[1])) for x in others]
        bad.sort(key=lambda r: hashlib.sha1(f'{r[0]}|{r[1]}|{r[3][0]}-{r[3][1]}'.encode()).hexdigest())
        with open(wrong, 'w') as f:
            f.write('family\ttarget\tsource\tstart\tend\tconfirmed_by\tcanonical\tin_curated\tdistance_to_nearest_assembled_intron\tchrom\tstrand\tgenome_start\tgenome_end' + ''.join('\tin_' + k for k, _ in idx) + '\n')
            for fam, t, sa, i, by, can, c1, near in bad:
                r = rows[fam][t]; wa = max(0, int(r['start']) - SC.PAD)
                f.write(f"{fam}\t{t}\t{sa}\t{i[0]}\t{i[1]}\t{by}\t{can}\t{c1}\t{near}\t{r['chrom']}\t{r['strand']}\t")
                L = LEN.setdefault((pdir, fam), {k: len(v) for k, v in C.fasta(os.path.join(pdir, fam, 'loci.fa')).items()})[t]; wb = wa + L
                a, b = (wa + i[0], wa + i[1]) if r['strand'] == '+' else (wb - i[1], wb - i[0])
                f.write(f'{a}\t{b}' + ''.join(f"\t{int(has(x, r['chrom'], r['strand'], a, b))}" for _, x in idx) + '\n')
    if show:
        report(cut, ['hidden-transcript copies'], ['assembled', 'curated', 'assembled or curated'], label_bars)
        print(f'\nconfirmed junctions outside the assembled truth: {len(bad)}' + (f' (written to {wrong}, in the order of a hash; the first twenty are read by hand)' if wrong else ''))
    return cut, bad
LEN = {}

def selftest():
    # the place conditions, on a made-up alignment table
    asm = S.Index([('c', '+', 100, 900, ('cell', [(100, 300), (700, 900)]))]); tes = S.Index([('c', '+', 5000, 5900, ('t1', [(5000, 5200), (5600, 5900)])), ('c', '+', 100, 900, ('t2', [(100, 300), (700, 900)]))])
    cur = S.Index([('c', '+', 5000, 5900, ('NM_1.1', 'GENE', [(5000, 5200), (5600, 5900)]))]); table = S.Index([('c', '+', 20000, 21000, 1)]); none = S.Index([])
    paf = ['f|L1\t1000\t0\t900\t+\tc\t99999\t5000\t5900\t800\t900\t60', 'f|L1\t1000\t0\t400\t+\tc\t99999\t8000\t8400\t300\t400\t60', 'f|L1\t1000\t0\t900\t+\tc\t99999\t20100\t21000\t800\t900\t60',
           'f|L1\t1000\t0\t900\t+\tc\t99999\t100\t900\t800\t900\t60', 'f|L1\t1000\t0\t900\t+\tc\t99999\t30000\t30900\t800\t900\t60', 'f|L1\t1000\t0\t900\t-\tc\t99999\t5000\t5900\t800\t900\t60']
    add, why = pick(paf, {'f|L1': '+'}, table, asm, tes, cur, set(), none)
    assert dict(why) == {'a locus of the copy table': 1, 'target': 1, 'has a spliced transcript of the cell line': 1, 'no spliced transcript of the testis sample': 2}, why
    assert [(x['a'], x['b'], x['truth'], x['curated']) for x in add['f']] == [(5000, 5900, {(5200, 5600)}, {(5200, 5600)})]
    assert pick(paf[:1], {'f|L1': '+'}, table, asm, tes, cur, {'GENE'}, none)[1] == {'seen': 1}
    assert has(tes, 'c', '+', 5200, 5600) and not has(tes, 'c', '+', 5200, 5601) and not has(asm, 'c', '-', 300, 700)
    # the label, on counts
    cut = collections.Counter(); g = {(1, 2), (3, 4), (5, 6), (7, 8)}
    P = {'graph': g, 'iso_dna': {(1, 2), (9, 9)}, 'iso_protein': {(3, 4)}, 'confirmed': {(1, 2), (3, 4)}, 'alone': {(5, 6), (7, 8)}, 'confirmed by DNA': {(1, 2)}, 'confirmed by protein': {(3, 4)},
         'confirmed by both': set(), 'graph or iso_dna': g | {(9, 9)}, 'graph and iso_dna': {(1, 2)}}
    count(cut, ('x', 't'), P, {(1, 2), (3, 4), (5, 6)}); import io, contextlib; buf = io.StringIO()
    with contextlib.redirect_stdout(buf): report(cut, ['x'], ['t'], label_bars)
    o = buf.getvalue(); assert 'confirmed\t2/2\t1.000\t0.667\t0.667' in o and 'alone\t1/2\t0.500\t0.333\t0.333' in o, o
    assert 'L1 (t truth): confirmed precision +0.250 against the graph (needs >= +0.10), holds 0.667 of its correct junctions (needs >= 0.60): HOLDS' in o and 'alone precision -0.250' in o and o.rstrip().endswith('HOLDS'), o
    # a family of three copies: A and B expressed, C silent; `arms`, `score` and `label` on it
    import random, resplice as RS; rnd = random.Random(3); R = lambda k: ''.join(rnd.choice('ACGT') for _ in range(k)); N = RS.N
    codons = [c for c, a in N.CODE.items() if a != '*']; cds = 'ATG' + ''.join(rnd.choice(codons) for _ in range(140)) + 'TAA'; intron = 'GT' + R(400) + 'AG'; five, three = R(40), R(60)
    def copy(rate, lead):
        mut = lambda s: ''.join(rnd.choice('ACGT') if rnd.random() < rate else x for x in s)
        s = R(lead) + mut(five + cds[:199]) + 'GT' + mut(intron[2:-2]) + 'AG' + mut(cds[199:] + three)
        return s, [(lead, lead + 239), (lead + 239 + len(intron), len(s))], (lead + 239, lead + 239 + len(intron))
    (A, exA, inA), (B, exB, inB), (Cc, exC, inC) = copy(0, 0), copy(0.02, 30), copy(0.03, 55)
    with tempfile.TemporaryDirectory() as w:
        d = os.path.join(w, 'fam'); wa = 10000 - SC.PAD
        SC.finish(d, {'HSA.L1': (A, {'t1': exA}), 'HSA.L2': (B, {'t2': exB}), 'HSA.G1': (Cc, {})}, {'HSA.G1': ({inC}, False), 'HSA.L2': ({inB}, True)}, 2)
        open(w + '/panel.tsv', 'w').write(HEAD + ''.join(f'fam\t{k}\tc\t+\t{10000}\t{10000 + len(s) - 2 * SC.PAD}\t{cl}\t{n}\t1\t0\t\n' for k, s, cl, n in (('L1', A, 'spliced', 1), ('L2', B, 'spliced', 1), ('G1', Cc, 'genome', 0))))
        open(w + '/curated.tsv', 'w').write(f'family\tlocus\tstart\tend\nfam\tG1\t{wa + inC[0]}\t{wa + inC[1]}\nfam\tG1\t{wa + 5}\t{wa + 9}\n')
        cut, n = score(w, show=False); k = ('all targets', 'testis')
        assert (cut[k + ('graph', 'hit')], cut[k + ('graph', 'placed')], cut[k + ('confirmed', 'hit')], cut[k + ('alone', 'placed')]) == (1, 1, 1, 0), [(a, cut[k + (a, 'hit')], cut[k + (a, 'placed')]) for a in ARMS]
        assert cut['all targets', 'curated', 'graph', 'truth'] == 2 and cut['all targets', 'testis or curated', 'graph', 'hit'] == 1 and cut['target with a curated intron', 'testis', 'graph', 'targets'] == 1
        cut, bad = label(w, w + '/wrong.tsv', [], show=False); k = ('hidden-transcript copies', 'assembled')
        assert cut[k + ('graph', 'targets')] == 1 and cut[k + ('confirmed', 'hit')] == 1 and cut[k + ('graph', 'truth')] == 1 and bad == [], (dict(cut), bad)
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif len(a) in (8, 9) and a[0] == 'places': places(*a[1:])
    elif len(a) == 4 and a[0] == 'ceiling': ceiling(*a[1:])
    elif len(a) in (2, 3) and a[0] == 'score': score(*a[1:])
    elif len(a) >= 2 and a[0] == 'label': label(a[1], a[2] if len(a) > 2 else None, a[3:])
    else: sys.exit(__doc__)
