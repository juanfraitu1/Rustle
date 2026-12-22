#!/usr/bin/env python3
"""Row 2538: six-ape junction table on CHM13 coordinates, built from xlift outputs.
  pan.py union OUT.gtf HSA.final.gtf TAG=LIFT_PREFIX ...   union of human chains + ape chains lifted whole (reads summed, `from`)
  pan.py table UNION.gtf TAG=COMPARE_PREFIX ...            pan.junctions.tsv + bars P1-P3 (PREREG.md)
  pan.py --selftest"""
import sys, os, re, collections, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'snap'))
SP = ['HSA', 'PTR', 'PPA', 'GGO', 'PPY', 'PAB']
EDGES = [frozenset(x) for x in (('PTR', 'PPA'), ('PTR', 'PPA', 'HSA'), ('PPY', 'PAB'))]   # internal branches of (((PTR,PPA),HSA),GGO),(PPY,PAB)
STATE = {'shared': 'used', 'dropped': 'used', 'lacks': 'unused', 'no_site': 'no_site', 'not_judged': 'not_judged', 'weak': 'not_judged', 'shifted': 'not_judged'}

def introns(ex): return [(ex[i][1], ex[i + 1][0]) for i in range(len(ex) - 1)]

def union(out, hsa, lifts):
    import xlift
    C = {}  # (contig, strand, introns) -> [exons, reads, set(tags)]
    for t, x in xlift.read_gtf(hsa).items():
        if len(x['ex']) > 1 and x['strand'] in '+-':
            k = (x['c'], x['strand'], tuple(introns(x['ex']))); r = C.setdefault(k, [x['ex'], 0.0, set()]); r[1] += x['reads']; r[2].add('HSA')
    for tag, p in lifts:
        for k, (ex, reads) in xlift.estimate_chains(p).items():
            r = C.setdefault(k, [ex, 0.0, set()]); r[1] += reads; r[2].add(tag)
    with open(out + '.tmp', 'w') as f:
        for j, k in enumerate(sorted(C)):
            ex, reads, tags = C[k]; a = f'gene_id "PAN_{j + 1}"; transcript_id "PAN_{j + 1}";'
            f.write(f'{k[0]}\tpan\ttranscript\t{ex[0][0] + 1}\t{ex[-1][1]}\t.\t{k[1]}\t.\t{a} reads "{reads:g}"; from "{",".join(t for t in SP if t in tags)}";\n')
            for s, e in ex: f.write(f'{k[0]}\tpan\texon\t{s + 1}\t{e}\t.\t{k[1]}\t.\t{a}\n')
    os.replace(out + '.tmp', out)
    print('union chains', len(C), 'by number of species', sorted(collections.Counter(len(v[2]) for v in C.values()).items()))

def tree_share(sets):
    return sum(1 for s in sets if s in EDGES or frozenset(SP) - s in EDGES) / len(sets) if sets else float('nan')

def bars(src, st, out=print):
    """src: junction -> set of species whose own assembly contributed it; st: junction -> {species: state}"""
    res = {}
    tot = ok = 0; low = 1.0
    for t in SP:
        d = [j for j in src if t in src[j]]; k = sum(1 for j in d if st[j].get(t) == 'used'); tot += len(d); ok += k
        if d: low = min(low, k / len(d)); out(f'  P1 {t}: {k} / {len(d)} = {k / len(d):.3f}')
    res['P1'] = tot and ok / tot >= 0.90 and low >= 0.85
    out(f'P1 round trip pooled {ok} / {tot} = {ok / max(1, tot):.3f} (bar 0.90, every species 0.85)', 'HOLDS' if res['P1'] else 'FAILS')
    b = {j: {t: (1 if s == 'used' else 0) for t, s in v.items() if s in ('used', 'unused', 'no_site')} for j, v in st.items()}
    var = [v for v in b.values() if 0 in v.values()]
    ag = {}
    for x, y in itertools.combinations(SP, 2):
        d = [v for v in var if x in v and y in v]; ag[x, y] = (sum(1 for v in d if v[x] == v[y]) / len(d)) if d else float('nan')
        out(f'  P2 {x}-{y}: {ag[x, y]:.3f} on {len(d)}')
    sis = [('PTR', 'PPA'), ('PPY', 'PAB')]; rest = [v for k, v in ag.items() if k not in sis]; m = sum(rest) / len(rest)
    res['P2'] = all(ag[s] >= m + 0.05 for s in sis)
    out(f'P2 sisters {ag[sis[0]]:.3f} / {ag[sis[1]]:.3f} v other pairs mean {m:.3f} (bar + 0.05)', 'HOLDS' if res['P2'] else 'FAILS')
    full = [frozenset(t for t in SP if v[t]) for v in b.values() if len(v) == 6]; mid = [s for s in full if 2 <= len(s) <= 4]
    obs = tree_share(mid)
    cnt = collections.Counter(mid); tot_n = len(mid); acc = 0.0
    for p in itertools.permutations(SP):   # permutation mean over distinct patterns, weighted by their counts
        mp = dict(zip(SP, p)); acc += sum(n for s, n in cnt.items() if (fs := frozenset(mp[t] for t in s)) in EDGES or frozenset(SP) - fs in EDGES)
    base = acc / 720 / tot_n if tot_n else float('nan')
    res['P3'] = None if tot_n < 100 else obs >= 2 * base
    out(f'P3 tree: {obs:.3f} of {tot_n} junctions (judged in six, 2-4 users) on an internal branch v relabelled {base:.3f} (bar 2 x)', 'not judged' if res['P3'] is None else 'HOLDS' if res['P3'] else 'FAILS')
    for e in EDGES: out(f'  branch {"+".join(sorted(e))}: users exactly these {cnt[e]}, users exactly the others {cnt[frozenset(SP) - e]}')
    return res

def table(union_gtf, cmps):
    import xlift
    src = {}
    for l in open(union_gtf):
        f = l.split('\t')
        if f[2] == 'transcript': cur = set(re.search(r'from "([^"]*)"', f[8]).group(1).split(',')); prev = None
        elif f[2] == 'exon':
            if prev is not None: src.setdefault((f[0], f[6], prev, int(f[3]) - 1), set()).update(cur)
            prev = int(f[4])
    st = {j: {} for j in src}
    for tag, p in cmps:
        for r in xlift.read_tsv(p + '.xcmp.junctions.tsv'):
            j = (r['a_contig'], r['a_strand'], int(r['a_start']), int(r['a_end']))
            if j in st: st[j][tag] = STATE[r['status']]
    with open('pan.junctions.tsv.tmp', 'w') as f:
        f.write('contig\tstrand\tstart\tend\tassembled_in\t' + '\t'.join(SP) + '\tusers\tjudged\tclass\n')
        klass = collections.Counter(); single = collections.Counter()
        for j in sorted(st):
            v = [st[j].get(t, 'unplaced') for t in SP]; u = v.count('used'); jd = sum(1 for x in v if x in ('used', 'unused', 'no_site'))
            k = 'core' if u == 6 else 'shared' if u >= 2 else 'single' if u == 1 else 'none'; klass[k, jd] += 1
            if u == 1 and jd == 6: single[SP[v.index('used')], 'sequence' if 'no_site' in v else 'usage'] += 1
            f.write('\t'.join(map(str, j)) + '\t' + ','.join(t for t in SP if t in src[j]) + '\t' + '\t'.join(v) + f'\t{u}\t{jd}\t{k}\n')
    os.replace('pan.junctions.tsv.tmp', 'pan.junctions.tsv')
    print('junctions', len(st)); print('class x species judged:', sorted(klass.items()))
    print('single-species junctions judged in all six, sequence (no site somewhere) v usage:', sorted(single.items()))
    bars(src, st)

def selftest():
    J = [('c', '+', i, i + 5) for i in range(400)]; src = {j: {'HSA'} for j in J}; st = {}
    for i, j in enumerate(J):
        users = [SP, ['PTR', 'PPA'], ['PPY', 'PAB'], ['HSA', 'PTR', 'PPA']][i % 4]
        st[j] = {t: ('used' if t in users else 'unused') for t in SP}
    r = bars(src, st, out=lambda *a: None)
    assert r['P2'] and r['P3'] and not r['P1'], r   # P1 fails: HSA 'contributed' junctions it does not use in 2 of 4 patterns
    assert tree_share([frozenset(('PTR', 'GGO'))]) == 0 and tree_share([frozenset(('HSA', 'GGO', 'PTR', 'PPA'))]) == 1
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a and a[0] == 'union': union(a[1], a[2], [x.split('=') for x in a[3:]])
    elif a and a[0] == 'table': table(a[1], [x.split('=') for x in a[2:]])
    else: sys.exit(__doc__)
