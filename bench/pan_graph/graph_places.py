#!/usr/bin/env python3
"""Row 2103: does a family's variation graph, aligned back to a genome, find members that single sequences do not?

    graph_places.py seqs  SPECIES.tsv AGE OUT FAMILY[,FAMILY...] GRAPHS[,GRAPHS...]      -> OUT/loci.fa, OUT/iso.fa
    minimap2 -x asm20     -c -N 500 -p 0.1 --secondary=yes GENOME OUT/loci.fa > OUT/L.TAG.paf     (every species TAG)
    minimap2 -x splice:hq -c -N 500 -p 0.1 --secondary=yes GENOME OUT/iso.fa  > OUT/I.TAG.paf
    graph_places.py score SPECIES.tsv AGE OUT FAMILY[,FAMILY...] GRAPHS[,GRAPHS...] [JOBS]
    graph_places.py --selftest
    (seqwish, GraphAligner, samtools on PATH; python with pysam for `seqs`)

SPECIES.tsv, AGE (copy_age.py output: members, genes.pkl) and GRAPHS (family_splicing.py output: FAMILY/loci.fa,
loci.paf, graph.gfa) as in row 2087. Three ways to look for a family in a target genome, one rule for all of them:
  I  isoforms: every annotated transcript of every member, spliced alignment (row 2038's route)
  L  loci:     every member's locus (the graph's paths), one sequence at a time
  G  graph:    the places any locus touches (>= SEED aligned bases, merged within PAD, padded by PAD) are cut from the
               genome and aligned to the family's graph with GraphAligner
A RECORD is one alignment line. It is CALLED when it covers >= HALF of its query (I, L) or when the nodes of its walk
hold >= HALF of the bases of one member path of the graph (G: the walk may switch between members, that is the graph).
A gene of the target genome is FOUND by an arm when ONE called record covers >= HALF of its exon bases.
Folds: `out` = queries / graph paths of the other species only (the target's members are hidden); `all` = every
member; `notself` (I, L) = every member but the gene itself.
Writes OUT/summary.tsv (family x species, fold `out`), OUT/candidates.tsv (fold `all`: called places on no annotated
exon) and prints the pooled counts of the pre-registration.
shortcut: G's candidates come from the L alignments, so G cannot see a place no locus touches at all; seed from graph
nodes if that is ever the limit.
shortcut: an L or G record covers its whole span, a gap inside it included."""
import sys, os, re, bisect, pickle, subprocess, collections
HALF, SEED, PAD = 0.5, 500, 2000

def sh(cmd, out=None, cwd=None):
    r = subprocess.run(cmd, stdout=open(out, 'w') if out else subprocess.PIPE, stderr=subprocess.PIPE, text=True, cwd=cwd)
    if r.returncode: sys.exit(f'{cmd[0]} failed: {r.stderr[-400:]}')
    return r.stdout

def fasta_names(path): return [l[1:].split()[0] for l in open(path) if l[0] == '>']
def species(name): return name.split('.')[0]                    # path / query name TAG.gene[::transcript]

def blocks(ts, cg):                                             # target blocks of a spliced alignment
    out, p, a = [], ts, ts
    for n, o in re.findall(r'(\d+)([MIDN=X])', cg):
        n = int(n)
        if o == 'N': out.append((a, p)); p += n; a = p
        elif o in 'MD=X': p += n
    out.append((a, p)); return [b for b in out if b[1] > b[0]]

def merged(iv):                                                 # sorted disjoint union of intervals
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1]: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return [tuple(x) for x in out]

class Index:                                                    # intervals with a key; bases of each key under a block list
    def __init__(s, items):
        s.d = collections.defaultdict(list)
        for c, a, b, k in items: s.d[c].append((a, b, k))
        for v in s.d.values(): v.sort()
        s.st = {c: [x[0] for x in v] for c, v in s.d.items()}; s.mx = {c: max(b - a for a, b, _ in v) for c, v in s.d.items()}
    def cover(s, c, bl):
        o = collections.Counter(); v = s.d.get(c)
        if not v: return o
        for a, b in bl:
            i = bisect.bisect_left(s.st[c], a - s.mx[c])
            while i < len(v) and v[i][0] < b:
                if v[i][1] > a: o[v[i][2]] += min(b, v[i][1]) - max(a, v[i][0])
                i += 1
        return o

def gene_index(genes):                                          # -> Index of merged exons, {gene: exon bases}, {gene: (contig, lo, hi)}
    items, tot, span = [], {}, {}
    for g, v in genes.items():
        ex = merged(e for t in v['tx'].values() for e in t)
        items += [(v['contig'], a, b, g) for a, b in ex]; tot[g] = sum(b - a for a, b in ex); span[g] = (v['contig'], ex[0][0], ex[-1][1])
    return Index(items), tot, span

def regions(hits, size):                                        # [(contig, a, b)] -> merged within PAD, padded, clamped
    by = collections.defaultdict(list)
    for c, a, b in hits: by[c].append((a - PAD, b + PAD))
    return [(c, max(0, a), min(size[c], b)) for c in sorted(by) for a, b in merged(by[c])]

def gfa(path):                                                  # -> {node: length}, {path: set of nodes}
    L, P = {}, {}
    for l in open(path):
        c = l.rstrip('\n').split('\t')
        if c[0] == 'S': L[c[1]] = len(c[2])
        elif c[0] == 'P': P[c[1]] = {x[:-1] for x in c[2].split(',')}
    return L, P

def walk_called(walk, L, P):                                    # does the walk hold >= HALF of one member path's bases
    w = set(re.findall(r'[<>]([^<>]+)', walk))
    return any(sum(L[n] for n in w & p) >= HALF * sum(L[n] for n in p) for p in P.values())

def run_g(job):                                                 # one family, target and fold -> called blocks [(contig, a, b)]
    fam, tag, fold, gdir, genome, reg, out, threads = job
    d = os.path.abspath(os.path.join(out, 'G', fam, f'{tag}.{fold}')); os.makedirs(d, exist_ok=True); p = lambda x: os.path.join(d, x)
    if not reg: return fam, tag, fold, [], (0, 0)
    g = os.path.join(gdir, 'graph.gfa')
    if fold == 'out':                                           # the graph without the target species: same pairwise alignments, fewer paths
        keep = [n for n in fasta_names(os.path.join(gdir, 'loci.fa')) if species(n) != tag]; ks = set(keep)
        if not keep: return fam, tag, fold, [], (len(reg), 0)
        sh(['cat'] + [os.path.join(gdir, n + '.fa') for n in keep], p('sub.fa'))
        with open(p('sub.paf'), 'w') as f:
            for l in open(os.path.join(gdir, 'loci.paf')):
                c = l.split('\t', 6)
                if c[0] in ks and c[5] in ks: f.write(l)
        g = p('graph.gfa'); sh(['seqwish', '-t', str(threads), '-s', p('sub.fa'), '-p', p('sub.paf'), '-g', g], cwd=d)   # its temporary files go to the working directory: one per fold
    open(p('regions.txt'), 'w').write(''.join(f'{c}:{a + 1}-{b}\n' for c, a, b in reg))
    sh(['samtools', 'faidx', genome, '-r', p('regions.txt')], p('cand.fa'))
    sh(['GraphAligner', '-g', g, '-f', p('cand.fa'), '-a', p('aln.gaf'), '-x', 'vg', '-t', str(threads)])
    L, P = gfa(g); called, n = [], 0
    for l in open(p('aln.gaf')):
        c = l.split('\t'); n += 1
        if walk_called(c[5], L, P):
            ctg, r = c[0].rsplit(':', 1); off = int(r.split('-')[0]) - 1; called.append((ctg, off + int(c[2]), off + int(c[3])))
    return fam, tag, fold, called, (len(reg), n)

def seqs(sp, age, out, fams, gdirs):
    import pysam
    A = pickle.load(open(os.path.join(age, 'genes.pkl'), 'rb')); F = {x[0]: pysam.FastaFile(x[1]) for x in sp}
    comp = str.maketrans('ACGTN', 'TGCAN'); os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, 'loci.fa'), 'w') as lo, open(os.path.join(out, 'iso.fa'), 'w') as iso:
        for fam in fams:
            d = graph_dir(gdirs, fam)
            for l in open(os.path.join(d, 'loci.fa')):
                lo.write(f'>{fam}@{l[1:]}' if l[0] == '>' else l)
            for n in fasta_names(os.path.join(d, 'loci.fa')):
                tag, g = n.split('.', 1); v = A[tag][g]
                for t, ex in v['tx'].items():
                    s = ''.join(F[tag].fetch(v['contig'], a, b) for a, b in sorted(ex)).upper()
                    iso.write(f'>{fam}@{n}::{t}\n{s if v["strand"] != "-" else s.translate(comp)[::-1]}\n')

def graph_dir(gdirs, fam):
    return next(os.path.join(d, fam) for d in gdirs if os.path.exists(os.path.join(d, fam, 'loci.fa')))

def tally(best, key, cov, name):                                # cov {gene: bases} of one called record of query `name` on target key[-1]
    arm, fam, tag = key
    for fold in ('all',) + (('out',) if species(name) != tag else ()):
        b = best[arm, fold, fam, tag]
        for g, v in cov.items(): b[g] = max(b[g], v)
    b = best[arm, 'notself', fam, tag]
    for g, v in cov.items():
        if name != f'{tag}.{g}': b[g] = max(b[g], v)

def found(b, tot): return {g for g, v in b.items() if v >= HALF * tot[g]}

def score(sp, age, out, fams, gdirs, jobs=9):
    from concurrent.futures import ProcessPoolExecutor
    A = pickle.load(open(os.path.join(age, 'genes.pkl'), 'rb')); tags = [x[0] for x in sp]; genome = {x[0]: x[1] for x in sp}
    GI = {t: gene_index(A[t]) for t in tags}
    mem = {f: collections.defaultdict(set) for f in fams}
    for f in fams:
        for n in fasta_names(os.path.join(graph_dir(gdirs, f), 'loci.fa')): mem[f][species(n)].add(n.split('.', 1)[1])
    best = collections.defaultdict(collections.Counter); cand = collections.defaultdict(list); places = collections.defaultdict(list)
    for t in tags:
        for arm in 'LI':
            for l in open(os.path.join(out, f'{arm}.{t}.paf')):
                c = l.rstrip('\n').split('\t'); fam, q = c[0].split('@', 1); name = q.split('::')[0]; ts, te = int(c[7]), int(c[8])
                if arm == 'L' and te - ts >= SEED:
                    for fold in ('all',) + (('out',) if species(name) != t else ()): cand[fam, t, fold].append((c[5], ts, te))
                if int(c[3]) - int(c[2]) < HALF * int(c[1]): continue
                bl = [(ts, te)] if arm == 'L' else blocks(ts, next(x[5:] for x in c[12:] if x.startswith('cg:Z:')))
                tally(best, (arm, fam, t), GI[t][0].cover(c[5], bl), name); places[arm, fam, t].append((c[5], bl))
    size = {t: {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(genome[t] + '.fai')} for t in tags}
    todo = [(f, t, fold, graph_dir(gdirs, f), genome[t], regions(cand[f, t, fold], size[t]), out, 8) for f in fams for t in tags for fold in ('out', 'all')
            if fold == 'all' or mem[f][t]]
    with ProcessPoolExecutor(jobs) as ex:
        for fam, t, fold, called, (nreg, nrec) in ex.map(run_g, todo):
            print(f'G {fam} {t} {fold}: regions {nreg}, records {nrec}, called {len(called)}', flush=True)
            for c, a, b in called:
                cov = GI[t][0].cover(c, [(a, b)])
                for g, v in cov.items(): best['G', fold, fam, t][g] = max(best['G', fold, fam, t][g], v)
                if fold == 'all': places['G', fam, t].append((c, [(a, b)]))
    rows, outs = [], {a: collections.Counter() for a in 'ILG'}; dump = []
    for f in fams:
        for t in tags:
            M = mem[f][t]; tot, span = GI[t][1], GI[t][2]
            if not M: continue
            ms = [span[g] for g in M]; near = lambda g: any(span[g][0] == c and span[g][1] < hi and lo < span[g][2] for c, lo, hi in ms)
            r = {'family': f, 'species': t, 'hidden': len(M)}; F = {}
            for arm in 'ILG':
                F[arm] = found(best[arm, 'out', f, t], tot); o = F[arm] - M; n = {g for g in o if near(g)}
                r['found_' + arm], r['outsiders_' + arm], r['overlapping_' + arm] = len(F[arm] & M), len(o - n), len(n)
                for g in o - n: outs[arm][A[t][g]['symbol'] if not A[t][g]['symbol'].startswith('LOC') else A[t][g]['desc'] or A[t][g]['symbol']] += 1
            r['G_not_L'], r['L_not_G'], r['G_not_I'], r['I_not_G'] = len(F['G'] & M - F['L']), len(F['L'] & M - F['G']), len(F['G'] & M - F['I']), len(F['I'] & M - F['G'])
            r['G_only'] = len(F['G'] & M - F['L'] - F['I'])
            for arm in 'IL': r['notself_' + arm] = len(found(best[arm, 'notself', f, t], tot) & M)
            rows.append(r); dump += [(arm, f, t, g, 'member' if g in M else 'overlapping' if near(g) else 'outsider') for arm in 'ILG' for g in sorted(F[arm])] + [('.', f, t, g, 'member_all') for g in sorted(M)]
    open(os.path.join(out, 'found.tsv'), 'w').write('arm\tfamily\tspecies\tgene\tkind\n' + ''.join('\t'.join(x) + '\n' for x in dump))
    with open(os.path.join(out, 'summary.tsv'), 'w') as w:
        w.write('\t'.join(rows[0]) + '\n' + ''.join('\t'.join(str(v) for v in r.values()) + '\n' for r in rows))
    ev = {}
    for x in sp:                                                # assembled evidence transcripts, for the candidates
        it = []
        if len(x) > 3 and x[3]:
            for l in open(x[3]):
                c = l.split('\t')
                if len(c) > 8 and c[2] == 'exon': it.append((c[0], int(c[3]) - 1, int(c[4]), 1))
        ev[x[0]] = Index(it)
    C = collections.Counter(); ivs = collections.defaultdict(list)
    with open(os.path.join(out, 'candidates.tsv'), 'w') as w:
        w.write('arm\tfamily\tspecies\tcontig\tstart\tend\trecords\tassembled_transcript\n')
        for (arm, f, t), recs in sorted(places.items()):
            if f.startswith('ctl_'): continue
            free = collections.defaultdict(list)                # called records on no annotated exon, merged when their blocks overlap
            for c, bl in recs:
                if not GI[t][0].cover(c, bl): free[c].append(bl)
            for c, v in free.items():
                par = list(range(len(v)))
                def find(x):
                    while par[x] != x: par[x] = par[par[x]]; x = par[x]
                    return x
                end, cur = -1, None
                for a, b, i in sorted((a, b, i) for i, bl in enumerate(v) for a, b in bl):
                    if a < end: par[find(i)] = find(cur); end = max(end, b)
                    else: end, cur = b, i
                grp, cnt = collections.defaultdict(list), collections.Counter()
                for i, bl in enumerate(v): grp[find(i)] += bl; cnt[find(i)] += 1
                for k, bl in grp.items():
                    n = cnt[k]
                    a, b = min(x[0] for x in bl), max(x[1] for x in bl); e = int(bool(ev[t].cover(c, merged(bl))))
                    w.write(f'{arm}\t{f}\t{t}\t{c}\t{a}\t{b}\t{n}\t{e}\n'); C[arm, 'places'] += 1; C[arm, 'evidence'] += e; ivs[arm].append((f, t, c, a, b))
    fam7 = [r for r in rows if not r['family'].startswith('ctl_')]; ctl = [r for r in rows if r['family'].startswith('ctl_')]
    S = lambda R, k: sum(r[k] for r in R); h = S(fam7, 'hidden')
    print(f'CONTROLS (folds {len(ctl)}): found I {S(ctl, "found_I")}, L {S(ctl, "found_L")}, G {S(ctl, "found_G")}; outsiders I {S(ctl, "outsiders_I")}, L {S(ctl, "outsiders_L")}, G {S(ctl, "outsiders_G")}')
    print(f'FAMILIES hidden members {h}: found I {S(fam7, "found_I")}, L {S(fam7, "found_L")}, G {S(fam7, "found_G")}; G not L {S(fam7, "G_not_L")}, L not G {S(fam7, "L_not_G")}, G not I {S(fam7, "G_not_I")}, I not G {S(fam7, "I_not_G")}, G only {S(fam7, "G_only")}')
    pr = {a: S(fam7, 'found_' + a) / max(1, S(fam7, 'found_' + a) + S(fam7, 'outsiders_' + a)) for a in 'ILG'}
    print('outsider genes (not overlapping a member): ' + ', '.join(f'{a} {S(fam7, "outsiders_" + a)} (precision {pr[a]:.3f}; overlapping set aside {S(fam7, "overlapping_" + a)})' for a in 'ILG'))
    print(f'C2 (G - L) / hidden = {(S(fam7, "found_G") - S(fam7, "found_L")) / h:+.3f} (bar +0.05); C3 precision G - L = {pr["G"] - pr["L"]:+.3f} (bar -0.02); C4 G - I = {S(fam7, "found_G") - S(fam7, "found_I"):+d} members (bar 0)')
    print(f'notself (every member but the gene itself): I {S(fam7, "notself_I")}, L {S(fam7, "notself_L")} of {h}')
    for a in 'ILG': print(f'top outsiders {a}: {outs[a].most_common(12)}')
    both = sum(any(x[:3] == y[:3] and x[3] < y[4] and y[3] < x[4] for y in ivs['I']) for x in ivs['G'])
    print('candidates, fold all (called places on no annotated exon; with an assembled transcript): ' + ', '.join(f'{a} {C[a, "places"]} ({C[a, "evidence"]})' for a in 'ILG') + f'; G places that an I place overlaps {both}')

def selftest():
    assert blocks(10, '5M100N7M2D3M') == [(10, 15), (115, 127)] and merged([(5, 9), (1, 3), (2, 6)]) == [(1, 9)]
    genes = {'a': {'contig': 'c', 'tx': {'t1': [(100, 200), (300, 400)], 't2': [(150, 250)]}}, 'b': {'contig': 'c', 'tx': {'t': [(1000, 1100)]}}}
    ix, tot, span = gene_index(genes)
    assert tot == {'a': 250, 'b': 100} and span['a'] == ('c', 100, 400) and ix.cover('c', [(0, 180), (390, 1050)]) == {'a': 90, 'b': 50} and not ix.cover('x', [(0, 9)])
    assert regions([('c', 5000, 6000), ('c', 9500, 9900), ('c', 30000, 30100)], {'c': 31000}) == [('c', 3000, 11900), ('c', 28000, 31000)]
    L = {'1': 100, '2': 100, '3': 100, '4': 100}; P = {'X.a': {'1', '2'}, 'X.b': {'3', '4'}}
    assert walk_called('>1<2', L, P) and walk_called('>1>3', L, P) and not walk_called('>9', L, P)   # half of a from 1, half of b from 3
    best = collections.defaultdict(collections.Counter)
    tally(best, ('L', 'F', 'X'), {'a': 200}, 'X.a'); tally(best, ('L', 'F', 'X'), {'a': 130, 'b': 20}, 'Y.q')
    assert best['L', 'all', 'F', 'X']['a'] == 200 and best['L', 'out', 'F', 'X'] == {'a': 130, 'b': 20} and best['L', 'notself', 'F', 'X']['a'] == 130
    assert found(best['L', 'out', 'F', 'X'], tot) == {'a'}
    print('graph_places selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest(); sys.exit()
    sp = [(l.rstrip('\n').split('\t') + [''])[:4] for l in open(sys.argv[2]) if l.strip() and not l.startswith('#')]
    a = (sp, sys.argv[3], sys.argv[4], sys.argv[5].split(','), sys.argv[6].split(','))
    if sys.argv[1] == 'seqs': seqs(*a)
    else: score(*a, *(int(x) for x in sys.argv[7:8]))
