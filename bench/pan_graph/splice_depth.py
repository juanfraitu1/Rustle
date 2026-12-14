#!/usr/bin/env python3
"""Row 2317: is a junction one species lacks a splicing difference, or too few reads to see it?

    splice_depth.py build-orth SPECIES.tsv OUT GENE[,GENE...]        one six-species graph per gene (gene_graph.py)
    splice_depth.py build-fam SPECIES.tsv COPY_AGE_OUT OUT FAMILY[,...]   one graph per family, every annotated copy a path
    splice_depth.py units SPECIES.tsv DIR [DIR...] > units.tsv       every junction of a copy A carried to a copy B
    splice_depth.py calibrate units.tsv                              E0 on half of the genes, D1-D3 on the other half
    splice_depth.py families E0 SPECIES.tsv DIR [DIR...] > junctions.tsv   per junction and species: uses / lacks / not judged
    splice_depth.py --selftest
(build: pixi `graph` env, minimap2, samtools on PATH.) SPECIES.tsv as gene_graph.py; the 4th column is the GTF whose
transcripts count (its `reads` attribute is the depth). Graph rule unchanged: junctions by position, graph_compare.Graph.

For a junction j that copy A uses and that is carried to exactly one intron of copy B:
  share   reads of A's transcripts using j / reads of A's transcripts whose span contains the intron
  depth   reads of B's transcripts whose span contains the carried intron
  E       share x depth = the reads B would show on j if it used it as A does
  site    the carried intron has GT / GC .. AG in B's sequence
B is JUDGED at j when site and E >= E0: it USES j or LACKS it; below E0 nothing is said.
`families`: a species USES j when a copy of it does; it LACKS j when none does and a copy is judged with the median
share of the using copies of the other species. A junction PASSES when >= 2 species use it and >= 1 lacks it;
`paralog_specific` = a using species also has a judged copy without it (which copies a species has, not how it splices).
shortcut: one library per species, so a difference is between these libraries; reads of near-identical copies can be
counted at more than one copy; no per-copy orthology inside a family (register 2193)."""
import sys, os, re, hashlib, pickle, statistics, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
GRID = (1, 2, 3, 5, 8, 12, 20, 30)
SISTERS, OTHERS = (('PTR', 'PPA'), ('PPY', 'PAB')), (('PTR', 'PPY'), ('PTR', 'PAB'), ('PPA', 'PPY'), ('PPA', 'PAB'))
sp = lambda c: c.split('.')[0]

def species(table): return [(l.rstrip('\n').split('\t') + [''])[:4] for l in open(table) if l.strip() and not l.startswith('#')]

def reads_of(gtf):                                              # transcript -> reads
    R = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'transcript':
            r = re.search(r'(?:^|; )reads "([0-9.]+)"', f[8]); R[re.search(r'transcript_id "([^"]+)"', f[8]).group(1)] = float(r.group(1)) if r else 1.0
    return R

def frames(d, F):                                               # copy -> contig, strand, start0, end of its locus on the genome
    with open(os.path.join(d, 'frames.tsv'), 'w') as f:
        for c, v in F.items(): f.write(c + '\t' + '\t'.join(str(x) for x in v) + '\n')

def build_orth(table, out, genes):
    import gene_graph
    S = species(table); E = {x[0]: gene_graph.exons_of(x[2], set(genes)) for x in S}; A = {x[0]: gene_graph.assembled(x[3]) for x in S}
    for g in genes:
        if any(len({e[:2] for e in E[x[0]][g]}) != 1 for x in S): print(f'{g}: skipped, not on one contig and strand in every species'); continue
        d = os.path.join(out, g); s = gene_graph.build(d, {x[0]: gene_graph.locus(x[1], E[x[0]][g], A[x[0]]) for x in S})
        frames(d, {x[0]: gene_graph.frame(x[1], E[x[0]][g]) for x in S}); print(g, s, flush=True)

def build_fam(table, cao, out, fams):
    import gene_graph, copy_age
    S = species(table); G = {x[0]: x[1] for x in S}; asm = {x[0]: gene_graph.assembled(x[3]) for x in S}; A = pickle.load(open(os.path.join(cao, 'genes.pkl'), 'rb'))
    for fam in fams:
        loci, F = {}, {}
        for m in copy_age.fasta(os.path.join(cao, fam, 'members.fa')):
            tag, g = m.split('|'); v = A[tag][g]; ex = [(v['contig'], v['strand'], s, e, t) for t, x in v['tx'].items() for s, e in x]
            loci[m.replace('|', '.')] = gene_graph.locus(G[tag], ex, asm[tag]); F[m.replace('|', '.')] = gene_graph.frame(G[tag], ex)
        d = os.path.join(out, fam); s = gene_graph.build(d, loci); frames(d, F); print(fam, len(loci), 'copies', s, flush=True)

class Depth:                                                    # a graph directory with the reads of its transcripts
    def __init__(self, d, R):
        import os, sys; sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))  # the module lives in tools/
        import graph_compare
        self.G = G = graph_compare.Graph(d); T = graph_compare.gtf_tx(os.path.join(d, 'tx.gtf'))
        self.tx = {t: [(R[sp(t)].get(n.split('|', 1)[1], 0.0), ex) for n, ex in T.get(t, {}).items()] for t in G.copies}
        self.use = {t: collections.Counter() for t in G.copies}; self.at = {t: {} for t in G.copies}
        for t in G.copies:
            for r, ex in self.tx[t]:
                for a, b in zip(ex, ex[1:]):
                    if b[0] > a[1]: k = G.key[(t, (a[1], b[0]))]; self.use[t][k] += r; self.at[t].setdefault(k, (a[1], b[0]))
        fr = os.path.join(d, 'frames.tsv'); self.frame = {l.split('\t')[0]: l.rstrip('\n').split('\t')[1:] for l in open(fr)} if os.path.exists(fr) else {}
    def span(self, t, i): return sum(r for r, ex in self.tx[t] if ex[0][0] < i[0] and ex[-1][1] > i[1])
    def share(self, t, k):
        n = self.span(t, self.at[t][k]); return self.use[t][k] / n if n else None
    def carried(self, k, t):                                    # -> (intron on t, site present) or None
        c = self.G.carry_all(k, t)
        return (c[0], self.G.canonical(t, c[0])) if len(c) == 1 else None
    def where(self, t, i):                                      # intron on copy t -> genome coordinates
        if t not in self.frame: return f'{t}:{i[0] + 1}-{i[1]}'
        c, strand, a, b = self.frame[t]; a, b = int(a), int(b); lo, hi = (a + i[0], a + i[1]) if strand == '+' else (b - i[1], b - i[0])
        return f'{c}:{lo + 1}-{hi}:{strand}'

def units(table, dirs):
    R = {x[0]: reads_of(x[3]) for x in species(table)}
    print('graph\tjunction\tcopy\tother\tshare\tuse_reads\tdepth\texpected\tsite\tother_uses')
    for d in dirs:
        D = Depth(d, R); name = os.path.basename(d.rstrip('/'))
        for a in D.G.copies:
            for n, k in enumerate(sorted(D.use[a], key=str)):
                s = D.share(a, k)
                if not s: continue
                for b in D.G.copies:
                    c = D.carried(k, b) if b != a else None
                    if c: dp = D.span(b, c[0]); print(name, f'{a}:{D.at[a][k][0] + 1}-{D.at[a][k][1]}', a, b, f'{s:.4f}', f'{D.use[a][k]:g}', f'{dp:g}', f'{s * dp:.3f}', int(c[1]), int(k in D.G.junc[b]), sep='\t')

half = lambda g: int(hashlib.md5(g.encode()).hexdigest()[-1], 16) % 2    # 0 = calibration, 1 = test

def pick(rows, floor=0.95):                                     # rows: (expected, uses) -> E0
    for e0 in GRID:
        j = [u for e, u in rows if e >= e0]
        if j and sum(j) / len(j) >= floor: return e0
    return GRID[-1]

def calibrate(path):
    U = [l.rstrip('\n').split('\t') for l in list(open(path))[1:]]; U = [(u[0], float(u[7]), int(u[9])) for u in U if u[8] == '1']
    cal = [(e, u) for g, e, u in U if half(g) == 0]; test = [(e, u) for g, e, u in U if half(g) == 1]
    sh = lambda r: f'{sum(u for _, u in r)} / {len(r)} = {sum(u for _, u in r) / len(r):.3f}' if r else '0 / 0'
    print(f'units with the site present: calibration {len(cal)} ({len({g for g, _, _ in U if half(g) == 0})} genes), test {len(test)} ({len({g for g, _, _ in U if half(g) == 1})} genes)')
    for e0 in GRID: print(f'  calibration, E >= {e0}: other uses {sh([r for r in cal if r[0] >= e0])}')
    e0 = pick(cal); ju = [r for r in test if r[0] >= e0]; lo = [r for r in test if r[0] < e0]
    print(f'E0 = {e0}'); print('D1 agreement of judged test units', sh(ju)); print(f'D2 judged share {len(ju)} / {len(test)} = {len(ju) / max(1, len(test)):.3f}'); print('D3 agreement below E0', sh(lo))
    for e in GRID: print(f'  test, E >= {e}: other uses {sh([r for r in test if r[0] >= e])}')
    return e0

def family_rows(D, e0):                                         # -> [(key, {species: U / L / -}, paralog_specific, raw differences, {species: where})]
    G = D.G; out = []
    for k in sorted({k for t in G.copies for k in D.use[t]}, key=str):
        users = {t: D.share(t, k) for t in G.copies if D.use[t][k] > 0 and D.share(t, k)}
        if not users: continue
        state, where, raw, para = {}, {}, 0, False
        for x in sorted({sp(t) for t in G.copies}):
            mine = [t for t in users if sp(t) == x]; rest = [s for t, s in users.items() if sp(t) != x]
            cand = [(t, D.carried(k, t)) for t in G.copies if sp(t) == x and t not in users]; cand = [(t, c[0]) for t, c in cand if c and c[1]]
            judged = [(t, i) for t, i in cand if rest and statistics.median(rest) * D.span(t, i) >= e0]
            if mine:
                state[x] = 'U'; t = max(mine, key=lambda t: D.use[t][k]); where[x] = f'{t}@{D.where(t, D.at[t][k])}'
                para = para or any(statistics.median(users.values()) * D.span(t, i) >= e0 for t, i in cand)
            else:
                raw += bool(cand); state[x] = 'L' if judged else '-'
                if judged: t, i = max(judged, key=lambda v: D.span(*v)); where[x] = f'{t}@{D.where(t, i)}'
        out.append((k, state, para, raw, where))
    return out

def agreement(states, pairs):                                   # [{species: state}] -> (same, both judged)
    both = [(s[a], s[b]) for s in states for a, b in pairs if s.get(a, '-') != '-' and s.get(b, '-') != '-']
    return sum(x == y for x, y in both), len(both)

def families(e0, table, dirs):
    R = {x[0]: reads_of(x[3]) for x in species(table)}; tags = [x[0] for x in species(table)]
    print('family\tjunction\t' + '\t'.join(tags) + '\tpasses\tparalog_specific\twhere')
    for d in dirs:
        D = Depth(d, R); name = os.path.basename(d.rstrip('/')); rows = family_rows(D, e0); st = [r[1] for r in rows]
        for n, (k, state, para, raw, where) in enumerate(rows):
            ok = sum(v == 'U' for v in state.values()) >= 2 and 'L' in state.values()
            print(name, f'j{n + 1}', *[state.get(t, '.') for t in tags], int(ok), int(ok and para), ' '.join(f'{x}={w}' for x, w in where.items()), sep='\t')
        ps = [r for r in rows if sum(v == 'U' for v in r[1].values()) >= 2 and 'L' in r[1].values()]
        rawd = sum(r[3] for r in rows); lacks = sum(v == 'L' for r in rows for v in r[1].values()); s, o = agreement(st, SISTERS), agreement(st, OTHERS)
        print(f'# {name}\tcopies {len(D.G.copies)}\tjunctions {len(rows)}\tpass {len(ps)}\tpass_not_paralog_specific {sum(not r[2] for r in ps)}\traw_differences {rawd}\tjudged_lacks {lacks}'
              f'\tsisters_same {s[0]}\tsisters_both {s[1]}\tothers_same {o[0]}\tothers_both {o[1]}')

def selftest():
    import tempfile, random, gene_graph
    assert pick([(1, 0), (2, 1), (2, 0), (6, 1), (9, 1)]) == 3 and pick([(1, 0)]) == 30 and pick([(1, 1)] * 20) == 1 and half('A') in (0, 1)
    assert agreement([{'PTR': 'U', 'PPA': 'U', 'PPY': 'L', 'PAB': '-'}, {'PTR': 'U', 'PPA': 'L'}], SISTERS) == (1, 2)
    random.seed(7); r = lambda n: ''.join(random.choice('ACGT') for _ in range(n))
    mut = lambda s, k: ''.join(random.choice('ACGT') if random.random() < k else c for c in s)
    e1, i1, e2, i2, e3 = r(300), 'GT' + r(696) + 'AG', r(250), 'GT' + r(896) + 'AG', r(400)
    A = e1 + i1 + e2 + i2 + e3; a = [(0, 300), (1000, 1250), (2150, 2550)]
    with tempfile.TemporaryDirectory() as d:
        for tag in ('PTR', 'PPA', 'PPY'): open(os.path.join(d, tag + '.gtf'), 'w').write(''.join(f'c\tx\ttranscript\t1\t9\t.\t+\t.\ttranscript_id "{t}"; reads "{n}";\n' for t, n in (('full', 30), ('skip', 10), ('low', 2))))
        tab = os.path.join(d, 's.tsv'); open(tab, 'w').write(''.join(f'{t}\t-\t-\t{d}/{t}.gtf\n' for t in ('PTR', 'PPA', 'PPY')))
        g = os.path.join(d, 'g'); loci = {'PTR': (A, {'full': a, 'skip': [a[0], a[2]]}), 'PPA': (mut(e1, .02) + i1 + mut(e2, .02) + i2 + mut(e3, .02), {'full': a}),
                                          'PPY': (mut(e1, .02) + i1 + mut(e2, .02) + i2 + mut(e3, .02), {'low': a})}
        gene_graph.build(g, loci); frames(g, {t: ('c', '+', 100, 100 + len(A)) for t in loci})
        R = {t: reads_of(f'{d}/{t}.gtf') for t in loci}; D = Depth(g, R); k = next(k for k in D.use['PTR'] if D.at['PTR'][k] == (300, 2150))
        assert D.share('PTR', k) == 0.25 and D.carried(k, 'PPA') == ((300, 2150), True) and D.span('PPA', (300, 2150)) == 30 and D.where('PPA', (300, 2150)) == 'c:401-2250:+'
        rows = {r[0]: r for r in family_rows(D, 5)}       # the skip junction: bonobo is judged (0.25 x 30 = 7.5) and lacks it, the orangutan (0.25 x 2) is not judged
        assert rows[k][1] == {'PTR': 'U', 'PPA': 'L', 'PPY': '-'} and rows[k][3] == 2, rows[k]
        assert sum(1 for r in rows.values() if set(r[1].values()) == {'U'}) == 2
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a[0] == 'build-orth': build_orth(a[1], a[2], a[3].split(','))
    elif a[0] == 'build-fam': build_fam(a[1], a[2], a[3], a[4].split(','))
    elif a[0] == 'units': units(a[1], a[2:])
    elif a[0] == 'calibrate': calibrate(a[1])
    elif a[0] == 'families': families(float(a[1]), a[2], a[3:])
    else: sys.exit(__doc__)
