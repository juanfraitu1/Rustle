#!/usr/bin/env python3
"""components.py GRAPH LOCI.gff3 CLUSTERS.tsv OUT_PREFIX : the homology graph before MCL (`rustle mcl-families --dump-graph`) read two ways as a family table for
`rustle pair-score`: OUT.comp.tsv = connected components (no MCL), OUT.mcl.tsv = the program's MCL clusters. Loci with two or more exons only, as the Family tab."""
import collections, re, sys
G, GFF, CL, OUT = sys.argv[1:]
L = {}; cur = None
for l in open(GFF):
    c = l.rstrip('\n').split('\t')
    if len(c) < 9: continue
    if c[2] == 'gene': cur = f'{c[0]}:{c[3]}-{c[4]}'; L[cur] = (c[0], c[6], [])
    elif c[2] == 'exon': L[cur][2].append((int(c[3]) - 1, int(c[4])))
E = [l.split('\t')[:2] for l in open(G) if l.strip() and l[0] != '#']
E = [e for e in E if ':' in e[0]]; up = {}
def find(x):
    while up.setdefault(x, x) != x: up[x] = up[up[x]]; x = up[x]
    return x
for a, b in E: up[find(a)] = find(b)
def table(path, fam):
    miss = sum(n not in L for n, _ in fam); assert not miss, (path, miss, next(n for n, _ in fam if n not in L))
    with open(path, 'w') as o:
        print('family_id', 'chrom', 'strand', 'exons', sep='\t', file=o)
        for n, f in fam:
            c, s, x = L[n]
            if len(x) > 1: print(f, c, s, ','.join(f'{a}-{b}' for a, b in sorted(x)), sep='\t', file=o)
    z = collections.Counter(f for _, f in fam); return len(z), len(fam), max(z.values())
comp = [(n, find(n)) for n in up]; mcl = []
for l in open(CL):
    c = l.rstrip('\n').split('\t')
    if c[0] != 'cluster_id': mcl.append((f'{c[5]}:{c[6]}-{c[7]}', c[0]))
print('edges', len(E)); print('components', *table(OUT + '.comp.tsv', comp)); print('mcl', *table(OUT + '.mcl.tsv', mcl))
