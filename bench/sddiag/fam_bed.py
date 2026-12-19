#!/usr/bin/env python3
"""RNA-family run -> the three tables sddiag.py reads (genes.tsv, annot.full.gtf, relations.tsv). usage: fam_bed.py RUN_PREFIX OUTDIR [--random]
--random: control, each pair keeps locus a and takes a locus of ANOTHER family in place of b (seed 0)."""
import sys, os, collections, hashlib, itertools, random
pre, out = sys.argv[1:3]; RAND = '--random' in sys.argv; rng = random.Random(0); os.makedirs(out, exist_ok=True)
loci = collections.defaultdict(list); exons = collections.defaultdict(list); info = {}
for l in open(pre + '.fam.loci.gff3'):
    f = l.rstrip('\n').split('\t')
    if len(f) < 9: continue
    if f[2] == 'gene':
        g = f[8].split('Name=')[1].split(';')[0]; info[g] = (f[0], int(f[3]), int(f[4]), f[6]); loci[f[0]].append((int(f[3]), int(f[4]), g))
    elif f[2] == 'exon':
        exons[f[8].split('gene=')[1].split(';')[0]].append((f[0], f[3], f[4], f[6]))
fam = collections.defaultdict(set); miss = 0
for i, l in enumerate(open(pre + '.fam.clusters.tsv')):
    f = l.split('\t')
    if not i: continue
    c, s, e = f[5], int(f[6]), int(f[7])
    best = max(loci[c], key=lambda x: min(e, x[1]) - max(s, x[0] - 1), default=None)   # locus with the largest overlap
    if best and min(e, best[1]) - max(s, best[0] - 1) > 0: fam[f[0]].add(best[2])
    else: miss += 1
with open(out + '/genes.tsv', 'w') as fh:
    print(*'gene name biotype gencode_biotype entrez hgnc_group chrom start end strand transcripts panel'.split(), sep='\t', file=fh)
    for g, (c, s, e, st) in info.items(): print(g, g, 'locus', 'NA', '', '', c, s, e, st, 1, 'none', sep='\t', file=fh)
with open(out + '/annot.full.gtf', 'w') as fh:
    for g, v in exons.items():
        for c, s, e, st in v: print(c, 'rustle', 'exon', s, e, '.', st, '.', f'gene_id "{g}";', sep='\t', file=fh)
n = 0
with open(out + '/relations.tsv', 'w') as fh, open(out + '/pair_family.tsv', 'w') as pf:
    print('gene_a', 'gene_b', 'relation', sep='\t', file=fh)
    for k, m in fam.items():
        ps = sorted(itertools.combinations(sorted(m), 2), key=lambda p: hashlib.md5(f'{p[0]}|{p[1]}'.encode()).hexdigest())[:60]
        if RAND:
            other = sorted(g for kk, mm in fam.items() if kk != k for g in mm)
            ps = [(a, rng.choice(other)) for a, _ in ps]
        for a, b in ps: print(a, b, 'fam', sep='\t', file=fh); print(a, b, k, len(m), sep='\t', file=pf); n += 1
print(f'families {len(fam)} members {sum(map(len, fam.values()))} unmatched cluster rows {miss} pairs {n}')
