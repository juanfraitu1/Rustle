#!/usr/bin/env python3
"""row 2070: candidate pairs from member_discovery's table -> PREFIX.cand.loci (one locus per line), PREFIX.cand.pairs;
filter an all-vs-all PAF to those pairs: cand.py filter PREFIX PAF > OUT"""
import sys
if sys.argv[1] == 'pairs':
    pre, tsv = sys.argv[2:4]; P = set()
    for l in list(open(tsv))[1:]:
        f = l.rstrip('\n').split('\t')
        if f[10] != '.' and f[10] != f[5]: P.add(tuple(sorted((f[5], f[10]))))
    open(pre + '.cand.pairs', 'w').write(''.join(f'{a}\t{b}\n' for a, b in sorted(P)))
    open(pre + '.cand.loci', 'w').write(''.join(f'{g}\n' for g in sorted({x for p in P for x in p})))
    print(f'candidate pairs {len(P)}', file=sys.stderr)
else:
    pre, paf = sys.argv[2:4]; P = {tuple(l.split()) for l in open(pre + '.cand.pairs')}
    for l in open(paf):
        f = l.split('\t', 6)
        if tuple(sorted((f[0], f[5]))) in P: sys.stdout.write(l)
