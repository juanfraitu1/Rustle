#!/usr/bin/env python3
"""Class of a pair from another source against its nucmer class. usage: agree.py NUCMER.tsv OTHER.tsv"""
import sys, csv, collections
rd = lambda p: {(r['a'], r['b']): r for r in csv.DictReader(open(p), delimiter='\t')}
n, o = rd(sys.argv[1]), rd(sys.argv[2]); ks = [k for k in n if k in o]
C = ['long', 'gene', 'exon', 'partial', 'none', 'skip_te', 'skip_overlap']
t = collections.Counter((n[k]['cls'], o[k]['cls']) for k in ks)
print(f'pairs in both {len(ks)} (nucmer {len(n)}, other {len(o)})\nnucmer class (rows) x other (columns)\n\t' + '\t'.join(C))
for a in C:
    if any(t[a, b] for b in C): print(a, *(t[a, b] for b in C), sep='\t')
lab = lambda c: 'sd_borne' if c == 'long' else 'no_unique_match' if c in ('none', 'skip_te') else 'own_diagonal'
print(f"long v not-long agreement {sum((n[k]['cls'] == 'long') == (o[k]['cls'] == 'long') for k in ks) / len(ks):.3f}")
print(f"same class {sum(n[k]['cls'] == o[k]['cls'] for k in ks) / len(ks):.3f}; same link label (3 kinds) {sum(lab(n[k]['cls']) == lab(o[k]['cls']) for k in ks) / len(ks):.3f}")
e = [k for k in ks if n[k]['cls'] == 'exon']
if e: print(f"nucmer exon pairs called exon or gene {sum(o[k]['cls'] in ('exon', 'gene') for k in e) / len(e):.3f} (n={len(e)})")
l = [k for k in ks if n[k]['cls'] == 'long']
if l: print(f"nucmer long pairs called long {sum(o[k]['cls'] == 'long' for k in l) / len(l):.3f} (n={len(l)})")
