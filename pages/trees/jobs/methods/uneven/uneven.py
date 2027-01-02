#!/usr/bin/env python3
"""Site and gene counts of human+gorilla v chimpanzee+gorilla.  uneven.py sites ALN_DIR ANCHOR.gtf OUT.tsv | uneven.py selftest"""
import sys, os, re, glob
from multiprocessing import Pool
import numpy as np
T = ['HSA', 'PTR', 'PPA', 'GGO', 'PPY', 'PAB']; K = ['tv', 'ts', 'cpg']
LUT = np.zeros(256, np.uint8)
for i, c in enumerate('ACGT', 1): LUT[ord(c)] = LUT[ord(c.lower())] = i
def read(p):
    d, k = {}, None
    for l in open(p):
        if l[0] == '>': k = l[1:].split()[0]; d[k] = []
        else: d[k].append(l.strip())
    return {k: ''.join(v) for k, v in d.items()}
def count(a, chimp='PTR'):
    m = {t: LUT[np.frombuffer(a[t].encode(), np.uint8)] for t in T}; h, c, g, o = m['HSA'], m[chimp], m['GGO'], m['PPY']
    ok = (o > 0) & (m['PAB'] == o) & (h > 0) & (c > 0) & (g > 0); cpg = np.zeros(len(o), bool)
    for s in (h, c, g, o):
        q = np.flatnonzero(s > 0); b = s[q]; i = np.flatnonzero((b[:-1] == 2) & (b[1:] == 3)); cpg[q[i]] = True; cpg[q[i + 1]] = True   # neighbours skip gaps
    r = []
    for x, y, z in ((h, c, g), (h, g, c), (c, g, h)):
        s = ok & (x == y) & (x != o) & (z == o); ts = s & (np.abs(x.astype(int) - o) == 2)      # A-G and C-T differ by 2
        r += [int((s & ~ts).sum()), int((ts & ~cpg).sum()), int((ts & cpg).sum())]
    return r
def one(p):
    a = read(p); return [os.path.basename(p)[:-4]] + count(a) + count(a, 'PPA')
if __name__ == '__main__' and sys.argv[1] == 'selftest':
    #    col: 0 CG transition in h,g   2 transversion c,g   4 A-G transition h,c
    a = dict(HSA='TGATG', PTR='CGCTG', PPA='CGCTG', GGO='TGCTA', PPY='CGATA', PAB='CGATA'); assert count(a) == [0, 1, 0, 0, 0, 1, 1, 0, 0], count(a); print('ok'); sys.exit()
if __name__ == '__main__':
    d, gtf, out = sys.argv[2:5]; pos = {}
    for l in open(gtf):
        if '\ttranscript\t' in l: c = l.split('\t'); pos[re.search('transcript_id "([^"]+)"', l).group(1)] = (c[0], c[3], c[4])
    with Pool() as p: R = p.map(one, sorted(glob.glob(d + '/*.aln')), chunksize=50)
    with open(out, 'w') as f:
        print('gene', 'chrom', 'start', 'end', *[f'{s}{p}_{k}' for s in ('', 'ppa_') for p in ('HC', 'HG', 'CG') for k in K], sep='\t', file=f)
        for r in R: print(r[0], *pos[r[0]], *r[1:], sep='\t', file=f)
