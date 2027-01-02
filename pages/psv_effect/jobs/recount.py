#!/usr/bin/env python3
"""recount.py R2611_DIR BAM TRUTH: real reads of known origin, primary against the next best place on another gene of the table, PSVs counted without exon models:
read bases that match (=) at one alignment and mismatch (X) at the other. Prints reads a 'move to the copy with more matching PSV bases' rule would move to / away from the true copy."""
import collections, sys, zlib
import numpy as np, pysam
from multiprocessing import Pool
D, BAM, TR = sys.argv[1:]; sys.path.insert(0, D); import panel_psv as Q
T = Q.Table(f'{D}/table.tsv'); truth = dict(l.rstrip('\n').split('\t')[:2] for l in open(TR)); N = 12
name = {l.split('\t')[0]: l.split('\t')[2] for l in open(f'{D}/genes.tsv')}; old = {l.split('\t')[0]: l.rstrip('\n').split('\t') for l in open(f'{D}/REAL.tsv')}
def eq(r, n):
    v = np.full(n, -1); q = 0
    for op, k in r.cigartuples:
        if op in (7, 8): v[q:q + k] = op == 7
        if op in (1, 4, 5, 7, 8): q += k
    return v[::-1] if r.is_reverse else v
def work(part):
    c = collections.Counter(); cur, v, go = None, [], 0
    def done():
        p = next((r for r in v if not r.is_secondary), None); o = old.get(cur)
        if p is None or o is None or o[4] == '.' or not (o[5] == 'lt0.98' or o[5][0] in '01'): return
        A, B, t, lead = o[3], o[4], o[2], int(o[6]); best = None       # A, B: primary's and rival's gene, chosen in row 2611
        for r in v:
            if r is not p and (best is None or r.get_tag('ms') > best.get_tag('ms')) and r.reference_name == T.g[B]['chrom'] and T.gene(r.reference_name, r.get_blocks()) == B: best = r
        if best is None: c['rival not found'] += 1; return
        n = p.query_length; x, y = eq(p, n), eq(best, n); w = int(((x == 1) & (y == 0)).sum() - ((x == 0) & (y == 1)).sum()); okP, okR = int(o[12]), int(o[13]); z = 'tied' if lead == 0 else 'untied'
        if o[5][0] in '01' and float(o[5]) >= .995: c['>= 0.995', z, 'n'] += 1; c['>= 0.995', z, 'wrong'] += not okP; c['>= 0.995', z, 'to'] += w < 0 and not okP and okR; c['>= 0.995', z, 'away'] += w < 0 and okP and not okR
        c[z, 'n'] += 1; c[z, 'wrong'] += not okP
        if w < 0: c[z, 'to'] += (not okP and okR); c[z, 'away'] += (okP and not okR); c['gene', z, 'to' if okR and not okP else 'away' if okP and not okR else 'neither', name[A] + '>' + name[B]] += 1
    for r in pysam.AlignmentFile(BAM, check_sq=False):
        if r.query_name != cur:
            if v: done()
            cur, v = r.query_name, []; go = cur in old and zlib.crc32(cur.encode()) % N == part
        if go and not r.is_supplementary and not r.is_unmapped: v.append(r)
    if v: done()
    return c
with Pool(N) as p: c = sum(p.imap(work, range(N)), collections.Counter())
for k, n in sorted(c.items(), key=lambda x: -x[1]): print(n, k)
