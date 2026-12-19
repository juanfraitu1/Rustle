#!/usr/bin/env python3
"""Tables for RESULT.md from pairs.tsv (PREREG D1-D5). Plain python: the pixi env has no pandas."""
import sys, csv, collections, statistics as st
d = list(csv.DictReader(open(sys.argv[1] if len(sys.argv) > 1 else 'pairs.tsv'), delimiter='\t'))
C = ['long', 'gene', 'exon', 'partial', 'none']
fl = lambda r, k: float(r[k]) if r[k] else 0.0
by = collections.defaultdict(list)
for r in d:
    by[r['rel']].append(r)
med = lambda v: round(st.median(v), 1) if v else 'NA'
print('rel\tn\t' + '\t'.join(C) + '\tsedef\tlong_any*\tdiag_med\tidy_med\t| aligned only: long gene exon partial')
for rel, v in sorted(by.items()):
    n = len(v); al = [r for r in v if r['cls'] != 'none']
    sh = [sum(r['cls'] == c for r in v) / n for c in C]
    la = sum(max(fl(r, k) for k in ('fl', 'fr', 'bl', 'br')) >= 0.5 for r in v) / n
    print(rel, n, *(f'{x:.3f}' for x in sh), f"{sum(int(r['sedef']) for r in v) / n:.3f}", f'{la:.3f}',
          med([int(r['diag']) for r in al]), med([float(r['idy']) for r in al]), '|',
          *(f"{sum(r['cls'] == c for r in al) / max(1, len(al)):.3f}" for c in C[:4]), sep='\t')
print('* post hoc: flank 0-5 kb of EITHER gene covered >= 50 %\n\nSEDEF-joined share by diagonal class, and diagonal length (bp) p10 / p50 / p90:')
for c in C:
    v = [r for r in d if r['cls'] == c]
    q = sorted(int(r['diag']) for r in v)
    print(c, len(v), f"{sum(int(r['sedef']) for r in v) / max(1, len(v)):.3f}", *(q[int(len(q) * p)] for p in (.1, .5, .9)) if q else '', sep='\t')
