#!/usr/bin/env python3
"""sirv.py SETS.tsv RUN ARM > sirv.txt: spike-ins (SIRV contigs of the mouse ES library) per tool: found of 60, false; what the others lack of Rustle's."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/../../../lib'); from curve import load
sets, RUN, ARM = sys.argv[1:4]
n, bam, fa, ref, keep, gp, sup, st, iq, fl = next(l for l in open(sets) if l.startswith('es\t')).rstrip('\n').split('\t')[:10]; O = f'{RUN}/other/es'; d = lambda v, x: x if v == '-' else v
sv = lambda p: {k for k in load(p) if k[0].startswith('SIRV')}
T = sv(ref)
A = {'Rustle': sv(f'{RUN}/runs/es/{ARM}/x.final.gtf'), 'StringTie': sv(d(st, f'{O}/st_dn.gtf')), 'IsoQuant': sv(d(iq, f'{O}/iq_dn/x/x.transcript_models.gtf')), 'FLAIR': sv(d(fl, f'{O}/fl_dn.isoforms.gtf'))}
for t, a in A.items(): print(t, 'found', len(a & T), 'of', len(T), 'false', len(a - T), sep='\t')
R = A['Rustle'] & T; print('lack of Rustle', {t: len(R - a) for t, a in A.items()}, 'Rustle alone', len(R - A['StringTie'] - A['IsoQuant'] - A['FLAIR']))
# the spike-ins Rustle lacks, by name, and the tools that report each (the rows typed into build/gen5.py)
import re, collections
ex = collections.defaultdict(list)
for l in open(ref):
    f = l.split('\t')
    if len(f) > 8 and f[2] == 'exon' and f[0].startswith('SIRV'): ex[f[0], f[6], re.search(r'transcript_id "([^"]+)"', f[8]).group(1)].append((int(f[3]), int(f[4])))
for (c, s, t), e in sorted(ex.items(), key=lambda x: x[0][2]):
    e.sort(); k = (c, s, tuple((e[i][1], e[i + 1][0] - 1) for i in range(len(e) - 1)))
    if len(e) > 1 and k not in A['Rustle']: print('missing', t, ', '.join(n for n in ('StringTie', 'IsoQuant', 'FLAIR') if k in A[n]) or 'no tool', sep='\t')
