#!/usr/bin/env python3
"""sirv.py SETS.tsv RUN ARM > sirv.txt: spike-ins (SIRV contigs of the mouse ES library) per tool: found of 60, false; what the others lack of Rustle's."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from curve import load
sets, RUN, ARM = sys.argv[1:4]
n, bam, fa, ref, keep, gp, sup, st, iq, fl = next(l for l in open(sets) if l.startswith('es\t')).rstrip('\n').split('\t')[:10]; O = f'{RUN}/other/es'; d = lambda v, x: x if v == '-' else v
sv = lambda p: {k for k in load(p) if k[0].startswith('SIRV')}
T = sv(ref)
A = {'Rustle': sv(f'{RUN}/runs/es/{ARM}/x.final.gtf'), 'StringTie': sv(d(st, f'{O}/st_dn.gtf')), 'IsoQuant': sv(d(iq, f'{O}/iq_dn/x/x.transcript_models.gtf')), 'FLAIR': sv(d(fl, f'{O}/fl_dn.isoforms.gtf'))}
for t, a in A.items(): print(t, 'found', len(a & T), 'of', len(T), 'false', len(a - T), sep='\t')
R = A['Rustle'] & T; print('lack of Rustle', {t: len(R - a) for t, a in A.items()}, 'Rustle alone', len(R - A['StringTie'] - A['IsoQuant'] - A['FLAIR']))
