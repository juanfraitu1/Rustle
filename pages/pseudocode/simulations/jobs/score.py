#!/usr/bin/env python3
"""score.py SETS.tsv RUN ARM > scores.tsv: distinct multi-exon intron chains per tool against the truth (curve.load), per dataset:
set, tool, reported, correct, precision, recall, truth chains; then `set union N` = correct chains found by any of the four tools.
Run under Slurm or one at a time: it reads every GTF of six datasets (minutes, a few GB)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/../../../lib'); from curve import load
sets, RUN, ARM = sys.argv[1:4]
for l in open(sets):
    if l.startswith('#') or not l.strip(): continue
    n, bam, fa, tr, keep, gp, sup, st, iq, fl = l.rstrip('\n').split('\t')[:10]; O = f'{RUN}/other/{n}'; d = lambda v, x: x if v == '-' else v
    sel = lambda c: {k for k in c if keep == '-' or k[0].startswith(keep)}
    T = sel(load(tr))
    arms = {'Rustle': f'{RUN}/runs/{n}/{ARM}/x.final.gtf', 'StringTie': d(st, f'{O}/st_dn.gtf'), 'IsoQuant': d(iq, f'{O}/iq_dn/x/x.transcript_models.gtf'), 'FLAIR': d(fl, f'{O}/fl_dn.isoforms.gtf')}
    U = set()
    for a, p in arms.items():
        if not os.path.exists(p): print(n, a, 'MISSING', p, sep='\t'); continue
        C = sel(load(p)); c = len(C & T); U |= C & T
        print(n, a, len(C), c, f'{c / max(1, len(C)):.4f}', f'{c / len(T):.4f}', len(T), sep='\t')
    print(n, 'union', len(U), sep='\t')
