#!/usr/bin/env python3
"""score.py [SET...] > one table per set (see HOWTO: split into tables/score.SET.txt). Environment: PAGE_RUN PAGE_CODE DATA REFSEQ, PAGE_SETS (default sets.tsv beside this script). Row 2222. Distinct multi-exon intron chains of x.final.gtf per arm against the truth (curve.load, as row 1880):
reported, correct, precision; for one-off arms the decision's effect = base against the arm (wrong removed, correct lost)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/../../../lib'); from curve import load
D = os.environ['PAGE_RUN'] + '/rules'
OFF = 'floor1 dup0 gate_off snap_off jratio0 frac0 share0 ism0 ret0 tss_off trunc5_off sub_off cs_off ext_on frac_resc0 end_resc0 oneread0 fam0 longi0 endx0 frac2 own0 own3 shadow0 primed_end0'.split(); LAD = [f'L{i}' for i in range(8)] + ['csr', 'resc_off', 'base']
# RUSTLE_FINAL_SUBCHAIN=off writes no final.gtf: the ladder arms (final layers off) are read from x.gtf; sub_off cannot be scored as set up.
gtf = lambda n, a: f'{D}/{n}/{a}/x.final.gtf' if os.path.exists(f'{D}/{n}/{a}/x.final.gtf') else f'{D}/{n}/{a}/x.gtf'
for l in open(os.environ.get('PAGE_SETS') or os.path.join(os.path.dirname(os.path.abspath(__file__)), 'sets.tsv')):
    if l.startswith('#'): continue
    n, grp, bam, fa, tr, keep = os.path.expandvars(l.rstrip('\n')).split('\t')[:6]
    if n not in (sys.argv[1:] or 'dme mmu dre es heart OR6737'.split()): continue
    sel = lambda d: {k for k in d if keep == '-' or k[0].startswith(keep)}
    T = sel(load(tr)); C = {a: sel(load(gtf(n, a))) for a in OFF + LAD if a != 'sub_off' and os.path.exists(gtf(n, a))}
    if 'base' not in C: print(n, 'no base'); continue
    B = C['base']; bp = len(B & T) / len(B)
    print(f'## {n}\ttruth {len(T)}\nbase\t{len(B)}\t{len(B & T)}\t{bp:.4f}')
    print('arm\treported\tcorrect\tprecision\tprecision the decision adds\twrong it removes\tcorrect it loses\tcorrect it gains\tshare of correct it costs')
    for a in OFF:
        if a not in C: print(a, 'MISSING', sep='\t'); continue
        A = C[a]; p = len(A & T) / len(A); lost = (A & T) - B; gain = (B & T) - A; wr = (A - T) - B; wa = (B - T) - A
        assert len(A & T) - len(lost) + len(gain) == len(B & T)
        print(a, len(A), len(A & T), f'{p:.4f}', f'{bp - p:+.4f}', len(wr) - len(wa), len(lost), len(gain), f'{(len(lost) - len(gain)) / len(A & T):.4f}', sep='\t')
    print('ladder\treported\tcorrect\tprecision\trecall')
    for a in LAD:
        if a in C: print(a, len(C[a]), len(C[a] & T), f'{len(C[a] & T) / len(C[a]):.4f}', f'{len(C[a] & T) / len(T):.4f}', sep='\t')
