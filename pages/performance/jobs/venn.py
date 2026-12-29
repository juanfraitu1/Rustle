#!/usr/bin/env python3
"""venn.py LOG_DIR > tables/venn.tsv: spliced transcripts (same contig, strand and introns = the same one) by the set of tools that report them.
LOG_DIR = the per-transcript log of bench/improvement_log, made from the runs of this tab. Columns: dataset, view (p, m, g as on the page),
tools (1 Rustle + 2 StringTie + 4 FLAIR + 8 IsoQuant), reported, of these in the annotation (simulated reads: among the planted ones).
The simulated human and ape sets leave out the mitochondrial contig, as the counts of the page do (comparison/jobs/quant/score.py)."""
import collections, csv, glob, gzip, multiprocessing as mp, os, sys
T = ('Rustle', 'StringTie', 'FLAIR', 'IsoQuant'); V = dict(p='primary', m='secondary', g='annotation')
def one(p):
    n = collections.Counter(); r = csv.reader(gzip.open(p, 'rt'), delimiter='\t'); h = next(r); k = h.index('class')
    # StringTie has no switch for secondary alignments: its one run stands in both views, as on the page
    at = {v: c for v, w in V.items() for c in [[next((h.index(f'{t}.{x}') for x in ((w, 'primary') if t == 'StringTie' and v == 'm' else (w,)) if f'{t}.{x}' in h), None) for t in T]] if None not in c}
    d, s = os.path.split(p); s = s.split('.chains')[0]; fa = next(l.split('\t')[3] for l in open(f'{d}/sets.tsv') if l.split('\t')[0] == s)
    MT = {f[0] for f in (l.split('\t') for l in open(fa + '.fai')) if 14000 < int(f[1]) < 19000} if s.startswith('sim_') else ()
    for f in r:
        if f[0] in MT: continue
        for v, c in at.items():
            m = sum(1 << i for i, j in enumerate(c) if f[j] == '1')
            if m: n[v, m, 0] += 1; n[v, m, 1] += f[k] == 'true'
    return s, n, list(at)
if __name__ == '__main__':
    print('# dataset\tview\ttools\treported\tcorrect')
    with mp.Pool(12) as P:
        for s, n, vs in P.imap(one, sorted(glob.glob(f'{sys.argv[1]}/*.chains.tsv.gz')), 1):
            for v in vs:
                for m in range(1, 16): print(s, v, m, n[v, m, 0], n[v, m, 1], sep='\t')
