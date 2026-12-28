#!/usr/bin/env python3
"""4_after.py SCORE_DIR OUT.json (bins: only genes with a primary read that covers half of the gene or more; user, 28 Dec 2026): tables/after.json, family-wise assembly after MCL (RUSTLE_FAMILY_MEMBERS=dna) in four libraries.
SCORE_DIR/SAMPLE/{ledger.tsv,effect.json,base.score,after.score}; ledger arms off (no step), dna, on (the default step) and the other tools."""
import csv, json, sys
D, OUT = sys.argv[1:]; BINS = ((1, 2), (3, 4), (5, 9), (10, 19), (20, 10 ** 9)); S = {}
def pairs(p):
    L = [l.rstrip('\n').split('\t') for l in open(p) if '\t' in l and l[0] != '#']; r = dict(zip(L[0], L[1])); hit, false = int(r['hit']), int(r['false'])
    return dict(hit=hit, false=false, precision=float(r['precision']), recall=float(r['recall']))
for n in ('A119b', 'HG002_kinnex.t2t', 'OR6737', 'GGO_KB3781_fib_mm'):
    R = [r for r in csv.DictReader(open(f'{D}/{n}/ledger.tsv'), delimiter='\t') if int(r['exons']) > 1]; f = lambda r, a: r[a][0] in 'Fc'
    assert not any(f(r, 'off') and not f(r, 'dna') for r in R), 'the step lost a gene'
    arms = dict(**{a: (lambda r, a=a: f(r, a)) for a in ('off', 'dna', 'on', 'FLAIR', 'IsoQuant', 'StringTie')})
    S[n] = dict(effect=json.load(open(f'{D}/{n}/effect.json')), before=pairs(f'{D}/{n}/base.score'), after=pairs(f'{D}/{n}/after.score'),
                bins=[dict(genes=len(q), **{a: sum(map(g, q)) for a, g in arms.items()}) for lo, hi in BINS for q in [[r for r in R if lo <= int(r['full']) <= hi]]])
json.dump(S, open(OUT, 'w'), indent=0)
