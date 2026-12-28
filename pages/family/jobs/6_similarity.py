#!/usr/bin/env python3
"""6_similarity.py CHK_DIR RUNS_DIR OUT.json : tables/similarity.json, how similar the candidate members are to their closest match (attributes family_* of the added transcripts).
CHK_DIR/SAMPLE.gtf = default step, twelve libraries (row 2663); RUNS_DIR/{a1,hg,or,kb}/dna/x.family_members.gtf = family-wise assembly.
bands: DNA identity >= 0.99, 0.95-0.99, 0.90-0.95, < 0.90 where at least half of the candidate member aligns; last = no such alignment."""
import glob, json, os, re, statistics, sys
C, R, OUT = sys.argv[1:]; S4 = dict(a1='A119b', hg='HG002_kinnex.t2t', kb='GGO_KB3781_fib_mm'); S4['or'] = 'OR6737'
def one(p):
    b = [0] * 5; D = []; P = []
    for l in open(p):
        if '\ttranscript\t' not in l: continue
        d, a, q = (float(m[1]) if (m := re.search(k + r' "([\d.]+)"', l)) else None for k in ('family_dna_identity', 'family_dna_aligned', 'family_protein_identity'))
        assert d is not None or q is not None, l
        if q is not None: P.append(q)
        if d is not None and a >= .5: D.append(d); b[0 if d >= .99 else 1 if d >= .95 else 2 if d >= .9 else 3] += 1
        else: b[4] += 1
    med = lambda v: round(statistics.median(v), 3) if v else None
    return dict(n=sum(b), bands=b, dna=med(D), protein_n=len(P), protein=med(P))
O = dict(default={os.path.basename(p)[:-4]: one(p) for p in sorted(glob.glob(f'{C}/*.gtf'))}, dna={n: one(f'{R}/{k}/dna/x.family_members.gtf') for k, n in S4.items()})
assert len(O['default']) == 12; json.dump(O, open(OUT, 'w'), indent=0)
for k, v in O.items():
    for n, x in v.items(): print(k, n, x)
