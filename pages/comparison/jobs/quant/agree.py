#!/usr/bin/env python3
"""agree.py STEM RUSTLE.gtf STRINGTIE.gtf FLAIR.gtf ISOQUANT.gtf: do the tools give one real transcript the same TPM? No known amount is needed.
Per pair of tools, over the spliced transcripts (same introns) both report: shared, within 2-fold, Spearman, quartiles of the ratio -> $PAGES_RUNS/quant/out/agree.STEM.json
TPM: each tool's own amount scaled to one million over all its transcripts (FLAIR: reads per transcript of flair collapse)."""
import sys, os, re, json, glob, itertools, collections
import numpy as np
from scipy.stats import spearmanr
from sim import gtf, chain, key
def amounts(tool, p):
    A = {}
    if tool in ('Rustle', 'StringTie'):
        for l in open(p):
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'transcript': A[re.search(r'transcript_id "([^"]+)"', f[8])[1]] = float(re.search(r' TPM "([^"]+)"', f[8])[1])
        return A
    q = p.replace('.transcript_models.gtf', '.discovered_transcript_tpm.tsv') if tool == 'IsoQuant' else p.replace('.isoforms.gtf', '.isoform.counts.txt')
    if not os.path.exists(q): return None
    for l in open(q):
        f = l.rstrip('\n').split('\t')
        try: A[f[0]] = float(f[1])
        except (ValueError, IndexError): continue
    return {**A, **{k.rsplit('_', 1)[0]: v for k, v in A.items()}} if tool == 'FLAIR' else A
def chains(tool, p):
    A = amounts(tool, p)
    if A is None: return None
    T = gtf(p); miss = sum(t not in A for t in T); assert miss <= .01 * len(T), (tool, 'transcripts without an amount', miss, len(T)); tot = sum(A.get(t, 0) for t in T); C = collections.Counter()
    for t, (c, s, g, e) in T.items():
        if chain(e): C[key(c, s, chain(e))] += A.get(t, 0) / tot * 1e6
    return {k: v for k, v in C.items() if v > 0}
if __name__ == '__main__':
    stem, *P = sys.argv[1:]; C = {t: chains(t, p) for t, p in sorted(zip(('Rustle', 'StringTie', 'FLAIR', 'IsoQuant'), P))}; out = {'chains': {t: len(c) if c else None for t, c in C.items()}, 'pairs': {}}
    for a, b in itertools.combinations(C, 2):
        if C[a] is None or C[b] is None: continue
        k = sorted(C[a].keys() & C[b].keys()); x, y = (np.array([C[t][i] for i in k]) for t in (a, b)); r = y / x
        out['pairs'][f'{a} v {b}'] = dict(shared=len(k), within2x=int(((r <= 2) & (r >= .5)).sum()), within20=int((np.abs(r - 1) <= .2).sum()), SCC=float(spearmanr(x, y).correlation), ratio=[float(q) for q in np.percentile(r, [25, 50, 75])])
    json.dump(out, open(f"{os.environ['PAGES_RUNS']}/quant/out/agree.{stem}.json", 'w'), indent=1)
    for n, v in out['pairs'].items(): print(stem, n, v['shared'], round(v['within2x'] / v['shared'], 3), round(v['within20'] / v['shared'], 3), round(v['SCC'], 3), [round(q, 2) for q in v['ratio']], flush=True)
