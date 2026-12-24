#!/usr/bin/env python3
"""score_single.py SET RUN_DIR TRUTH.gtf[.gz] KEEP: SET, arm, single-exon models, of them on an annotated single-exon transcript
(same strand, overlap at least half of both), annotated ones found (several models on one gene count once) for every arm of RUN_DIR (arms.sbatch) that has x.final.gtf. KEEP = contig prefix, - = all."""
import bisect, collections, glob, gzip, os, sys
BIN = 10000
def singles(p, keep):
    n, at = collections.Counter(), {}
    for l in (gzip.open if p.endswith('.gz') else open)(p, 'rt'):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon' and (keep == '-' or f[0].startswith(keep)):
            k = f[0], f[6], f[8].split('transcript_id "')[1].split('"')[0]; n[k] += 1; at[k] = int(f[3]), int(f[4])
    out = collections.defaultdict(list)
    for k, c in n.items():
        if c == 1: out[k[:2]].append(at[k])
    return out
def matched(models, truth):    # models on a truth transcript, truth transcripts with a model
    hit, found = 0, 0
    for k, v in models.items():
        t = sorted(truth.get(k, [])); bins = collections.defaultdict(list); got = set()
        for i, (a, b) in enumerate(t):
            for x in range(a // BIN, b // BIN + 1): bins[x].append(i)
        for a, b in v:
            ok = {i for x in range(a // BIN, b // BIN + 1) for i in bins.get(x, ()) if 2 * (min(b, t[i][1]) - max(a, t[i][0]) + 1) >= max(b - a, t[i][1] - t[i][0]) + 1}
            hit += bool(ok); got |= ok
        found += len(got)
    return hit, found
if sys.argv[1] == '--selftest':
    assert matched({'c': [(1, 100), (300, 400), (900, 999)]}, {'c': [(40, 140), (1, 5000), (300, 420)]}) == (2, 2)
    assert matched({'c': [(1, 60), (41, 100)]}, {'c': [(1, 100)]}) == (2, 1); print('ok'); sys.exit()
name, run, truth, keep = sys.argv[1:]; T = singles(truth, keep)
for p in sorted(glob.glob(f'{run}/*/x.final.gtf')):
    M = singles(p, keep); print(name, p.split('/')[-2], sum(map(len, M.values())), *matched(M, T), sep='\t', flush=True)
