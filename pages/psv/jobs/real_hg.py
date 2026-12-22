#!/usr/bin/env python3
"""Row 1785's HG002 reads (origin from HG002's own haplotypes): primary right by ms lead, and fix / break of the PSV rule (best rival, margin >= m). Weighted to the sample as row 2204."""
import sys, os, collections, pysam
sys.path.insert(0, os.environ['RUSTLE_REPO'] + '/tools')          # psv_labels.py, for ms_psv_truth.py (next to this file)
import ms_psv_truth as M
rows = {f[0]: f for f in (l.rstrip('\n').split('\t') for l in open(os.environ['PSV_REAL_READS'])) if f[0] != 'read' and f[1] != 'S0'}
took = collections.Counter(f[1] for f in rows.values()); w = {'S1': 118354 / took['S1'], 'S2': 7770 / took['S2']}
print('read_lead\tfit\tpsv_margin_for_rival\tsampled\tweighted'); C = collections.defaultdict(lambda: [0, 0.0])
def flush(q, recs):
    f = rows.get(q); pr = f and M.pair(recs)
    if not pr: return
    P, R, lead, vp, vr = pr; loci = []
    for x in f[6].split(';'):
        i, c, se, _ = x.split(':', 3); a, b = se.split('-'); loci.append((int(i), c, int(a) - 1, int(b)))
    ip, ir = M.locus_index(loci, P), M.locus_index(loci, R)
    if ip is None or ir is None or ip == ir: return
    org = {int(i) for i in f[5].split(',') if i}
    fit = 'unjudged' if f[3] not in ('decidable', 'tie') else ('both' if ir in org else 'P') if ip in org else 'R' if ir in org else 'neither'
    c = C[lead, fit, vr - vp]; c[0] += 1; c[1] += w[f[1]]
cur, recs = None, []
for r in pysam.AlignmentFile(os.environ['PSV_REAL_BAM'], check_sq=False):
    if r.is_unmapped or r.is_supplementary: continue
    if r.query_name != cur: flush(cur, recs); cur, recs = r.query_name, []
    recs.append((not r.is_secondary, r.get_tag(os.environ.get('PSV_TAG', 'ms')), r.reference_name, r.reference_start, r.reference_end, r.cigartuples, r.is_reverse, r.infer_read_length()))
flush(cur, recs)
for k, (n, x) in sorted(C.items()): print(*k, n, f'{x:.2f}', sep='\t')
