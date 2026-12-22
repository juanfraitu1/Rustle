#!/usr/bin/env python3
"""tops.py TPL.pkl IN.bam OUT.tsv PART PARTS : per read the ms of the primary and of the next best places (up to 5), and which of them is the simulated origin.
Same place / right definitions as sweep.judge. Columns: read, set, primary ms, right, primary place, others 'ms:right:chrom:start' joined by ';'"""
import os, sys, pickle, pysam
from sweep import blocks, ov, size
def top(recs, chrom, exons, k=5):
    P = next((r for r in recs if r[0]), None)
    if P is None: return None
    right = lambda r: int(r[2] == chrom and ov(r[3], exons) >= 0.5 * size(r[3]))
    same = lambda a, b: a[2] == b[2] and ov(a[3], b[3]) >= 0.5 * min(size(a[3]), size(b[3]))
    keep = []
    for r in sorted((r for r in recs if r is not P and not same(r, P)), key=lambda r: -r[1]):
        if len(keep) == k: break
        if not any(same(r, x) for x in keep): keep.append(r)
    loc = lambda r: f'{r[2]}:{r[3][0][0] + 1}'
    return [P[1], right(P), loc(P), ';'.join(f'{r[1]}:{right(r)}:{loc(r)}' for r in keep)]
def main(tpl, bam, out, part, parts):
    T = pickle.load(open(tpl, 'rb')); part, parts = int(part), int(parts); cur, recs = None, []; w = open(out, 'w')
    def flush():
        if cur is None: return
        t = T[int(cur.split('.')[0])]; w.write('\t'.join(map(str, [cur, t[0]] + (top(recs, t[4], t[5]) or ['NA', 0, '', '']))) + '\n')
    for r in pysam.AlignmentFile(bam, check_sq=False):
        if r.is_supplementary or int(r.query_name.split('.')[0]) % parts != part: continue
        if r.query_name != cur: flush(); cur, recs = r.query_name, []
        if not r.is_unmapped: recs.append((not r.is_secondary, r.get_tag(os.environ.get('PSV_TAG', 'ms')), r.reference_name, blocks(r)))
    flush(); w.close()
if __name__ == '__main__':
    if sys.argv[1] == '--selftest':
        R = lambda p, m, c, a: (p, m, c, [(a, a + 100)])
        assert top([R(True, 95, 'c', 0), R(False, 90, 'c', 5000), R(False, 80, 'c', 5010), R(False, 70, 'c', 10)], 'c', [(5000, 5100)]) == [95, 0, 'c:1', '90:1:c:5001']; print('ok')
    else: main(*sys.argv[1:])
