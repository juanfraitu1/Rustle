#!/usr/bin/env python3
"""Per read: does an arm's primary alignment agree with the FLNC arm's (register 1973)?

    read_agree.py FLNC.bam name=ARM.bam [...]

Same place = same contig, overlapping. Transcript strand = alignment strand, flipped by ts:A:- (the assembler's rule).
Same chain = the same introns (spliced reads of the FLNC arm only)."""
import sys, pysam, collections
def load(bam):
    R = {}
    for r in pysam.AlignmentFile(bam):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        pos = r.reference_start; introns = []
        for op, ln in r.cigartuples:
            if op == 3: introns.append((pos, pos + ln))
            if op in (0, 2, 3, 7, 8): pos += ln
        minus = r.is_reverse != (r.has_tag('ts') and r.get_tag('ts') == '-')
        R[r.query_name] = (r.reference_name, r.reference_start, pos, minus, tuple(introns), r.mapping_quality)
    return R
A = load(sys.argv[1]); sp = sum(1 for v in A.values() if v[4])
print('arm\tmapped\tsame_place\tsame_strand\tsame_strand_spliced\tsame_strand_unspliced\tsame_chain\tmapq0')
for a in sys.argv[2:]:
    name, bam = a.split('=', 1); B = load(bam); n = collections.Counter()
    for q, x in A.items():
        y = B.get(q)
        if y is None: continue
        n['mapped'] += 1; place = x[0] == y[0] and x[1] < y[2] and y[1] < x[2]; n['place'] += place
        if place and x[3] == y[3]: n['strand'] += 1; n['strand_sp' if x[4] else 'strand_un'] += 1
        if x[4] and place and x[4] == y[4]: n['chain'] += 1
        n['mapq0'] += y[5] == 0
    f = lambda k, d: f'{n[k] / max(1, d):.4f}'
    print(name, f('mapped', len(A)), f('place', len(A)), f('strand', len(A)), f('strand_sp', sp), f('strand_un', len(A) - sp), f('chain', sp), f('mapq0', len(A)), sep='\t')
