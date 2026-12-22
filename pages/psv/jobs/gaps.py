#!/usr/bin/env python3
"""gaps.py IN.bam K OUT.tsv : ms lead of the primary over its best other place, for 1 in K read names (crc32). Slim BAMs hold places >= 0.8 of the best only."""
import os, sys, zlib, collections, pysam
bam, K, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
P, S = {}, collections.defaultdict(list)
for r in pysam.AlignmentFile(bam, threads=8):
    if r.is_unmapped or r.is_supplementary or zlib.crc32(r.query_name.encode()) % K: continue
    t = (r.get_tag(os.environ.get('PSV_TAG', 'ms')), r.reference_name, r.reference_start, r.reference_end)
    if r.is_secondary: S[r.query_name].append(t)
    else: P[r.query_name] = t
C = collections.Counter()
for q, p in P.items():
    o = [x[0] for x in S.get(q, []) if not (x[1] == p[1] and x[2] < p[3] and p[2] < x[3])]
    C['NA' if not o else p[0] - max(o)] += 1
with open(out, 'w') as w: w.writelines(f'{k}\t{n}\n' for k, n in C.items())
