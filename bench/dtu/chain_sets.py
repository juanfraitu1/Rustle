#!/usr/bin/env python3
"""Intron chains of one GTF against another: shared, only in A, only in B (multi-exon transcripts).
    chain_sets.py A.gtf B.gtf"""
import collections, re, sys

def chains(path):
    ex = collections.defaultdict(list)
    for l in open(path):
        f = l.split("\t")
        if len(f) > 8 and f[2] == "exon":
            ex[(f[0], f[6], re.search(r'transcript_id "([^"]+)"', f[8]).group(1))].append((int(f[3]), int(f[4])))
    out = set()
    for (c, s, _), e in ex.items():
        e.sort()
        if len(e) > 1:
            out.add((c, s, tuple((a[1], b[0]) for a, b in zip(e, e[1:]))))
    return out

if __name__ == "__main__":
    a, b = chains(sys.argv[1]), chains(sys.argv[2])
    print(f"A {len(a)} B {len(b)} shared {len(a & b)} only_A {len(a - b)} only_B {len(b - a)}")
