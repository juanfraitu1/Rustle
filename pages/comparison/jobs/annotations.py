#!/usr/bin/env python3
"""annotations.py TAG REFSEQ.gtf[.gz] CAT.gtf [TAG REFSEQ CAT ...] >> ../tables/annotations.tsv : spliced transcripts (distinct intron chains) in RefSeq, curated ones (NM_, NR_), in CAT, in both"""
import os, re, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'quant'))
from sim import gtf, chain
for tag, ref, cat in zip(*[iter(sys.argv[1:])] * 3):
    R = {}
    for t, (c, s, g, e) in gtf(ref).items():
        if chain(e): k = c, s, chain(e); R[k] = R.get(k, False) or bool(re.search(r'(^|[^A-Z])N[MR]_', t))
    C = {(c, s, chain(e)) for c, s, g, e in gtf(cat).values() if chain(e)}; print(tag, len(R), sum(R.values()), len(C), len(C & R.keys()), sep='\t')
