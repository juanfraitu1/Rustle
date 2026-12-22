#!/usr/bin/env python3
"""togtf.py IN.gff3 OUT.gtf: exon lines of a CAT GFF3 as GTF (transcript_id from transcript_id= or Parent=, gene_id from gene_id= or the transcript)."""
import sys, re
n = set()
with open(sys.argv[2] + '.tmp', 'w') as w:
    for l in open(sys.argv[1]):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        a = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
        t = a.get('transcript_id') or a['Parent']; g = a.get('gene_id', t); n.add(t)
        w.write('\t'.join(f[:8]) + f'\ttranscript_id "{t}"; gene_id "{g}";\n')
assert n, 'no exon lines'
import os; os.replace(sys.argv[2] + '.tmp', sys.argv[2]); print(sys.argv[2], len(n), 'transcripts')
