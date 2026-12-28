#!/usr/bin/env python3
"""spliced.py IN.gtf[.gz] OUT.gtf : only the transcripts with two or more exons (user, 27 Dec 2026: no single-exon transcripts in any comparison of the tab)."""
import collections, gzip, re, sys
I, O = sys.argv[1:]; tid = lambda l: (re.search(r'transcript_id "([^"]+)"', l) or [0, None])[1]
rd = lambda: gzip.open(I, 'rt') if I.endswith('gz') else open(I)
n = collections.Counter(tid(l) for l in rd() if '\texon\t' in l)
with open(O, 'w') as f: f.writelines(l for l in rd() if n[tid(l)] > 1)
print(I, sum(v > 1 for k, v in n.items() if k), 'of', len(n) - (None in n), 'transcripts')
