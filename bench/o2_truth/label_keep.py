#!/usr/bin/env python3
"""Row 2000: a labelled GTF (o2_status on transcript rows) without the transcripts whose status is in DROP.

    label_keep.py LABELLED.gtf OUT.gtf STATUS [STATUS ...]      e.g. homology_only, or homology_only shared"""
import sys, re
src, out, *drop = sys.argv[1:]
lines = open(src).read().splitlines(True); gone = set()
for l in lines:
    f = l.split('\t')
    if len(f) > 8 and f[2] == 'transcript':
        m = re.search(r'o2_status "([^"]+)"', f[8])
        if m and m.group(1) in drop: gone.add(re.search(r'transcript_id "([^"]+)"', f[8]).group(1))
assert any('o2_status "' in l for l in lines), f'{src} carries no o2_status'
with open(out, 'w') as o:
    o.writelines(l for l in lines if l[0] == '#' or re.search(r'transcript_id "([^"]+)"', l).group(1) not in gone)
print(f'{out}: {len(gone)} transcripts dropped ({" ".join(drop)})')
