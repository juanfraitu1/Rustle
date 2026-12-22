#!/usr/bin/env python3
"""reduce_class_codes.py GFFC_DIR > tables/class_codes.tsv
gffcompare class codes of multi-exon transcripts per set and tool, from GFFC_DIR/SET/cmp.TOOL.gtf.tmap (the counting gen3.py did on the tmap files)."""
import collections, os, sys
G = sys.argv[1]
print('set', 'tool', 'code', 'transcripts', sep='\t')
for n in ('dme', 'mmu', 'dre', 'es', 'heart'):
    assert os.path.exists(f'{G}/{n}/done'), n
    for t in ('rustle', 'stringtie', 'flair', 'isoquant'):
        c = collections.Counter()
        with open(f'{G}/{n}/cmp.{t}.gtf.tmap') as fh:
            next(fh)
            for l in fh:
                f = l.split('\t', 6)
                if f[5] != '1': c[f[2]] += 1          # multi-exon transcripts only, as everywhere on the page
        for k, v in sorted(c.items()): print(n, t, k, v, sep='\t')
