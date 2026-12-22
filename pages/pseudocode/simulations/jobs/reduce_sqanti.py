#!/usr/bin/env python3
"""reduce_sqanti.py SQANTI_DIR > tables/sqanti_categories.tsv
SQANTI3 structural categories of multi-exon transcripts per set and tool, from SQANTI_DIR/SET/TOOL/x_classification.txt."""
import collections, csv, os, sys
S = sys.argv[1]
print('set', 'tool', 'structural_category', 'transcripts', sep='\t')
for n in ('dme', 'mmu', 'dre', 'es', 'heart'):
    assert os.path.exists(f'{S}/{n}/done'), n
    for t in ('rustle', 'stringtie', 'flair', 'isoquant'):
        c = collections.Counter(r['structural_category'] for r in csv.DictReader(open(f'{S}/{n}/{t}/x_classification.txt'), delimiter='\t') if r['exons'] != '1')
        for k, v in sorted(c.items()): print(n, t, k, v, sep='\t')
