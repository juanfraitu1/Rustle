#!/usr/bin/env python3
"""yag_genes.py human|gorilla REF.gtf Y_CONTIG -> family<TAB>gene_id of the Y-ampliconic genes in the RefSeq GTF.
human: gene symbols (famtruth.YAGS). gorilla: RefSeq product descriptions of the genes on the Y (copies are LOC genes, any biotype)."""
import sys, re, os, gzip
sys.path.insert(0, os.environ['RUSTLE_REPO'] + '/bench/denovo_eval'); import famtruth as F
sp, ref, y = sys.argv[1:4]
GGO = {"BPY2": "testis-specific basic protein Y", "CDY": "chromodomain protein Y", "DAZ": "deleted in azoospermia", "HSFY": "heat shock transcription factor, Y-linked",
       "PRY": "PTPN13 like Y-linked", "RBMY": "RNA-binding motif protein, Y chromosome", "TSPY": "testis-specific Y-encoded protein", "VCY": "variable charge Y", "XKRY": "XK-related protein, Y-linked"}
desc = {}
if sp == 'gorilla':
    for l in open(os.environ['DENOVO_GGO_GFF']):
        f = l.split('\t')
        if len(f) > 8 and f[0] == y and f[2] in ('gene', 'pseudogene'):
            a = dict(x.split('=', 1) for x in f[8].strip().split(';') if '=' in x); desc[a['ID']] = a.get('description', '').replace('%2C', ',')
seen = set()
for l in (gzip.open(ref, 'rt') if ref.endswith('.gz') else open(ref)):
    f = l.split('\t')
    if len(f) < 9 or f[0] != y or f[2] != 'transcript': continue
    m = re.search(r'gene_id "([^"]+)"', f[8]); k = re.search(r'gene_name "([^"]+)"', f[8])
    if not m or not k or m.group(1) in seen: continue
    gid, name = m.group(1), k.group(1)
    fam = next((k for k, p in F.YAGS.items() if re.match(p, name)), None) if sp == 'human' else next((k for k, p in GGO.items() if p in desc.get(gid, '')), None)
    if fam: seen.add(gid); print(fam, gid, sep='\t')
assert seen, 'no Y-ampliconic gene found'
