#!/usr/bin/env python3
"""families_v2.py S1C.tsv S1E.tsv CHM13_v2.gtf TABLES_DIR: every row that Soto 2025 Table S1C puts in a family (ID_*), placed on CHM13 v2.0
by its CHM13 gene ID (no liftover) -> soto_families_v2.csv; compared with the v2.0 intervals Soto gives in Table S1E -> soto_families_v2.check.json"""
import collections, csv, json, re, sys
c_, e_, gtf, out = sys.argv[1:]; rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
rows = rd(c_); ids = {r['Gene ID'] for r in rows}; g = {}
for l in open(gtf):
    m = re.search(r'gene_id "([^"]+)"', l)
    if m and m[1] in ids:
        f = l.split('\t'); a = g.setdefault(m[1], [f[0], 1 << 60, 0, f[6]]); a[1] = min(a[1], int(f[3]) - 1); a[2] = max(a[2], int(f[4]))
for r in rows:
    if r['Gene Name'].startswith('Table S2.'): r['Gene Name'] = next(x['Gene Name'] for x in rd(e_) if x['Gene ID'] == r['Gene ID'])   # published S1C has its caption in this cell; S1E and the annotation say FOXO3B
fam = [r for r in rows if r['Family ID'].startswith('ID_')]; missing = [r['Gene ID'] for r in fam if r['Gene ID'] not in g]; assert not missing, missing
t = sorted({(int(r['Family ID'][3:]), *g[r['Gene ID']][:3], r['Gene Name'], g[r['Gene ID']][3], r['Gene ID'], r['Biotype']) for r in fam}); assert len(t) == len(fam)
with open(out + '/soto_families_v2.csv', 'w', newline='') as o:
    w = csv.writer(o, lineterminator='\n'); w.writerow('family,chrom,start,end,gene,strand,gene_id,biotype'.split(',')); w.writerows(('ID_%d' % x[0], *x[1:]) for x in t)
n = collections.Counter(unassigned=len(rows) - len(fam))
for r in rd(e_):
    m = re.match(r'(\w+):(\d+)-(\d+)$', r['SD98_v2.0'] or ''); a = g.get(r['Gene ID'])
    if not m or not a: n['no_value'] += 1; continue
    s, e = int(m[2]), int(m[3]); same = m[1] == a[0]
    n['same' if same and abs(s - a[1]) <= 2 and abs(e - a[2]) <= 2 else 'inside' if same and s >= a[1] - 2 and e <= a[2] + 2 else 'conflict'] += 1
json.dump({'conflict': 0, **n}, open(out + '/soto_families_v2.check.json', 'w')); print(len(t), dict(n))
