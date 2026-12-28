#!/usr/bin/env python3
"""older_tables.py SD_RUN_DIR DATA80.json TABLES : the parts of the tab that 2_tables.sbatch does not make, from the output folder of 3_older_score.sbatch.
older/{a1,hg}.off.f80 (family genes touched without the single-exon rules), older/cells.off.tsv, older/missed.json (family genes with 5 or more reads and no model, by cause:
row 2493's account.py; fewer than 5 reads of its own first, then the rule that removed the model), embedded/identity_bins.json (copies and junctions by identity)."""
import collections, csv, json, os, re, shutil, sys
D, J, T = sys.argv[1:]; os.makedirs(T + '/older', exist_ok=True)
for k in ('a1', 'hg'): shutil.copy(f'{D}/{k}.off.f80', f'{T}/older/')
open(T + '/older/cells.off.tsv', 'w').writelines(l for l in open(D + '/cells.tsv') if l.split('\t')[1] == 'off')
f80 = {l.split('\t')[3].strip() for l in open(T + '/a1.f80')}; acc = {r['gene_id']: r for r in csv.DictReader(open(D + '/a1.genes.tsv'), delimiter='\t')}; M = collections.defaultdict(list)
for f in json.load(open(J)):
    for g in f['g']:
        if g[5] >= 5 and f'{g[1]}|{f["id"]}' not in f80: a = acc[g[0]]; M['own' if int(a['own']) < 5 else a['drop_rule']].append(g[1])
json.dump(sorted(M.items(), key=lambda x: (x[0] == 'none', -len(x[1]))), open(T + '/older/missed.json', 'w'), indent=0)
L = [l.rstrip('\n').split('\t') for l in open(D + '/spectrum.tsv') if l.strip()]; h = [x.split(':')[0] for x in L[0]]; R = {r[0]: r for r in L[1:]}; out = []
for lab, k in (('none', 'no paralog'), ('< 80', '< 80 %'), ('80–90', '80-90 %'), ('90–95', '90-95 %'), ('95–98', '95-98 %'), ('98–99', '98-99 %'), ('99–99.5', '99-99.5 %'), ('≥ 99.5', '>= 99.5 %')):
    r = R[k]; out.append(dict(lab=lab, ex=int(r[2]), arms={a: dict(m=int(v[0]), j=float(v[1])) for a, x in zip(h[3:], r[3:]) for v in [x.split(' / ')]}))
json.dump(out, open(T + '/embedded/identity_bins.json', 'w'), ensure_ascii=True)
