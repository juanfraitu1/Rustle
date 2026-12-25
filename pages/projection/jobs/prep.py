"""prep.py ANN.gff.gz OUT.gff3: curated RefSeq models as a GFF3 that CAT, Liftoff and Rustle all read (chr names)."""
import gzip, re, sys
from collections import defaultdict
at = lambda s: dict(x.split('=', 1) for x in s.rstrip(';\n').split(';') if '=' in x)
chrom, genes, loci, tx, parts = {}, {}, defaultdict(set), {}, defaultdict(list)
for l in gzip.open(sys.argv[1], 'rt'):
    if l[0] == '#': continue
    f = l.rstrip('\n').split('\t'); a = at(f[8])
    if f[2] == 'region' and 'chromosome' in a and a.get('genome') == 'chromosome': chrom[f[0]] = 'chr' + a['chromosome']
    gid = re.search(r'GeneID:(\d+)', a.get('Dbxref', ''))
    if a.get('gbkey') == 'Gene' and gid:
        loci[gid[1]].add(a['ID']); genes[a['ID']] = (f, a, gid[1])
    elif f[2] in ('mRNA', 'lnc_RNA', 'lncRNA', 'transcript') and a.get('Name', '')[:3] in ('NM_', 'NR_'): tx[a['ID']] = (f, a)
    elif f[2] in ('exon', 'CDS') and a.get('Parent') in tx: parts[a['Parent']].append(f)
by = defaultdict(list)
for t, (f, a) in tx.items(): by[a['Parent']].append(t)
n = defaultdict(int); out = open(sys.argv[2], 'w'); out.write('##gff-version 3\n')
order = {c: i for i, c in enumerate(chrom.values())}
seen = set()
for g, ts in sorted(by.items(), key=lambda x: (order.get(chrom.get(genes[x[0]][0][0]), 99), int(genes[x[0]][0][3])) if x[0] in genes else (99, 0)):
    if g not in genes: n['no gene line'] += 1; continue
    f, a, gid = genes[g]; bt = a['gene_biotype']
    if bt not in ('protein_coding', 'lncRNA') or len(loci[gid]) > 1 or f[0] not in chrom: n['left out: ' + (bt if bt not in ('protein_coding', 'lncRNA') else 'several loci')] += 1; continue
    c = chrom[f[0]]; keep = []
    for t in ts:
        ex = [p for p in parts[t] if p[2] == 'exon']; name = tx[t][1]['Name']
        if not ex or any(p[0] != f[0] or p[6] != f[6] for p in ex) or name in seen: n['transcript left out'] += 1; continue
        cds = [p for p in parts[t] if p[2] == 'CDS']
        if bt == 'protein_coding' and name[:3] == 'NM_' and not cds: n['transcript left out'] += 1; continue
        seen.add(name); keep.append((name, ex, cds))
    if not keep: continue
    lo = min(int(p[3]) for _, ex, _ in keep for p in ex); hi = max(int(p[4]) for _, ex, _ in keep for p in ex)
    sym = a.get('gene', a['Name']); base = f'gene_id=G{gid};gene_name={sym};gene_biotype={bt}'
    out.write('\t'.join([c, 'RefSeq', 'gene', str(lo), str(hi), '.', f[6], '.', f'ID=G{gid};Name={sym};{base}']) + '\n'); n['genes ' + bt] += 1
    for name, ex, cds in keep:
        tb = 'protein_coding' if cds else 'lncRNA'; n['transcripts ' + tb] += 1
        b = f'{base};transcript_id={name};transcript_name={name};transcript_biotype={tb}'
        out.write('\t'.join([c, 'RefSeq', 'transcript', str(min(int(p[3]) for p in ex)), str(max(int(p[4]) for p in ex)), '.', f[6], '.', f'ID={name};Parent=G{gid};Name={name};{b}']) + '\n')
        for k, ps in (('exon', ex), ('CDS', cds)):
            for i, p in enumerate(sorted(ps, key=lambda p: int(p[3])), 1):
                out.write('\t'.join([c, 'RefSeq', k, p[3], p[4], '.', f[6], p[7], f'ID={k}:{name}:{i};Parent={name};Name={name};{b}']) + '\n')
for k, v in sorted(n.items()): print(v, k)
