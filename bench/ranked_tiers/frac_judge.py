"""How many isoform-fraction drops are judged against another gene's reads?
The assembler's locus = union-find over shared exact introns among the chains that reach the polish
(family.rs collapse_loci_groups); the fraction rule drops r < 0.02 * best reads of the locus; the
bridge regrouping that splits loci into final genes runs AFTER. Rebuilt here from PREFIX.gtf (survivors)
+ PREFIX.polish_reasons.tsv (drops). Self-check: the rebuilt rule must reproduce the recorded frac drops.
Prediction (before running): < 5% judged against another gene, < 2% would survive inside their own.
usage: frac_judge.py PREFIX.gtf PREFIX.polish_reasons.tsv REFSEQ.gff [fraction]"""
import sys, re, collections
gtf, reasons, gff = sys.argv[1:4]
FR = float(sys.argv[4]) if len(sys.argv) > 4 else 0.02
BEFORE = {'ism', 'ism_mono', 'shadow', 'floor', 'mono_primed'}   # rules that act before the fraction (source order)

def introns(e):
    e = sorted(e); return tuple((e[i][1], e[i + 1][0]) for i in range(len(e) - 1))
T = {}   # tid -> dict(c, s, ex, intr, reads, rule, gene)
ex = collections.defaultdict(list); meta = {}
for l in open(gtf):
    if l[0] == '#': continue
    f = l.split('\t', 9); tid = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
    if f[2] == 'transcript':
        meta[tid] = (f[0], f[6], int(re.search(r'reads "(\d+)"', f[8]).group(1)), re.search(r'gene_id "([^"]+)"', f[8]).group(1))
    elif f[2] == 'exon': ex[tid].append((int(f[3]), int(f[4])))
for tid, (c, s, r, g) in meta.items():
    T[tid] = dict(c=c, s=s, ex=sorted(ex[tid]), reads=r, rule=None, gene=g)
for l in open(reasons):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'transcript': continue
    T['drop:' + f[0] + ':' + f[5]] = dict(c=f[1], s=f[2], ex=sorted(tuple(map(int, x.split('-'))) for x in f[3].split(',')), reads=int(f[4]), rule=f[5], gene=None)
for t in T.values(): t['intr'] = introns(t['ex'])

# locus = union-find over shared (contig, donor, acceptor)
ids = [k for k, t in T.items() if t['intr']]
par = {k: k for k in ids}
def find(x):
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
owner = {}
for k in ids:
    for i in T[k]['intr']:
        o = owner.setdefault((T[k]['c'], i), k)
        if o != k: par[find(k)] = find(o)
best = {}
for k in ids:
    if T[k]['rule'] in BEFORE: continue
    r = find(k)
    if r not in best or T[k]['reads'] > T[best[r]]['reads']: best[r] = k
would = lambda k: (b := best.get(find(k))) is not None and T[k]['reads'] < T[b]['reads'] and T[k]['reads'] < FR * T[b]['reads']
frac = [k for k in ids if T[k]['rule'] == 'frac']
kept = [k for k in ids if T[k]['rule'] is None]
print(f'self-check: recorded frac drops the rebuilt rule also drops {sum(map(would, frac))} / {len(frac)}; survivors it would wrongly drop {sum(map(would, kept))} / {len(kept)}')

# final genes (after the regrouping) = gene_id of the survivors
gbest = collections.Counter(); intr_gene = collections.defaultdict(collections.Counter)
exons_by = collections.defaultdict(list)
for k in kept:
    t = T[k]; gbest[t['gene']] = max(gbest[t['gene']], t['reads'])
    for i in t['intr']: intr_gene[(t['c'], i)][t['gene']] += 1
    for a, b in t['ex']: exons_by[(t['c'], t['s'])].append((a, b, t['gene']))
import bisect
for v in exons_by.values(): v.sort()
starts = {k: [x[0] for x in v] for k, v in exons_by.items()}
maxlen = {k: max(b - a for a, b, _ in v) for k, v in exons_by.items()}
def own_gene(t):
    c = collections.Counter()
    for i in t['intr']: c.update(intr_gene.get((t['c'], i), {}).keys())
    if c: return c.most_common(1)[0][0], 'intron'
    key = (t['c'], t['s']); v = exons_by.get(key)
    if v:
        for a, b in t['ex']:
            j = bisect.bisect_left(starts[key], a - maxlen[key])
            while j < len(v) and v[j][0] <= b:
                if v[j][1] >= a: c[v[j][2]] += min(b, v[j][1]) - max(a, v[j][0]) + 1
                j += 1
    return (c.most_common(1)[0][0], 'exon') if c else (None, 'none')

# RefSeq: intron -> gene, annotated chains
g = collections.defaultdict(list); pg = {}
for l in open(gff):
    if l[0] == '#': continue
    f = l.split('\t')
    if f[2] == 'exon':
        m = re.search(r'Parent=([^;\n]+)', f[8]) or re.search(r'transcript_id "([^"]+)"', f[8])   # GFF3 or GTF
        p = m.group(1); g[(f[0], f[6], p)].append((int(f[3]), int(f[4])))
        m = re.search(r'gene=([^;\n]+)', f[8]) or re.search(r'gene_id "([^"]+)"', f[8]); pg[p] = m.group(1) if m else p
ann = set(); ref_i = collections.defaultdict(set)
for (c, s, p), e in g.items():
    it = introns(e); ann.add((c, s, it))
    for i in it: ref_i[(c, i)].add(pg[p])
def ref_genes(t):
    s = [ref_i[(t['c'], i)] for i in t['intr'] if (t['c'], i) in ref_i]
    return set.union(*s) if s else set()

rel = collections.Counter(); rows = []
for k in frac:
    t = T[k]; d = T[best[find(k)]]
    si = set(t['intr']) & set(d['intr'])
    sites = {x for i in t['intr'] for x in i} & {x for i in d['intr'] for x in i}
    ov = any(a <= y and x <= b for a, b in t['ex'] for x, y in d['ex'])
    span = t['ex'][0][0] <= d['ex'][-1][1] and d['ex'][0][0] <= t['ex'][-1][1]
    r = 'shares an intron' if si else 'shares a splice site only' if sites else 'exons overlap only' if ov else 'spans overlap, no exon overlap' if span else 'spans apart'
    og, how = own_gene(t)
    diff = og != d['gene']
    surv = diff and og is not None and not (t['reads'] < gbest[og] and t['reads'] < FR * gbest[og])
    rg_t, rg_d = ref_genes(t), ref_genes(d)
    refdiff = bool(rg_t) and bool(rg_d) and not (rg_t & rg_d)
    rows.append((k, r, diff, og, surv, refdiff, (t['c'], t['s'], t['intr']) in ann, t['reads'], d['reads']))
    rel[r] += 1
n = len(rows); sh = lambda s: f'{len(s):6d} = {len(s)/n:.4f} of frac drops, annotated {sum(x[6] for x in s)/max(1,len(s)):.3f}'
print(f'\nfraction drops (multi-exon): {n}, annotated {sum(x[6] for x in rows)/n:.3f}')
print('relation of the dropped chain to the chain it was judged against:')
for r, c in rel.most_common(): print(f'  {r:32s} {sh([x for x in rows if x[1] == r])}')
D = [x for x in rows if x[2]]
print(f'\njudge is in a different FINAL gene (after the regrouping): {sh(D)}')
print(f'  dropped chain fits no final gene:                      {sh([x for x in D if x[3] is None])}')
S = [x for x in D if x[4]]
print(f'  would SURVIVE the fraction inside its own final gene:  {sh(S)}')
b = lambda v: '2' if v == 2 else '3-4' if v < 5 else '5-9' if v < 10 else '10-49' if v < 50 else '50+'
print('    by reads (count, annotated):', {q: (sum(b(x[7]) == q for x in S), round(sum(x[6] for x in S if b(x[7]) == q) / max(1, sum(b(x[7]) == q for x in S)), 3)) for q in ('2', '3-4', '5-9', '10-49', '50+')})
print(f'judge and dropped chain carry introns of different RefSeq genes: {sh([x for x in rows if x[5]])}')
print(f'  ... and would survive inside own final gene:           {sh([x for x in rows if x[5] and x[4]])}')
if len(sys.argv) > 5:
    with open(sys.argv[5], 'w') as o:
        for x in sorted(S, key=lambda x: -x[7])[:40]:
            t = T[x[0]]; o.write(f"{x[0]}\t{t['c']}:{t['ex'][0][0]}-{t['ex'][-1][1]}\t{t['s']}\treads {x[7]} vs judge {x[8]}\town gene {x[3]} best {gbest[x[3]]}\tannotated {x[6]}\n")
