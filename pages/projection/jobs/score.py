"""score.py T TAXID RUNDIR TOOL=out.gff3 ... : measures M1-M4 of PREREG.md for one target -> RUNDIR/score.json, genes.tsv
T PTR GGO PAB. Reads in/human.gff3, in/T.fa, in/contigs.tsv, dl/gene_orthologs.gz and the RefSeq annotation of T."""
import gzip, json, os, re, sys
from collections import defaultdict
import pysam
D = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); T, TAX, R = sys.argv[1:4]
tools = dict(a.split('=', 1) for a in sys.argv[4:])
WS = os.environ['APE_GENOMES']   # TAG/TAG_genomic.gff = RefSeq annotation (gorilla: ~/data/denovo_eval/GGO_genomic.gff)
TRUTH = f'{WS}/{T}/{T}_genomic.gff' if T != 'GGO' else os.path.expanduser('~/data/denovo_eval/GGO_genomic.gff')
at = lambda s: dict(x.split('=', 1) for x in s.rstrip(';\n').split(';') if '=' in x)

def models(path):
    """{transcript: [(chrom, strand, exons, cds)]} + {transcript: gene}; the name is the SOURCE transcript"""
    ids, ex, cds = {}, defaultdict(list), defaultdict(list)
    for l in open(path):
        if l[0] == '#': continue
        f = l.rstrip('\n').split('\t')
        if f[2] == 'transcript':
            a = at(f[8]); ids[a['ID']] = (a.get('source_transcript') or a['transcript_id'], a.get('source_gene') or a['gene_id'], f[0], f[6])
        elif f[2] in ('exon', 'CDS'):
            p = re.search(r'Parent=([^;]+)', f[8])[1]; (ex if f[2] == 'exon' else cds)[p].append((int(f[3]), int(f[4])))
    out, gene = defaultdict(list), {}
    for i, (t, g, c, s) in ids.items(): out[t].append((c, s, sorted(ex[i]), sorted(cds[i]))); gene[t] = g
    return out, gene
chain = lambda e: tuple((a[1], b[0]) for a, b in zip(e, e[1:]))

src, sgene = models(f'{D}/in/human.gff3')
gtx = defaultdict(list)
for t, g in sgene.items(): gtx[g].append(t)
coding = {sgene[t] for t in src if src[t][0][3]}
# one-to-one orthologs: a GeneID with exactly one partner, whose partner has exactly one
h, o = defaultdict(set), defaultdict(set)
for l in gzip.open(f'{D}/dl/gene_orthologs.gz', 'rt'):
    f = l.rstrip('\n').split('\t')
    for a, b in ((f[:2], f[3:5]), (f[3:5], f[:2])):
        if a[0] == '9606' and b[0] == TAX: h[a[1]].add(b[1]); o[b[1]].add(a[1])
# truth in the coordinates of the alignment's genome, only sequences that are the same in both assembly versions
name = {b: a for t, a, _, b in (l.rstrip('\n').split('\t') for l in open(f'{D}/in/contigs.tsv')) if t == T and b != '-'}
tg, tp, tx = {}, defaultdict(list), {}; tex = defaultdict(list)
for l in open(TRUTH):
    if l[0] == '#': continue
    f = l.rstrip('\n').split('\t')
    if f[0] not in name: continue
    if f[2] == 'exon':
        p = re.search(r'Parent=([^;]+)', f[8]); g = re.search(r'GeneID:(\d+)', f[8])
        if p and g: tp[p[1]].append((int(f[3]), int(f[4]))); tx[p[1]] = (name[f[0]], f[6], g[1])
chains, introns, gex, places = set(), set(), defaultdict(set), defaultdict(set)
for p, (c, s, g) in tx.items():
    e = sorted(tp[p]); gex[g].update((c, s, *x) for x in e); places[g].add((c, s)); k = chain(e)
    if k: chains.add((c, s, k)); introns.update((c, s, *x) for x in k)
pairs = {g: next(iter(h[g[1:]])) for g in coding if len(h[g[1:]]) == 1}
pairs = {g: b for g, b in pairs.items() if len(o[b]) == 1 and len(places[b]) == 1}
multi = [t for g in pairs for t in gtx[g] if len(src[t][0][2]) > 1]; cod = [t for g in pairs for t in gtx[g] if src[t][0][3]]
# genes with at least half of their exonic bases in segmental duplications of CHM13
from bisect import bisect_right
sd = defaultdict(list)
for l in open(os.path.expanduser('~/data/chm13/chm13v2.0.fa.sedef.bed')):
    if l[0] != '#': f = l.split('\t'); sd[f[0]].append((int(f[1]) + 1, int(f[2])))
def union(v):
    out = []
    for a, b in sorted(v):
        if out and a <= out[-1][1] + 1: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out
sd = {c: union(v) for c, v in sd.items()}; ends = {c: [b for _, b in v] for c, v in sd.items()}
def share(c, ex):
    n = 0
    for a, b in ex:
        i = bisect_right(ends.get(c, []), a - 1)
        while i < len(sd.get(c, [])) and sd[c][i][0] <= b: n += min(b, sd[c][i][1]) - max(a, sd[c][i][0]) + 1; i += 1
    return n / sum(b - a + 1 for a, b in ex)
insd = {g for g in pairs if share(src[gtx[g][0]][0][0], union([x for t in gtx[g] for x in src[t][0][2]])) >= .5}
mgenes = {sgene[t] for t in multi}
fa = pysam.FastaFile(f'{D}/in/{T}.fa'); COMP = str.maketrans('ACGTN', 'TGCAN')
def intact(fa, c, s, cds):
    q = ''.join(fa.fetch(c, a - 1, b) for a, b in cds).upper()
    if s == '-': q = q.translate(COMP)[::-1]
    st = [i for i in range(0, len(q) - 2, 3) if q[i:i + 3] in ('TAA', 'TAG', 'TGA')]
    return len(q) % 3 == 0 and q[:3] == 'ATG' and st == [len(q) - 3]
hf = pysam.FastaFile(f'{D}/in/human.fa')
hok = {t for t in cod if intact(hf, src[t][0][0], src[t][0][1], src[t][0][3])}
res = {'target': T, 'genes': len(pairs), 'multi': len(multi), 'coding_intact_in_human': len(hok), 'coding': len(cod), 'genes_sd': len(insd), 'genes_multi': len(mgenes), 'tools': {}}
state, best = {}, {}
for tool, path in tools.items():
    m, _ = models(path); n = defaultdict(int); st = state[tool] = {}; pi = set(); ok = best[tool] = {}
    for g, b in pairs.items():
        ps = [x for t in gtx[g] for x in m.get(t, [])]; e = gex[b]
        on = any(c == c2 and s == s2 and a <= y and x <= z for c, s, es, _ in ps for x, y in es for c2, s2, a, z in e)
        st[g] = 'ortholog' if on else 'elsewhere' if ps else 'none'; n['g_' + st[g]] += 1
        if g in insd: n['sd_' + st[g]] += 1
        pi.update((c, s, *i) for c, s, es, _ in ps for i in chain(es))
    for t in multi:
        k = m.get(t, []); ok[t] = any((c, s, chain(es)) in chains for c, s, es, _ in k); n['t_same' if ok[t] else 't_other' if k else 't_none'] += 1
    n['genes_with_same'] = len({sgene[t] for t in multi if ok[t]})
    for t in hok:
        k = m.get(t, []); n['c_intact' if any(cd and intact(fa, c, s, cd) for c, s, _, cd in k) else 'c_broken' if k else 'c_none'] += 1
    n['introns'] = len(pi); n['introns_annotated'] = len(pi & introns)
    n['tx_out'] = sum(map(len, m.values())); n['genes_out'] = len({sgene[t] for t in m if t in sgene}); n['unknown_tx'] = sum(t not in src for t in m)
    res['tools'][tool] = dict(n)
from collections import Counter
names = list(tools)
res['patterns_genes'] = Counter('|'.join(state[x][g] for x in names) for g in pairs).most_common()
res['patterns_chains'] = Counter('|'.join(str(int(best[x][t])) for x in names) for t in multi).most_common(); res['order'] = names
json.dump(res, open(f'{R}/score.json', 'w'), indent=1)
with open(f'{R}/genes.tsv', 'w') as f:
    print('gene', 'ortholog', *names, sep='\t', file=f)
    for g in pairs: print(g, pairs[g], *(state[x][g] for x in names), sep='\t', file=f)
print(json.dumps(res, indent=1))
