#!/usr/bin/env python3
"""table.py WORKSPACE RUN > ../tables/graph.json : everything the tab "One graph" draws.
RUN = folder of jobs 1 and 2 (RUN/a1/g.graph/aggregate.tsv, RUN/pan/pan.junctions.tsv). The other folders are those of register rows 2697, 2696, 2695, 2586, 2304 in WORKSPACE."""
import collections, csv, json, re, sys
W, R = (x.rstrip('/') + '/' for x in sys.argv[1:3]); SP = ['HSA', 'PTR', 'PPA', 'GGO', 'PPY', 'PAB']; APE = SP[1:]
tsv = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
num = lambda s: int(s.replace(',', ''))
# 1 TOR1AIP1 (row 2697): the nodes around the start of exon 2 in all 18 paths, as one list of columns; a column with two nodes = a bubble
S, P = {}, {}
for l in open(W + 'r2697_tor1aip1_graph/g.gfa'):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'S': S[f[1]] = f[2]
    elif f[0] == 'P': P[f[1]] = f[2].split(',')
win = {}
for n, p in P.items():
    i = next(k for k, x in enumerate(p) if x[:-1] in ('611', '3005')); win[n] = p[i - 5:i + 7]; assert all(x[-1] == '+' for x in win[n]), n
cols = [sorted({w[k][:-1] for w in win.values()}, key=lambda x: (x != win['CHM13'][k][:-1], x)) for k in range(12)]
assert all(len(c) <= 2 and len({len(S[x]) for x in c}) == 1 for c in cols)   # bubbles of two alleles of one length
gene = dict(cols=[[S[x] for x in c] for c in cols], walk={n: [cols[k].index(x[:-1]) for k, x in enumerate(w)] for n, w in win.items()}, exon=7, nodes=len(S), paths=len(P))
assert [S[x] for x in cols[5]] == ['A', 'G'] and S[cols[6][0]] == 'CAG'
# reads at the two starts of exon 2: testis of six species (read.txt), blood cell lines of six people (RESULT.md: carriers and the pooled others; per person fig.py)
rd = {}
for l in open(W + 'r2697_tor1aip1_graph/read.txt'):
    m = re.match(r'(\w+) reads by acceptor node (\{.*?\})', l)
    if m: d = eval(m[2], {}); rd[m[1]] = [int(d.get('upstream (+3 bp)', 0)), int(sum(d.values()))]
for n, a, k, t in re.findall(r"\('(HG\d+)','(. / .)',(\d+),(\d+)\)", open(W + 'r2697_tor1aip1_graph/fig.py').read()): rd[n] = [int(k), int(t)]
assert set(rd) == set(SP) | {'HG00741', 'HG00673', 'HG02027', 'HG002', 'HG03579', 'HG03050'}
gene['reads'] = rd; gene['panel'] = float(re.search(r'(0\.\d+) of 300 human haplotypes', open(W + 'r2697_tor1aip1_graph/RESULT.md').read())[1])
# 2 the same test at many splice sites (row 2696)
s = open(W + 'r2696_panel_splice_sites_2/score.txt').read(); m = re.search(r'U1 .*?with (\d+)/(\d+) = \S+ without (\d+)/(\d+)', s); sites = list(map(int, m.groups()))
# 3 copies (row 2695): per family the copy number of every human haplotype and the apes
T = tsv(W + 'r2695_panel_copies_ape_rna/families.tsv'); D = W + 'r2695_panel_copies_ape_rna/places/'
side = {a: [sum(int(r[a]) < int(r['human_min']) and r[a] != r['chm13'] for r in T), sum(int(r['human_min']) <= int(r[a]) <= int(r['human_max']) and r[a] != r['chm13'] for r in T), sum(int(r[a]) > int(r['human_max']) and r[a] != r['chm13'] for r in T)] for a in APE}
H = [l.strip() for l in open(W + 'r2527_ren_constraint_150/haps.txt') if l.strip()]; cnt = {h: collections.Counter(l.split('\t', 1)[0] for l in open(f'{D}{h}.tsv')) for h in H}
PICK = [('SRGAP2', 'SRGAP2C'), ('NOTCH2', 'NOTCH2'), ('ARHGAP11', 'ARHGAP11B'), ('BOLA2', 'BOLA2'), ('TBC1D3', 'TBC1D3L'), ('NPIP', 'NPIPB2'), ('GOLGA8', 'GOLGA8CP'), ('GOLGA6L', 'GOLGA6L6'), ('ZC3H11B', 'ZC3H11B'), ('RABL2', 'RABL2A'), ('ANKRD18', 'ANKRD18CP'), ('ADAMTS7', 'ADAMTS7P3')]
fam = []
for n, g in PICK:
    r = next(r for r in T if g in r['genes'].split(',')); c = collections.Counter(cnt[h][r['family']] for h in H)
    fam.append(dict(name=n, human=sorted(c.items()), chm13=int(r['chm13']), copies=[int(r[a]) for a in APE], rna=[int(r[a + '_rna']) for a in SP]))
m = re.search(r'above range (\d+)/(\d+) = \S+ same number (\d+)/(\d+)', open(W + 'r2695_panel_copies_ape_rna/score.txt').read()); assert m
copies = dict(families=len(T), haplotypes=len(H), side=side, fam=fam, used=list(map(int, m.groups())))
# 4 one table of splice junctions for six apes (row 2538, job 2)
J = collections.Counter(); K = collections.Counter(); n = 0
for r in tsv(R + 'pan/pan.junctions.tsv'):
    n += 1; K[r['class']] += 1
    if r['judged'] != '6': continue
    J['-'.join(a for a in SP if r[a] == 'used')] += 1
sm = open(R + 'pan/summary.txt').read(); m = re.search(r'P3 tree: (\S+) of (\d+) junctions .*? v relabelled (\S+)', sm)
mid = {k: v for k, v in J.items() if 2 <= len(k.split('-')) <= 4}; assert sum(mid.values()) == int(m[2]), (sum(mid.values()), m[2])
p2 = re.search(r'P2 sisters (\S+) / (\S+) v other pairs mean (\S+)', sm)
junc = dict(total=n, classes=K, judged=J, tree=[float(m[1]), int(m[2]), float(m[3])], pairs=[float(x) for x in p2.groups()])
# 5 what lies on the family graphs of one run (job 1), and 302 haplotypes folded (row 2586, rerun of 22 December)
A = tsv(R + 'a1/g.graph/aggregate.tsv'); G = [r for r in A if r['status'] == 'graph']; tot = lambda k: sum(int(r[k]) for r in G)
run = dict(families=len(A), on_graph=len(G), copies=tot('copies'), transcripts=tot('transcript_paths'), haplotypes=tot('haplotype_paths'), reads=tot('reads'))
s = open(W + 'r2586_panel_alleles_unseen/RESULT.md').read(); m = re.search(r'Graph (\S+) Mb for (\S+) Gb of copies', s); assert '100 of 100, every path exact' in s
fold = dict(families=100, haplotypes=302, gb=float(m[2]), mb=float(m[1]))
# 6 heterozygous sites read off 24 family graphs that hold both haplotypes of HG002 (row 2304)
l = next(l for l in open(sys.argv[3]) if l.startswith('| 2304 ')); m = re.search(r'precision (\d+) of (\d+) = \S+, recall (\d+) of (\d+).*?one haplotype ([\d,]+) of ([\d,]+)', l); hap = list(map(num, m.groups()))
json.dump(dict(gene=gene, sites=sites, copies=copies, junctions=junc, run=run, fold=fold, hap=hap), sys.stdout, separators=(',', ':'))
