"""reads_table.py T BAM OUT.json: classes of the introns of `rustle xlift compare`, share of each class NCBI annotates in the ape and in human,
and examples by rule: status lacks, annotated in human and not in the ape, used by >= 80 % of the human reads there and by >= 10 reads, human gene outside
segmental duplications, >= 20 primary ape reads aligned across the place (counted here from the BAM, 10 bases beyond both ends), one per gene, most ape reads first."""
import csv, gzip, json, os, re, sys
from collections import Counter, defaultdict
import pysam
D = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); T, bam, out = sys.argv[1:4]
APE = f"{os.environ['APE_GENOMES']}/{T}/{T}_genomic.gff" if T != 'GGO' else os.path.expanduser('~/data/denovo_eval/GGO_genomic.gff')
def introns(path, ren=None):
    ex, w = defaultdict(list), {}
    for l in (gzip.open(path, 'rt') if path.endswith('.gz') else open(path)):
        if l[0] == '#': continue
        f = l.split('\t')
        if ren is not None and f[2] == 'region' and 'genome=chromosome' in f[8]: ren[f[0]] = 'chr' + re.search(r'chromosome=([^;]+)', f[8])[1]
        if f[2] == 'exon' and (p := re.search(r'Parent=([^;]+)', f[8])): ex[p[1]].append((int(f[3]) - 1, int(f[4]))); w[p[1]] = (f[0], f[6], (re.search(r';gene=([^;\n]+)', f[8]) or [0, '?'])[1])
    I = {}
    for p, e in ex.items():
        e.sort(); c, s, g = w[p]; c = (ren or {}).get(c, c)
        for a, b in zip(e, e[1:]): I[c, s, a[1], b[0]] = g
    return I
hum = introns(f'{D}/dl/hs1.refseq.gff.gz', {}); ape = introns(APE); assert any(k[0] == 'chr1' for k in hum)
K = {'shared': 'used', 'dropped': 'used', 'lacks': 'not_used', 'weak': 'unclear', 'shifted': 'unclear', 'moved': 'unclear', 'no_site': 'no_site', 'not_judged': 'few'}
n, ia, ih, cand = Counter(), Counter(), Counter(), []
sd = defaultdict(list)
for l in open(os.path.expanduser('~/data/chm13/chm13v2.0.fa.sedef.bed')):
    f = l.split('\t'); sd[f[0]].append((int(f[1]), int(f[2]))) if l[0] != '#' else 0
R = list(csv.DictReader(open(f'{D}/runs/reads/{T}/x.xcmp.junctions.tsv'), delimiter='\t'))
for r in R:
    k = K[r['status']]; h = hum.get((r['a_contig'], r['a_strand'], int(r['a_start']), int(r['a_end']))); a = (r['b_contig'], r['b_strand'], int(r['b_start']), int(r['b_end'])) in ape
    n[k] += 1; ia[k] += a; ih[k] += h is not None
    if r['status'] == 'lacks' and h and not a and not h.startswith('LOC') and float(r['a_share']) >= .8 and float(r['a_reads']) >= 10 and not any(x < int(r['a_end']) and y > int(r['a_start']) for x, y in sd[r['a_contig']]): cand.append((h, r))
B = pysam.AlignmentFile(bam); ex = []
for h, r in cand:
    c, s, e = r['b_contig'], int(r['b_start']), int(r['b_end']); o = Counter(); tot = 0; through = 0
    for x in B.fetch(c, max(0, s - 10), e + 10):
        if x.is_secondary or x.is_supplementary or x.reference_start > s - 10 or x.reference_end < e + 10: continue
        p = x.reference_start; js = []; tot += 1
        for op, l in x.cigartuples:
            if op == 3: js.append((p, p + l))
            if op in (0, 2, 3, 7, 8): p += l
        js = [j for j in js if j[0] < e and j[1] > s]; o[tuple(js)] += 1
    use = sum(v for k, v in o.items() if (s, e) in k)
    if tot >= 20: ex.append(dict(gene=h, human=f"{r['a_contig']}:{int(r['a_start']) + 1}-{r['a_end']}", human_reads=int(float(r['a_reads'])), human_share=float(r['a_share']), ape=f'{c}:{s + 1}-{e}', across=tot, use=use, top=[[list(map(list, k)), v] for k, v in o.most_common(2)]))
best = {}
for x in sorted(ex, key=lambda x: -x['across']): best.setdefault(x['gene'], x)
res = dict(T=T, n=n, ape=ia, human=ih, total=len(R), candidates=len(cand), examples=list(best.values())[:8], n_examples=len(best), with_use=sum(x['use'] > 0 for x in best.values()))
json.dump(res, open(out, 'w'), indent=1)
print(T, 'introns', len(R), 'candidates', len(cand), 'genes with >= 20 reads across', len(best), 'of these any read uses it', res['with_use'])
for k in n: print('  ', k, n[k], f'{n[k] / len(R):.3f}', 'NCBI ape', f'{ia[k] / n[k]:.3f}', 'NCBI human', f'{ih[k] / n[k]:.3f}')
for x in res['examples']: print('  ', x)
