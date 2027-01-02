"""The other page tables: tables.py OUT PAGE_TABLES score_B.txt"""
import sys, csv, re, collections, os
O, P, SB = sys.argv[1:]; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from score_A import parse, acc
W = lambda n, h, rows: open(f'{P}/{n}', 'w').write('\t'.join(h) + '\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in rows))
A = O + '/A/'; fs = frozenset; C = [fs(['PTR', 'PPA']), fs(['HSA', 'PTR', 'PPA']), fs(['HSA', 'PTR', 'PPA', 'GGO']), fs(['PPY', 'PAB']), fs(['HSA', 'PTR', 'PPA', 'GGO', 'PPY', 'PAB'])]
h = ['method', 'chimpanzee + bonobo', '+ human', '+ gorilla', 'two orangutans', 'great apes', 'kind', 'note']; rows = []
boot = {fs(l[1].split('+')): int(l[2]) for l in (x.rstrip('\n').split('\t') for x in open(A + 'pars.summary.tsv')) if l[0] == 'gene_bootstrap_of_1000'}
rows.append(['maximum parsimony'] + [f'{boot[c] / 10:g}' for c in C] + ['mp', 'no substitution model; genes resampled 1,000 times'])
name = {'JC': 'Jukes-Cantor', 'K80': 'Kimura 2-parameter', 'HKY+F': 'HKY', 'GTR+F': 'GTR', 'GTR+F+G4': 'GTR, rates vary between sites (gamma)', 'GTR+F+R4': 'GTR, rates vary (4 free classes)'}
for m, n in name.items():
    t = set(parse(open(f'{A}m.{m}.treefile').read())); bic = float(re.search(r'BIC\) score: ([\d.]+)', open(f'{A}m.{m}.iqtree').read()).group(1))
    rows.append([f'maximum likelihood, {n}'] + ['found' if c in t else 'absent' for c in C] + ['ml', f'BIC {bic / 1e6:.2f} million'])
for m, n in (('raw', 'neighbour joining, plain distance'), ('K80', 'neighbour joining, Kimura distance')):
    t = set(parse(open(f'{A}nj.{m}.nwk').read())); rows.append([n] + ['found' if c in t else 'absent' for c in C] + ['nj', ''])
def astral(f):
    s = open(f).read(); s = re.sub(r"'\[[^\]]*?localPP=([\d.e-]+)[^\]]*\]'", r'\1', s); s = re.sub(r"'\[[^\]]*\]'", '', s); out = {}; st = []; last = None
    for tok in re.findall(r'[(),]|[^(),;\s]+', s):
        if tok == '(': st.append([])
        elif tok == ')': x = fs().union(*st.pop()); last = x; (st[-1].append(x) if st else None)
        elif tok == ',': last = None
        elif last is None: st[-1].append(fs([tok.split(':')[0]]))
        elif tok.split(':')[0]: out[last] = float(tok.split(':')[0])
    return out
a, b = astral(A + 'astral.tre'), astral(O + '/B/fam.astralpro.tre'); ng = sum(1 for _ in open(A + 'genes.names'))
rows.append(['ASTRAL, one tree per gene'] + [f'{100 * a[c]:.4g}' for c in C] + ['co', f'{ng:,} gene trees'])
rows.append(['ASTRAL-Pro, multi-copy families only'] + [f'{100 * b[c]:.4g}' for c in C] + ['co', '18 family trees, among them TBC1D3, NPIP and NBPF'])
g = {}
for l in open(A + 'gcf.cf.stat'):
    if re.match(r'\d', l): c = l.split('\t'); g[c[0]] = float(c[1])
order = ['12', '11', '10', '13', '9']; rows.append(['share of single-gene trees with the branch'] + [f'{g[k]:.0f}' for k in order] + ['gcf', 'not a support value: how often one gene alone shows it'])
W('methods.tsv', h, rows)
ml = {l.split('\t')[0]: set(parse(l.split('\t')[1])) == set(acc) for l in open(A + 'chrom.ml.tsv')}
W('chrom.tsv', ['chrom', 'genes', 'ml', 'mp', 'mp_shuffled'], [(r['chrom'], r['genes'], int(ml[r['chrom']]), r['accepted_is_best'], r['shuffled_accepted_is_best']) for r in csv.DictReader(open(A + 'pars.chrom.tsv'), delimiter='\t')])
R = list(csv.DictReader(open(A + 'genes.tree.tsv'), delimiter='\t')); tri = collections.Counter(r['trio'] for r in R if r['trio_branch'] and float(r['trio_branch']) > 1e-5)
W('trio.tsv', ['pair', 'genes'], [(n, tri[k]) for k, n in (('human+chimp', 'human and chimpanzee'), ('chimp+gorilla', 'chimpanzee and gorilla'), ('human+gorilla', 'human and gorilla'))])
x = sorted((int(r['informative_sites']), int(r['ml_is_accepted'])) for r in R if r['chrom'][3:].isdigit() and int(r['chrom'][3:]) % 2 == 0)
q = [x[i * len(x) // 5:(i + 1) * len(x) // 5] for i in range(5)]; W('fifths.tsv', ['from', 'to', 'genes', 'share'], [(y[0][0], y[-1][0], len(y), f'{sum(v for _, v in y) / len(y):.3f}') for y in q])
T = [l.rstrip('\n').split('\t') for l in open(A + 'pars.summary.tsv')]; t = [int(l[2]) for l in T if l[0] == 'tree']
W('facts.tsv', ['what', 'value'], [('mp_margin', f'{t[1] - t[0]:,}'), ('astral_genes', f'{ng:,}')])
fam = [l.split() for l in open(SB).read().split('share_boot95\n')[1].strip().split('\n')]
fam.sort(key=lambda r: (-(float(r[7]) + float(r[8])), r[0])); W('families.tsv', ['family', 'tips', 'species', 'sites', 'informative', 'phi_p', 'boot_median', 'mp', 'nj', 'jc', 'boot95', 'model'], fam)
