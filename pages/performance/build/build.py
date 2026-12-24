#!/usr/bin/env python3
"""build.py OUT.html: the tab "Performance": assembly and quantification of Rustle, StringTie, FLAIR and IsoQuant on every dataset,
simulated and real, from the tables of pages/pseudocode/{simulations,lrgasp} and pages/comparison (nothing is typed in). The closed
sections open the detailed pages (simulations.html, comparison/, lrgasp.html), which site.py builds beside this one.
A dataset without a table for a view is left out of that view; LRGASP rows appear when its tables hold all four tools."""
import collections, json, os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); P = f'{H}/../..'; SIM, CMP, LR = f'{P}/pseudocode/simulations/tables', f'{P}/comparison/tables', f'{P}/pseudocode/lrgasp/tables'
T = ['Rustle', 'StringTie', 'FLAIR', 'IsoQuant']; tsv = lambda p: [l.rstrip('\n').split('\t') for l in open(p) if l.strip() and l[0] != '#']
OWN = [('dme', 'Fly', 0), ('mmu', 'Mouse', 0), ('dre', 'Zebrafish', 0), ('sce', 'Yeast', 0), ('es', 'Mouse ES cells', 1), ('heart', 'Mouse heart', 1)]
APE = [('A119b', 'Human testis A119b'), ('HG002_kinnex.t2t', 'Human HG002'), ('OR6737', 'Gorilla testis'), ('GGO_KB3781_fib_mm', 'Gorilla fibroblast'), ('PTR_mm', 'Chimpanzee testis'), ('PTR_AG18354_lcl_mm', 'Chimpanzee lymphoblast'),
       ('PPA_mm', 'Bonobo testis'), ('PPA_PR00251_fib_mm', 'Bonobo fibroblast'), ('PPY_mm', 'Bornean orangutan testis'), ('PPY_AG05252_fib_mm', 'Bornean orangutan fibroblast'), ('PAB_mm', 'Sumatran orangutan testis'), ('PAB_AG06213_fib_mm', 'Sumatran orangutan fibroblast')]
QUANT = [('HSA', 'Human'), ('GGO', 'Gorilla'), ('PTR', 'Chimpanzee'), ('PPA', 'Bonobo'), ('PPY', 'Bornean orangutan'), ('PAB', 'Sumatran orangutan')]
G = ['Simulated reads', 'Spike-ins in real reads', 'Real reads']; A, Q, C = [], [], []   # A, Q: [view, group, dataset, [per tool: [per measure: value or None, ...], note]]; C: [real, dataset, [per tool: counts per class]]
n0 = '{:,}'.format

# ---------- assembly: precision, share found
def asm(view, g, name, cells):   # cells: tool -> (reported, correct, of)
    assert all(0 <= c <= r and c <= of for r, c, of in cells.values()), (view, name, cells)
    A.append([view, g, name, [[[c / r if r else None, c / of], f'{n0(c)} correct of {n0(r)} reported; {n0(of)} to find'] if t in cells else None for t in T for r, c, of in [cells.get(t, (0, 0, 1))]]])
def table(p, own):   # rustle chain-eval table: "union N", then name, reported, correct
    L = tsv(p); return int(L[0][0].split()[1]), {('Rustle' if f[0] == own else f[0]): (int(f[1]), int(f[2])) for f in L[1:] if f[0] == own or f[0] in T[1:]}
def guided(p):       # rustle chain-eval guided-classes
    X = {f[0]: f for f in tsv(p)}; return int(X['guided'][1]), int(X['hidden'][1]), {t: (int(X[f'{t} -G' if t == 'StringTie' else f'{t} guided'][1]), sum(map(int, X[f'{t} -G' if t == 'StringTie' else f'{t} guided'][2:4]))) for t in T}
S = {(f[0], f[1]): f for f in tsv(f'{SIM}/scores.end2.tsv')}
for i, name, real in OWN:
    of = int(S[i, 'union'][2]) if real else int(S[i, 'Rustle'][6])
    asm('p', 2 * real, name, {t: (int(S[i, t][2]), int(S[i, t][3]), of) for t in T})
    if os.path.exists(p := f'{SIM}/fair/{i}.txt'):
        u, r = table(p, 'Rustle_def'); assert table(p, 'Rustle_pri')[1]['Rustle'] == tuple(map(int, S[i, 'Rustle'][2:4])), i
        asm('m', 2 * real, name, {t: (*r[t], u if real else of) for t in T})
    if os.path.exists(p := f'{SIM}/guided/{i}.classes.txt'):
        u, _, r = guided(p); asm('g', 2 * real, name, {t: (*r[t], u if real else of) for t in T})
sirv = {f[0]: (int(f[2]) + int(f[6]), int(f[2]), int(f[4])) for f in tsv(f'{SIM}/sirv.end2.txt') if f[1:2] == ['found']}; asm('p', 1, 'SIRV, spliced (mouse ES)', sirv)
for i, lab in (('es', 'mouse ES'), ('heart', 'mouse heart')): asm('p', 1, f'ERCC, unspliced ({lab})', {f[0]: (int(f[1]) + int(f[3]), int(f[1]), int(f[2])) for f in tsv(f'{SIM}/ercc.{i}.txt') if f[0] in T})
for i, name in APE:
    for view, f, own in (('p', 'tab1.txt', 'Rustle'), ('m', 'fair.tab.txt', 'Rustle_def')): u, r = table(f'{CMP}/score/{i}/{f}', own); asm(view, 2, name, {t: (*r[t], u) for t in T})
    u, _, r = guided(f'{CMP}/score/{i}/gcheck.txt'); asm('g', 2, name, {t: (*r[t], u) for t in T})
R = json.load(open(f'{LR}/results_c1.json'))['results']
for v, suf in (('m', ''), ('g', ', guided')):   # LRGASP counts a transcript as found only with its ends; Rustle ran at its default seeding there
    four = lambda s: all(t + suf in R.get(s, {}) for t in T) and 'StringTie' in R.get(s, {})   # before the rerun with the four tools, "FLAIR" and "IsoQuant" were the consortium's guided entries
    for s, name in (('hsim', 'Human, LRGASP (ends count)'), ('msim', 'Mouse, LRGASP (ends count)')):
        if four(s): A.append([v, 0, name, [[[x['precision'], x['sensitivity']], f"{n0(x['TP'])} of {n0(x['truth'])} found with correct ends; {n0(x['models'])} reported"] for t in T for x in [R[s][t + suf]['sim']['all']]]])
    for s, name in (('wtc', 'human WTC11'), ('es', 'mouse ES, LRGASP')):
        if four(s): A.append([v, 1, f'SIRV, spliced ({name})', [[[x['precision'], x['sensitivity']], f"{x['TP']} of {x['truth']} found with correct ends; {x['models']} reported"] for t in T for x in [R[s][t + suf]['spikes']['spliced']]]])

# ---------- quantification: given an amount, within 2-fold, rank agreement (loci, then transcripts)
def quant(view, g, name, f): Q.append([view, g, name, [f(t) for t in T]])
one = lambda x, n: [x['quantified'] / n, x['within2x'] / n, x['SCC']]
for i, name in QUANT:
    o = json.load(open(f'{CMP}/quant/{i}.nomt.json'))
    for v, s in (('p', 'P'), ('m', 'M')):
        def f(t, X=o['settings'][s]): x = X['Rustle counted' if t == 'Rustle' else t]; return [one(x['locus'], o['loci']), one(x['transcript'], o['spliced']), f"{n0(x['locus']['quantified'])} of {n0(o['loci'])} loci, {n0(x['transcript']['quantified'])} of {n0(o['spliced'])} transcripts given an amount"]
        quant(v, 0, name, f)
        if v == 'm':
            def f(t, X=o['settings'][s]): x = X['Rustle counted' if t == 'Rustle' else t]['by']['similar']; return [one(x, x['n']), None, f"{x['quantified']} of {x['n']} loci given an amount"]
            quant(v, 1, name, f)
W = json.load(open(f'{CMP}/quant/wtc.json')); w = lambda k, t: W[k]['Rustle counted' if t == 'Rustle' else t]
quant('p', 2, 'Human WTC11, SIRV + ERCC', lambda t: [[x['quantified'], x['within2x'], x['SCC']] for x in (w('spike', t)['loci'], w('spike', t)['transcripts'])] + [f"{w('spike', t)['loci']['n']} loci, {w('spike', t)['transcripts']['n']} transcripts of known amount"])
quant('p', 3, 'Human WTC11, 3 replicates', lambda t: [[x['all3'], None, x['SCC']] for x in (w('rep', t)['loci'], w('rep', t)['transcripts'])] + ['found in all three; agreement between replicates, no known amount'])
own = [json.load(open(f'{LR}/results_c1.json'))['submitted'][i]['FLAIR']['spikes']['spliced'] for i in ('wtc', 'es')]; assert own[0] == own[1]   # one sentence serves both samples
NOTE = f"LRGASP spike-ins: FLAIR depends on its settings; its authors' own run, with the annotation, finds {own[0]['TP']} of {own[0]['truth']} at precision {own[0]['precision']:.2f}."
B = json.load(open(f'{LR}/quant.B.json'))
for v, suf in (('m', ''), ('g', ', guided')):
    for s, name in (('human', 'Human, LRGASP'), ('mouse', 'Mouse, LRGASP')):
        if all(t + suf in B['sim'][s] for t in T): quant(v, 0, name, lambda t: (lambda x: [None, [x['n'] / x['truth_expressed'], None, x['all_truth']['SCC']], f"{n0(int(x['n']))} of {n0(x['truth_expressed'])} transcripts given an amount"])(B['sim'][s][t + suf]))
    for s in ('WTC11', 'H1-mix', 'H1-hESC', 'H1-DE'):
        if all(t + suf in B['pet'] for t in T): quant(v, 2, f'Human {s}, SIRV + ERCC', lambda t: (lambda x: [None, [(69 * x['SIRV'] + 15 * x['Long SIRV'] + 92 * x['ERCC']) / 176, None, None], '176 spike-ins; mean of 3 replicates'])(B['pet'][t + suf][s]))
QG = ['Simulated reads, real expression', 'Simulated reads, only loci with a near-identical copy', 'Spike-ins in real reads', 'Real reads, replicates']

# ---------- what the transcripts are (SQANTI3)
CLS = [('Known', ('full-splice_match',)), ('Part of a known one', ('incomplete-splice_match',)), ('New mix of known sites', ('novel_in_catalog',)), ('New splice site', ('novel_not_in_catalog',)), ('Elsewhere', None)]
K = collections.defaultdict(collections.Counter)
for f in tsv(f'{SIM}/sqanti_categories.tsv')[1:] + tsv(f'{H}/../tables/sqanti.tsv'): K[f[0], f[1]][f[2]] += int(f[3])
for i, name, real in [x for x in OWN if x[0] != 'sce'] + [(i, n, 1) for i, n in APE]:
    c = [K[i, t.lower()] for t in T]; assert all(c), i
    C.append([real, name, [[x[k[0]] for _, k in CLS[:4] for x in [y]] + [sum(y.values()) - sum(y[k[0]] for _, k in CLS[:4])] for y in c]])
    s = next(a for a in A if a[0] == 'p' and a[2] == name)   # same runs: known transcripts here = correct ones there (0.3 %)
    assert abs(C[-1][2][0][0] / int(s[3][0][1].split()[0].replace(',', '')) - 1) < 0.003, (name, C[-1][2][0][0], s[3][0][1])

# ---------- gffcompare: precision and sensitivity at six levels (against the whole annotation or answer key), and class codes of the same primary runs as C
LEV = ['Base', 'Exon', 'Intron', 'Intron chain', 'Transcript', 'Locus']; F, E = [], []
CODE = [('Same introns (=)', '='), ('Contains or contained (c k)', 'ck'), ('Shares a junction (j)', 'j'), ('Retained intron (m n)', 'mn'), ('Other overlap (o e)', 'oe'), ('Opposite strand (x s)', 'xs'), ('Inside an intron (i y)', 'iy'), ('Between genes (u p)', 'up')]
def stats(p):   # tool -> ([[precision, sensitivity] per level], note, matching chains)
    out = {}
    for b in open(p).read().split('#= Summary for dataset: ')[1:]:
        t = {'rustle': 'Rustle', 'stringtie': 'StringTie', 'flair': 'FLAIR', 'isoquant': 'IsoQuant'}.get(re.split(r'[_.]', b)[0].lower())
        if not t: continue   # bambu, off the page
        lv = {m[0].strip(): [float(m[2]) / 100, float(m[1]) / 100] for m in re.findall(r'^ *([A-Z][a-z ]+) level: +([\d.]+) +\| +([\d.]+)', b, re.M)}; assert list(lv) == LEV and t not in out, (p, t, list(lv))
        q, r = [int(re.search(x + r' mRNAs : +(\d+)', b)[1]) for x in ('Query', 'Reference')]; c, x, l = [int(re.search(f'Matching {k}: +(\\d+)', b)[1]) for k in ('intron chains', 'transcripts', 'loci')]
        out[t] = ([lv[k] for k in LEV], f'{n0(q)} reported; {n0(r)} in the reference; matching: {n0(c)} intron chains, {n0(x)} transcripts, {n0(l)} loci', c)
    assert set(out) == set(T), (p, list(out)); return out
cc = collections.defaultdict(collections.Counter)
for f in tsv(f'{SIM}/class_codes.tsv')[1:]: cc[f[0], f[1]][f[2]] += int(f[3])
for i, a in json.load(open(f'{CMP}/classes/counts.json')).items():
    for t, k in (('rustle', next(x for x in ('rustle_primary', 'rustle') if x in a['a'])), ('stringtie', 'stringtie'), ('flair', 'flair'), ('isoquant', 'isoquant')):
        for c, x in a['a'][k].items():
            if c.endswith('|multi'): cc[i, t][c[0]] += x
for i, name, real in [x for x in OWN if x[0] != 'sce'] + [(i, n, 1) for i, n in APE]:
    own = i in dict((x[0], 1) for x in OWN); s = stats(f'{SIM}/gffcompare/{i}.stats' if own else f'{CMP}/score/{i}/g1/cmp.stats')
    lev = lambda view, x: F.append([view, 2 * real, name, [[*x[t][0], x[t][1]] for t in T]]); lev('p', s)
    m = stats(f'{SIM}/gffcompare/{i}.mm.stats' if own else f'{CMP}/score/{i}/g4/cmp.stats'); lev('m', m)   # every tool with its multimapper switch on: the assemblies of view m above
    for t, x in zip(T, next(a for a in A if a[0] == 'm' and a[2] == name)[3]):
        k = int(x[1].split()[0].replace(',', '')); assert abs(k - m[t][2]) <= .01 * k, (i, t, 'chains matched, gffcompare against the secondary view', m[t][2], k)
    if not own: lev('g', stats(f'{CMP}/score/{i}/g2/cmp.stats'))
    row = [[sum(cc[i, t.lower()][k] for k in ks) for _, ks in CODE] for t in T]; E.append([real, name, row])
    for t, r in zip(T, row):
        n = sum(cc[i, t.lower()].values()); assert n and n - sum(r) <= .002 * n, (i, t, n, sum(r))
        assert abs(r[0] - s[t][2]) <= .005 * s[t][2], (i, t, 'class = against matching intron chains', r[0], s[t][2])

best = lambda rows, k: sum(max((x[0][k], t) for x, t in zip(r[3], T) if x and x[0][k] is not None)[1] == 'Rustle' for r in rows)
for v in 'pmg':
    for g in range(3): X = [r for r in A if r[0] == v and r[1] == g]; X and print('assembly', v, G[g], len(X), 'datasets; Rustle most precise', best(X, 0), 'finds most', best(X, 1))
sizes = {v: (sum(r[0] == v for r in A), sum(r[0] == v for r in Q)) for v in 'pmg'}; print(sizes, len(C))
MORE = [('simulations', 'Fly, mouse, zebrafish, yeast; mouse ES and heart', 'simulations.html'), ('comparison', 'Human and apes: RefSeq or CAT, class codes, full output', 'comparison/index.html'), ('quantification', 'Quantification: more measures', 'comparison/quant.html'), ('lrgasp', 'LRGASP benchmark', 'lrgasp.html')]
head = open(f'{P}/pseudocode/rules/head.html').read(); head = head[:head.index('</head>')] if '</head>' in head else head
head = re.sub(r'<meta name="claude:search"[^>]*>', '<meta name="claude:search" content="How FLAIR, IsoQuant, Rustle and StringTie assemble and quantify transcripts from long reads, on one page: precision and share found, detection and accuracy of the amounts, and the kinds of transcripts reported, on simulated reads, spike-ins and real human, ape and mouse libraries. Switch between primary alignments, secondary alignments and a partial annotation; detailed pages fold out.">', head).replace('<title>Simulations</title>', '<title>Rustle: assembly and quantification</title>')
s = open(f'{H}/template.html').read()
for k, v in (('/*DATA*/', json.dumps(dict(A=A, Q=Q, C=C, G=G, QG=QG, K=[c[0] for c in CLS], N=NOTE, F=F, LEV=LEV, E=E, KE=[c[0] for c in CODE]), separators=(',', ':'), ensure_ascii=False).replace('</', '<\\/')), ('<!--MORE-->', ''.join(f'<details id="{i}"><summary>{t}</summary><iframe data-src="{u}" title="{t}"></iframe></details>' for i, t, u in MORE))): assert s.count(k) == 1, k; s = s.replace(k, v)
s = re.sub(r'(-?\d+\.\d{4})\d+', r'\1', s); open(sys.argv[1], 'w').write(head + s)
print(len(re.sub(r'<style.*?</style>|<script.*?</script>|<[^>]+>', ' ', s, flags=re.S).split()), 'words outside the charts')
