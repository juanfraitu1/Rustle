#!/usr/bin/env python3
"""build.py OUT_DIR: the tabs "Assembly" (performance.html) and "Quantification" (quantification.html): one template, the same layout,
Rustle, StringTie, FLAIR and IsoQuant on every dataset, simulated and real, from the tables of pages/pseudocode/{simulations,lrgasp} and pages/comparison (nothing is typed in). The closed
sections open the detailed pages (simulations.html, comparison/, lrgasp.html), which site.py builds beside these.
A dataset without a table for a view is left out of that view; LRGASP rows appear when its tables hold all four tools."""
import collections, itertools, json, os, re, statistics, sys
H = os.path.dirname(os.path.abspath(__file__)); P = f'{H}/../..'; SIM, CMP, LR = f'{P}/pseudocode/simulations/tables', f'{P}/comparison/tables', f'{P}/pseudocode/lrgasp/tables'
T = ['Rustle', 'StringTie', 'FLAIR', 'IsoQuant']; tsv = lambda p: [l.rstrip('\n').split('\t') for l in open(p) if l.strip() and l[0] != '#']
OWN = [('dme', 'Fly', 0), ('mmu', 'Mouse', 0), ('dre', 'Zebrafish', 0), ('sce', 'Yeast', 0), ('es', 'Mouse ES cells', 1), ('heart', 'Mouse heart', 1)]
APE = [('A119b', 'Human testis A119b'), ('HG002_kinnex.t2t', 'Human HG002'), ('OR6737', 'Gorilla testis'), ('GGO_KB3781_fib_mm', 'Gorilla fibroblast'), ('PTR_mm', 'Chimpanzee testis'), ('PTR_AG18354_lcl_mm', 'Chimpanzee lymphoblast'),
       ('PPA_mm', 'Bonobo testis'), ('PPA_PR00251_fib_mm', 'Bonobo fibroblast'), ('PPY_mm', 'Bornean orangutan testis'), ('PPY_AG05252_fib_mm', 'Bornean orangutan fibroblast'), ('PAB_mm', 'Sumatran orangutan testis'), ('PAB_AG06213_fib_mm', 'Sumatran orangutan fibroblast')]
QUANT = [('HSA', 'Human'), ('GGO', 'Gorilla'), ('PTR', 'Chimpanzee'), ('PPA', 'Bonobo'), ('PPY', 'Bornean orangutan'), ('PAB', 'Sumatran orangutan')]
G = ['Simulated reads', 'Spike-ins in real reads', 'Real reads, judged by RefSeq (mouse: GENCODE)', 'The same human and ape reads, judged by CAT']; A, Q, C, M = [], [], [], []   # A, Q: [view, group, dataset, [per tool: [left, right] per menu entry, note]]; C: [real, dataset, [per tool: counts per class]]; M: [view, group, dataset, [transcripts, loci: [per tool: counts per class] or None]]
n0 = '{:,}'.format

# ---------- assembly: precision, share found
WH = json.load(open(f'{CMP}/quant/whole.json')); WO = json.load(open(f'{CMP}/quant/whole_own.json')); cnt = lambda d, bs: sum(d.get(b, 0) for b in bs)   # comparison/jobs/quant/{whole,whole_own}.py
def asm(view, g, name, cells, two=None):   # cells: tool -> (reported, correct, of); two, simulated reads: tool -> (found, of) among the transcripts with at least 2 whole reads, for the share found (user, 26 Dec 2026)
    if two:
        assert all(two[t][0] <= c and two[t][1] <= of for t, (r, c, of) in cells.items()), (view, name)
        A.append([view, g, name, [[[c / r, two[t][0] / two[t][1]], f'{n0(c)} correct of {n0(r)} reported; {n0(two[t][0])} of {n0(two[t][1])} with at least 2 whole reads found, {n0(c)} of all {n0(of)}'] for t in T for r, c, of in [cells[t]]]]); return
    assert all(0 <= c <= r and c <= of for r, c, of in cells.values()), (view, name, cells)
    A.append([view, g, name, [[[c / r if r else None, c / of], f'{n0(c)} correct of {n0(r)} reported; {n0(of)} to find'] if t in cells else None for t in T for r, c, of in [cells.get(t, (0, 0, 1))]]])
def table(p, own):   # rustle chain-eval table: "union N", then name, reported, correct
    L = tsv(p); return int(L[0][0].split()[1]), {('Rustle' if f[0] == own else f[0]): (int(f[1]), int(f[2])) for f in L[1:] if f[0] == own or f[0] in T[1:]}
def guided(p):       # rustle chain-eval guided-classes
    X = {f[0]: f for f in tsv(p)}; return int(X['guided'][1]), int(X['hidden'][1]), {t: (int(X[f'{t} -G' if t == 'StringTie' else f'{t} guided'][1]), sum(map(int, X[f'{t} -G' if t == 'StringTie' else f'{t} guided'][2:4]))) for t in T}
S = {(f[0], f[1]): f for f in tsv(f'{SIM}/scores.end2.tsv')}
for i, name, real in OWN:
    of = int(S[i, 'union'][2]) if real else int(S[i, 'Rustle'][6])
    two = lambda v: None if real else {t: (WO[i]['found'][v][t], WO[i]['n']) for t in T}; assert real or WO[i]['all'] == of
    asm('p', 2 * real, name, {t: (int(S[i, t][2]), int(S[i, t][3]), of) for t in T}, two('p'))
    if os.path.exists(p := f'{SIM}/fair/{i}.txt'):
        u, r = table(p, 'Rustle_def'); assert table(p, 'Rustle_pri')[1]['Rustle'] == tuple(map(int, S[i, 'Rustle'][2:4])), i
        asm('m', 2 * real, name, {t: (*r[t], u if real else of) for t in T}, two('m'))
    if os.path.exists(p := f'{SIM}/guided/{i}.classes.txt'):
        u, _, r = guided(p); asm('g', 2 * real, name, {t: (*r[t], u if real else of) for t in T}, two('g'))
sirv = {f[0]: (int(f[2]) + int(f[6]), int(f[2]), int(f[4])) for f in tsv(f'{SIM}/sirv.end2.txt') if f[1:2] == ['found']}; asm('p', 1, 'SIRV, spliced (mouse ES)', sirv)
for i, lab in (('es', 'mouse ES'), ('heart', 'mouse heart')): asm('p', 1, f'ERCC, unspliced ({lab})', {f[0]: (int(f[1]) + int(f[3]), int(f[1]), int(f[2])) for f in tsv(f'{SIM}/ercc.{i}.txt') if f[0] in T})
for i, name in APE:
    for view, f, own in (('p', 'tab1.txt', 'Rustle'), ('m', 'fair.tab.txt', 'Rustle_def')): u, r = table(f'{CMP}/score/{i}/{f}', own); asm(view, 2, name, {t: (*r[t], u) for t in T})
    u, _, r = guided(f'{CMP}/score/{i}/gcheck.txt'); asm('g', 2, name, {t: (*r[t], u) for t in T})
for i, name in APE:      # the same runs against the second annotation (CAT; human: GENCODE-based)
    for view, f, own in (('p', 'tab1.txt', 'Rustle'), ('m', 'fair.tab.txt', 'Rustle_def')): u, r = table(f'{CMP}/score/{i}/cat/{f}', own); asm(view, 3, name, {t: (*r[t], u) for t in T})
AN = {f[0]: [int(x) for x in f[1:]] for f in tsv(f'{CMP}/annotations.tsv')}; pc = lambda v: '{:.0f} to {:.0f} %'.format(100 * min(v), 100 * max(v)); ape = [v for k, v in AN.items() if k != 'HSA']
TWO = (f"Two annotations: RefSeq and CAT share few transcripts ({pc([b / r for r, _, _, b in AN.values()])} of RefSeq’s have the same introns in CAT). Curated by hand in RefSeq: {100 * AN['HSA'][1] / AN['HSA'][0]:.0f} % for human, {100 * min(c / r for r, c, _, _ in ape):.1f} to {100 * max(c / r for r, c, _, _ in ape):.1f} % for the apes; the rest is predicted. ")
for i, name in QUANT:   # the reads of the Quantification tab: spliced transcripts reported and correct in the same runs
    o = json.load(open(f'{CMP}/quant/{i}.nomt.json'))
    for v, s in (('p', 'P'), ('m', 'M')): asm(v, 0, name, {t: (o['settings'][s][t]['chains_reported'], o['settings'][s][t]['chains_true'], o['spliced']) for t in T}, {t: (x['quantified'], x['n']) for t in T for x in [WH[i]['two'][s][t]]})
R = json.load(open(f'{LR}/results_c1.json'))['results']
for v, suf in (('m', ''), ('g', ', guided')):   # LRGASP counts a transcript as found only with its ends; Rustle ran at its default seeding there
    four = lambda s: all(t + suf in R.get(s, {}) for t in T) and 'StringTie' in R.get(s, {})   # before the rerun with the four tools, "FLAIR" and "IsoQuant" were the consortium's guided entries
    for s, name in (('hsim', 'Human, LRGASP (all transcripts, ends count)'), ('msim', 'Mouse, LRGASP (all transcripts, ends count)')):
        if four(s): A.append([v, 0, name, [[[x['precision'], x['sensitivity']], f"{n0(x['TP'])} of {n0(x['truth'])} found with correct ends; {n0(x['models'])} reported"] for t in T for x in [R[s][t + suf]['sim']['all']]]])
    for s, name in (('wtc', 'human WTC11'), ('es', 'mouse ES, LRGASP')):
        if four(s): A.append([v, 1, f'SIRV, spliced ({name})', [[[x['precision'], x['sensitivity']], f"{x['TP']} of {x['truth']} found with correct ends; {x['models']} reported"] for t in T for x in [R[s][t + suf]['spikes']['spliced']]]])

# ---------- quantification: [typical error = median |amount - truth| / truth of those found, share found, rank agreement]; transcripts, then loci
def quant(view, g, name, f, kinds=None):   # f(tool) -> (transcripts, loci, note), each (share found, typical error or None, rank agreement), or None
    two = lambda x: x and [x[1], x[0], x[2]]
    Q.append([view, g, name, [[two(a), two(b), n] for a, b, n in map(f, T)]])
    if kinds: M.append([view, g, name, [[kinds(t, l) for t in T] if kinds(T[0], l) else None for l in (0, 1)]])
one = lambda x, n: (x['quantified'] / n, x['MRD_reported'], x['SCC'])
def split(n, w20, w2, q): assert 0 <= w20 <= w2 + 1e-9 and w2 <= q + 1e-9 and q <= n + 1e-9, (n, w20, w2, q); return [round(max(x, 0), 1) for x in (w20, w2 - w20, q - w2, n - q)]
for i, name in QUANT:   # transcripts: only those with at least 2 whole reads (user, 26 Dec 2026); loci: all
    o = json.load(open(f'{CMP}/quant/{i}.nomt.json'))
    for v, s in (('p', 'P'), ('m', 'M')):
        X2 = lambda t, i=i, s=s: WH[i]['two'][s][t]
        X = lambda t, o=o, s=s: o['settings'][s]['Rustle counted' if t == 'Rustle' else t]; cut = lambda x: split(x['n'], x['within20'], x['within2x'], x['quantified'])
        quant(v, 0, name, lambda t: (one(X2(t), X2(t)['n']), one(X(t)['locus'], o['loci']), f"{n0(X2(t)['quantified'])} of {n0(X2(t)['n'])} transcripts with at least 2 whole reads, {n0(X(t)['transcript']['quantified'])} of all {n0(o['spliced'])}; {n0(X(t)['locus']['quantified'])} of {n0(o['loci'])} loci found"),
              lambda t, l: cut(X(t)['locus'] if l else X2(t)))
        if v == 'm': quant(v, 1, name, lambda t: (lambda x: (None, one(x, x['n']), f"{x['quantified']} of {x['n']} loci found"))(X(t)['by']['similar']), lambda t, l: cut(X(t)['by']['similar']) if l else None)
W = json.load(open(f'{CMP}/quant/wtc.json')); w = lambda k, t: W[k]['Rustle counted' if t == 'Rustle' else t]; LV = ('transcripts', 'loci')
quant('p', 2, 'Human WTC11, SIRV + ERCC', lambda t: (*[(x['quantified'], x['off'], x['SCC']) for l in LV for x in [w('spike', t)[l]]], f"{w('spike', t)['transcripts']['n']} transcripts, {w('spike', t)['loci']['n']} loci of known amount; mean of 3 replicates"),
      lambda t, l: (lambda x: split(x['n'], *[x[k] * x['n'] for k in ('within20rel', 'within2x', 'quantified')]))(w('spike', t)[LV[l]]))
quant('p', 3, 'Human WTC11, one replicate against another', lambda t: (*[(x['all3'], x['off'], x['SCC']) for l in LV for x in [w('rep', t)[l]]], 'found = in all three replicates; error = difference between two replicates'))
own = [json.load(open(f'{LR}/results_c1.json'))['submitted'][i]['FLAIR']['spikes']['spliced'] for i in ('wtc', 'es')]; assert own[0] == own[1]   # one sentence serves both samples
NOTE = f"LRGASP spike-ins: FLAIR depends on its settings; its authors' own run, with the annotation, finds {own[0]['TP']} of {own[0]['truth']} at precision {own[0]['precision']:.2f}."
IQ = [int(d) / int(t) - 1 for _, d, t in tsv(f'{H}/../tables/isoquant_polya.tsv')]
IQN = f"IsoQuant is told that the polyA tails were cut, as its log advises (--polya_trimmed). With a partial annotation, its default setting finds more correct spliced transcripts in each of the {len(IQ)} real libraries run both ways (middle value {100 * statistics.median(IQ):.0f} % more). "; assert min(IQ) > 0
B, SE = (json.load(open(f'{LR}/quant.{x}.json')) for x in ('B', 'spike_error'))
for v, suf in (('m', ''), ('g', ', guided')):
    for s, name in (('human', 'Human, LRGASP (all transcripts)'), ('mouse', 'Mouse, LRGASP (all transcripts)')):
        if all(t + suf in B['sim'][s] for t in T): quant(v, 0, name, lambda t: (lambda x: ((x['n'] / x['truth_expressed'], x['MRD'], x['all_truth']['SCC']), None, f"{n0(int(x['n']))} of {n0(x['truth_expressed'])} transcripts found"))(B['sim'][s][t + suf]))
    for s in ('WTC11', 'H1-mix', 'H1-hESC', 'H1-DE'):   # the same spike-in mix in all four; error: lrgasp/jobs/spike_error.py, the measure of the WTC11 row above
        if all(t + suf in B['pet'] for t in T): quant(v, 2, f'Human {s}, SIRV + ERCC', lambda t: (lambda x, e: (((69 * x['SIRV'] + 15 * x['Long SIRV'] + 92 * x['ERCC']) / 176, e['off'], None), None, f"{e['found']:.0f} of 176 spike-ins found, mean of 3 replicates; error on the {e['n_common']:.0f} that all four tools find: {100 * e['common']:.0f}"))(B['pet'][t + suf][s], SE[t + suf][s]))
# two tools on the same real transcripts, where no amount is known (comparison/jobs/quant/agree.py)
AG = json.load(open(f'{CMP}/quant/agree.json')); PR = [f'{a} v {b}' for a, b in itertools.combinations(sorted(T), 2)]
cell = lambda x: f"<td title=\"{n0(x['shared'])} transcripts\">{100 * x['ratio'][1]:.0f} <span class='no'>({100 * x['ratio'][0]:.0f}–{100 * x['ratio'][2]:.0f})</span></td>" if x else '<td>–</td>'
def says(a, b):   # what b says when a says 100: the middle one of the samples
    v = [100 * x if a < b else 100 / x for i, _ in APE for p in [AG[i]['pairs'].get(' v '.join(sorted((a, b))))] if p for x in [p['ratio'][1]]]; return f"<td title=\"{len(v)} samples: {min(v):.0f} to {max(v):.0f}\">{statistics.median(v):.0f}</td>"
ALL4 = ("<p class='no'>This shows only that the tools differ. It cannot show which one is right, because nobody knows the true amount. Read along a row: middle value of 12 real samples (9 with FLAIR), same transcripts.</p>"
        "<table class='tb num all'><tr><th></th>" + ''.join(f'<th>{t} says</th>' for t in sorted(T)) + '</tr>' + ''.join(f"<tr><th>When {a} says 100</th>{''.join('<td class=no>100</td>' if a == b else says(a, b) for b in sorted(T))}</tr>" for a in sorted(T)) + '</table>')
assert sum('FLAIR v Rustle' in AG[i]['pairs'] for i, _ in APE) == 9 and len(APE) == 12
EACH = ("<details id='samples'><summary>Real reads: one tool against another</summary><div class='scroll'>" + ALL4 + "<p class='no'>Middle value, and in brackets the range that holds half of the transcripts. Primary alignments; – = no amounts kept from that run.</p><table class='tb num'><tr><th></th>"
        + ''.join('<th>{} says 100,<br>{} says</th>'.format(*p.split(' v ')) for p in PR) + '</tr>' + ''.join(f"<tr><td>{n}</td>{''.join(cell(AG[i]['pairs'].get(p)) for p in PR)}</tr>" for i, n in APE) + '</table></div></details>')
# amounts against the planted truth = 100: the middle found transcript, then all genes of a kind added together (a missed gene counts as zero)
KIND = [('Transcripts<br>it finds', None), ('Genes with<br>1 to 2 reads', 'r1_2'), ('Genes with<br>3 to 10', 'r3_10'), ('Genes with<br>11 to 100', 'r11_100'), ('Genes with<br>over 100', 'r101'), ('Near-identical<br>copies', 'similar')]
def of100(t, k):
    X = [json.load(open(f'{CMP}/quant/{i}.nomt.json'))['settings']['P']['Rustle counted' if t == 'Rustle' else t] for i, _ in QUANT]
    return [100 * (x['transcript']['scale'] if k is None else x['by'][k]['sum_est'] / x['by'][k]['sum_true']) for x in X]
NEAR = {(t, k): of100(t, k) for t in sorted(T) for _, k in KIND}; m1 = lambda t, k: round(statistics.median(NEAR[t, k])); few = [m1(t, 'r1_2') for t in T]
off = max(abs(m1('Rustle', k) - 100) for k in (None, 'r11_100', 'r101')); assert off <= 5 and max(few) < 95   # the sentence below
lows = ', '.join(t + ' ' + str(m1(t, 'r1_2')) for t in sorted(T))
TC = dict(zip(T, ('--s1', '--s2', '--t3', '--t4')))   # the tool colours of the template
def dots():       # one row per kind, one dot per tool, line = the truth
    X = lambda v: 170 + 3.4 * v; H = 46; h = ''.join(f'<path d="M{X(v)} 22V{26 + H * len(KIND)}" stroke="var(--{"ink" if v == 100 else "line"})" stroke-width="{1.6 if v == 100 else 1}"/><text x="{X(v)}" y="14" text-anchor="middle">{"truth = 100" if v == 100 else v}</text>' for v in (0, 50, 100))
    for j, (n, k) in enumerate(KIND):
        y = 44 + H * j; h += f'<text x="0" y="{y + 5}">{n.replace("<br>", " ")}</text>' + ''.join(f'<circle cx="{X(m1(t, k))}" cy="{y - 9 + 6 * q}" r="5" fill="var({TC[t]})"><title>{t}: {m1(t, k)} (6 species: {min(NEAR[t, k]):.0f} to {max(NEAR[t, k]):.0f})</title></circle>' for q, t in enumerate(sorted(T))) + (f'<path d="M0 {y + 23}H590" stroke="var(--line)"/>' if j < len(KIND) - 1 else '')
    return f'<div class="qs"><svg viewBox="0 0 600 {30 + H * len(KIND)}" role="img" aria-label="Amounts of four tools against the truth, by kind of gene">{h}</svg></div>'
BIAS = ("<section id='bias'><h2>Too high or too low?</h2><p class='no'>Simulated reads, primary alignments. One dot per tool: what it says when the truth is 100. Genes with 1 to 2 reads come out low with every tool.</p>" + dots() + "</section>")
BIAST = ("<details id='biastable'><summary>Too high or too low: the numbers</summary><div class='scroll'><p class='no'>Simulated reads, where the truth is known and set to 100. Above 100 = higher than the truth, below 100 = lower. Middle value of six species. Coloured: more than 5 % away. "
        f"<b>Rustle: within {off} % for the transcripts it finds and for genes with more than 10 reads. Genes with 1 to 2 reads come out lower with every tool ({lows}).</b></p>"
        "<table class='tb num all bias'><tr><th>Truth = 100</th>" + ''.join(f'<th>{h}</th>' for h, _ in KIND) + '</tr>' + ''.join(f"<tr><th>{t}</th>" + ''.join(f'<td{" class=hi" if m1(t, k) > 105 else " class=lo" if m1(t, k) < 95 else ""} title="6 species: {min(NEAR[t, k]):.0f} to {max(NEAR[t, k]):.0f}">{m1(t, k)}</td>' for _, k in KIND) + '</tr>' for t in sorted(T))
        + "</table><p class='no'>First column: the middle transcript; a missed one is not counted. Other columns: all genes of that kind added together; a missed gene counts as zero. Primary alignments.</p></div></details>")
# what "found" counts: transcripts by their whole reads (comparison/jobs/quant/whole.py), genes by their reads; primary alignments, middle value of the six species
BW = ('0', '1', '2_4', '5'); six = lambda f: [100 * f(i) for i, _ in QUANT]
QS = {i: json.load(open(f'{CMP}/quant/{i}.nomt.json'))['settings']['P'] for i, _ in QUANT}; qk = lambda t: 'Rustle counted' if t == 'Rustle' else t
assert all(x['n'] == cnt(WH[i]['n'], ('2_4', '5')) and x['quantified'] == cnt(WH[i]['found'][s][t], ('2_4', '5')) for i in QS for s in 'PM' for t in T for x in [WH[i]['two'][s][t]])
assert all(sum(WH[i]['found']['P'][t].values()) == QS[i][qk(t)]['transcript']['quantified'] for i in QS for t in T)
td = lambda v: f'<td title="6 species: {min(v):.0f} to {max(v):.0f}">{statistics.median(v):.0f}</td>'
row = lambda h, cells, c='': f"<tr{c}><th>{h}</th>{''.join(map(td, cells))}</tr>"; COLS = [BW, ('0',), ('1',), ('2_4',), ('5',), ('2_4', '5')]
KG = ['r1_2', 'r3_10', 'r11_100', 'r101']; gn = lambda i, t, k: QS[i][qk(t)]['locus'] if k is None else QS[i][qk(t)]['by'][k]
low = six(lambda i: cnt(WH[i]['n'], '01') / cnt(WH[i]['n'], BW))
MUT = ' style="fill:var(--muted)"'
def lines(labels, vals, label):      # vals: tool -> one list of six species per point; middle value drawn
    X = lambda i: 44 + 118 * i; Y = lambda v: 226 - 2 * v; n = len(labels); h = ''.join(f'<path d="M34 {Y(v)}H{X(n - 1) + 8}" stroke="var(--line)"/><text x="26" y="{Y(v) + 4}" text-anchor="end">{v}</text>' for v in (0, 50, 100))
    ends = []
    for t in sorted(T):
        m = [statistics.median(v) for v in vals[t]]; ends.append([Y(m[-1]), t, m[-1]]); h += f'<path d="M' + 'L'.join(f'{X(i)} {Y(v):.1f}' for i, v in enumerate(m)) + f'" fill="none" stroke="var({TC[t]})" stroke-width="2.5"/>' + ''.join(f'<circle cx="{X(i)}" cy="{Y(v):.1f}" r="4.5" fill="var({TC[t]})"><title>{t}: {v:.0f} of 100 (6 species: {min(z):.0f} to {max(z):.0f})</title></circle>' for i, (v, z) in enumerate(zip(m, vals[t])))
    ends.sort()
    for a, b in zip(ends, ends[1:]): b[0] = max(b[0], a[0] + 17)
    h += ''.join(f'<text x="{X(n - 1) + 16}" y="{y + 4:.1f}" style="fill:var({TC[t]});font-weight:600">{t} {v:.0f}</text>' for y, t, v in ends)
    h += ''.join(f'<text x="{X(i)}" y="{250 + 16 * k}" text-anchor="middle"{MUT if k else ""}>{x}</text>' for i, l in enumerate(labels) for k, x in enumerate(l))
    return f'<div class="qs"><svg viewBox="0 0 500 272" role="img" aria-label="{label}">{h}</svg></div>'
mid6 = lambda f: f'{statistics.median(six(f)):.0f} %'
DEPTH = ("<section id='depth'><h2>More reads, more found</h2><p class='no'>Simulated reads, primary alignments. Found, of 100 that are really there.</p><div class='q2'><div><h3>Transcripts, by whole reads</h3>"
         + lines([(l, mid6(lambda i: cnt(WH[i]['n'], b) / cnt(WH[i]['n'], BW)) + ' of all') for l, b in (('none', ('0',)), ('1', ('1',)), ('2 to 4', ('2_4',)), ('5 or more', ('5',)))], {t: [six(lambda i: cnt(WH[i]['found']['P'][t], (b,)) / cnt(WH[i]['n'], (b,))) for b in BW] for t in T}, 'Transcripts found by the number of whole reads, four tools')
         + "<p class='no'>A whole read shows all introns of its transcript.</p></div><div><h3>Genes, by reads</h3>"
         + lines([(l,) for l in ('1 to 2', '3 to 10', '11 to 100', 'over 100')], {t: [six(lambda i: gn(i, t, k)['quantified'] / gn(i, t, k)['n']) for k in KG] for t in T}, 'Genes found by the number of reads, four tools') + '</div></div></section>')
DEPTHT = ("<details id='depthtable'><summary>Found, by the number of reads: the numbers</summary><div class='scroll'><p class='no'>The first chart counts the transcripts of the last column; “All” also counts those that got a single cut read. A whole read shows all introns of its transcript. "
         f"<b>{min(low):.0f} to {max(low):.0f} % of the simulated transcripts have no whole read or only one</b>, so at most one read shows their full structure. Simulated reads, primary alignments, middle value of six species.</p>"
         "<table class='tb num all bias'><tr><th>Transcripts<br>found, of 100</th><th>All</th><th>No whole<br>read</th><th>1 whole<br>read</th><th>2 to 4</th><th>5 or<br>more</th><th>All with 2<br>or more</th></tr>"
         + ''.join(row(t, [six(lambda i: cnt(WH[i]['found']['P'][t], bs) / cnt(WH[i]['n'], bs)) for bs in COLS]) for t in sorted(T))
         + row('Share of the transcripts, %', [six(lambda i: cnt(WH[i]['n'], bs) / cnt(WH[i]['n'], BW)) for bs in COLS], ' class="no"') + row('Share of their reads, %', [six(lambda i: cnt(WH[i]['reads'], bs) / cnt(WH[i]['reads'], BW)) for bs in COLS], ' class="no"') + '</table>'
         "<table class='tb num all bias'><tr><th>Genes found,<br>of 100</th><th>All</th><th>1 to 2<br>reads</th><th>3 to 10</th><th>11 to 100</th><th>Over 100</th></tr>"
         + ''.join(row(t, [six(lambda i: gn(i, t, k)['quantified'] / gn(i, t, k)['n']) for k in [None, *KG]]) for t in sorted(T))
         + "</table><p class='no'>Found = gets an amount. A transcript is found when all its introns are right; a gene is found when any reported transcript lies in it, right or not. "
         "The tools differ in whether they report transcripts seen in one read; how many of the reported ones are right is in the Assembly tab.</p></div></details>")
# where the true amounts come from; every number read from the tables
SP = {t: {a[0]: a[2] for a in W['spike_points'][t]} for t in ('Rustle counted', 'StringTie')}; both = sorted((SP['StringTie'][k] / v, k) for k, v in SP['Rustle counted'].items() if v > 0 and SP['StringTie'][k] > 0)
sim = {i: json.load(open(f'{CMP}/quant/{i}.nomt.json')) for i, _ in QUANT}; mid = lambda t: '{:.0f} to {:.0f}'.format(*(100 * f(o['settings']['P'][t]['transcript']['scale'] for o in sim.values()) for f in (min, max)))
far = max(both, key=lambda x: max(x[0], 1 / x[0]))[1]; cls = {i: {f[0]: int(f[1]) for f in tsv(f'{CMP}/quant/{i}.classes.tsv')} for i, _ in QUANT}; made = {round(sum(c.values()), -5) for c in cls.values()}; assert len(made) == 1
noise = [100 * sum(v for k, v in c.items() if k[0] == 'n' and not k.startswith('novel')) / sum(c.values()) for c in cls.values()]
DR = json.load(open(f'{CMP}/quant/direct.json')); wtc, = (r for r in Q if r[0] == 'p' and r[2] == 'Human WTC11, SIRV + ERCC'); wtc.append([round(DR[l]['off'], 4) for l in LV])   # grey line of that row
SD = json.load(open(f'{LR}/quant.spike_direct.json'))   # and of the four LRGASP libraries in the other two views (transcripts only)
for r in Q:
    if r[0] != 'p' and r[1] == 2: r.append([round(SD[r[2].split()[1].rstrip(',')]['off'], 4), None])
READ = ('<details id="reading"><summary>How to read the charts, and how this was measured</summary><div class="scroll"><p>Typical error: the middle error of one amount, not the number of wrong transcripts. Found: how many of 100 that are really there get any amount. On the spike-ins all four tools have a similar, large error. <!--DIRECT--> The six simulated species count only transcripts with at least 2 whole reads, reads that show all introns. Rustle, too, mostly reports a transcript only from 2 reads, so this limit suits it. <a href="#depthtable" style="color:var(--accent)">All transcripts, by number of reads</a>.</p><p><!--FOOT--></p></div></details>')
DIRECT = f"Only counting the reads of each spike-in, without any of the tools, gives the same size of error ({100 * DR['transcripts']['off']:.0f} for transcripts, {100 * DR['loci']['off']:.0f} for loci): the reads themselves are not in proportion to the amounts added."
TRUTH = ("<style>.q2{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,27rem),1fr));gap:1.4rem 3rem}.q2>div{min-width:0}.q2 h3{margin:0;font-size:1rem}p.no{margin:.2rem 0 .5rem;max-width:75ch}.qs svg text{font-size:13px}.qs{max-width:46rem}footer:empty{display:none}.scroll>p{max-width:75ch}.know{list-style:none;margin:.7rem 0 0;padding:0;display:grid;gap:.7rem}.know li{display:grid;grid-template-columns:3.2rem 1fr;gap:.8rem;align-items:center}.know svg{width:3.2rem}</style>"
  '<section id="truth"><div class="q2"><div><h2>What is an error of 5?</h2><div class="qs"><svg viewBox="0 0 500 92" role="img" aria-label="Really there 100, the tool says 95: off by 5">'
  '<text x="0" y="26">really there</text><rect x="100" y="12" width="320" height="20" fill="var(--muted)"/><text x="430" y="27">100</text><text x="0" y="62">tool says</text><rect x="100" y="48" width="304" height="20" fill="var(--accent)"/><rect x="404" y="48" width="16" height="20" fill="none" stroke="var(--warn)" stroke-width="1.6"/><text x="430" y="63">95</text><text x="412" y="86" text-anchor="middle" style="fill:var(--warn);font-weight:600">off by 5</text></svg></div></div>'
  '<div><h2>How is the truth known?</h2><ul class="know">' + ''.join(f'<li><svg viewBox="0 0 48 30" aria-hidden="true">{d}</svg><span>{t}</span></li>' for d, t in (
    ('<path d="M4 6H44M4 15H34M4 24H40" stroke="var(--accent)" stroke-width="4" fill="none"/>', '<b>Simulated reads:</b> we planted the amounts.'),
    ('<path d="M17 3V21a7 7 0 0 0 14 0V3" stroke="var(--ink)" stroke-width="2" fill="none"/><path d="M18 14V21a6 6 0 0 0 12 0V14Z" fill="var(--accent)"/>', '<b>Spike-ins:</b> RNA added in known amounts.'),
    ('<circle cx="14" cy="15" r="9" fill="none" stroke="var(--ink)" stroke-width="2"/><circle cx="34" cy="15" r="9" fill="none" stroke="var(--ink)" stroke-width="2"/>', '<b>Real reads:</b> not known. Replicates are compared.'))) + '</ul></div></div></section>')
TRUTHT = ('<details id="truthtable"><summary>How the true amount is known, and the units</summary><div class="scroll"><table class="tb src"><tr><th>Data</th><th>What is really there</th><th>How many</th></tr>'
         f"<tr><td>Simulated reads, six species</td><td>Made by us from a real testis library: {n0(*made)} molecules per species copy the introns and ends of real reads, with sequence from the genome and new errors. So the origin of every read is known: a whole or cut transcript, or ({min(noise):.0f} to {max(noise):.0f} % of the reads) unspliced RNA and rare splicing that belong to no transcript.</td><td>Human: {n0(sim['HSA']['spliced'])} spliced transcripts at {n0(sim['HSA']['loci'])} loci; {n0(cnt(WH['HSA']['n'], ('2_4', '5')))} of the transcripts have at least 2 whole reads. Other species: Details, “Every value with its counts”.</td></tr>"
         f"<tr><td>Simulated reads, LRGASP</td><td>Planted by the LRGASP consortium, which publishes the true amounts.</td><td>Human {n0(B['sim']['human']['Rustle']['truth_expressed'])} and mouse {n0(B['sim']['mouse']['Rustle']['truth_expressed'])} transcripts.</td></tr>"
         f"<tr><td>Spike-ins in real reads</td><td>Synthetic RNA (SIRV, ERCC) of known sequence, added to the cells’ RNA in known amounts.</td><td>{W['spike']['Rustle']['transcripts']['n']} transcripts at {W['spike']['Rustle']['loci']['n']} loci; 176 in the LRGASP scoring.</td></tr>"
         '<tr><td>Real reads</td><td>Not known. We only compare replicates with each other, and tools with each other, so a tool can be consistent and wrong.</td><td>No true number exists.</td></tr></table>'
         f"<p id=\"units\"><b>Same scale for Rustle and StringTie:</b> both are TPM, not RPKM or FPKM. Rustle’s TPM is reads per million, not divided by length. In the simulations, where the truth is 100, Rustle’s middle value is {mid('Rustle counted')} and StringTie’s {mid('StringTie')} (spliced transcripts found). "
         f"On the spike-ins, {len(both)} of {W['spike']['Rustle']['loci']['n']} loci get an amount from both tools: when Rustle says 100, StringTie’s middle value is {100 * both[len(both) // 2][0]:.0f}, and at {sum(.5 <= x <= 2 for x, _ in both)} of the {len(both)} neither amount is more than double the other. The largest gap is {far} (Rustle {SP['Rustle counted'][far]:,.0f}, StringTie {SP['StringTie'][far]:,.0f}). "
         'On the cells’ own RNA: <a href="#samples">under Details</a>.</p></div></details>')
TH = json.load(open(f'{CMP}/quant/threshold.json')); order = lambda x, b: sorted(T, key=lambda t: -x['tools'][t][1 + b]); moved = [n for i, n in QUANT if order(TH[i], 0)[0] != order(TH[i], 1)[0]]
SIMTXT = (f"Simulated reads copy the introns and ends of real reads, so cut molecules, unspliced RNA, internal priming and rare splicing are in them (LRGASP’s own sets: annotated transcripts only). An unannotated transcript counts as real from 5 whole reads, and 1 per million, in the full library; rarer ones count as wrong. "
          + (f"Counted over all transcripts and with 2 reads as the bar, the tool that finds most changes on {len(moved)} of {len(QUANT)} ape and human sets ({', '.join(moved)}). " if moved else 'Counted over all transcripts and with 2 reads as the bar, the order of the tools stays. '))
QG = ['Simulated reads: amount planted', 'Simulated reads: amount planted, only loci with a near-identical copy', 'Spike-ins in real reads: amount known from the mix', 'Real reads: true amount unknown, replicates compared']; KM = ['Off by 20 % or less', 'Off by more, up to half or double', 'Further off', 'Not found']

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
    if not own: lev('g', stats(f'{CMP}/score/{i}/g2/cmp.stats')); F.append(['p', 3, name, [[*x[t][0], x[t][1]] for x in [stats(f'{CMP}/score/{i}/cat/g1/cmp.stats')] for t in T]])
    row = [[sum(cc[i, t.lower()][k] for k in ks) for _, ks in CODE] for t in T]; E.append([real, name, row])
    for t, r in zip(T, row):
        n = sum(cc[i, t.lower()].values()); assert n and n - sum(r) <= .002 * n, (i, t, n, sum(r))
        assert abs(r[0] - s[t][2]) <= .005 * s[t][2], (i, t, 'class = against matching intron chains', r[0], s[t][2])

# ---------- which tools report the same transcript or locus (jobs/venn.py, from the same runs): counts of the 15 sets of tools, all and correct
U, vn = [], collections.defaultdict(lambda: {u: [[0] * 15, [0] * 15] for u in 'tl'})   # t transcripts, l loci
for u, i, v, m, n, c in tsv(f'{H}/../tables/venn.tsv'): x = vn[i, v][u]; x[0][int(m) - 1], x[1][int(m) - 1] = int(n), int(c)
for i, name, g in [(i, n, 1) for i, n in APE] + [(i, n, r) for i, n, r in OWN] + [('sim_' + i, n, 0) for i, n in QUANT]:
    U.append([name, g, {v: vn[i, v] for v in 'pmg' if (i, v) in vn}])
    for v, x in U[-1][2].items():   # the page's own counts of these runs
        r, = (r for r in A if r[0] == v and r[2] == name and r[1] == 2 * g)
        for k in range(4):
            c, n = [int(y.replace(',', '')) for y in re.match(r'([\d,]+) correct of ([\d,]+)', r[3][k][1]).groups()]; q = [sum(y[m - 1] for m in range(1, 16) if m >> k & 1) for y in x['t']]
            assert q[0] == n and abs(q[1] - c) <= .0005 * c, (i, v, T[k], q, n, c)

best = lambda rows, k: sum(max((x[0][k], t) for x, t in zip(r[3], T) if x and x[0][k] is not None)[1] == 'Rustle' for r in rows)
for v in 'pmg':
    for g in range(4): X = [r for r in A if r[0] == v and r[1] == g]; X and print('assembly', v, G[g], len(X), 'datasets; Rustle most precise', best(X, 0), 'finds most', best(X, 1))
sizes = {v: (sum(r[0] == v for r in A), sum(r[0] == v for r in Q)) for v in 'pmg'}; print(sizes, len(C))
head = open(f'{P}/pseudocode/rules/head.html').read(); head = head[:head.index('</head>')] if '</head>' in head else head; TPL = open(f'{H}/template.html').read()
def page(out, title, desc, foot, more, truth='', agree='', each='', second='', depth='', ties='', **D):
    h = re.sub(r'<meta name="claude:search"[^>]*>', lambda m: f'<meta name="claude:search" content="{desc}">', head).replace('<title>Simulations</title>', f'<title>Rustle: {title.lower()}</title>'); s = TPL
    for k, v in (('/*DATA*/', json.dumps(D, separators=(',', ':'), ensure_ascii=False).replace('</', '<\\/')), ('<!--TITLE-->', title), ('<!--FOOT-->', foot), ('<!--NUMBERS-->', '<details id="numbers"><summary>Every value with its counts</summary><div class="scroll" id="N"></div></details>' if D['q'] else ''), ('<!--AGREE-->', agree), ('<!--SECOND-->', second), ('<!--DEPTH-->', depth), ('<!--TIES-->', ties), ('<!--TRUTH-->', truth), ('<!--MORE-->', each + ''.join(f'<details id="{i}"><summary>{t}</summary><iframe data-src="{u}" title="{t}"></iframe></details>' for i, t, u in more))): assert s.count(k) == 1, k; s = s.replace(k, v)
    s = re.sub(r'(-?\d+\.\d{4})\d+', r'\1', s); open(f'{sys.argv[1]}/{out}', 'w').write(h + s)
    print(out, len(re.sub(r'<style.*?</style>|<script.*?</script>|<[^>]+>', ' ', s, flags=re.S).split()), 'words outside the charts')
# Rustle with a second library of the species (row 2635): comparison/tables/second_library.tsv
TWOLIB = {}
for n, p, a, r1, c1, r2, c2 in tsv(f'{CMP}/second_library.tsv'): TWOLIB.setdefault((n, p), {})[a] = [int(x) for x in (r1, c1, r2, c2)]
NAME = {**dict(APE), 'testis': 'Mouse testis', 'es': 'Mouse ES cells', 'cortex': 'Mouse cortex', 'adrenal': 'Mouse adrenal gland', 'wtc': 'Human WTC11 (iPS cells)', 'h1_1': 'Human H1 (ES cells)', 'de1': 'Human endoderm (from H1)'}
def lib2(x):
    if x is None: return '<td>–</td><td>–</td>'
    r1, c1, r2, c2 = x; sg = lambda v, t: (f'{v:+{t}}' if float(f'{v:{t}}') else f'{0:{t}}').replace('-', '−')
    return f'<td title="{n0(c1)} to {n0(c2)} correct">{sg(100 * (c2 / c1 - 1), ".1f")} %</td><td title="{c1 / r1:.3f} to {c2 / r2:.3f}">{c1 / r1:.2f} <small>({sg(c2 / r2 - c1 / r1, ".3f")})</small></td>'
part = lambda t, on: f'<tr><th colspan="6">{t}</th></tr>' + ''.join(f"<tr><td>{NAME[k[0]]}</td><td>{NAME[k[1]]}</td>{lib2(x.get('RefSeq') or x.get('GENCODE'))}{lib2(x.get('CAT'))}</tr>" for k, x in TWOLIB.items() if on(k[0]))
pair = lambda n: n in dict(APE) or n in ('testis', 'es')
SECOND = ("<section id='second'><h2>Rustle with a second library of the same species</h2><div class='no'>Option <code>--partners</code> with <code>RUSTLE_ON=partner-drop</code>, off by default. A transcript seen in one read is added when the second library has it too; one of at most two reads is dropped when the second library reads the gene well and never shows it. "
          "Primary alignments. The other tools were run on one library each, so this is not in the charts above. Correct = same introns as an annotated transcript; – = not judged by CAT.</div><div class='card scroll'><table class='tb two'><tr><th>Library</th><th>Second library</th><th>Correct transcripts</th><th>Precision alone (change)</th><th>Correct, by CAT</th><th>Precision alone, by CAT</th></tr>"
          + part('Testis and a cell line (human and apes by RefSeq and by CAT, mouse by GENCODE)', pair) + part('Other pairs (by GENCODE)', lambda n: not pair(n)) + '</table></div></section>')
# ---------- exact ties and the rules, each switched on and off (jobs/ties: sets.sh, run.sbatch, score.py, table.py; Y copies: comparison/tables/mm)
def tied_loci():
    R = json.load(open(f'{H}/../tables/ties_loci.json')); nm = {**{i: n for i, n, _ in OWN}, **dict(APE), **{'sim_' + i: n for i, n in QUANT}}; pc = lambda a, b: '>99.9 %' if a < b and 100 * a / b >= 99.95 else f'{100 * a / b:.1f} %'
    CP, CT, CN = 'var(--accent)', 'var(--s2)', 'var(--line)'
    # the drawing: reads (one row each) at two identical paralogs; one = where the aligner put the primary of each read
    def pair(x0, reads, ties, found):
        o = ''
        for g, (nm_, y) in enumerate((('A', 0), ('B', 0))):
            x = x0 + g * 150; o += f'<rect x="{x}" y="14" width="34" height="9" fill="var(--ink)"/><path d="M{x + 34} 18.5H{x + 86}" stroke="var(--ink)"/><rect x="{x + 86}" y="14" width="34" height="9" fill="var(--ink)"/><text x="{x + 60}" y="9" text-anchor="middle">paralog {nm_}</text>'; y = 31
            for r in reads:
                p = r == nm_
                if p or ties: o += f'<g fill="{CP if p else CT}" stroke="{CP if p else CT}"><rect x="{x}" y="{y}" width="34" height="5" stroke="none"/><path d="M{x + 34} {y + 2.5}H{x + 86}" stroke-width=".8"/><rect x="{x + 86}" y="{y}" width="34" height="5" stroke="none"/></g>'; y += 8
            o += f'<text x="{x + 60}" y="{y + 13}" text-anchor="middle" font-weight="650">{"found" if found[g] else "missed"}</text>'
        return o
    def scene(t, reads, found, note):
        return f'<figure><figcaption><b>{t}</b></figcaption><div class="tg">' + ''.join(f'<div><div class="no">{h}</div><svg viewBox="0 0 272 {50 + 8 * len(reads)}" role="img" aria-label="{t}, {h.lower()}: paralog A {"found" if f[0] else "missed"}, paralog B {"found" if f[1] else "missed"}">{pair(1, reads, k, f)}</svg></div>' for h, k, f in (('Primary alignments only', 0, found), ('With tied alignments', 1, (1, 1)))) + f'</div><p class="no">{note}</p></figure>'
    draw = scene('Eight reads fit both paralogs', 'ABAABABA', (1, 1), 'Each read gets its primary at one of the two, by chance, so both paralogs keep some reads.') + scene('Two reads fit both paralogs', 'AA', (1, 0), 'Few reads: all primaries can land on one paralog. Rustle mostly needs 2 reads for a transcript.')
    def bar(n, parts, num, tip): return f'<div class="n">{n}</div><div data-t="{tip}" tabindex="0"><p class="tb1" role="img" aria-label="{tip}">' + ''.join(f'<em style="flex:{max(v, 0)} 0 0;background:{c}"></em>' for v, c in parts) + f'</p><span>{num}</span></div>'
    hd = lambda t: f'<div></div><div class="hd"><span></span><span>{t}</span></div>'; real = hd('primaries alone + added by ties')
    for r in (r for r in R if r['kind'] == 'real'):
        a, b, n = r['also_primary'], r['loci_ties'], nm[r['set']]; real += bar(n, [(a, CP), (b - a, CT)], f'<b>{pc(a, b)}</b> + {pc(b - a, b)} <small>{n0(b - a)} of {n0(b)}</small>', f'{n}: {n0(b)} loci with tied alignments, {n0(a)} of them with primary alignments alone')
    S = [r for r in R if r['set'].startswith('sim_')]; sim = hd('primaries alone + added by ties'); tot = collections.Counter()
    for r in S:
        c = collections.Counter()
        for b in r['expressed'].values(): c.update(b)
        tot.update(c); a, t, m, n = c['primary'], c['only_ties'], c['loci'], nm[r['set']]; sim += bar(n, [(a, CP), (t, CT), (m - a - t, CN)], f'<b>{pc(a, m)}</b> + {pc(t, m)} <small>{n0(t)} of {n0(m)}</small>', f'{n}: {n0(m)} loci with at least 2 reads; {n0(a)} found with primary alignments alone, {n0(t)} more with ties, {n0(m - a - t)} not found')
    X = {k: sum((collections.Counter(r[k]) for r in S), collections.Counter()) for k in ('extra', 'primary_sample')}; true = ''
    for k, n in (('extra', 'Loci only ties find'), ('primary_sample', 'Loci primaries find <small class="no">(400 per library, drawn at random)</small>')):
        a, m = X[k]['made_there'], X[k]['loci']; true += bar(n, [(a, CP if k != 'extra' else CT), (m - a, CN)], f'<b>{pc(a, m)}</b> <small>{n0(a)} of {n0(m)}</small>', f'{n0(a)} of {n0(m)} loci hold a read that was made there')
    ev = sum((collections.Counter(r['expressed']['every']) for r in S), collections.Counter())
    print('loci: simulated', dict(tot), 'every read tied', dict(ev), 'real?', X)
    k = lambda c, t: f'<span><i style="background:{c}"></i>{t}</span>'
    return ('<section id="ties"><h2>What tied reads add to the loci found</h2><div class="no">Paralogs can be identical over the length of a read. The read then fits both equally well, and the aligner writes one place as its <b>primary</b>, by chance. The other place is a <b>tied</b> alignment. '
            'Rustle was run twice on each library: on the primary alignments only, and with the tied ones.</div>'
            f'<div class="key sq">{k(CP, "primary alignment, or locus found with these alone")}{k(CT, "tied alignment, or locus found only with ties")}{k(CN, "locus not found")}</div>'
            f'<div class="card tf"><h3>1 · One read, two places</h3><div class="ts">{draw}</div>'
            f'<h3>2 · Loci found, real reads</h3><p class="no">Full bar = all loci Rustle finds with ties.</p><div class="tr">{real}</div>'
            f'<h3>3 · Loci found, simulated reads</h3><p class="no">Here the true loci are known. Full bar = every locus that at least 2 reads were made from. Of the loci not found, {100 * tot["neither_under5"] / tot["neither"]:.0f} % have fewer than 5 reads.</p><div class="tr">{sim}</div>'
            f'<h3>4 · Do the loci hold reads that were made there?</h3><p class="no">Simulated reads of the six species. Every read is traced back to the place it was made from. Grey = all reads there come from another place. Loci of unspliced and other reads outside the known transcripts count here too, so there are more than in 3.</p><div class="tr">{true}</div></div></section>')
def reach():
    """what the reads show with the annotation in hand, no assembler: tables/reach.json"""
    R = json.load(open(f'{H}/../tables/reach.json')); nm = {**{i: n for i, n, _ in OWN}, **dict(APE)}; pc = lambda a, b: '>99.9 %' if a < b and 100 * a / b >= 99.95 else f'{100 * a / b:.1f} %'
    C = ('var(--accent)', 'color-mix(in srgb,var(--accent) 45%,var(--panel))', 'var(--s2)', '#d9a63a', '#8b6f9e'); CN = 'var(--line)'; CX = 'var(--muted)'
    def bar(n, parts, num, tip): return f'<div class="n">{n}</div><div data-t="{tip}" tabindex="0"><p class="tb1" role="img" aria-label="{tip}">' + ''.join(f'<em style="flex:{max(v, 0)} 0 0;background:{c}"></em>' for v, c in parts) + f'</p><span>{num}</span></div>'
    k = lambda c, t: f'<span><i style="background:{c}"></i>{t}</span>'; q = lambda *v: '<span class="q4">' + ''.join(f'<span>{x}</span>' for x in v) + '</span>'
    real = [r for r in R if r['kind'] == 'real']; S = [r for r in R if r.get('reads')]; tot = lambda f: [sum(x) for x in zip(*map(f, S))]
    def lib(w):
        o = '<div></div><div class="hd"><span></span>' + q('primaries', '+ tied', '+ within 10', '+ all others') + '</div>'
        for r in real:
            a, h, i, n = r[w]['2']['added'], r[w]['2']['rustle_has']['ties'][0], r['inside']['two'] if w == 'transcripts' else 0, nm[r['set']]
            o += bar(n, [(h, C[0]), (i, C[1]), (a[0] - h - i, CX)] + list(zip(a[1:], C[2:])), q(f'<b>{n0(a[0])}</b>', *(f'+{n0(x)}' for x in a[1:])), f'{n}: primaries show {n0(a[0])} {w}, {n0(h)} of them in the output of Rustle{f", {n0(i)} only as part of a longer one" if i else ""}; tied alignments add {n0(a[1])}, those within 10 points {n0(a[2])}, all others {n0(a[3])}')
        return f'<div class="tr t4">{o}</div>'
    near = '<div></div><div class="hd"><span></span><span>primary at the true place</span></div>'
    for key, n in (('tied', 'Another place fits equally well'), ('near', 'The next place is 1 to 10 points lower'), ('far', 'The next place is more than 10 points lower')):
        m, a, b = (sum(r['reads'][key][x] for r in S) for x in ('reads', 'primary_right', 'right_within')); near += bar(n, [(a, C[0]), (b, C[2]), (m - a - b, CN)], f'<b>{pc(a, m)}</b> <small>{n0(a)} of {n0(m)} reads</small>', f'{n}: primary at the true place for {n0(a)} of {n0(m)} reads, the other place for {n0(b)}')
    sh, fa = tot(lambda r: r['expressed']['shown']), tot(lambda r: r['expressed']['false']); add = '<div></div><div class="hd"><span></span><span>expressed</span></div>'
    for n, a, b in zip(('Shown by primaries', 'Added by tied alignments', 'Added by those within 10 points', 'Added by all others'), sh, fa): add += bar(n, [(a, C[0]), (b, CN)], f'<b>{pc(a, a + b)}</b> <small>{n0(a)} of {n0(a + b)}</small>', f'{n}: {n0(a)} of {n0(a + b)} transcripts had reads made from them')
    by = '<div></div><div class="hd"><span></span><span>in the output of Rustle</span></div>'
    B = [[sum(r['transcripts']['by_reads']['ties'][i][j] for r in real) for j in (0, 1)] + [sum(r['inside']['by_reads'][i] for r in real)] for i in range(5)]
    for n, (m, h, i) in zip(('1 read', '2 to 4', '5 to 9', '10 to 49', '50 and more'), B): by += bar(n, [(h, C[0]), (i, C[1]), (m - h - i, CX)], f'<b>{pc(h, m)}</b> <small>{n0(h)} of {n0(m)}</small>', f'{n}: {n0(h)} of {n0(m)} transcripts are in the output of Rustle, {n0(i)} only as part of a longer one')
    print('reach: reads', {x: tot(lambda r: list(r['reads'][x].values())) for x in ('tied', 'near', 'far')}, 'then', tot(lambda r: r['reads']['then'] + [r['reads']['never'], r['reads']['primaries'], r['reads']['right']]), 'transcripts', sh, fa, 'by reads', B)
    return ('<section id="reach"><h2>What the reads show, without an assembler</h2><div class="no">The annotation is taken as given. A transcript counts as shown when at least 2 reads have exactly its introns. '
            'First only the primary alignment of each read is used, then more of its other places: those that fit equally well (tied), those up to 10 points of alignment score (ms) lower, and all others in the file.</div>'
            f'<div class="card tf"><h3>1 · Annotated transcripts shown, real reads</h3><div class="key sq">{k(C[0], "in the output of Rustle")}{k(C[1], "only as part of a longer transcript there")}{k(CX, "not there")}{k(C[2], "added: tied")}{k(C[3], "added: within 10 points")}{k(C[4], "added: all others")}</div>{lib("transcripts")}'
            f'<details><summary>The same for genes (at least 2 reads with one of its introns)</summary>{lib("genes")}</details>'
            f'<h3>2 · Shown transcripts by their number of reads</h3><p class="no">The {len(real)} real libraries together, primary alignments.</p><div class="tr">{by}</div>'
            f'<h3>3 · Is the primary the true place?</h3><p class="no">Simulated reads of six species, only reads with more than one place. They were made from the reference genome itself; the genome of a real donor differs from it.</p><div class="key sq">{k(C[0], "primary is the true place")}{k(C[2], "the other place is")}{k(CN, "neither")}</div><div class="tr">{near}</div>'
            f'<h3>4 · Are the added transcripts expressed?</h3><p class="no">Same simulated reads, transcripts with at least 1 read. Grey = no read was made from the transcript.</p><div class="tr">{add}</div></div></section>')
def ties():
    R = json.load(open(f'{H}/../tables/ties.json')); nm = {**{i: n for i, n, _ in OWN}, **dict(APE), **{'sim_' + i: n for i, n in QUANT}}; sg = lambda v, t: (f'{v:+{t}}' if float(f'{v:{t}}'.replace(',', '')) else f'{0:{t}}').replace('-', '−')
    for r in R:   # rules on = the runs of the first chart: same counts
        for v, a in (('p', 'rules'), ('m', 'rules_ties')):
            x = next(q for q in A if q[0] == v and q[2] == nm[r['set']] and q[1] == (0 if r['kind'] == 'sim' else 2))[3][0]; c, n = [int(y.replace(',', '')) for y in re.match(r'([\d,]+) correct of ([\d,]+)', x[1]).groups()]
            assert abs(c - r['arms'][a][1]) <= 3 and abs(n - r['arms'][a][0]) <= 3, (r['set'], a, c, n, r['arms'][a])
    top = 5000 * -(-max(x[1] for r in R for x in r['arms'].values()) // 5000)
    mark = lambda x, y, c: f'<circle cx="{100 * x:.2f}%" cy="{y}" r="3" fill="var({c})"/>', lambda x, y, c: f'<circle cx="{100 * x:.2f}%" cy="{y}" r="5.5" fill="none" stroke="var({c})" stroke-width="1.8"/>'
    grid = ''.join(f'<line x1="{x}%" x2="{x}%" y1="0" y2="100%" stroke="var(--line)"/>' for x in (0, 50, 100))
    def strip(lanes, num, tip):   # lanes = [(primary only, with ties, colour)]
        ys = (6, 16) if len(lanes) == 2 else (11,); g = grid + ''.join(f(x, y, c) for (a, b, c), y in zip(lanes, ys) for f, x in zip(mark, (a, b)) if x is not None)
        return f'<div data-t="{e(tip)}" tabindex="0"><div class="r"><svg role="img" aria-label="{e(tip)}">{g}</svg><span>{num}</span></div></div>'
    e = lambda t: t.replace('&', '&amp;').replace('"', '&quot;').replace('<', '&lt;'); axis = lambda l, h: '<div class="ax"><span>' + ''.join(f'<i>{x}</i>' for x in l) + f'</span><span style="text-align:right;white-space:nowrap">{h}</span></div>'
    o = f'<div class="x"></div><div class="x"><div style="width:100%">Precision{axis((0, .5, 1), "by rules / by ties")}</div></div><div class="x"><div style="width:100%">Correct transcripts reported{axis((0, n0(top // 2), n0(top)), "by rules / by ties")}</div></div>'
    for k, t in (('sim', 'Simulated reads'), ('real', 'Real reads: correct = in the annotation')):
        o += f'<div class="t">{t}</div>'
        for r in (r for r in R if r['kind'] == k):
            a = r['arms']; n = nm[r['set']]; P = {x: a[x][1] / a[x][0] if x in a else None for x in ('raw', 'raw_ties', 'rules', 'rules_ties')}; C = {x: a[x][1] if x in a else None for x in P}   # None = not run yet
            o += f'<div class="n">{n}</div>'
            for w, V, z, f, ch in (('Precision', P, 1, lambda x: f'{x:.4f}', ('.2f', '.3f')), ('Correct transcripts', C, top, n0, (',', ','))):
                q = {x: 'not run yet' if y is None else f(y) for x, y in V.items()}; d = '–' if V['raw'] is None else sg(V['rules'] - V['raw'], ch[0])
                o += strip([tuple(None if V[x] is None else V[x] / z for x in k) + (c,) for k, c in ((('raw', 'raw_ties'), '--muted'), (('rules', 'rules_ties'), '--accent'))], f'{d} / {sg(V["rules_ties"] - V["rules"], ch[1])}',
                           f'{n}\n{w}, primary alignments only / with tied alignments\nwithout the rules {q["raw"]} / {q["raw_ties"]}\nwith the rules {q["rules"]} / {q["rules_ties"]}')
    one = f'<div class="card"><div class="ti">{o}</div></div>'
    B = [[sum(r['by_tie'][b][j] for r in R if r['set'].startswith('sim_')) for j in ('all', 'rules', 'rules_ties')] for b in range(4)]; tot = sum(b[0] for b in B)
    o = f'<div class="x"></div><div class="x"><div style="width:100%">Share of all{axis(("0 %", "50 %", "100 %"), "")}</div></div><div class="x"><div style="width:100%">Found{axis(("0 %", "50 %", "100 %"), "primary → ties")}</div></div><div class="t">Simulated spliced transcripts of six species with at least 2 reads, by how many of these reads are tied</div>'
    def row(n, k, m, a, b, what):
        s = 100 * k / m; pc = f'{s:.0f} %' if s >= 99.95 else f'{s:.1f} %'
        return f'<div class="n">{n}</div><div><div class="r"><svg role="img" aria-label="{pc} of {n0(m)}">{grid}<rect x="0" y="6" width="{s:.3f}%" height="10" fill="var(--muted)"/></svg><span>{pc} <small>{n0(k)} {what}</small></span></div></div>' \
            + strip([(a / k, b / k, '--accent')], f'{100 * a / k:.0f} % → {100 * b / k:.0f} % <small>{n0(a)} → {n0(b)}</small>', f'{n}: {n0(k)} {what}\nfound with primary alignments only {n0(a)}, with tied alignments {n0(b)}')
    for n, b in zip(('No read tied', 'Fewer than half', 'Half or more, not all', 'Every read tied'), B): o += row(n, b[0], tot, b[1], b[2], 'transcripts')
    o += '<div class="t">Real testis reads: annotated members of the Y gene families that get a transcript</div>'
    for d, n in (('a1', 'Human A119b'), ('or', 'Gorilla')):
        x = [l for l in tsv(f'{CMP}/mm/{d}/copies.tsv') if l[0] == 'ALL'][0]; o += f'<div class="n">{n}</div><div></div>' + strip([(int(x[3].split()[0]) / int(x[1]), int(x[4].split()[0]) / int(x[1]), '--accent')], f'{x[3].split()[0]} → {x[4].split()[0]} <small>of {x[1]} members</small>', f'{n}: {x[1]} annotated members\nwith a transcript: {x[3].split()[0]} with primary alignments only, {x[4].split()[0]} with tied alignments')
    dot = lambda c, k: f'<svg viewBox="0 0 16 16"><circle cx="8" cy="8" r="{3 if k == 0 else 6}" ' + (f'fill="var({c})"' if k == 0 else f'fill="none" stroke="var({c})" stroke-width="1.8"') + '/></svg>'
    for r in R: print('ties', r['set'], r['arms'])
    print('by share of tied reads', B); left = sum('raw_ties' not in r['arms'] for r in R)
    return ('<details id="ruleties"><summary>Rules and tied reads, each switched on and off: precision and correct transcripts per library</summary><div class="scroll">'
            '<div class="no">With primary alignments only a tied read counts at one of its places; with ties at all of them.' + (f' Runs without the rules are still being added: {len(R) - left} of {len(R)} libraries are complete; – = not run yet.' if left else '') + '</div>'
            f'<div class="key"><span>{dot("--ink", 0)}primary alignments only</span><span>{dot("--ink", 1)}with tied alignments</span><span>{dot("--muted", 0)}without the rules</span><span>{dot("--accent", 0)}with the rules</span></div>{one}'
            f'<h3 style="margin:.8rem 0 0">Transcripts, with the rules on</h3><div class="card"><div class="ti ti2">{o}</div></div></div></details>')
SW = 'Switch between primary alignments, secondary alignments and a partial annotation; detailed pages fold out.'
page('performance.html', 'Assembly', f'How FLAIR, IsoQuant, Rustle and StringTie assemble transcripts from long reads: precision and share found, and the kinds of transcripts reported, on simulated reads, spike-ins and real human, ape and mouse libraries. {SW}',
     '– = the tool reported no transcript there, so precision (correct ÷ reported) has no value; its share found is 0. ' + TWO + IQN + SIMTXT + 'Simulated: found = of the transcripts with at least 2 whole reads (reads that show all introns), LRGASP: of all. Precision counts every reported transcript. Real: found = of the annotated transcripts any of the four finds, so a wrong one may be real but not annotated. gffcompare: sensitivity = of the whole reference, expressed or not. Spliced transcripts, matched by all their introns, unless a row says otherwise.',
     [('simulations', 'Spike-ins that Rustle misses, and why', 'simulations.html'), ('comparison', 'Human and apes: RefSeq or CAT, class codes, full output', 'comparison/index.html')], second=SECOND, ties=tied_loci() + reach(), each=ties(), q=0, A=A, C=C, G=G, K=[c[0] for c in CLS], N=NOTE, F=F, LEV=LEV, E=E, U=U, KE=[c[0] for c in CODE])
FOOT = IQN + 'Typical error = median of |amount − truth| ÷ truth, over the transcripts or loci the tool found. Every tool’s amounts are TPM, scaled to one million; a tool that leaves genes out shares the million among fewer transcripts, which raises all its other amounts; on the spike-ins one more factor per tool puts them on the scale of the added amounts. The four human LRGASP libraries hold the same spike-in mix, so they show how well a result repeats, not four separate tests; the error on only the spike-ins that all four tools find is under Details. Transcripts of the six simulated species: only those with at least 2 whole reads, in both charts and under Details. Rank agreement (Details) = Spearman correlation over all that are counted, a missed one counts as zero. Spliced transcripts, matched by all their introns. Mitochondrial genes are left out of the simulated amounts.'
page('quantification.html', 'Quantification', f'How FLAIR, IsoQuant, Rustle and StringTie quantify transcripts and loci from long reads: share found and typical error per 100, on simulated reads, spike-ins and replicates. {SW}',
     '',
     [('measures', 'More measures', 'comparison/quant.html')], truth=TRUTH, depth=DEPTH, agree=BIAS, each=READ.replace('<!--DIRECT-->', DIRECT).replace('<!--FOOT-->', FOOT) + TRUTHT + DEPTHT + BIAST + EACH, q=1, A=Q, C=M, G=QG, K=KM)
