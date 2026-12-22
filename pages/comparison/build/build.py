#!/usr/bin/env python3
"""build.py: the three assembler pages as ONE artifact with tabs (user 2026-12-08), no bambu (user 2026-12-09),
Rustle at its defaults of 2026-12-09 (copy of artifact_merge_2026-12-08/build.py; every Rustle arm rerun, see score.sbatch).

Inputs : src/cmp.html, src/sq.html = the live pages of 2026-12-08 (comparison 1796711036-82f9, SQANTI3 1796091805-f368);
         score/ID/ and score/ID/cat/ (score.sbatch: Rustle runs artifact_refresh_2026-12-09/runs/ID/{pri,def}; view 3 = def, today's default seeding, in place of the exact-tie pool);
         the page built in artifact_merge_2026-12-08 = the reference for the check that no NON-Rustle number moved; its cat/sqanti for the other tools' CAT counts;
         classes/ (agg.py + build.py + template.html of pages/gffcompare_classes_2026-12-01, pointed at score/).
Outputs: OUT_DIR/index.html (tab bar + one frame per tab), comparison.html, sqanti.html, classes.html, multimap.html (mm_tab.py), quant.html (quant_build.py), phased.html (phased_build.py).
CAT    : cat/ (togtf.py, score.sbatch) = the unguided views rescored against the CAT annotation; a RefSeq / CAT switch on the accuracy and class-code tabs (user 2026-12-08).
Run    : python3 build.py OUT_DIR   (this repo copy: every input is a small table under ../tables, see ../HOWTO.txt)
"""
import re, json, os
import sys, subprocess
# repo version: reads only ../tables (jobs/reduce.py writes them) and src/ beside this script; writes OUT_DIR
T = '../tables'; OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=True); os.chdir(os.path.dirname(os.path.abspath(__file__)))
def sub(h, old, new, n=1):
    assert h.count(old) == n, (h.count(old), old[:90]); return h.replace(old, new)

# every inner page tells the tab bar its height and its hash (species / view), so the frame fits and links can be shared
CHILD = ('<script>if(parent!==window){const post=()=>parent.postMessage({h:Math.ceil(document.body.getBoundingClientRect().height),hash:location.hash.slice(1)},"*");'
         'new ResizeObserver(post).observe(document.body);addEventListener("hashchange",post);post()}</script>')

# ---------------------------------------------------------------- comparison page
h = open('src/cmp.html').read()
h = sub(h, '1. Assembler alone (primary alignments only)', '1. Assembler alone (as we ran them: primary alignments, multimapper switches off)')   # row 2336: FLAIR and IsoQuant have multimapper switches we left off; they are on in multimap.html
m = re.search(r'const S=(\[.*\]);\n', h); OLD = json.loads(m.group(1))
def tab(p, names):
    L = [l.split('\t') for l in open(p).read().splitlines()]; R = {f[0]: f for f in L[1:]}
    return int(L[0][0].split()[1]), [[n, int(R[k][1]), int(R[k][2]), float(R[k][3]), float(R[k][4]), c] + ([1] if ho else []) for k, n, c, ho in names]
N1 = [('Rustle', 'Rustle', 's1', 0), ('StringTie', 'StringTie', 's2', 0), ('FLAIR', 'FLAIR', 's3', 0), ('IsoQuant', 'IsoQuant', 's4', 0)]   # bambu off the page (user 2026-12-09)
LAB5 = 'Rustle, default seeding (primary + ms ties + secondaries within 3 ms of the tie)'   # wording of the user, 2026-12-09
# user 2026-12-14: once Rustle uses secondaries the other tools run with their own multimapper switch (fair.sbatch -> fair.tab.txt)
T5 = [('Rustle_def', LAB5, 's1', 0), ('Rustle_pri', 'Rustle, primary only', 's1', 1), ('StringTie', 'StringTie (no such switch)', 's2', 0), ('FLAIR', 'FLAIR --allow_paralogs', 's3', 0), ('IsoQuant', 'IsoQuant --use_secondary', 's4', 0)]
def guided(d, old):
    L = open(d + '/guided.txt').read().splitlines(); R = {}
    for l in L[2:]:
        f = l.split('\t')
        if len(f) >= 7: R[f[0]] = [int(f[2]), int(f[4]), int(f[5]), float(f[6])]
    key = {'Rustle guided': 'ours guided', 'StringTie -G': 'StringTie -G', 'FLAIR guided': 'FLAIR guided',
           'IsoQuant guided': 'IsoQuant guided pt' if 'IsoQuant guided pt' in R else 'IsoQuant guided default',
           'IsoQuant guided, shipped polyA setting': 'IsoQuant guided default', 'Rustle without a guide (reference, not a guided result)': 'ours de novo'}
    pts = [[q[0]] + R[key[q[0]]] + q[5:] for q in old['pts'] if not q[0].startswith('bambu')]
    return dict(hid=int(re.search(r'hidden chains (\d+)', L[0]).group(1)), u=int(open(d + '/union.txt').read().split()[1]), pts=pts)
GT = [('Rustle', 'Rustle guided', 's1'), ('StringTie', 'StringTie -G', 's2'), ('FLAIR', 'FLAIR guided', 's3'), ('IsoQuant', 'IsoQuant guided', 's4')]
def gall(d, n):
    """score/ID/gcheck.txt (guided_check/gcheck.py): the guided runs against ALL of RefSeq, guide and hidden transcripts alike = the definitions of view 1 (user 2026-12-10).
    Returns the union (RefSeq chains found by any guided run) and one row per run as in view 1: name, distinct chains, RefSeq matches, sensitivity, precision, colour."""
    X = [l.rstrip('\n').split('\t') for l in open(d + '/gcheck.txt')]
    assert [x[0] for x in X[:4]] == ['hidden', 'union', 'guided', 'arm'] and len(X) == 12 and int(X[0][1]) == n['g']['hid'], d
    R = {}
    for f in X[4:]:
        cl = [tuple(map(int, x.split('/'))) for x in f[7:]]; ch, gu, hi, ng = map(int, f[1:5])
        assert len(cl) == 5 and sum(x[0] for x in cl) == ng and sum(x[1] for x in cl) == hi and f[5] == '%.3f' % (hi / max(1, ng)), (d, f[0])
        R[f[0]] = dict(ch=ch, gu=gu, hi=hi, ng=ng, pr=f[5])
    # check: the rows are the rows of guided.txt (the page until 2026-12-10), for every run that file has
    G = {f[0]: f for f in (l.split('\t') for l in open(d + '/guided.txt').read().splitlines()[2:]) if len(f) >= 7}
    iq = 'IsoQuant guided pt' if 'IsoQuant guided pt' in G else 'IsoQuant guided default'
    for a, b in (('Rustle', 'ours de novo'), ('Rustle guided', 'ours guided'), ('StringTie -G', 'StringTie -G'), ('FLAIR guided', 'FLAIR guided'), ('IsoQuant guided', iq)):
        x = R[a]; assert [str(x['ch']), str(x['gu']), str(x['hi']), str(x['ng']), x['pr']] == [G[b][1], G[b][2], G[b][4], G[b][5], G[b][6]], (d, a, G[b])
    # check: guide + hidden matches = RefSeq matches: each unguided run gives the counts of view 1
    for (tn, g, c), r in zip(GT, n['t1']): assert r[0] == tn and (R[tn]['ch'], R[tn]['gu'] + R[tn]['hi']) == (r[1], r[2]), (d, tn, r)
    u = int(X[2][1]); m = {g: R[g]['gu'] + R[g]['hi'] for tn, g, c in GT}; assert max(m.values()) <= u <= sum(m.values()), d
    return u, [[g, R[g]['ch'], m[g], round(m[g] / u, 4), round(m[g] / R[g]['ch'], 4), c] for tn, g, c in GT]
def gfftext(p):
    t = open(p).read().replace('&', '&amp;').replace('<', '&lt;')   # reduce.py took the tool's install path out of the command line
    t = t[:t.index('#= Summary for dataset: bambu')].replace(' bambu.gtf', '').replace(' bambu_guided.gtf', '')   # bambu is the last dataset of every run
    assert t.count('Summary for dataset') == 4 and 'bambu' not in t, p
    return t
dsets = lambda t: {x.split('\n', 1)[0].strip(): x for x in t.split('#= Summary for dataset: ')[1:]}
# the page built on 2026-12-08 / 09 from the Rustle runs of 2026-12-01 (no bambu): what every NON-Rustle row is checked against
PREV = {d['id']: d for d in json.load(open(T + '/prev/S.json'))}
S = []; GFF = {1: '', 2: '', 3: ''}; MOVED = []
for o in OLD:
    d = T + '/score/' + o['id']; dc = d + '/cat'; assert os.path.exists(d + '/done'), d
    n = dict(id=o['id'], sp=o['sp'], s=o['s']); c = n['c'] = {}; p = PREV[o['id']]
    # sensitivity is over the union of all tools' matches, without bambu (as nobambu.sbatch of 2026-12-09)
    for x, dd in ((n, d), (c, dc)): x['u1'], x['t1'] = tab(dd + '/tab1.txt', N1); x['u5'], x['t5'] = tab(dd + '/fair.tab.txt', T5)
    n['g'] = guided(d, o['g']); assert n['g']['hid'] == o['g']['hid'] == p['g']['hid']
    n['ug'], n['tg'] = gall(d, n)
    # check: only Rustle moved. Every other row keeps its counts and precision (its sensitivity may move with the union).
    for ann, x, y in (('RefSeq', p, n), ('CAT', p['c'], c)):
        for k in ('t1', 't5'):
            assert len(x[k]) == len(y[k]), (o['id'], ann, k)
            for a, b in zip(x[k], y[k]):
                rus = a[0].startswith('Rustle'); assert b[0].startswith('Rustle') == rus and a[5:] == b[5:] and (rus or a[0].split()[0] == b[0].split()[0]), (o['id'], ann, k, a, b)
                if rus or (k == 't5' and not a[0].startswith('StringTie')): continue   # view 3 since 2026-12-14: FLAIR and IsoQuant are their switched-on runs
                assert a[1:3] == b[1:3] and a[4] == b[4], (o['id'], ann, k, a, b)
                if a[3] != b[3]: MOVED.append((o['id'], ann, k, a[0], a[3], b[3]))
        assert y['t5'][1][1:3] == y['t1'][0][1:3] and y['t5'][1][4] == y['t1'][0][4], (o['id'], ann)   # the same primary-only run in both views
    assert len(p['g']['pts']) == len(n['g']['pts'])
    for a, b in zip(p['g']['pts'], n['g']['pts']): assert a[0] == b[0] and (a[0].startswith('Rustle') or a == b), (o['id'], a, b)
    S.append(n)
    for k, dd, od, ann in ((1, d, T + '/prev/score/', ''), (2, d, T + '/prev/score/', ''), (3, d, T + '/prev/score/', ''), (1, dc, T + '/prev/cat/', ' data-ann="cat"'), (3, dc, T + '/prev/cat/', ' data-ann="cat"')):
        t = gfftext('%s/g%d/cmp.stats' % (dd, k)); new, old = dsets(t), dsets(gfftext('%s%s/g%d/cmp.stats' % (od, o['id'], k)))
        for x in old:   # gffcompare of the other tools: the same files, so the same summary
            if not x.startswith('rustle'): assert new[x] == old[x], (o['id'], k, ann, x)
        assert sum(x.startswith('rustle') for x in new) == 1 and len(new) == len(old) == 4, (o['id'], k, sorted(new))
        GFF[k] += '<details data-sp="%s"%s><summary>%s: full gffcompare output%s</summary><pre>%s</pre></details>\n' % (o['sp'], ann, o['s'], ' against CAT' if ann else '', t)
print('non-Rustle rows: counts and precision unchanged everywhere; sensitivity moved in %d rows (the union changed), largest move %.4f' % (len(MOVED), max([abs(x[4] - x[5]) for x in MOVED] or [0])))
for x in MOVED: print('  sensitivity moved', *x)
h = h[:m.start()] + 'const S=%s;\n' % json.dumps(S) + h[m.end():]
pat = re.compile(r'(?:<details data-sp="[a-z]+"><summary>[^<]*: full gffcompare output</summary><pre>.*?</pre></details>\s*){12}', re.S)
ms = list(pat.finditer(h)); assert len(ms) == 3, len(ms)
order = [1, 3, 2] if h.index('<div id="t2"') < h.index('<div id="t4"') else [1, 2, 3]
for mm, k in reversed(list(zip(ms, order))): h = h[:mm.start()] + GFF[k] + '\n' + h[mm.end():]

# headlines, recomputed (formulas of artifact_refresh_2026-12-01/build.py); every claim printed, none assumed
SPK0 = [d['sp'] for d in S]; SPK0 = sorted(set(SPK0), key=SPK0.index)
N = len(S); row = lambda d, k, name: next(r for r in d[k] if r[0] == name)
top = [max(d['t1'], key=lambda r: r[2])[0] for d in S]
more_st = sum(row(d, 't1', 'Rustle')[2] > row(d, 't1', 'StringTie')[2] for d in S)
prec3 = sum(row(d, 't1', 'Rustle')[4] > max(row(d, 't1', 'StringTie')[4], row(d, 't1', 'FLAIR')[4]) for d in S)
iqp = sum(row(d, 't1', 'IsoQuant')[4] > row(d, 't1', 'Rustle')[4] for d in S)
fewer = all(row(d, 't1', x)[2] < row(d, 't1', 'Rustle')[2] for d in S for x in ('IsoQuant',))
fl = [row(d, 't1', 'FLAIR')[4] / row(d, 't1', 'Rustle')[4] for d in S if max(d['t1'], key=lambda r: r[2])[0] == 'FLAIR']
print('tab 1: top', top, '| Rustle > StringTie correct', more_st, '| more precise than StringTie and FLAIR', prec3, '| IsoQuant more precise', iqp, '| IsoQuant fewer everywhere', fewer)
assert prec3 == N and fewer
old1 = re.search(r'<div id="t1">\n<h2 style="font-size:19px">(.*?)</h2>', h).group(1)
h = sub(h, old1 + '</h2>', 'Using only primary alignments, Rustle is more precise than StringTie and FLAIR on all %d samples and finds more RefSeq transcripts than StringTie on %d. FLAIR finds the most on %d, at %.0f%% to %.0f%% of Rustle\'s precision; '
        'IsoQuant finds fewer on every sample and is more precise than Rustle on %d</h2>' % (N, more_st, top.count('FLAIR'), 100 * min(fl), 100 * max(fl), iqp))
# guided view (user 2026-12-10): precision and sensitivity against all of RefSeq, as view 1. Every claim counted here, none typed in.
gname = lambda x: x.replace(' guided', '').replace(' -G', '')
def gwho(i):   # which guided run leads column i of its row, counted over the samples
    w = [gname(max(d['tg'], key=lambda r: r[i])[0]) for d in S]; x = ['%s on %d' % (tn, w.count(tn)) for tn in sorted(set(w), key=lambda tn: -w.count(tn))]
    return ' and '.join([', '.join(x[:-1]), x[-1]]) if len(x) > 1 else '%s on all %d samples' % (w[0], N)
nof = lambda k: 'all %d samples' % N if k == N else '%d of %d samples' % (k, N)
gbeat = lambda i: sum(row(d, 'tg', 'Rustle guided')[i] > max(row(d, 'tg', 'FLAIR guided')[i], row(d, 'tg', 'IsoQuant guided')[i]) for d in S)
HEAD4 = ('Given the same partial annotation, the most RefSeq transcripts are found by %s and the most precise is %s. Rustle is more precise than FLAIR and IsoQuant on %s and finds more RefSeq transcripts than both on %s'
         % (gwho(2), gwho(4), nof(gbeat(4)), nof(gbeat(2))))
print('guided headline:', HEAD4)
old4 = re.search(r'<div id="t4" hidden>\n<h2 style="font-size:19px">(.*?)</h2>', h).group(1)
h = sub(h, old4 + '</h2>', HEAD4 + '</h2>')
# the tab bar changes the hash of this frame: follow it
h = sub(h, 'const hs=location.hash.slice(1);for(const [k] of SPN)if(hs.startsWith(k))SP=k;for(const i of [1,2,4,5,6])if(hs.endsWith(HN[i]))sel(i);render();',
        'const route=()=>{const hs=location.hash.slice(1);for(const [k] of SPN)if(hs.startsWith(k))SP=k;for(const i of [1,2,4,5,6])if(hs.endsWith(HN[i]))sel(i);render()};route();addEventListener("hashchange",route);')
# a label that does not fit to the right of its point sits to its left for good (it used to drift back over the point)
h = sub(h, 'const h=20,bx=LP.map((q,i)=>[q.X+12,q.Y-10,ws[i],h]);', 'const h=20,hx=LP.map((q,i)=>q.X+12+ws[i]>W-3&&q.X-12-ws[i]>L+2?q.X-12-ws[i]:q.X+12),bx=LP.map((q,i)=>[hx[i],q.Y-10,ws[i],h]);')
h = sub(h, 'b[0]+=.02*(LP[i].X+12-b[0]);', 'b[0]+=.02*(hx[i]-b[0]);')
h = sub(h, 'if(b[0]+b[2]>W-3)b[0]=it==0&&LP[i].X-12-b[2]>L+2?LP[i].X-12-b[2]:Math.min(b[0],W-3-b[2]);\nb[0]=Math.max(L+3,b[0]);', 'b[0]=Math.max(L+3,Math.min(b[0],W-3-b[2]));')
h = sub(h, 'q.lab.length*8.6+8', 'q.lab.length*9.8+10')   # bold 15 px text is wider than first assumed: 'bambu' was cut at the right edge

# ---- RefSeq / CAT switch (user 2026-12-08). CAT headlines are counted here, nothing asserted: the ranking may differ from RefSeq.
C = [d['c'] for d in S]; rg = lambda v, f: '%s to %s' % (f % min(v), f % max(v)) if min(v) != max(v) else f % min(v)
ctop = [max(c['t1'], key=lambda r: r[2])[0] for c in C]; R1 = lambda c, x: row(c, 't1', x)
HC = {1: 'Against CAT, using only primary alignments, Rustle is more precise than StringTie and FLAIR on %d of %d samples, and finds more CAT transcripts than StringTie on %d. The most are found by %s. IsoQuant is more precise than Rustle on %d samples' % (
          sum(R1(c, 'Rustle')[4] > max(R1(c, 'StringTie')[4], R1(c, 'FLAIR')[4]) for c in C), N, sum(R1(c, 'Rustle')[2] > R1(c, 'StringTie')[2] for c in C),
          ', '.join('%s on %d' % (t, ctop.count(t)) for t in sorted(set(ctop), key=lambda t: -ctop.count(t))), sum(R1(c, 'IsoQuant')[4] > R1(c, 'Rustle')[4] for c in C))}
fm = lambda v: format(v, ',')
def gtxt(v):   # v = correct transcripts of the default-seeding run minus those of the primary-only run, per sample
    if min(v) >= 0: return '%s to %s more correct transcripts than primary only' % (fm(min(v)), fm(max(v)))
    if max(v) <= 0: return '%s to %s fewer correct transcripts than primary only' % (fm(-max(v)), fm(-min(v)))
    return 'from %s fewer to %s more correct transcripts than primary only' % (fm(-min(v)), fm(max(v)))
dpc = [c['t5'][0][4] - c['t5'][1][4] for c in C]
assert max(dpc) <= 0   # default seeding is never the more precise one
HC[5] = 'Against CAT, default seeding gives %s per sample, at up to %.3f lower precision' % (gtxt([c['t5'][0][2] - c['t5'][1][2] for c in C]), -min(dpc))
for i in sorted(HC): print('CAT headline', i, HC[i])
h = sub(h, 'const rows=(d,k)=>d[k];', 'const rows=(d,k)=>ANN=="cat"?d.c[k]:d[k];')
h = sub(h, 'let MODE="sens",SP=SPN[0][0],TAB=1;', 'let MODE="sens",SP=SPN[0][0],TAB=1,ANN="refseq";')
h = sub(h, '"Hidden transcripts found":"RefSeq transcripts found"', '"Hidden transcripts found":(ANN=="cat"?"CAT":"RefSeq")+" transcripts found"')
h = sub(h, 'A transcript counts as found when its whole intron chain matches a RefSeq transcript exactly.',
        'A transcript counts as found when its whole intron chain matches a <span class="annname">RefSeq</span> transcript exactly.<span data-ann="cat"> CAT = the Comparative Annotation Toolkit gene set of each T2T genome (apes: the CAT + RefSeq consensus set, v3; human: the CHM13 v2.0 gene annotation).</span>')
h = sub(h, '<div class="tabs" role="tablist"><button role="tab" id="b1"', '<div class="segw"><span>Annotation</span><div class="segA" role="group" aria-label="Annotation"><button data-a="refseq" aria-pressed="true">RefSeq</button><button data-a="cat" aria-pressed="false">CAT</button></div></div>\n<div class="tabs" role="tablist"><button role="tab" id="b1"')
h = sub(h, '</style></head>', '.segA{display:inline-flex;border:1px solid var(--grid);border-radius:6px;overflow:hidden}.segA button{font:inherit;font-size:13px;background:none;border:0;color:var(--ink2);padding:5px 12px;cursor:pointer}.segA button[aria-pressed=true]{background:var(--ink);color:var(--bg)}</style></head>')
m4 = re.search(r'<div id="t4" hidden>\n<h2 style="font-size:19px">.*?</h2>', h)
h = h[:m4.end()] + '\n<p data-ann="cat"><b>Shown against RefSeq.</b> Every tool\'s guide was cut from RefSeq, so the guided runs have no CAT score.</p>' + h[m4.end():]
h = sub(h, 'document.querySelectorAll("[data-sp]").forEach(e=>{if(e.tagName!="BUTTON")e.hidden=!e.dataset.sp.split(" ").includes(SP)});',
        'annUI();document.querySelectorAll("[data-sp],[data-ann]").forEach(e=>{if(e.tagName!="BUTTON")e.hidden=!!(e.dataset.sp&&!e.dataset.sp.split(" ").includes(SP))||!!(e.dataset.ann&&e.dataset.ann!=ANN)});')
h = sub(h, 'setHash=()=>{location.hash=SP+"-"+HN[TAB]};', 'setHash=()=>{location.hash=SP+(ANN=="cat"?"-cat":"")+"-"+HN[TAB]};')
h = sub(h, 'const route=()=>{const hs=location.hash.slice(1);for(const [k] of SPN)if(hs.startsWith(k))SP=k;',
        '// under CAT only the plots, their controls and the CAT gffcompare output stay: every other block of tabs 1, 3, 4, 5 states RefSeq numbers\n'
        'const HC=%s,HR={};for(const i in HC){const t=document.getElementById("t"+i),h0=t.querySelector("h2");HR[i]=h0.textContent;'
        'for(const e of t.children)if(e!=h0&&!e.dataset.ann&&!e.matches(".legend,.segw,.row")&&!(e.tagName=="H2"&&e.textContent.startsWith("Full gffcompare")))e.dataset.ann="refseq"}\n'
        'function annUI(){for(const i in HC)document.querySelector("#t"+i+">h2").textContent=(ANN=="cat"?HC:HR)[i];document.querySelectorAll(".annname").forEach(e=>e.textContent=ANN=="cat"?"CAT":"RefSeq");'
        'document.querySelectorAll(".segA button").forEach(b=>b.setAttribute("aria-pressed",b.dataset.a==ANN))}\n'
        'document.querySelectorAll(".segA button").forEach(b=>b.onclick=()=>{ANN=b.dataset.a;render();setHash()});\n'
        'const route=()=>{const hs=location.hash.slice(1);ANN=/-cat(-|$)/.test(hs)?"cat":"refseq";for(const [k] of SPN)if(hs.startsWith(k))SP=k;' % json.dumps(HC))
# user 2026-12-09: the views "tied + other high-scoring secondaries" (t2) and "high-scoring secondaries, no ties" (t6) are off the page, with their results
h = h[:h.index('<div id="t2" hidden>')] + h[h.index('<div id="t5" hidden>'):h.index('<div id="t6" hidden>')] + h[h.index('<div id="t4" hidden>'):]
h, k = re.subn(r'<button role="tab" id="b[26]"[^>]*>[^<]*</button>', '', h); assert k == 2
h, k = re.subn(r' \(\d+% to \d+% of the number with both kinds\)', '', h); assert k == 1
h, k = re.subn(r' Other high-scoring = .*?</p>', '</p>', h); assert k == 1
h = sub(h, 'for(const i of [1,2,4,5,6])', 'for(const i of [1,4,5])', 3)
h = sub(h, '2:"with-secondary",', ''); h = sub(h, ',6:"no-ties"', '')
h = sub(h, 'plot("t3","row2");', ''); h = sub(h, 'plot("t6","row6");', ''); h = sub(h, '["row1","row2","row4","row5","row6"]', '["row1","row4","row5"]')
h, k = re.subn(r'<h2>The seeding pools side by side</h2><table>.*?</table>', '', h, flags=re.S); assert k == 1   # its rows were the removed pools
assert not re.search(r'id="[tb][26]"|row[26]\b|high-scoring', h, re.I)
# user 2026-12-09: bambu off the page (legend entries, title, the rows of the hidden IsoCon tables)
h, k = re.subn(r'<span><i style="background:var\(--s5\)"></i>bambu[^<]*</span>', '', h); assert k
h = re.sub(r'<tr><td></td><td>bambu[^<]*</td>.*?</tr>', '', h); h = sub(h, 'Rustle, StringTie, FLAIR, IsoQuant and bambu on', 'Rustle, StringTie, FLAIR and IsoQuant on')
h = sub(h, 'StringTie, FLAIR, IsoQuant, bambu', 'StringTie, FLAIR, IsoQuant', 2); assert 'bambu' not in h.lower()
# ---- 2026-12-09: view 3 is Rustle's default seeding (every primary + alignments within 3 ms), no longer the exact-tie pool
def loci(sid):
    d = dict(l.strip().split('\t') for l in open(T + '/score/%s/def.loci.txt' % sid))
    return [int(d[k]) for k in ('new with seeding, absent from StringTie and FLAIR', 'of those on an annotated gene', 'spliced', 'with an exact RefSeq intron chain')]
LC = {d['id']: loci(d['id']) for d in S}; nl = [LC[d['id']][0] for d in S]; gain = [d['t5'][0][2] - d['t5'][1][2] for d in S]
print('view 3: new loci', nl, '| correct against primary only', gain, '| precision difference', ['%+.4f' % (d['t5'][0][4] - d['t5'][1][4]) for d in S])
big = ''.join('<div data-sp="%s"><div class="big">%s</div></div>' % (sp, ''.join('<div><b>%s</b>new loci, %s<br>%s on a RefSeq gene, %s spliced, %s with an exact RefSeq intron chain</div>' % ((fm(LC[d['id']][0]), d['s']) + tuple(fm(v) for v in LC[d['id']][1:])) for d in S if d['sp'] == sp)) for sp in SPK0)
_r = lambda d, k, n: next(r for r in d[k] if r[0].startswith(n))
_fl = [(_r(d, 't5', 'FLAIR')[2] - _r(d, 't1', 'FLAIR')[2], _r(d, 't1', 'FLAIR')[4] - _r(d, 't5', 'FLAIR')[4]) for d in S]; _iq = [(_r(d, 't1', 'IsoQuant')[2] - _r(d, 't5', 'IsoQuant')[2], _r(d, 't5', 'IsoQuant')[4] - _r(d, 't1', 'IsoQuant')[4]) for d in S]
assert min(x for x, _ in _fl) > 0 and min(p for _, p in _fl) > 0 and min(x for x, _ in _iq) > 0 and min(p for _, p in _iq) > 0   # the sentence below says so for every sample
FAIRTXT = ('%s to %s' % (fm(min(x for x, _ in _fl)), fm(max(x for x, _ in _fl))), min(p for _, p in _fl), max(p for _, p in _fl), '%s to %s' % (fm(min(x for x, _ in _iq)), fm(max(x for x, _ in _iq))), min(p for _, p in _iq), max(p for _, p in _iq))
m5 = re.search(r'(<div id="t5" hidden>\n<h2 style="font-size:19px">).*?(</h2>\n)<p class="pooldef">.*?</p>.*?(<p>New loci = )', h, re.S); assert m5 and m5.end() - m5.start() < 6000
h = (h[:m5.start()] + m5.group(1) + 'Every tool with its multimapper switch on. Rustle default seeding (primary alignments, every exact ms tie, and secondary alignments within 3 ms of the tie): %s to %s new loci per sample, and %s' % (fm(min(nl)), fm(max(nl)), gtxt(gain)) + m5.group(2)
     + '<p class="pooldef">Default seeding takes every primary alignment, every other alignment of the same read with exactly the same minimap2 score (the ms tag), and every other alignment whose score is within 3 of that. Rustle seeds its assembly this way by default since 10 Dec 2026. So that the comparison is like for like, the other tools run here with their own switch for multimapping reads: FLAIR with --allow_paralogs and IsoQuant with --use_secondary; StringTie has no such switch and is its run of view 1. Against their runs of view 1, FLAIR finds %s more RefSeq transcripts per sample at %.3f to %.3f lower precision, and IsoQuant finds %s fewer at %.3f to %.3f higher precision (its switch can only take a read away from a place).</p>' % FAIRTXT   # 2026-12-22: the pointer to the tab 'Multimapper switches on' went with the tab
     + big + m5.group(3) + h[m5.end():])
h = sub(h, '>3. Tied secondaries only</button>', '>3. Multimapper switches on (every tool)</button>')
h = sub(h, '</i>Rustle, ties only</span>', '</i>%s</span>' % LAB5)
h = sub(h, '5:"tied-only"', '5:"default-seeding"'); h = sub(h, 'const route=()=>{const hs=location.hash.slice(1);ANN=', 'const route=()=>{const hs=location.hash.slice(1).replace("tied-only","default-seeding");ANN=')   # links to the old name still open view 3
h = sub(h, 'lab=hollow?"":n;', r'lab=hollow?"":n.replace(/ \(primary \+.*\)$/,"");')   # the point label stays short; the legend has the full name
h = sub(h, '</span></p>\n\n<div class="tabs sp"', '</span></p>\n<p>Rustle results are from its defaults of 10 Dec 2026: the final GTF also keeps fraction-dropped chains with chain score &gt;= 0.2; chains removed as a part of a longer isoform are kept when their own reads stop together at least 20 bp inside any intron of the longer isoform (unless the 3\' end looks internally primed); chains removed as a retained intron are kept from 8 reads that start and stop together; a transcript seen in one read is kept when it passes the one-read rule with a score of 0.25 or more; and by default Rustle seeds on primary alignments, every exact ms tie and secondary alignments within 3 ms of the tie (view 3; views 1 and 2 seed on primary alignments only).</p>\n\n<div class="tabs sp"')
# Rustle cut to IsoQuant's number of correct transcripts (iqcut.py = the function of artifact_refresh_2026-12-01/build.py)
(go, gi), (ho, hi) = [[float(x) for x in open(T + '/score/%s/iqcut.txt' % s).read().split()] for s in ('OR6737', 'A119b')]; print('IsoQuant cut', go, gi, ho, hi); assert go > gi and ho > hi
h, k = re.subn(r'Rustle is the more precise \([\d.]+ against ([\d.]+) on gorilla OR6737, [\d.]+ against ([\d.]+) on human A119b\)\.',
               lambda mm: 'Rustle is the more precise (%.3f against %.3f on gorilla OR6737, %.3f against %.3f on human A119b).' % (go, gi, ho, hi) if ('%.3f' % gi, '%.3f' % hi) == mm.groups() else mm.group(0), h); assert k == 1 and '(%.3f against' % go in h
# the IsoCon section (taken off the page at load since 2026-12-08, never shown) held Rustle numbers of the 2026-12-01 runs: out of the source too
a = h.index('<h2>IsoCon'); e = h.index('<h2', a + 4); print('IsoCon section cut from the source:', e - a, 'bytes, ends before', h[e:e + 40]); assert 'gffcompare' not in h[a:e] and 'id="row' not in h[a:e]
h = h[:a] + h[e:]
hv = re.sub(r'<pre>.*?</pre>|<script>.*?</script>', '', h, flags=re.S)   # visible text only; bad = [hv[x.start() - 60:x.end() + 60] for x in re.finditer(r'1 Dec|AS\)|IsoCon', hv)]; assert not bad, bad[:8]
# ---- guided view, 2026-12-10 (user): one scatter per sample like view 1, precision against sensitivity over all of RefSeq; nothing on what the guide adds
m4b = re.search(r'<p>Every tool is given RefSeq with.*?(?=<h2>Full gffcompare output</h2>)', h, re.S); assert m4b and m4b.end() - m4b.start() < 3000 and h.index('<div id="t4"') < m4b.start()
h = (h[:m4b.start()] + '<p>Every tool is given RefSeq with 31% of its transcripts taken out. A transcript counts as found when its whole intron chain matches a RefSeq transcript exactly, in the guide or hidden; sensitivity is over the transcripts found by any guided tool. Rustle writes a guide transcript when one read carries its whole intron chain, or, since 10 Dec 2026, when every one of its introns is seen in a read and at least one read fits it without leaving it (the test StringTie -G applies to a guide, plus the fitting read).</p>\n'
     '<div class="legend">' + ''.join('<span><i style="background:var(--%s)"></i>%s</span>' % (c, g) for tn, g, c in GT) + '</div>\n'
     '<div class="segw"><span>Vertical axis</span><div class="seg" role="group" aria-label="Vertical axis"><button data-m="sens" aria-pressed="true">Sensitivity</button><button data-m="count" aria-pressed="false">Number found</button></div></div>\n'
     '<div class="row" id="row4"></div>\n' + h[m4b.end():])
# the scatter of plot() becomes scat(), so the guided view draws the same chart with its own axis title; views 1 and 3 call it as before
h = sub(h, 'if(VIEW=="bars"){bars(p,d,Q,cnt,xl);continue}\n', 'if(VIEW=="bars"){bars(p,d,Q,cnt,xl);continue}\nscat(p,d,Q,cnt,xl,guided)}}\n')
h = sub(h, 'const xs=Q.map(q=>q.pr),ys=Q.map(q=>cnt?q.m:q.se),so=[...xs].sort((a,b)=>a-b),off=so.length>2&&', 'function scat(p,d,Q,cnt,xl,guided,yl){const xs=Q.map(q=>q.pr),ys=Q.map(q=>cnt?q.m:q.se),so=[...xs].sort((a,b)=>a-b),off=so.length>2&&')
h = sub(h, 'el(s,"text",{x:L,y:14},cnt?(guided?', 'el(s,"text",{x:L,y:14},yl||(cnt?(guided?'); h = sub(h, '"Sensitivity (of transcripts found by any tool)"));', '"Sensitivity (of transcripts found by any tool)")));')
h = sub(h, 'q.lab))}}\nconst render=', 'q.lab))}\n' + r"""function gplot(){const cnt=MODE=="count",host=document.getElementById("row4");host.innerHTML="";for(const d of cur()){const p=document.createElement("div");p.className="panel";p.innerHTML="<h2>"+d.s+"</h2>";host.appendChild(p);
const Q=d.tg.map(q=>({n:q[0],m:q[2],se:q[3],pr:q[4],col:q[5],lab:q[0].replace(" guided",""),tt:`${q[0]}\nsensitivity ${q[3].toFixed(3)}\nprecision ${q[4].toFixed(3)}\n${q[2].toLocaleString()} of ${q[1].toLocaleString()} match`}));
if(VIEW=="bars")bars(p,d,Q,cnt,"Precision");else scat(p,d,Q,cnt,"Precision",0,cnt?"RefSeq transcripts found":"Sensitivity (of transcripts found by any guided tool)")}}
""" + 'const render=')
h = sub(h, 'plot("g","row4",1);', 'gplot();')
h = sub(h, '</body>', CHILD + '</body>')
open(OUT + '/comparison.html', 'w').write(h)

# ---------------------------------------------------------------- SQANTI3 page: the default-cut arms were already in its data
q = open('src/sq.html').read()
# user 2026-12-09: no bambu arm and no "Rustle, final.gtf" arm
q = sub(q, "['rustle_final','Rustle, final.gtf'],", ''); q = sub(q, ",['bambu_ndr1','bambu, NDR 1'],['bambu_default','bambu, default cut']", '')
q = sub(q, ",['bambu_guided_ndr1','bambu guided, NDR 1'],['bambu_guided_recommended','bambu guided, recommended cut']", ''); q = sub(q, ",['bambu','bambu_ndr1']", '')
q = sub(q, "+'%, bambu at its default cut '+(100*p('bambu_default')).toFixed(0)+'%.'", "+'%.'")
q = sub(q, ", and bambu's bars are mostly the guide itself, because bambu writes every guide transcript.", '.')
q = sub(q, '"final.gtf" is the primary-only assembly after the chain score filter, and the guided row starts from it. bambu NDR 1 is everything bambu can report; the default or recommended cut is its own threshold.', 'the guided row starts from the primary-only assembly after the chain score filter.')
q = sub(q, '<h2>Counts</h2><div class="tw"><table id="tb"></table></div>', '<details style="margin-top:26px"><summary style="cursor:pointer;font-weight:600">Counts</summary><div class="tw"><table id="tb"></table></div></details>')
q = sub(q, ':root{--bg:#fff;--fg:#1c1c1c;', ':root{--bg:#fcfcfb;--fg:#0b0b0b;'); q = sub(q, ':root{--bg:#161616;', ':root{--bg:#1a1a19;')   # same page colour in every tab
q = sub(q, 'return s}));all();\n</script>', 'return s}));all();\n'
        "for(const i of ['sS','sA'])document.getElementById(i).addEventListener('click',()=>{location.hash=st.s+(st.a=='cat'?'-cat':'')});const rt=()=>{const hs=location.hash.slice(1),x=hs.replace(/-cat$/,''),a=hs.endsWith('-cat')?'cat':'refseq';if(SP.some(y=>y[0]==x)&&(x!=st.s||a!=st.a)){st.s=x;st.a=a;all()}};addEventListener('hashchange',rt);rt();\n</script>" + CHILD)
SQID = ['A119b', 'HG002_kinnex.t2t', 'OR6737', 'GGO_KB3781_fib_mm', 'PTR_mm', 'PTR_AG18354_lcl_mm', 'PPA_mm', 'PPA_PR00251_fib_mm', 'PPY_mm', 'PPY_AG05252_fib_mm', 'PAB_mm', 'PAB_AG06213_fib_mm']   # order of D (sqanti/build_sq.py)
mD = re.search(r'const D=(\[.*?\]);const GC=', q, re.S); DQ = json.loads(mD.group(1)); spid = {d['id']: d['sp'] for d in S}
assert len(DQ) == len(SQID) and all(spid[i] == s['sp'] for i, s in zip(SQID, DQ))
# the counts of SQANTI3's x_classification.txt files (structural category x mono / multi-exon) are made by jobs/lib/reduce.py
maxdrop = 0; fsm = lambda c: c.get('full-splice_match|multi', 0)
for sid, s in zip(SQID, DQ):
    SQ = json.load(open(T + '/score/%s/sqanti.json' % sid)); PC = json.load(open(T + '/prev/cat_sqanti/%s.json' % sid)); s['c'] = {}; s['a'] = {k: v for k, v in s['a'].items() if k != 'rustle_final' and not k.startswith('bambu')}
    for a in ('rustle_primary', 'rustle_default', 'rustle_guided'):   # the Rustle arms, rerun on the 2026-12-09 assemblies (same files as before: pri/x.gtf, the seeded run's x.gtf, pri/x.guided.gtf)
        n = SQ['a'][a]; maxdrop = max(maxdrop, SQ['dropped'][a])
        print('SQANTI3 %-20s %-15s transcripts %7d -> %7d   full splice match, multi-exon %6d -> %6d' % (sid, a, sum(s['a'][a].values()), sum(n.values()), fsm(s['a'][a]), fsm(n))); s['a'][a] = n
    for a in ('rustle_primary', 'rustle_default', 'stringtie', 'flair', 'isoquant'):
        n = SQ['c'][a] if a.startswith('rustle') else PC[a]
        tr, tc = sum(s['a'][a].values()), sum(n.values())   # same assembly in both runs: the totals should agree
        if tr != tc: print('SQANTI3 total differs', sid, a, 'RefSeq', tr, 'CAT', tc)
        s['c'][a] = n
print('SQANTI3: most transcripts removed before classification in a Rustle arm', maxdrop)
q = q[:mD.start(1)] + json.dumps(DQ, separators=(',', ':')) + q[mD.end(1):]
# text edits only after the data went in: mD holds offsets into q
if maxdrop > 58: q = sub(q, '(at most 58 per assembly)', '(at most %d per assembly)' % maxdrop)
q = sub(q, 'Rustle rows are at the defaults of 1 Dec: "primary only" seeds from primary alignments; "+ tied secondary" also seeds from near-tied secondary alignments;',
        'Rustle rows are at its defaults of 10 Dec 2026: "primary only" seeds from primary alignments; "default seeding" seeds from primary alignments, every exact ms tie and secondary alignments within 3 ms of the tie;')
q = sub(q, "['rustle_default','Rustle + tied secondary']", "['rustle_default','Rustle, default seeding']")
q = sub(q, "const c=CUR.a[a];", "const c=(st.a=='cat'?CUR.c:CUR.a)[a];")
q = sub(q, "let st={s:SP[0][0],m:'share',x:'multi'}", "let st={s:SP[0][0],a:'refseq',m:'share',x:'multi'}")
q = sub(q, '<div class="ctl"><div class="seg" id="sS"></div></div>', '<div class="ctl"><div class="seg" id="sS"></div><div class="seg" id="sA"><button data-v="refseq">RefSeq</button><button data-v="cat">CAT</button></div></div>')
q = sub(q, "[['sS','s'],['sM','m'],['sX','x']]", "[['sS','s'],['sA','a'],['sM','m'],['sX','x']]", 2)
q = sub(q, "draw('u',U);draw('g',G);", "draw('u',U);if(!ct)draw('g',G);")   # no CAT counts for the guided arms
q = sub(q, "function all(){gx();", "function all(){gx();const ct=st.a=='cat';document.getElementById('gd').hidden=ct;document.getElementById('gn').hidden=!ct;document.querySelectorAll('.an').forEach(e=>e.textContent=ct?'CAT':'RefSeq');")
q = sub(q, "[...U,...G].forEach(a=>{const sv=st.x;", "(st.a=='cat'?U:[...U,...G]).forEach(a=>{const sv=st.x;")
q = sub(q, '<h2>Guided (a partial annotation given)</h2>', '<p class="mut" id="gn" hidden>The guided runs are shown against RefSeq only: every guide was cut from RefSeq.</p><div id="gd"><h2>Guided (a partial annotation given)</h2>')
q = sub(q, '<div id="g"></div>', '<div id="g"></div></div>')
q = sub(q, 'against the RefSeq annotation of its genome', 'against the <span class="an">RefSeq</span> annotation of its genome')
q = sub(q, 'every intron matches one RefSeq transcript', 'every intron matches one annotated transcript')
q = sub(q, "a contiguous part of a RefSeq transcript's introns", "a contiguous part of an annotated transcript's introns")
q = sub(q, 'at least one splice site RefSeq does not have', 'at least one splice site the annotation does not have')
q = sub(q, 'so this is structure against RefSeq only', 'so this is structure against the annotation only')
q = sub(q, 'is not proof of an error: RefSeq is incomplete, more so for the apes than for human.', 'is not proof of an error: RefSeq is incomplete, more so for the apes than for human. CAT = the Comparative Annotation Toolkit gene set of each T2T genome (apes: the CAT + RefSeq consensus set, v3; human: the CHM13 v2.0 gene annotation).')
assert not re.search(r'bambu|final\.gtf|rustle_final|tied|1 Dec', q, re.I)
open(OUT + '/sqanti.html', 'w').write(q)

# ---------------------------------------------------------------- class-code page
subprocess.run([sys.executable, 'classes_build.py', OUT + '/classes.html'], check=True); c = open(OUT + '/classes.html').read()
assert not re.search(r'bambu|tied|1 Dec|with_secondary', c, re.I)
open(OUT + '/classes.html', 'w').write(sub(c, '</body>', CHILD + '</body>'))

# ---------------------------------------------------------------- the tab bar
SPK = [d['sp'] for d in S]; SPK = sorted(set(SPK), key=SPK.index)
subprocess.run([sys.executable, 'mm_tab.py', OUT + '/multimap.html'], check=True)   # no tab opens it since 2026-12-22; the file is still served
subprocess.run([sys.executable, 'quant_build.py', OUT + '/quant.html'], check=True)   # tab Quantification (row 2607)
subprocess.run([sys.executable, 'phased_build.py', OUT + '/phased.html'], check=True)   # tab Phasing into haplotypes (copy of artifact 86334071)
open(OUT + '/index.html', 'w').write('''<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Assembler comparison: Rustle, StringTie, FLAIR, IsoQuant</title>
<meta name="claude:search" content="Comparison of long-read transcript assemblers (Rustle, StringTie, FLAIR, IsoQuant) on 12 RNA samples from six ape species, in five tabs: accuracy against RefSeq or the CAT annotation as scatter plots or bars, SQANTI3 structural categories and gffcompare class codes, each against RefSeq or CAT, counts against known amounts, and phasing against FLAIR2, IsoPhase and HapIso. Pick a tab and a species; the species carries over between tabs.">
<style>
:root{--bg:#fcfcfb;--ink:#0b0b0b;--ink2:#52514e;--grid:#e4e3df}
@media (prefers-color-scheme:dark){:root{--bg:#1a1a19;--ink:#f0efec;--ink2:#c3c2b7;--grid:#383835}}
body{background:var(--bg);color:var(--ink);font:15px/1.5 system-ui,sans-serif;margin:0}
nav{display:flex;flex-wrap:wrap;gap:8px;max-width:1060px;margin:0 auto;padding:12px 18px 0;border-bottom:1px solid var(--grid)}
nav button{font:inherit;font-weight:600;background:none;border:0;border-bottom:3px solid transparent;color:var(--ink2);padding:8px 12px;cursor:pointer}
nav button[aria-selected=true]{color:var(--ink);border-bottom-color:var(--ink)}
iframe{display:block;width:100%;height:85vh;border:0}iframe[hidden]{display:none}
</style></head><body>
<nav role="tablist" aria-label="Analysis"><button role="tab" data-t="cmp">Accuracy against RefSeq or CAT</button><button role="tab" data-t="sq">SQANTI3 categories</button><button role="tab" data-t="cls">gffcompare class codes</button><button role="tab" data-t="qt">Quantification</button><button role="tab" data-t="ph">Phasing into haplotypes</button></nav>
<div id="frames"></div>
<script>
// One frame per tab, made when first opened. This page's hash: a comparison view (human-guided, human-cat-guided), sqanti-SPECIES[-cat], classes-SPECIES[-cat] quant- or phasing-SPECIES[-cat]-VIEW.
const T={cmp:["comparison.html","","Accuracy against RefSeq or CAT"],sq:["sqanti.html","sqanti-","SQANTI3 categories"],cls:["classes.html","classes-","gffcompare class codes"],qt:["quant.html","quant-","Quantification"],ph:["phased.html","phasing-","Phasing into haplotypes"]},SPK=%s,F={},known={};
let TAB="cmp",SP=SPK[0],ANN="";const rest={};
const parse=hs=>{const t=hs.startsWith("sqanti-")?"sq":hs.startsWith("classes-")?"cls":hs.startsWith("quant-")?"qt":hs.startsWith("phasing-")?"ph":"cmp",inner=hs.slice(T[t][1].length);return[t,inner]};
const spOf=x=>SPK.find(k=>x.startsWith(k));
// an inner hash is SPECIES[-cat][-VIEW]: take the species, the annotation (both shared by all tabs) and the tab's own view
const take=(t,x)=>{const s=spOf(x);if(!s)return;const r=x.slice(s.length),c=/^-cat(-|$)/.test(r);SP=s;ANN=c?"-cat":"";rest[t]=c?r.slice(4):r};
function open_(t,inner){TAB=t;take(t,inner);const want=SP+ANN+(rest[t]||"");
  if(!F[t]){const f=F[t]=document.createElement("iframe");f.title=T[t][2];f.src=T[t][0]+"#"+want;known[t]=want;document.getElementById("frames").append(f)}
  else if(known[t]!=want){known[t]=want;F[t].src=T[t][0]+"#"+want}
  for(const k in F)F[k].hidden=k!=t;
  document.querySelectorAll("nav button").forEach(b=>b.setAttribute("aria-selected",b.dataset.t==t));return want}
const route=()=>{const[t,inner]=parse(location.hash.slice(1));open_(t,inner)};
document.querySelectorAll("nav button").forEach(b=>b.onclick=()=>{const t=b.dataset.t;location.hash=T[t][1]+open_(t,"")});
addEventListener("message",e=>{const t=Object.keys(F).find(k=>F[k].contentWindow===e.source);if(!t||!e.data)return;
  if(e.data.h>0)F[t].style.height=e.data.h+24+"px";
  const x=e.data.hash;if(typeof x=="string"&&x&&/^[a-z0-9-]+$/.test(x)){known[t]=x;if(t==TAB){take(t,x);if(location.hash.slice(1)!=T[t][1]+x)location.hash=T[t][1]+x}}});
addEventListener("hashchange",route);route();
</script></body></html>
'''.replace('SPK=%s', 'SPK=' + json.dumps(SPK)))
for f in ('index', 'comparison', 'sqanti', 'classes'): print(f, os.path.getsize(OUT + '/%s.html' % f))
