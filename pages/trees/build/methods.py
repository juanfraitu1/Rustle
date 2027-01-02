"""Second half of the Trees tab: other methods, published multi-copy trees, which genes to use (register row 2713).
Reads ../tables/methods only; every number drawn or written here comes from those tables. Python 3 standard library."""
import csv, math, os, re
D = os.path.dirname(os.path.abspath(__file__)) + '/../tables/methods/'
tsv = lambda f: list(csv.DictReader(open(D + f), delimiter='\t'))
LIN = {'CHM13': 'human', 'PTR': 'chimpanzee, bonobo', 'PPA': 'chimpanzee, bonobo', 'GGO': 'gorilla', 'PPY': 'orangutans', 'PAB': 'orangutans', 'SSY': 'siamang', 'MFA': 'macaque'}
COL = {'human': '#2a78d6', 'chimpanzee, bonobo': '#1b8a5a', 'gorilla': '#c2569b', 'orangutans': '#dd7a1f', 'siamang': '#7b61c9', 'macaque': '#8a8f94'}
SP = {'HSA': 'human', 'CHM13': 'human', 'PTR': 'chimpanzee', 'PPA': 'bonobo', 'GGO': 'gorilla', 'PPY': 'Bornean orangutan', 'PAB': 'Sumatran orangutan', 'SSY': 'siamang', 'MFA': 'macaque'}


def newick(s):
    """-> nested [name or support, length, children]"""
    i = 0
    def node():
        nonlocal i
        ch = []
        if s[i] == '(':
            while s[i] in '(,': i += 1; ch.append(node())
            i += 1
        m = re.match(r'([^,():;]*)(?::([-\d.eE+]+))?', s[i:]); i += m.end()
        return [m.group(1), float(m.group(2) or 0), ch]
    return node()


def layout(t, lengths):
    """-> tips in order, edges (x0, x1, y, y of parent, support, is_tip)"""
    tips, edges = [], []
    depth = lambda n: 1 + max(map(depth, n[2])) if n[2] else 0
    top = depth(t)
    def go(n, x):
        if not n[2]: tips.append(n[0]); y = len(tips) - 1; return y
        ys = []
        for c in n[2]:
            cx = x + max(c[1], 0) if lengths else top - depth(c)
            at = len(edges); edges.append(None); y = go(c, cx); ys.append(y); edges[at] = [x, cx, y, None, c[0] if c[2] else '', not c[2]]
            edges[at][3] = at
        y = (ys[0] + ys[-1]) / 2
        for e in edges:
            if e and e[3] is not None and e[0] == x and e[2] in ys and not isinstance(e[3], tuple): e[3] = (ys[0], ys[-1])
        return y
    go(t, 0); return tips, edges


def tbc(m, place):
    tips, edges = layout(newick(open(D + f'tbc1d3.{m}.nwk').read().strip()), m != 'MP')
    R, W, X0 = 8.6, 620, 10; far = sorted(e[1] for e in edges)
    top = far[-3] if m in ('ML', 'JC', 'NJ') and len(far) > 3 else far[-1]   # two siamang copies with very long branches are cut at the frame
    px = lambda x: X0 + min(x / top, 1.0) * 400; py = lambda y: 26 + y * R; H = 26 + len(tips) * R + 10; o = []
    for x0, x1, y, (a, b), s, tip in edges:
        o.append(f'<path d="M{px(x0):.1f} {py(a):.1f}V{py(b):.1f}M{px(x0):.1f} {py(y):.1f}H{px(x1):.1f}"/>')
    o = ['<g fill="none" stroke="currentColor" stroke-width="1">' + ''.join(o) + '</g>']
    for x0, x1, y, _, s, tip in edges:
        v = [float(q) for q in re.findall(r'[\d.]+', s)]
        if not tip and v and v[-1] >= 95: o.append(f'<circle cx="{px(x1):.1f}" cy="{py(y):.1f}" r="2" fill="currentColor"/>')
    where = {'cluster': 'clusters 1 and 2', 'USP6': 'at USP6', '61': '61 to 63 Mb'}
    for y, t in enumerate(tips):
        l = LIN[t.split('_')[0]]; p = place[t]
        o.append(f'<rect x="424" y="{py(y) - R / 2:.1f}" width="26" height="{R + .2:.1f}" fill="{COL[l]}"><title>{SP[t.split("_")[0]]}, {t.split("_h1_")[1]}: {where.get(p, "elsewhere")}</title></rect>')
        if p == 'cluster': o.append(f'<rect x="454" y="{py(y) - R / 2:.1f}" width="10" height="{R + .2:.1f}" fill="currentColor"/>')
    # names of blocks: a run of tips of one lineage (or of one of the two old duplicates)
    key = [('USP6 and its copies' if place[t] == 'USP6' else 'human, chimpanzee, gorilla: copies at 61 to 63 Mb' if place[t] == '61' else LIN[t.split('_')[0]] + (', clusters 1 and 2' if place[t] == 'cluster' else '')) for t in tips]
    i = 0
    while i < len(tips):
        j = i
        while j + 1 < len(tips) and key[j + 1] == key[i]: j += 1
        if j - i >= 2: o.append(f'<text x="472" y="{py((i + j) / 2) + 4:.1f}">{key[i]} ({j - i + 1})</text>')
        i = j + 1
    return f'<svg viewBox="0 0 {W + 130} {H:.0f}" role="img" aria-label="Tree of {len(tips)} TBC1D3 copies" data-m="{m}"><text x="424" y="14">species</text><text x="472" y="14" class="s">second bar: copy lies at the place of human clusters 1 and 2</text>{"".join(o)}</svg>'


def srgap(dates):
    nm = lambda t: SP.get(t.split('_')[0], t) if not t.startswith('CHM13') else (lambda q: 'SRGAP2C' if q < 1.3e8 else 'SRGAP2D' if q < 1.435e8 else 'SRGAP2B' if q < 1.5e8 else 'SRGAP2 (A)')(float(re.search(r'_(\d+)-', t).group(1)))
    tips, edges = layout(newick(open(D + 'srgap2.ML.nwk').read().strip()), False); o = []
    top = max(e[1] for e in edges); px = lambda x: 10 + x / top * 330; py = lambda y: 18 + y * 26
    for x0, x1, y, (a, b), s, tip in edges: o.append(f'<path d="M{px(x0):.1f} {py(a):.1f}V{py(b):.1f}M{px(x0):.1f} {py(y):.1f}H{px(x1):.1f}" fill="none" stroke="currentColor" stroke-width="1.6"/>')
    for y, t in enumerate(tips): o.append(f'<text x="348" y="{py(y) + 4:.1f}"{" font-weight=600" if t.startswith("CHM13") else ""}>{nm(t)}</text>')
    return f'<svg viewBox="0 0 520 {18 + len(tips) * 26}" role="img" aria-label="Tree of SRGAP2 copies: D and B together, then C, then A, then the apes">{"".join(o)}</svg>'.replace(' font-weight=600', ' font-weight="600"')


def section():
    place = {r[0]: r for r in (l.rstrip('\n').split('\t') for l in open(D + 'tbc1d3.place.tsv'))}
    pl = {}
    for t, r in place.items():
        n = {x for x in r[5:7]}
        pl[t] = 'cluster' if r[2] == 'cluster' else 'USP6' if 'chr17:5' in n else '61' if n & {'chr17:61', 'chr17:63'} else 'other'
    F = {r['what']: r['value'] for r in tsv('facts.tsv')}
    # 1. methods x branches
    mt = tsv('methods.tsv'); cols = [k for k in mt[0] if k not in ('method', 'kind', 'note')]
    m1 = '<div class="wide"><table><tr><th>method</th>' + ''.join(f'<th>{c}</th>' for c in cols) + '<th></th></tr>' + ''.join(
        f'<tr><td>{r["method"]}</td>' + ''.join(f'<td class="n yes">{r[c]}</td>' for c in cols) + f'<td class="why">{r["note"]}</td></tr>' for r in mt) + '</table></div>'
    ch = tsv('chrom.tsv')
    def strip(k, lab): return f'<tr><td>{lab}</td>' + ''.join(f'<td class="c {"on" if r[k] == "1" else "off"}" title="{r["chrom"]}"></td>' for r in ch) + f'<td class="n">{sum(r[k] == "1" for r in ch)} / {len(ch)}</td></tr>'
    m2 = '<div class="wide"><table class="strip"><tr><th>chromosome</th>' + ''.join(f'<th>{r["chrom"][3:]}</th>' for r in ch) + '<th></th></tr>' + strip('ml', 'maximum likelihood') + strip('mp', 'parsimony') + strip('mp_shuffled', 'parsimony, species names shuffled') + '</table></div>'
    bar = lambda v, full, c='var(--cob)': f'<span class="b"><i style="width:{100 * v / full:.1f}%;background:{c}"></i></span>'
    trio = tsv('trio.tsv'); tot = sum(int(r['genes']) for r in trio)
    un = {r['anchor']: r for r in tsv('uneven.tsv')}; assert (un['human']['cg'], un['human']['hg']) == (trio[1]['genes'], trio[2]['genes']); p2 = math.erfc(abs(float(un['human']['z'])) / math.sqrt(2)); og = un['orangutan']   # z from a 5 Mb block jackknife (row 2714)
    m3 = '<table>' + ''.join(f'<tr><td>{r["pair"]}</td><td class="w">{bar(int(r["genes"]) / tot, 1)}</td><td class="n">{int(r["genes"]):,}</td><td class="n">{100 * int(r["genes"]) / tot:.1f} %</td></tr>' for r in trio) + '</table>'
    five = tsv('fifths.tsv')
    m4 = '<table><tr><th>informative sites in the gene</th><th>gene trees equal to the species tree</th><th></th></tr>' + ''.join(f'<tr><td>{r["from"]} to {r["to"]}</td><td class="w">{bar(float(r["share"]), 1)}</td><td class="n">{100 * float(r["share"]):.0f} %</td></tr>' for r in five) + '</table>'
    lin = tsv('tbc1d3.lineages.tsv'); ms = ['ML', 'JC', 'MP', 'NJ']; full = {'ML': 'maximum likelihood', 'JC': 'ML, Jukes-Cantor', 'MP': 'parsimony', 'NJ': 'neighbour joining'}
    m5 = '<table><tr><th>one group per lineage?</th>' + ''.join(f'<th>{full[m]}</th>' for m in ms) + '</tr>' + ''.join(f'<tr><td>{r["lineage"]} ({r["copies"]})</td>' + ''.join(f'<td class="{"yes" if r[m] == "yes" else "nope"}">{r[m]}</td>' for m in ms) + '</tr>' for r in lin) + '</table>'
    dt = tsv('dates.tsv'); m6 = '<table><tr><th>split</th><th>published</th><th>here, human and chimpanzee = 6.5</th><th>here, macaque = 25</th></tr>' + ''.join(f'<tr><td>{r["split"]}</td><td class="n">{r["published"]}</td><td class="n">{r["hc"]}</td><td class="n">{r["mfa"]}</td></tr>' for r in dt) + '</table>'
    fm = tsv('families.tsv')
    m7 = '<div class="wide"><table><tr><th>family</th><th>copies in 8 genomes</th><th>informative sites</th><th>branches with bootstrap of at least 95</th><th>ML branches also in the parsimony tree</th><th>also in the neighbour-joining tree</th><th>model chosen</th><th>recombination or conversion (PHI test, p below 0.001)</th></tr>' + ''.join(
        f'<tr><td>{r["family"]}</td><td class="n">{r["tips"]}</td><td class="n">{int(r["informative"]):,}</td><td class="w">{bar(float(r["boot95"]), 1)} {100 * float(r["boot95"]):.0f} %</td><td class="w">{bar(float(r["mp"]), 1)} {100 * float(r["mp"]):.0f} %</td><td class="w">{bar(float(r["nj"]), 1)} {100 * float(r["nj"]):.0f} %</td><td>{r["model"]}</td><td>{"yes" if float(r["phi_p"]) < 0.001 else "no sign"}</td></tr>' for r in fm) + '</table></div>'
    svgs = ''.join(tbc(m, pl) for m in ms)
    btn = ''.join(f'<button type="button" data-m="{m}" aria-pressed="{"true" if m == "ML" else "false"}">{full[m]}</button>' for m in ms)
    leg = ''.join(f'<span><i style="background:{c}"></i>{k}</span>' for k, c in COL.items())
    return f'''<section class="band" id="methods"><div class="wrap"><h2>The same species tree by other methods</h2>
<p class="why">Everything from here down to TBC1D3 uses the {F["astral_genes"]} gene alignments of 30 December 2026, before the last change of Rustle; they were not run again.</p>
{m1}<p class="why">Support in per cent for each branch; "found" means the branch is in the tree. Maximum likelihood trees are from IQ-TREE; a lower BIC is a better fit. Parsimony scored all 10,395 possible trees of eight species; the next best needs {F["mp_margin"]} more changes. ASTRAL joins {F["astral_genes"]} separate gene trees and allows genes to disagree.</p>
<h2>Each chromosome on its own</h2>{m2}<p class="why">Filled: the chromosome alone gives the accepted tree. In the last row the species names were shuffled inside every gene.</p>
<div class="grid"><div class="card"><h3>Which two are closest, gene by gene</h3>{m3}<p class="why">{tot:,} gene trees that place human, chimpanzee and gorilla. The two smaller classes are expected when ancestral variation is sorted at random between close splits (incomplete lineage sorting). Sorting alone makes them equally large; here they differ by more than chance (p = {p2:.3f}, allowing for linked neighbouring genes). Starting from orangutan instead of human gene models gives the same direction ({int(og["cg"]):,} and {int(og["hg"]):,}). The cause is not known.</p></div>
<div class="card"><h3>Which genes make a good tree</h3>{m4}<p class="why">Genes on even chromosomes, in five equal groups. A site is informative when at least two bases are each seen in two or more species.</p></div></div></div></section>
<section class="band zone"><div class="wrap"><h2>TBC1D3: 118 copies in eight primates</h2>
<div class="pick" role="group" aria-label="Method">{btn}</div><div class="leg">{leg}</div><div class="tb">{svgs}</div>
<p class="why">Intron sequence, 6,169 aligned bases. The copies were cut from the genomes as in Ren et al. 2026; they are not Rustle transcripts. Dots: bootstrap of at least 95. Hover a colour block for the position of the copy. Position was not used to build the tree.</p>
<div class="grid"><div class="card"><h3>Against Guitart et al. 2024, Figure 2B</h3>{m5}<p class="why">The paper reports one group per lineage for copies in clusters 1 and 2. With copies from all places included, only human clusters and siamang form one group each: the copies at USP6 and at 61 to 63 Mb were duplicated before human, chimpanzee and gorilla split. Restricting to the clusters was decided after seeing that.</p></div>
<div class="card"><h3>SRGAP2, published order A, B, C, D</h3>{srgap(dt)}<p class="why">All four methods give this tree, the order of Dennis et al. 2012: B was copied from A, then C and D from B.</p></div></div>
<h3>Dates, in million years</h3>{m6}<p class="why">One constant rate for the whole tree. Guitart et al. used a Bayesian clock (BEAST2). No single fixed point gives every published date.</p></div></section>
<section class="band"><div class="wrap"><h2>Which gene families make a good tree</h2>{m7}<p class="why">Alignments of {len(fm)} families, one genome per species, copies cut from the genomes as for TBC1D3. Trees are safer where sites are many, methods agree and conversion shows no sign. Where methods disagree, read the large groups and not the fine branches.</p></div></section>'''


CSS = '''<style>.wide{overflow-x:auto}td.yes{color:var(--ok);font-weight:600}td.nope{color:var(--no);font-weight:600}.strip td.c{width:26px;min-width:20px;border:2px solid var(--bg);border-radius:4px}.strip .on{background:var(--ok)}.strip .off{background:light-dark(#e3e7ea,#2b3539)}.strip th{text-align:center;padding:4px 2px}.strip th:first-child{text-align:left}
.b{display:inline-block;vertical-align:middle;width:120px;height:12px;background:light-dark(#e3e7ea,#2b3539);border-radius:3px;overflow:hidden}.b i{display:block;height:100%}td.w{white-space:nowrap}.tb svg{display:none;width:100%;max-width:900px;height:auto;font-size:11px;fill:currentColor}.tb svg .s{font-size:10px}.tb svg.show{display:block}.card svg{width:100%;max-width:520px;height:auto;font-size:14px;fill:currentColor}
.pick{display:flex;flex-wrap:wrap;gap:8px;margin:10px 0}.pick button{font:inherit;font-size:14px;padding:6px 12px;border:1px solid var(--line);border-radius:4px;background:none;color:inherit;cursor:pointer}.pick button[aria-pressed=true]{background:var(--ink);color:var(--bg)}.leg{display:flex;flex-wrap:wrap;gap:14px;font-size:14px;margin:8px 0}.leg span{display:inline-flex;align-items:center;gap:6px}.leg i{width:14px;height:14px;border-radius:3px}</style>'''
JS = '''<script>(()=>{const s=document.querySelectorAll('.tb svg'),b=document.querySelectorAll('.pick button'),f=m=>{s.forEach(x=>x.classList.toggle('show',x.dataset.m===m));b.forEach(x=>x.setAttribute('aria-pressed',x.dataset.m===m))};b.forEach(x=>x.onclick=()=>f(x.dataset.m));f('ML')})()</script>'''
