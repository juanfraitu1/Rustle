"""First view of the phasing page, 'Both copies of a gene', from ../tables/phased/copies.json (jobs/phased/both.py, copies.py). phased_build.py puts `view` and `css` into the page."""
import json, os, random
D = json.load(open(os.path.dirname(os.path.abspath(__file__)) + '/../tables/phased/copies.json')); C = D['counts']; r, k = D['both']['result'], D['both']['control']
n = lambda x: f'{x:,}'; pc = lambda a, b: f'{100 * a / b:.0f} %'; T = lambda x, y, t, c='', a='middle': f'<text x="{x:.1f}" y="{y:.1f}" class="{c}" text-anchor="{a}">{t}</text>'
css = ('.cp{--mo:light-dark(#7a3fb5,#c4a3f5);--fa:light-dark(#0b6b74,#5cc4cc);--on:light-dark(#fff,#101416)}.cp svg{display:block;height:auto;max-width:none}.cp text{font:13px var(--t-sans,sans-serif);fill:var(--ink)}.cp text.s{fill:var(--mute)}.cp text.b{font-weight:650}'
       '.cp text.l{font:600 13px var(--t-mono,monospace)}.cp .mo{fill:var(--mo)}.cp .fa{fill:var(--fa)}.cp text.on{fill:var(--on)}.cp .gy{fill:var(--track);stroke:var(--mute);stroke-width:.6}.cp .ex{fill:var(--mute)}.cp .ln{stroke:var(--mute);stroke-width:1;fill:none}.cp .thin{stroke:var(--rule);stroke-width:1}'
       '.cp .im{opacity:.16}.cp .box{fill:none;stroke:var(--bad);stroke-width:2}.cp .two{display:flex;flex-wrap:wrap;gap:20px 40px}.cp .two>div{min-width:0;max-width:100%}.cp h3{margin:20px 0 6px;font-size:16px}.cp p{max-width:74ch}.cp i.mo,.cp i.fa{display:inline-block;width:12px;height:12px;border-radius:3px;margin-right:5px;background:var(--mo)}.cp i.fa{background:var(--fa)}'
       '.cp .row{grid-template-columns:15em minmax(0,1fr) 9.5em}.cp details{margin-top:28px}.cp summary{cursor:pointer;font-weight:600}@media(max-width:640px){.cp .row{grid-template-columns:1fr 5em}.cp .row .bar{grid-row:2}.cp .row .lab{grid-column:1/-1}}')


def letters(x, sort):
    """the gene, its letters that differ between the parents, and 16 reads: as sequenced (sort False) or in Rustle's two groups beside the parents' DNA"""
    S = x['sites']; L, step = 128, 40; W = L + step * len(S) + 8; X = lambda i: L + step * (i + .5); ex = x['exons']; gap = 8; u = (W - L - 8 - gap * (len(ex) - 1)) / sum(b - a for a, b in ex); h, at = '', L; pos = {}
    h += f'<path class="ln" d="M{L} 16H{W - 8}"/>' + T(0, 20, x['gene'], 'b', 'start')
    for a, b in ex:
        w = (b - a) * u; h += f'<rect class="ex" x="{at:.1f}" y="9" width="{max(w, 1.5):.1f}" height="14"/>'
        for i, s in enumerate(S):
            if a <= s['p'] < b: pos[i] = at + (s['p'] - a) * u
        at += w + gap
    h += ''.join(f'<path class="ln" d="M{pos[i]:.1f} 23L{X(i):.1f} 44"/>' for i in range(len(S))); y = 58
    def row(b, lab, cls, dna=False):
        nonlocal h, y; on = [i for i, c in enumerate(b) if c]
        if dna: h += T(0, y + 5, lab, 'b', 'start')
        else: h += f'<path class="thin" d="M{X(on[0]):.1f} {y}H{X(on[-1]):.1f}"/>' + T(0, y + 5, lab, 's', 'start')
        for i in on:
            c = 'gy' if not sort else 'mo' if b[i] == S[i]['parents'][0] else 'fa' if b[i] == S[i]['parents'][1] else 'gy'; z = 22 if dna else 18
            h += f'<rect class="{c}" x="{X(i) - z / 2:.1f}" y="{y - z / 2}" width="{z}" height="{z}" rx="3"/>' + T(X(i), y + 4.5, b[i], 'l' + ('' if c == 'gy' else ' on'))
        y += 27 if dna else 21
    if not sort:
        R = x['reads'][:]; random.Random(1).shuffle(R)
        for i, q in enumerate(R): row(q['b'], f'read {i + 1}', '')
    else:
        for i, who in enumerate(('Mother’s DNA', 'Father’s DNA')):
            g = i ^ x['owner']; row([s['parents'][i] for s in S], who, '', True)
            for j, q in enumerate(q for q in x['reads'] if q['h'] == g): row(q['b'], (f'Group {g + 1}', f'8 of {n(x["groups"][g])} reads')[j] if j < 2 else '', '')
            y += 12
    return f'<div class="scroll"><svg width="{W}" height="{y}" viewBox="0 0 {W} {y}" role="img" aria-label="{x["gene"]}: letters that differ between the two copies, in 16 reads">{h}</svg></div>'


def splice(x):
    """the letters around a splice site in both copies; exon part filled up to the cut most reads of the copy show"""
    c = x['cuts']; A = x['letters']; w = 14 if len(A[0]) < 40 else 12; L = 128; W = max(L + w * len(A[0]) + 8, 500); h = ''; y = 0; diff = [i for i, (a, b) in enumerate(zip(*A)) if a != b]
    for i, (who, cls) in enumerate((('Mother’s copy', 'mo'), ('Father’s copy', 'fa'))):
        s = A[i]; use = [x['reads'][i], x['alt']['n'][i]]; m = max((0, 1), key=lambda j: use[j][0] / use[j][1]); site = lambda j: s[c[j] - 2:c[j]] == 'AG' if x['acceptor'] else s[c[j]:c[j] + 2] in ('GT', 'GC'); assert site(m), (x['gene'], who)
        h += T(0, y + 45, who, 'b', 'start') + T(0, y + 62, f'{n(x["groups"][i])} reads', 's', 'start')
        for j in (0, 1): X = L + c[j] * w; h += f'<path class="ln" d="M{X} {y + 20}V{y + 54}"/>' + T(X, y + 14, pc(*use[j]), 'b' if j == m else 's')
        a, b = (c[m], len(s)) if x['acceptor'] else (0, c[m]); h += f'<rect class="{cls}" x="{L + a * w}" y="{y + 29}" width="{(b - a) * w}" height="22"/><rect class="{cls} im" x="{L}" y="{y + 29}" width="{len(s) * w}" height="22"/>'
        h += ''.join(T(L + (q + .5) * w, y + 44.5, ch, 'l' + (' on' if a <= q < b else '')) for q, ch in enumerate(s)) + ''.join(f'<rect class="box" x="{L + q * w - .5}" y="{y + 28}" width="{w + 1}" height="24"/>' for q in diff); y += 78
    return f'<h3>{x["gene"]}</h3><div class="scroll"><svg width="{W}" height="{y - 8}" viewBox="0 0 {W} {y - 8}" role="img" aria-label="{x["gene"]}: splice site in the mother’s and the father’s copy">{h}</svg></div>'


bar = lambda lab, a, b: f'<div class="row"><span class="lab">{lab}</span><span class="bar"><i style="width:{max(.3, 100 * a / b):.1f}%;background:var(--ink)"></i></span><small>{n(a)} of {n(b)}</small></div>'
J, F, Q = "('tested', True)", "('broken in one parent', True)", "('owner undecided', True)"; good, seen = C["('right direction', True)"], C[F] - C[Q]; dele = C["('deletion in one parent', True)"]; nos = C["('no parent sequence', True)"]
less = r['both'] - r['clear']; first, rest = D['split'][0], D['split'][1:]; assert r['judged'] == r['both'] + r['same'] + r['unclear'] and len(D['spliced']) == 3
view = f'''<section id="v-copies" class="cp"><h2>Can the reads of one gene be sorted into the mother’s and the father’s copy?</h2>
<p>We carry every gene twice: one copy from the mother, one from the father. The two copies differ in a letter here and there. A long read that covers several of these letters shows which copy it was read from.</p>
<p>Rustle sees only the reads. It puts reads with the same letters into the same group. To check the result we use the DNA this person inherited from each parent, assembled separately. Rustle is never given it.</p>
<div class="two"><div><h3>1. The reads as they come</h3>{letters(first, False)}<p class="cap">16 reads of {first["gene"]}. Grey bars: exons. Columns: the letters that differ between the two copies.</p></div>
<div><h3>2. Sorted by Rustle, then compared with the parents’ DNA</h3>{letters(first, True)}<p class="cap"><i class="mo"></i>same letter as the mother’s DNA &nbsp; <i class="fa"></i>same letter as the father’s DNA</p></div></div>
<h3>Two more genes</h3><div class="two">{"".join("<div>" + letters(x, True) + "</div>" for x in rest)}</div>
<p class="cap">The three genes are those with the most equal groups. They were chosen by a rule fixed beforehand, without looking at the parents.</p>
<h2>Are both copies found in the other genes too?</h2>
<p>Yes, in {n(r["clear"])} of {n(r["judged"])} genes ({pc(r["clear"], r["judged"])}). There, one group fits the mother’s DNA and the other the father’s, each with at least 9 in 10 of its reads. If the same reads are put into two groups at random, this happens in {k["clear"]} genes.</p>
<div class="chart">{bar("Groups made by Rustle", r["clear"], r["judged"])}{bar("Random groups", k["clear"], k["judged"])}<p class="cap">Genes in which both copies are clearly found. Up to 10 reads of each group were compared with both parents’ whole genomes.</p></div>
<h2>Can the two copies be spliced differently?</h2>
<p>Yes. A splice site needs fixed letters: an intron starts with GT and ends with AG. If one parent passed on a different letter there, that copy cannot be cut at this place. The reads show it.</p>
{"".join(map(splice, D["spliced"]))}
<p class="cap">Filled: exon. Pale: intron. Red box: the letter that differs between the copies. Percentages: of the reads of this copy that cross the place, those cut there; the rest are cut elsewhere or not at all. The three genes are those with the largest difference among the introns with a changed letter whose other splice site is at most 60 letters away.</p>
<p>In {seen} introns with such a changed letter the parent could be told. In {"all " + str(seen) if good == seen else good}, the copy with the intact site is the one that uses the intron more.</p>
<h2>Which genes cannot be sorted?</h2>
<div class="scroll"><table style="max-width:46em"><tr><th>Genes with 20 or more reads</th><th class="n">{n(C["genes"])}</th></tr>
<tr><td>Both copies clearly found</td><td class="n">{n(r["clear"])}</td></tr><tr><td>Two groups that fit different parents, but with fewer than 9 in 10 reads</td><td class="n">{n(less)}</td></tr>
<tr><td>Two groups that fit the same parent, or fit both equally: not the two copies</td><td class="n">{n(r["same"] + r["unclear"])}</td></tr><tr><td>Two groups, too few reads that fit one parent better: not checked</td><td class="n">{n(r["None"])}</td></tr>
<tr><td>Not sorted: the two copies have the same letters where the reads lie</td><td class="n">{n(C["not split, no letter differs"])}</td></tr><tr><td>Not sorted, although at least one letter differs</td><td class="n">{n(C["not split"] - C["not split, no letter differs"])}</td></tr></table></div>
<details><summary>How this was checked</summary>
<p>Sample HG03050, chromosomes 1 to 22. For each gene with two groups, up to 10 random reads per group were aligned to the mother’s and to the father’s assembly. A read fits the parent with the higher alignment score. A gene is judged when 3 or more reads of each group fit one parent better. Of all reads compared in the judged genes, {pc(r["reads fit"], r["reads"])} fit the parent of their group ({pc(k["reads fit"], k["reads"])} with random groups). The limit of 9 in 10 was added after the first run, because random groups fit different parents by chance in {n(k["both"])} genes when a simple majority is enough.</p>
<p>Letters are called by Rustle at its defaults. Genes drawn first: 30 or more reads per group, 4 to 8 differing letters in the exons of the gene’s main transcript, 4 to 12 exons, a gene name in the annotation, one gene per chromosome. The 8 reads drawn per group are random among the reads that cover two or more of the letters.</p>
<p>Splicing: {C[J]} introns in {C["genes with a called intron"]} genes are used differently by the two copies, among introns with 20 or more reads of each copy. In {C[F]} of them one parent has a changed letter at the splice site; for {C[Q]} of these the groups could not be matched to the parents. In {dele} more, one parent lacks the piece of DNA: the reads show this as an intron, but it is a deletion and no splicing. This was seen after the first run, and these are left out here. For {nos}, a parent’s DNA was not found. In the other {C[J] - C[F] - dele - nos} the splice site is the same in both parents, so this check says nothing about them.</p></details></section>'''
