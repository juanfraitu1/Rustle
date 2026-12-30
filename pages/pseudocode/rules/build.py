#!/usr/bin/env python3
"""build.py OUT.html: the tab "Rules": how many of the reported transcripts are right, without and with each rule, from tables/score.SET.txt (spliced transcripts),
tables/single.tsv (single-exon models), tables/right.json (spike-ins and example genes, jobs/right.py) and tables/others.tsv (what the other assemblers do). Stylesheet = head.html."""
import json, os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); R = f'{H}/tables'
SETS = [('dme', 'Fly, simulated'), ('mmu', 'Mouse, simulated'), ('dre', 'Zebrafish, simulated'), ('es', 'Mouse ES cells'), ('heart', 'Mouse heart'), ('OR6737', 'Gorilla testis')]
N = [n for n, _ in SETS]
arm, lad, one = {}, {}, {}      # (set, arm) -> reported, correct: spliced transcripts, ladder steps; wrong, correct: single-exon models
for n in N:
    d = None
    for l in open(f'{R}/score.{n}.txt'):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'base' and d is None: arm[n, 'base'] = int(f[1]), int(f[2])
        elif f[0] in ('arm', 'ladder'): d = arm if f[0] == 'arm' else lad
        elif d is not None and f[1] != 'MISSING': d[n, f[0]] = int(f[1]), int(f[2])
    truth = int(open(f'{R}/score.{n}.txt').readline().split()[-1]); lad[n, 'truth'] = truth, truth
for l in open(f'{R}/single.tsv'):
    if l[0] != '#': n, a, m, c, d = l.split('\t'); one[n, a] = int(m) - int(c), int(d)   # unmatched, annotated ones found

# name, what it does, run with the rule, run without it, table, has it: StringTie FLAIR IsoQuant (y yes, s similar, n no, ? not checked)
S, M = arm, one
GROUPS = [
 ('Reads and introns', 'spliced transcripts', [
  ('Two reads', 'A transcript needs two reads.', 'base', 'floor1', S, 'syy'),
  ('Splice-site motif', 'Every intron is GT-AG, GC-AG or AT-AC.', 'base', 'gate_off', S, 'nns'),
  ('Junction replacement', 'An intron within 10 bp of one with 20 times its reads becomes that one.', 'base', 'jratio0', S, 'sny'),
  ('Junction snap', 'An intron within 10 bp of a better one moves there unless its own reads prove it.', 'base', 'snap_off', S, 'sns'),
  ('Identical reads count', 'Reads at the same coordinates each add to the count.', 'base', 'dup0', S, 'yyy'),
  ('No extension', 'No transcript is joined from fragments: some read shows it whole.', 'base', 'ext_on', S, 'ny?'),
  ('Long intron', 'Intron over 200 kb: dropped when half of its reads align almost as well without it.', 'base', 'longi0', S, 'snn'),
  ('Short-exon repair', 'Exons the aligner skipped (15 bp or less) or clipped (6 to 34 bp) are put back. Off in the full pipeline.', 'base', 'sx0', S, 'nns')]),
 ('Isoforms of one gene', 'spliced transcripts', [
  ('Rare isoform', 'Dropped under 1% of the reads of the gene’s main isoform.', 'base', 'frac0', S, 'yny'),
  ('Retained intron', 'Dropped under a tenth of the spliced form’s reads.', 'base', 'ret0', S, 'ynn'),
  ('Part of a longer one', 'Dropped under 0.3 of the longer isoform’s reads.', 'base', 'ism0', S, 'sys'),
  ('Part of a longer one, last check', 'Dropped when the longer isoform has half its reads or more and the ends agree.', 'base', 'sub_off', S, 'sys'),
  ('Short piece of a longer one', 'Under 5 reads, wholly inside a longer isoform, and cut in the middle of its exons: dropped.', 'base', 'cont0', S, 'sys'),
  ('Misaligned intron', 'A one-intron transcript goes when every read of it has a mismatch or gap within 3 bases of the intron.', 'base', 'mis0', S, '???'),
  ('Join of two loci', 'A transcript crossing from one locus into the next goes when the transcripts on each side have 10 times its reads.', 'base', 'sep0', S, '???'),
  ('Piece from internal priming', 'Only in libraries where this is common: a piece of a longer isoform goes when it ends at a genomic A stretch or starts inside an exon, unless it has 3 times the longer one’s reads.', 'base', 'prim0', S, '???'),
  ('Rarely spliced intron', 'Dropped when under 5% of the reads across an intron splice it.', 'base', 'share0', S, '???'),
  ('Cut 5′ end', 'Dropped when reads that continue past its start outnumber its own 3.22 to 1.', 'base', 'trunc5_off', S, 'sss'),
  ('Real start', 'A shorter isoform is kept when read starts pile up there.', 'base', 'tss_off', S, 'nnn'),
  ('Chain score', 'The lowest scores on read features are dropped.', 'base', 'cs_off', S, 'nnn')]),
 ('Single-exon models', 'single-exon models', [
  ('Read floor', 'Needs more reads than 82% of the chromosome’s spliced transcripts.', 'base', 'mfloor0', M, 'sss'),
  ('Single-exon overlap', 'Dropped when it overlaps a spliced transcript (its exons on either strand, its introns on the same strand).', 'base', 'overlap0', M, 'ss?'),
  ('Internal priming', 'Dropped when 80% of its reads end at a genomic A stretch.', 'base', 'primed0', M, 'ysn'),
  ('Read clusters', 'Three unspliced reads that start and end within 50 bp of each other also make a model.', 'base', 'clust0', M, 'sys'),
  ('Inside a longer cluster', 'A cluster inside a longer one is dropped.', 'base', 'nested0', M, '?y?'),
  ('No read spans it', 'From 3 kb: dropped when no unspliced read covers half of it.', 'base', 'unsp0', M, '???'),
  ('Minimum 200 bp', 'A shorter cluster is dropped.', 'base', 'len0', M, 'ynn'),
  ('Strand vote', 'The strand is that of most of its reads.', 'base', 'strand0', M, 'sss')]),
 ('Rules that give transcripts back', 'spliced transcripts', [
  ('One read', 'Enough when other reads confirm every intron, it has a reading frame and it scores 0.25.', 'fam0', 'oneread0', S, 'snn'),
  ('Rare isoform, second look', 'Kept when its chain score is 0.2 or more.', 'base', 'frac_resc0', S, 'nnn'),
  ('Reads end together', 'A dropped partial or intron-retaining isoform is kept when its reads end at one place.', 'base', 'end_resc0', S, 'nny'),
  ('Tied gene copies', 'A read that fits several copies equally well builds at each.', 'own0', 'base', S, 'nnn')])]
def rr(T, n, a): x, y = T[n, a]; return (x + y, y) if T is one else (x, y)   # reported, right; single-exon models on one gene count once
def pool(T, ns, a): return tuple(map(sum, zip(*(rr(T, n, a) for n in ns))))
SIM, REAL = N[:3], N[3:]; D = json.load(open(f'{R}/right.json')); SV = D['sirv']; share = lambda x: 100 * x[1] / x[0]; num = lambda x: f'{x:,.0f}'
spike = lambda a: tuple(map(sum, zip(*(SV[s][a] for s in SV))))
def sgn(v): return '0' if abs(v) < 0.05 else (f'{v:+.0f} %' if abs(v) >= 9.95 else f'{v:+.1f} %').replace('-', '−')
def dumb(off, on):          # right of 100 reported, without -> with the rule
    lo, hi = sorted((off, on)); return (f'<div class="db"><b>{off:.0f} → {on:.0f}</b><span class="ax"><i style="left:{lo:.1f}%;width:{hi - lo:.1f}%"></i><u style="left:{off:.1f}%"></u><s style="left:{on:.1f}%"></s></span></div>')
MARK = {'y': ('●', 'yes'), 's': ('◐', 'similar'), 'n': ('–', 'no'), '?': ('?', 'not checked')}
marks = lambda s: ''.join(f'<td class="k" title="{MARK[x][1]}"><span aria-label="{MARK[x][1]}">{MARK[x][0]}</span></td>' for x in s)
assert all(len(r[5]) == 3 and set(r[5]) <= set(MARK) for _, _, g in GROUPS for r in g)
PLAIN = {'Two reads': 'Two reads must agree', 'Rare isoform': 'Rare forms need support', 'Splice-site motif': 'Introns need known end letters', 'Identical reads count': 'Identical reads all count', 'Retained intron': 'An intron left in needs enough reads', 'Junction replacement': 'Slightly shifted introns are corrected',
         'One read': 'One read, confirmed by others', 'Reads end together': 'Reads that stop at one place', 'Rare isoform, second look': 'Rare form with good reads', 'Tied gene copies': 'Read that fits several gene copies'}   # names in the charts
rows, wide, back, gain = {}, '', [], []
for title, unit, g in GROUPS:
    for r in g:
        T = r[4]; e = [(pool(T, ns, r[3]), pool(T, ns, r[2])) for ns in (SIM, REAL)]; up = max(share(on) - share(off) for off, on in e); ch = [100 * (on[1] / off[1] - 1) for off, on in e]
        rows.setdefault(title, []).append((up, f'<tr><td><b>{r[0]}</b><p>{r[1]}</p></td>' + ''.join(f'<td>{dumb(share(off), share(on))}</td>' for off, on in e) + f'<td class="q">{sgn(ch[1])}</td>{marks(r[5])}</tr>'))
        if title == 'Rules that give transcripts back':
            v = [(spike(r[2])[1] - spike(r[3])[1])] + [on[1] - off[1] for off, on in e]; back.append((-sum(v), PLAIN[r[0]], dict(zip(('spike', 'sim', 'real'), v)), f'<tr><td><b>{r[0]}</b><p>{r[1]}</p></td>' + ''.join(f'<td class="q">{x:+,}</td>' if x else '<td class="q">0</td>' for x in v) + marks(r[5]) + '</tr>'))
        elif T is arm and up >= 1: gain.append((-sum(share(on) - share(off) for off, on in e), PLAIN[r[0]], {k: share(on) - share(off) for k, (off, on) in zip(('sim', 'real'), e)}))
        wide += f'<tr><td><b>{r[0]}</b></td>' + ''.join('<td>{:.1f} → {:.1f}<br>{}</td>'.format(share(rr(T, n, r[3])), share(rr(T, n, r[2])), f'{rr(T, n, r[2])[1] - rr(T, n, r[3])[1]:+,}'.replace('-', '−')) for n in N) + '</tr>'
        print(f'{r[0]:34}', ' '.join(f'{share(off):.1f}>{share(on):.1f}' for off, on in e), sgn(ch[0]), sgn(ch[1]))
nrules = sum(len(g) for *_, g in GROUPS); BACK, ONE = 'Rules that give transcripts back', 'Single-exon models'
hd = '<thead><tr><th>Rule</th><th>Simulated reads<br><small>right of 100 reported</small></th><th>Real reads<br><small>right of 100 reported</small></th><th>Right transcripts found<br><small>real reads, change</small></th><th class="k">String&shy;Tie</th><th class="k">FLAIR</th><th class="k">Iso&shy;Quant</th></tr></thead>'
tab = lambda b: f'<div class="scroll"><table class="rt">{hd}<tbody>{b}</tbody></table></div>'
spl = [x for t in rows if t not in (BACK, ONE) for x in rows[t]]; spl.sort(key=lambda x: -x[0])
order = lambda v: ''.join(x[1] for x in sorted(v, key=lambda x: -x[0]))

# drawings: blocks on a scale where long introns are shortened. One row = (blocks, class, height)
def draw(rows, names, end=None, W=900, L=20, Rr=90):
    ex = sorted(tuple(e) for r in rows if r for e in r[0]); u = []
    for a, b in ex:
        if u and a <= u[-1][1] + 1: u[-1][1] = max(b, u[-1][1])
        else: u.append([a, b])
    tx = [e for r in rows if r[1] in ('ann', 'rus') for e in r[0]]; sc = [1 if any(a <= q and p <= b for p, q in tx) else .1 for a, b in u]   # parts only a read outside the transcripts covers: a tenth of the scale
    gap = 26; un = (W - L - Rr - gap * (len(u) - 1)) / sum((b - a + 1) * z for (a, b), z in zip(u, sc)); pos = []; x = L
    for (a, b), z in zip(u, sc): pos.append((a, b, x, un * z)); x += (b - a + 1) * un * z + gap
    X = lambda p: next(x + (min(max(p, a), b) - a) * k for a, b, x, k in reversed(pos) if p >= a)
    y, h, at = 6, '', []
    for r, (left, right) in zip(rows, names):
        at.append(y)
        e, cls, z, pad = r; px = [(X(a), max(X(b), X(a) + 2)) for a, b in e]
        h += f'<path class="in" d="M{px[0][0]:.1f} {y + z / 2}H{px[-1][1]:.1f}"/>' + ''.join(f'<rect class="{cls}" x="{a:.1f}" y="{y}" width="{b - a:.1f}" height="{z}"/>' for a, b in px)
        if left: h += T_(0, y + z / 2 + 4.5, left, cls)
        if right: h += T_(W - Rr + 14, y + z / 2 + 4.5, right, 'ok' if right.startswith('✓') else 's')
        y += z + pad
    if end: h += f'<path class="cut" d="M{X(end[0]):.1f} {at[end[1]] - 5}V{y - 8}"/>'
    return h, y, W
T_ = lambda x, y, t, c='': f'<text x="{x}" y="{y:.1f}" class="t-{c}">{t}</text>'
svg = lambda d, label: f'<div class="scroll"><svg viewBox="0 0 {d[2]} {d[1]}" style="min-width:min(100%,{d[2] * .75:.0f}px)" role="img" aria-label="{label}">{d[0]}</svg></div>'

g = D['gene']; r_, n_ = [], []
for t in sorted(g['tx'], key=lambda t: (t['e'][0][0], -t['e'][-1][1])):
    r_ += [(t['e'], 'ann', 9, 1), (t['found'], 'rus', 9, 9)] if t['found'] else [(t['e'], 'ann', 9, 19)]; n_ += [('', ''), ('', '✓ found')] if t['found'] else [('', 'not found')]
hit = sum(bool(t['found']) for t in g['tx']); assert not g['extra']
key = svg(draw(r_, n_), f'{g["name"]}: {len(g["tx"])} known transcripts and the {hit} Rustle reports')

def gene(x, note, left_out):
    r, n, end = [], [], None
    for i, t in enumerate(x['tx']):
        r += [(t['ann'], 'ann', 11, 2), (t['e'], 'rus', 11, 5)]; n += [('', ''), ('', '✓ right')]
        show = t['reads'][:4 if x['arm'] == 'end_resc0' and t['new'] else 2]
        if x['arm'] == 'end_resc0' and t['new']: assert x['s'] == '+'; end = sorted(q[-1][1] for q in show)[len(show) // 2], len(r) - 2
        r += [(q, 'rd', 5, 3) for q in show]; n += [('' if k else f'{num(t["r"])} read' + ('s' if t['r'] != 1 else ''), '') for k, q in enumerate(show)]; r[-1] = r[-1][:3] + (16,)
    if x['part']: r += [(q, 'rd', 5, 5) for q in x['part']]; n += [('other reads' if not k else '', '') for k in range(len(x['part']))]
    if left_out: q = x['others'][0]; r += [(q['reads'][0], 'rd out', 5, 8)]; n += [(left_out, 'not reported')]
    return f'<div><h3>{note[0]}</h3><p>{note[1]}</p>{svg(draw(r, n, end, 620, 92, 92), x["name"] + ": annotation, Rustle and reads")}<p class="cap"><b>{x["name"]}</b>, mouse. {note[2]}</p></div>'
Gx = {x['arm']: x for x in D['genes']}; a_, f_, e_, o_ = (Gx[k] for k in ('floor1', 'frac0', 'end_resc0', 'oneread0')); new = next(t for t in e_['tx'] if t['new'])
assert [x['r'] for x in a_['others']] == [1] and all(t['e'] for x in D['genes'] for t in x['tx']) and min(p['n'] for p in o_['prove']) >= 1 and all(not x['new'] for x in a_['tx'] + f_['tx'])
word = {1: 'one', 2: 'two', 3: 'three', 4: 'four'}; W4 = lambda x: word[len(x['tx'])]
examples = ('<div class="two">'
  + gene(a_, ('Two reads must agree', 'One read alone is not enough.', f'{len(a_["tx"])} of {len(a_["tx"])} right.'), '1 read')
  + gene(f_, ('Rare forms need support', 'The third form is rare, but its reads are good.', f'{len(f_["tx"])} of {len(f_["tx"])} right.'), f'{num(f_["others"][0]["r"])} reads')
  + gene(e_, ('Reads that stop at one place', 'The short form is kept: its reads share one end.', f'{len(e_["tx"])} of {len(e_["tx"])} right.'), '')
  + gene(o_, ('One read, confirmed by others', 'Other reads confirm each of its introns.', '1 of 1 right.'), '') + '</div>')
STEP = [('L0', 'no', 'rule'), ('L1', 'two reads', 'that agree'), ('L4', 'splice sites', 'checked'), ('L6', 'rare and partial', 'forms checked'), ('base', 'all', 'rules')]
get = {'spike': spike, 'sim': lambda a: pool(arm if a == 'base' else lad, SIM, a), 'real': lambda a: pool(arm if a == 'base' else lad, REAL, a)}
WHO = {'spike': 'added RNA', 'sim': 'simulated reads', 'real': 'real reads, annotation'}
kept = {k: 100 * f('base')[1] / f('L0')[1] for k, f in get.items()}
def lines():
    X = lambda i: 46 + 104 * i; Y = lambda v: 268 - 2.4 * v; h = ''.join(f'<path class="gd" d="M36 {Y(v)}H474"/>' + f'<text x="28" y="{Y(v) + 5}" class="t-s" text-anchor="end">{v}</text>' for v in (0, 50, 100))
    for k, f in get.items():
        v = [share(f(a)) for a, *_ in STEP]; h += f'<path class="ln-{k}" d="M' + 'L'.join(f'{X(i)} {Y(x):.1f}' for i, x in enumerate(v)) + '"/>' + ''.join(f'<circle class="pt-{k}" cx="{X(i)}" cy="{Y(x):.1f}" r="5"><title>{WHO[k]}: {x:.0f} of 100</title></circle>' for i, x in enumerate(v))
        h += f'<text x="{X(4) + 14}" y="{Y(v[-1]) + 1:.1f}" class="nm-{k}"><tspan class="big">{v[-1]:.0f}</tspan></text><text x="{X(4) + 14}" y="{Y(v[-1]) + 17:.1f}" class="nm-{k}">{WHO[k].split(",")[0]}</text>'
    h += ''.join(f'<text x="{X(i)}" y="292" text-anchor="middle">{a}</text><text x="{X(i)}" y="309" text-anchor="middle">{b}</text>' for i, (_, a, b) in enumerate(STEP))
    return f'<div class="scroll"><svg viewBox="0 0 600 316" style="min-width:min(100%,460px);max-width:820px" role="img" aria-label="Right transcripts of 100 reported, from no rule to all rules">{h}</svg></div>'
def bars(rows, txt):        # rows = (name, {series: value})
    m = max(v for _, d in rows for v in d.values())
    return '<div class="hb">' + ''.join(f'<span>{n}</span><div>' + ''.join(f'<p><i class="bg-{k}" style="width:{max(.4, 78 * max(v, 0) / m):.1f}%"></i>{txt(v)}</p>' for k, v in d.items()) + '</div>' for n, d in rows) + '</div>'
lg = lambda *ks: '<p class="cap">' + ' &nbsp; '.join(f'<i class="lg bg-{k}"></i>{WHO[k]}' for k in ks) + '</p>'
z = spike('L0'), spike('base'); E = SV['es']; assert re.search(r'Rustle\tfound\t(\d+)\tof\t(\d+)\tfalse\t(\d+)', open(f'{H}/../simulations/tables/sirv.end2.txt').read()).groups() == (str(E['base'][1]), str(D['known']), str(E['base'][0] - E['base'][1])), 'spike-ins differ from the Simulations tab'; o1 = pool(one, REAL, 'base'), pool(one, SIM, 'base'); print('spike', z, E['L0'], E['base'], 'kept', kept, 'single', o1)
# rules that move an end or set something aside: intron chains cannot judge them. rule, what, effect, cost, marks (register rows 1992, 2427, 1993, 1994; 1717, 1720-1722; 2129)
nb = [int(l.split("\t")[1]) for l in open(f"{R}/bridges.tsv") if not l.startswith("#")]
ENDS = [
 ('Start', 'The furthest start that a tenth of the reads (at least 2) reach.', 'at an annotated or CAGE start: human 0.78 → 0.94, mouse 0.62 → 0.82', 'gorilla, within 50 bp of the annotated start: 0.60 → 0.47', 'sss'),
 ('End', 'The furthest end that a tenth of the reads (at least 2) reach.', 'at a polyA site: 0.75 → 0.80', 'simulated reads without noise: −0.005', 'sss'),
 ('Second 3′ end', 'Reported when half of the reads (at least 3) end together 50 bp or more inside, after a polyA signal.', '3 to 5% of transcripts gain one; 0.66 to 0.70 of them at a polyA site', 'the other third are at none', 'nyy'),
 ('Read-through', 'A transcript that alone joins two genes does not merge them into one.', f'{min(nb)} to {max(nb)} transcripts per dataset', 'stays in the list; effect not scored', '???'),
 ('Nested starts and early ends', 'Dropped ones with a cap or polyA signature go to side files.', 'human: 0.45 to 0.71 at a known start or end', 'precision −0.001 to −0.005 if merged', '???'),
 ('Dropped transcripts', 'Listed after the main list, each with the rule that dropped it.', 'nothing is lost for good', 'none: main list unchanged', '???')]
ends = ('<div class="scroll"><table class="rt"><thead><tr><th>Rule</th><th>Effect</th><th>Cost</th><th class="k">String&shy;Tie</th><th class="k">FLAIR</th><th class="k">Iso&shy;Quant</th></tr></thead><tbody>'
        + ''.join(f'<tr><td><b>{a}</b><p>{b}</p></td><td class="g"><small>{c}</small></td><td class="b"><small>{d}</small></td>{marks(m)}</tr>' for a, b, c, d, m in ENDS) + '</tbody></table></div>')
LAD = [('L0', 'No rule'), ('L1', '+ two reads, identical reads count'), ('L2', '+ splice-site motif'), ('L3', '+ junction snap'), ('L4', '+ junction replacement'), ('L5', '+ rare isoform, rarely spliced intron'),
       ('L6', '+ part of a longer one, retained intron'), ('csr', '+ last check, cut 5′ end'), ('resc_off', '+ chain score'), ('base', '+ rules that give back')]
step = lambda n, a: arm[n, 'base'] if a == 'base' else lad[n, a]
ladder = ('<details><summary>Rules added one group at a time, in every dataset</summary><div class="scroll"><table class="dt"><thead><tr><th>Precision / sensitivity (0 to 1)</th>' + ''.join(f'<th>{l}</th>' for _, l in SETS) + '</tr></thead><tbody>'
          + ''.join(f'<tr><td><b>{t}</b></td>' + ''.join('<td>{:.3f}<br>{:.3f}</td>'.format(step(n, a)[1] / step(n, a)[0], step(n, a)[1] / lad[n, 'truth'][0]) for n in N) + '</tr>' for a, t in LAD) + '</tbody></table></div></details>')
per = ('<details><summary>Every rule in every dataset</summary><p>Right of 100 reported, without → with the rule. Below: change in the number of right transcripts.</p><div class="scroll"><table class="dt"><thead><tr><th>Rule</th>' + ''.join(f'<th>{l}</th>' for _, l in SETS) + f'</tr></thead><tbody>{wide}</tbody></table></div></details>')
o = [l.rstrip('\n').split('\t') for l in open(f'{R}/others.tsv') if not l.startswith('#')]; assert all(len(r) == 4 for r in o)
oth = ('<details><summary>What the other assemblers do</summary><div class="scroll"><table class="dt"><thead><tr><th>Rule</th><th>StringTie -L</th><th>FLAIR</th><th>IsoQuant</th></tr></thead><tbody>'
       + ''.join('<tr><td><b>' + r[0] + '</b></td>' + ''.join(f'<td>{x}</td>' for x in r[1:]) + '</tr>' for r in o) + '</tbody></table></div></details>')
css = ('<style>main{max-width:1400px;gap:2.6rem}p{max-width:72ch;margin:0}section{gap:.8rem}table{border-collapse:collapse;width:100%}th,td{text-align:left;vertical-align:top;padding:.55rem .7rem .55rem 0;border-bottom:1px solid var(--line)}th{font-weight:600;font-size:.88rem}th small{font-weight:400;color:var(--muted)}.cap,.dt{font-size:.88rem}.cap{color:var(--muted)}.cap b{color:var(--ink)}h3{margin:0 0 .15rem;font-size:1.05rem}'
       ':root{--cs:var(--ink);--cm:var(--accent);--cr:light-dark(#b4560f,#f0a060)}.bg-spike{background:var(--cs)}.bg-sim{background:var(--cm)}.bg-real{background:var(--cr)}svg .gd{stroke:var(--line);fill:none}svg .ln-spike,svg .ln-sim,svg .ln-real{fill:none;stroke-width:3}svg .ln-spike{stroke:var(--cs)}svg .ln-sim{stroke:var(--cm)}svg .ln-real{stroke:var(--cr)}svg .pt-spike,svg text.nm-spike{fill:var(--cs)}svg .pt-sim,svg text.nm-sim{fill:var(--cm)}svg .pt-real,svg text.nm-real{fill:var(--cr)}svg tspan.big{font-size:22px;font-weight:650}'
       '.hb{display:grid;grid-template-columns:minmax(7rem,15rem) minmax(0,1fr);gap:.7rem 1rem;align-items:center;max-width:44rem}.hb p{display:flex;align-items:center;gap:.5rem;font-size:.9rem;line-height:1.35;font-variant-numeric:tabular-nums}.hb i{display:block;height:13px}.two{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,31rem),1fr));gap:2.4rem 3rem}.two>div{min-width:0}.two svg{margin:.8rem 0 .3rem}.two h2{margin:0 0 .3rem}.hb{margin:1rem 0 .8rem}'
       'svg .ann{fill:var(--accent)}svg .rus{fill:var(--rustle,var(--s1))}svg .rd{fill:var(--muted)}svg .out{opacity:.45}svg .in{stroke:var(--muted);stroke-width:1;fill:none}svg .cut{stroke:var(--ink);stroke-width:1.2;stroke-dasharray:4 3}svg text{font-size:14px}svg text.t-ann,svg text.t-ok{fill:var(--accent);font-weight:600}svg text.t-rus{fill:var(--rustle,var(--s1));font-weight:600}svg text.t-rd,svg text.t-s,svg text[class="t-rd out"]{fill:var(--muted);opacity:1}'
       '.lg{display:inline-block;width:14px;height:10px;margin-right:.35rem}'
       '.rt{min-width:46rem}.rt td:first-child{width:34%}.rt p{color:var(--muted);font-size:.9rem;line-height:1.4}.rt .k{text-align:center;width:4rem}.rt td.k{color:var(--muted)}.rt .q{font-variant-numeric:tabular-nums}.rt .h th{padding-top:1.4rem;font-size:1rem}.rt small{font-size:.85rem}'
       '.db{max-width:15rem}.db b{font-variant-numeric:tabular-nums}.ax{display:block;position:relative;height:12px;margin:.3rem 7px 0;background:linear-gradient(var(--line),var(--line)) 0 50%/100% 2px no-repeat}.ax i{position:absolute;top:4px;height:4px;background:var(--accent)}.ax u,.ax s{position:absolute;top:1px;width:10px;height:10px;margin-left:-5px;border-radius:50%;border:2px solid var(--accent);background:var(--panel)}.ax s{background:var(--accent)}.k1{display:inline-block;width:10px;height:10px;border-radius:50%;border:2px solid var(--accent);margin-right:.35rem}.k1.f{background:var(--accent)}'
       'details{border-top:1px solid var(--line)}details:last-child{border-bottom:1px solid var(--line)}summary{cursor:pointer;padding:.8rem 0;font-weight:600}details>p{margin:0 0 .6rem}.dt{min-width:44rem}.dt td{font-variant-numeric:tabular-nums}.dt .mu{color:var(--muted)}.fold{gap:0}</style>')
h = open(f'{H}/head.html').read() + '</head>'   # head.html = the <head> of the Simulations page, up to </head>
head = re.sub(r'<meta name="claude:search"[^>]*>', '<meta name="claude:search" content="How the rules of the Rustle long-read transcript assembler lead to right transcripts. Right is judged by three answer keys: added RNA of known sequence, simulated reads, and the annotation. Examples of real genes, right transcripts of 100 reported without and with each rule, and whether StringTie, FLAIR and IsoQuant have the rule.">', h[:h.index('</head>')]).replace('<title>Simulations</title>', '<title>Rustle: rules and right transcripts</title>')
LEG = '<i class="lg" style="background:var(--accent)"></i>known transcript &nbsp; <i class="lg" style="background:var(--rustle)"></i>Rustle &nbsp; '
eb = next(d['spike'] for _, n, d, _ in back if n == PLAIN['Reads end together']); KEEP = ''.join(f'<span>{WHO[k]}</span><div><p><i class="bg-{k}" style="width:{.78 * v:.1f}%"></i>{v:.0f}</p></div>' for k, v in kept.items())
body = f"""<header><h1>How do the rules lead to the right transcripts?</h1></header>
<section><h2>Right = same introns as a known transcript</h2>{key}<p class="cap">{LEG} {g["name"]}, an added RNA gene: {hit} of {len(g["tx"])} found, no other spliced transcript reported.</p></section>
<section><div class="two"><div><h2>Each step makes more of the list right</h2><p>Right transcripts of 100 reported.</p>{lines()}
<p class="cap"><b>Added RNA:</b> real reads, known answer. <b>Simulated reads:</b> known answer. <b>Real reads:</b> compared with the annotation, which is incomplete.</p></div>
<div><h2>The price: some right ones are lost</h2><p>Right transcripts still in the list, of 100 found with no rule.</p><div class="hb">{KEEP}</div></div></div></section>
<section><h2>Four rules in real genes</h2><p class="cap">{LEG.replace('known transcript', 'annotation')}<i class="lg" style="background:var(--muted)"></i>reads</p>{examples}</section>
<section><div class="two"><div><h2>Which rules help most?</h2><p>More right transcripts of 100 reported.</p>{lg("sim", "real")}{bars([x[1:3] for x in sorted(gain, key=lambda x: x[0])], lambda v: "0" if abs(v) < .5 else f"+{v:.0f}")}</div>
<div><h2>Which rules bring right transcripts back?</h2><p>Right transcripts added.</p>{lg("sim", "real")}{bars([(n, {k: d[k] for k in ("sim", "real")}) for _, n, d, _ in sorted(back, key=lambda x: x[0])], lambda v: f"+{v:,}")}<p class="cap">Reads that stop at one place also bring back {eb} of the {z[1][1]} right added RNA transcripts.</p></div></div></section>
<section class="fold"><details><summary>All rules for spliced transcripts, and which other tools have them</summary><p><span class="k1"></span>without the rule &nbsp; <span class="k1 f"></span>with the rule, all other rules on. Other tools: ● has it, ◐ similar, – no, ? not checked.</p>{tab("".join(x[1] for x in spl) + "".join(x[1] for x in sorted(rows[BACK], key=lambda x: -x[0])))}</details>
<details><summary>Transcripts with one exon</summary><p>They have no intron to compare. Right here means that the transcript and an annotated one cover at least half of each other. With all rules, {share(o1[1]):.0f} of 100 are right for simulated reads and {share(o1[0]):.0f} of 100 are in the annotation for real reads.</p>{tab(order(rows[ONE]))}</details>
<details><summary>Where a transcript starts and ends, and what is set aside</summary>{ends}</details>{per}{ladder}{oth}
<details><summary>How this was measured</summary><p>A transcript is right when all its introns are the same as those of a transcript in the answer key. Its start and end are not compared. A transcript missing from the annotation may still be real.</p><p>Added RNA: molecules of known sequence (SIRV), added to the two mouse samples before sequencing; {D["known"]} spliced transcripts. In the stem cells {E["base"][1]} of them are found and {E["base"][0]} transcripts reported. The gene drawn is the one with the most spliced transcripts. Simulated: fly, mouse and zebrafish. Real: mouse stem cells, mouse heart and gorilla testis, against GENCODE (mouse) and RefSeq (gorilla). Numbers are for transcripts with introns, summed over the libraries of a group. All of these sets, the added RNA included, were also used while the rules were developed or checked.</p><p>In the drawings bars are exons and lines are introns; introns are shortened. Example genes were chosen by a rule fixed beforehand: mouse genes in which every reported transcript is in the annotation and the rule makes a difference; among those, the one with the most transcripts (up to three), then the most reads. They show how a rule works, not how often. {Gx["floor1"]["candidates"]}, {Gx["frac0"]["candidates"]}, {Gx["end_resc0"]["candidates"]} and {Gx["oneread0"]["candidates"]} genes qualified for the four rules. Up to four reads per transcript are drawn. In {f_["name"]}, {len(f_["others"])} other rare patterns are not reported; the one with the most reads is drawn. In {e_["name"]}, the annotated short form continues further than the reads.</p><p>The rules for families, copies and haplotypes are on the Pipeline steps tab.</p></details></section>"""
out = head + css + '</head>\n<body>\n<main>\n' + body + '\n</main>\n</body>\n</html>\n'
open(sys.argv[1], 'w').write(out)
seen = re.sub(r'<details>.*?</details>|<style.*?</style>|<head>.*?</head>', ' ', out, flags=re.S); print(nrules + len(ENDS), 'rules;', len(re.sub(r'<[^>]+>', ' ', seen).split()), 'words in view')
