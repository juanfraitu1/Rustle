#!/usr/bin/env python3
"""mcl.py: the figures "How Markov clustering works" of step 5, from mcl.tsv (real links of the A119b run). build.py imports html().
MCL is computed here with the arithmetic of mcl_pair_rule_counted in src/family.rs: self-loop 1, M*M, power, rescale, drop < 1e-9.
shortcut: inflation up to about 8; above it the drop empties the columns of nine equal copies and scale() stops (as it should)."""
import math, os
H = os.path.dirname(os.path.abspath(__file__)); R = [l.rstrip('\n').split('\t') for l in open(f'{H}/mcl.tsv') if l[0] != '#']
LOC = [r[2:] for r in R if r[0] == 'locus']; LINK = {(int(r[1]), int(r[2])): float(r[3]) for r in R if r[0] == 'link'}; BIG = [int(x) for x in next(r for r in R if r[0] == 'big')[1:]]; N = len(LOC)
def scale(c): s = sum(c); return [v / s for v in c]
def run(I):                                   # [start, after M*M, after power + rescale, ...]; column j = where a walk from locus j is
    M = [scale([1.0 if i == j else LINK.get((min(i, j), max(i, j)), 0.0) for i in range(N)]) for j in range(N)]; out = [M]
    for _ in range(100):
        E = [[sum(M[j][k] * M[k][i] for k in range(N)) for i in range(N)] for j in range(N)]
        P = [scale([v ** I if v ** I >= 1e-9 else 0.0 for v in c]) for c in E]; out += [E, P]
        if max(abs(a - b) for x, y in zip(M, P) for a, b in zip(x, y)) < 1e-7: break
        M = P
    return out
def groups(M):                                # loci whose walks end at the same locus
    p = list(range(N))
    def f(x):
        while p[x] != x: x = p[x]
        return x
    for j, c in enumerate(M): a, b = sorted((f(j), f(c.index(max(c))))); p[b] = a
    return sorted(([x for x in range(N) if f(x) == r] for r in {f(x) for x in range(N)}), key=lambda g: (-len(g), g[0]))
W = run(2.0); LAST = len(W) // 2; AT = lambda r: W[2 * r]; FAM = groups(W[-1])
assert [len(g) for g in FAM] == [9, 4, 1], FAM   # the families of the published run (MCL83, MCL270 before records of one place are merged)
HUB, FROM = 6, 10; IN = set(FAM[0])
A, B, O, M_, K = 'var(--exonA)', 'var(--exonB)', 'var(--read-outlier)', 'var(--muted)', 'var(--ink)'; COL = lambda i: A if i in FAM[0] else B if i in FAM[1] else M_
def T(x, y, s, a='middle', f=M_, b=0, z=''): return f'<text x="{x:.1f}" y="{y:.1f}" class="track-label" text-anchor="{a}" style="fill:{f}{";font-weight:600" if b else ""}{z}">{s}</text>'
ln = lambda p, q, c, w, o=1: f'<line x1="{p[0]:.1f}" y1="{p[1]:.1f}" x2="{q[0]:.1f}" y2="{q[1]:.1f}" style="stroke:{c}" stroke-width="{w:.2f}" stroke-opacity="{o:.2f}"/>'
dot = lambda p, r, c: f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="{r}" style="fill:{c}"/>'
svg = lambda w, h, b, l: f'<svg viewBox="0 0 {w} {h}" role="img" aria-label="{l}">{b}</svg>'
XY = [(0, 0)] * N; XY[HUB] = (205, 120)
for n, i in enumerate([0, 1, 2, 3, 4, 5, 7, 8]): t = 2 * math.pi * (n + 1) / 9; XY[i] = (115 + 90 * math.cos(t), 120 + 90 * math.sin(t))
XY[10], XY[11], XY[9], XY[12], XY[13] = (275, 70), (275, 170), (345, 70), (345, 170), (405, 120)
NUM = lambda c: ''.join(T(x, y + 4, i + 1, 'middle', 'var(--surface)', 1) for i, (x, y) in enumerate(XY))
pct = lambda v: '0%' if v < .0005 else '&lt; 1%' if v < .01 else f'{100 * v:.0f}%'
def places():                                 # where the 14 loci lie
    o = ''; 
    for n, (a, b) in enumerate([(37.26, 37.45), (38.90, 39.14), (60.86, 61.02), (63.12, 63.16)]):
        y = 30 + 52 * n; x = lambda p: 78 + (p / 1e6 - a) / (b - a) * 350; o += T(70, y + 4, f'{a:.2f} Mb', 'end') + ln((78, y), (428, y), 'var(--rule-strong)', 1)
        last = {-1: 0, 1: 0}
        for i, (pl, st, g) in sorted(enumerate(LOC), key=lambda q: int(q[1][0].split(':')[1].split('-')[0])):
            s, e = map(int, pl.split(':')[1].split('-'))
            if not a <= s / 1e6 <= b: continue
            d = -1 if st == '+' else 1; w = max(x(e) - x(s), 3); o += f'<rect x="{x(s):.1f}" y="{y + (-9 if d < 0 else 2)}" width="{w:.1f}" height="7" rx="1" style="fill:{K}" opacity=".65"><title>{i + 1}: {g}, {pl} ({st})</title></rect>'
            tx = max(x(s) + w / 2, last[d] + 20); last[d] = tx; o += T(tx, y + (-13 if d < 0 else 20), i + 1, 'middle', K)
    return svg(440, 232, o + T(78, 226, 'above the line: + strand · below: − strand', 'start'), 'Where the 14 loci lie on chromosome 17')
def network():
    o = ''.join(ln(XY[i], XY[j], O if HUB in (i, j) and (i in IN) != (j in IN) else 'var(--arc)', .6 + 2.2 * w, .9 if w < .8 else .55) for (i, j), w in LINK.items())
    return svg(440, 250, o + ''.join(dot(p, 12, K) for p in XY).replace('/>', ' opacity="1"/>') + ''.join(T(x, y + 4, i + 1, 'middle', 'var(--surface)', 1) for i, (x, y) in enumerate(XY)) + T(240, 70, '0.63', 'middle', O, 1) + T(240, 182, '0.63', 'middle', O, 1) + T(115, 124, f'{min(w for (i, j), w in LINK.items() if i in IN and j in IN):.2f} – 1.00', 'middle', K, 1, ';paint-order:stroke;stroke:var(--surface);stroke-width:5px')
               + T(385, 88, '0.11', 'middle') + T(385, 162, '0.11', 'middle'), 'The links between the 14 loci')
def first():                                  # one step from FROM
    c = W[0][FROM]; o = ''
    for i, v in enumerate(c):
        if v and i != FROM: o += ln(XY[FROM], XY[i], O if i == HUB else B, 1 + 22 * v, .8); x, y = XY[i]; o += T(x + (0 if i != HUB else -4), y + (28 if y > 130 else -17), pct(v), 'middle', K, 1)
    o += ''.join(dot(p, 12, O if i == FROM else K if c[i] else 'var(--rule-strong)') for i, p in enumerate(XY)) + ''.join(T(x, y + 4, i + 1, 'middle', 'var(--surface)' if i == FROM else 'var(--surface)' if c[i] else M_, 1) for i, (x, y) in enumerate(XY))
    return svg(440, 250, o + T(XY[FROM][0], XY[FROM][1] - 17, f'stays {pct(c[FROM])}', 'middle', K, 1), 'Chances of the first step from one locus')
def moves():                                  # the two moves on the same walk
    o = ''; cols = [(W[0][FROM], 'one step'), (W[1][FROM], '1. two steps'), (W[2][FROM], '2. squared')]
    for i in range(N): o += T(20, 41 + 15 * i, i + 1, 'end', K)
    for n, (c, t) in enumerate(cols):
        x = 30 + 137 * n; o += T(x, 18, t, 'start', K, 1)
        for i, v in enumerate(c): o += f'<rect x="{x}" y="{31 + 15 * i}" width="{max(v * 230, .8):.1f}" height="11" rx="2" style="fill:{COL(i)}"/>' + (T(x + v * 230 + 4, 40 + 15 * i, pct(v), 'start') if v >= .0005 else '')
    return svg(440, 246, o, 'Chances after one step, after two steps, and after squaring and rescaling')
def leak():
    v = [sum(AT(r)[FROM][i] for i in IN) for r in range(6)]; top = .22; X = lambda r: 50 + 64 * r; Y = lambda p: 205 - 165 * p / top
    o = ''.join(ln((38, Y(p)), (425, Y(p)), 'var(--rule)', 1) + T(32, Y(p) + 4, f'{100 * p:.0f}%', 'end') for p in (0, .1, .2))
    o += ''.join(f'<rect x="{X(r)}" y="{Y(p):.1f}" width="44" height="{max(205 - Y(p), .8):.1f}" rx="3" style="fill:{O}"/>' + T(X(r) + 22, Y(p) - 6, pct(p), 'middle', K, 1) + T(X(r) + 22, 222, 'start' if not r else r) for r, p in enumerate(v))
    return svg(440, 246, o + T(232, 241, 'round (one round = both moves)'), 'Chance that a walk from locus 11 is at a TBC1D3 locus, per round')
def rounds():                                 # the same network, line width = chance
    def one(r):
        C = AT(r); o = ''
        for i in range(N):
            for j in range(i):
                v = max(C[i][j], C[j][i])
                if v >= .005: o += ln(XY[i], XY[j], COL(i) if COL(i) == COL(j) else O, .5 + 9 * v, .75)
        return svg(440, 235, o + ''.join(dot(p, 12, COL(i) if r == LAST else K) for i, p in enumerate(XY)), f'The chances after round {r}')
    return ''.join(f'<div>{one(r)}<p>{"Start" if not r else f"Round {r}"}{" (last)" if r == LAST else ""}</p></div>' for r in (0, 1, 2, 3, 4, LAST))
def inflation():
    o = ''
    for n, I in enumerate((1.2, 1.4, 2.0, 3.0, 6.0)):
        g = groups(run(I)[-1]); y = 20 + 44 * n; x = 74; o += T(56, y + 5, f'{I:g}', 'end', K, I == 2)
        for q in g:
            o += f'<rect x="{x}" y="{y - 12}" width="{19 * len(q) + 3}" height="24" rx="12" fill="none" style="stroke:{K}" stroke-width="1.3"/>' + ''.join(dot((x + 11 + 19 * k, y), 8, COL(i)) + T(x + 11 + 19 * k, y + 4, i + 1, 'middle', 'var(--surface)', 1, ';font-size:9.5px') for k, i in enumerate(q)); x += 19 * len(q) + 8
        if I == 2: o += T(74, y + 25, 'Rustle uses 2', 'start')
    return svg(440, 222, o, 'Families at five inflation values')
def largest():
    s = sum(BIG); u = 864 / s; o = T(8, 20, f'linked directly or through others: 1 group of {s} loci', 'start', K, 1) + f'<rect x="8" y="30" width="864" height="28" rx="3" style="fill:{M_}"/>' + T(8, 84, f'after MCL: {sum(x > 1 for x in BIG)} groups and {BIG.count(1)} single loci', 'start', K, 1); x = 8
    for n, k in enumerate(BIG): o += f'<rect x="{x:.2f}" y="92" width="{max(k * u - (1.2 if k > 4 else .4), .4):.2f}" height="28" style="fill:{(A, B)[n % 2]}"><title>{k} loci</title></rect>' + (T(x + k * u / 2, 110, k, 'middle', 'var(--surface)', 1) if k >= 19 else ''); x += k * u
    return svg(880, 128, o , 'The largest connected group of the sample before and after MCL')
card = lambda s, t, c: f'<figure class="rc">{s}<figcaption><b>{t}</b> {c}</figcaption></figure>'
def html():
    c0, v = W[0][FROM], [sum(AT(r)[FROM][i] for i in IN) for r in range(5)]
    return ('<style>.mcl{grid-template-columns:repeat(auto-fit,minmax(max(40%,min(100%,300px)),1fr))}.mr{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,260px),1fr));gap:6px 14px}.mr p{margin:0;text-align:center;font-size:14px;color:var(--ink-soft)}</style>'
     '<details class="pt"><summary>How Markov clustering (MCL) works: 14 real loci of this sample</summary><div class="rg mcl">'
     + card(places(), '1. The loci.', 'All on chromosome 17. Loci 1–9 are TBC1D3 genes and pseudogenes. Loci 10–13 are short loci beside them; the annotation has the lncRNA AC005702.5 at three of the four. Locus 14 is another lncRNA.')
     + card(network(), '2. The links.', f'Line = two loci with similar DNA; thicker = more similar over more of the locus. {len(LINK)} links join all 14. Orange: one long locus, 7, is linked to both sides.')
     + card(first(), '3. A random walk.', f'Start at locus 11. At each step follow a link by chance, thick links more often, or stay. From locus 11, {pct(c0[HUB])} of the walks go to locus 7.')
     + card(moves(), '4. Two moves.', 'Move 1: let the walk take two steps, so it spreads. Move 2: square every chance and rescale the sum to 100%, so large chances grow and small ones shrink. Blue: loci 1–9. Green: 10–13.')
     + '</div><figure class="card real"><div class="mr">' + rounds() + f'</div><figcaption><b>5. Repeat both moves, for all 14 walks.</b> Line width = chance of going between two loci, in the direction with the larger chance; under 0.5% not drawn; orange = between groups. After round {LAST} nothing changes any more: every walk ends at one locus of its group. Loci whose walks end at the same place are one family. Which locus that is has no meaning.</figcaption></figure><div class="rg mcl">'
     + card(leak(), '6. The same rounds, seen from locus 11.', f'Chance that its walk is at one of the loci 1–9. Many short paths lead back into its own group, few lead out: {pct(v[0])} at the start, {pct(v[3])} after three rounds.')
     + card(inflation(), '7. The one setting.', 'Move 2 can use another power than the square; it is called inflation. Each outline is one family. A low value joins more, a high value cuts more.')
     + '</div><figure class="card real">' + largest() + '<figcaption><b>8. The largest connected group of the sample,</b> one bar piece per family. Without MCL, a chain of links would make all of it one family.</figcaption></figure>'
     '<p class="lim">The example was picked by hand, because its loci have gene names. Loci 10 and 11 are two records of one place and are merged afterwards, so the family table lists 9 and 3 members. Link weights as in step 4. MCL: van Dongen 2000.</p></details>')
