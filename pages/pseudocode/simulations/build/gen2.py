"""gen2.py SCORES.tsv PAGE.html: rebuild the main figure of PAGE.html (four tools per dataset, no bambu since 2026-12-09; bars and scatter views with a toggle)."""
import sys, re, xml.dom.minidom
h = open(sys.argv[2]).read(); h = re.sub(r'(<figure class="card"[^>]*?) data-tab="[^"]*"', r'\1', h)   # tabs.py puts the tab marks back
rows = [l.split('\t') for l in open(sys.argv[1]).read().splitlines()]
d = {(r[0], r[1]): r for r in rows}
sets = [('dme', 'Fly, simulated', 0), ('mmu', 'Mouse, simulated', 0), ('dre', 'Zebrafish, simulated', 0), ('sce', 'Yeast, simulated', 0), ('es', 'Mouse ES cells, real', 1), ('heart', 'Mouse heart, real', 1)]
tools = [('Rustle', 't1', 'Rustle', 'Rustle'), ('StringTie', 't2', 'StringTie', 'StringTie'), ('FLAIR', 't3', 'FLAIR', 'FLAIR'), ('IsoQuant', 't4', 'IsoQuant', 'IsoQuant')]
sets = [s for s in sets if all(d[s[0], t[0]][2] != 'MISSING' for t in tools)]
def vals(n, key, real):
    r = d[n, key]; rep, cor = int(r[2]), int(r[3]); den = int(d[n, 'union'][2]) if real else int(r[6])
    return rep, cor, cor / rep, cor / den, den
# bars
y = 0; out = []
for n, title, real in sets:
    den = vals(n, 'Rustle', real)[4]
    y += 24; out.append(f'<text class="big" x="8" y="{y}" style="font-size:14px">{title}</text><text class="m" x="700" y="{y}" text-anchor="end">{den:,} ' + ('annotated transcripts found by any tool' if real else 'simulated transcripts') + '</text>'); y += 8
    for key, cls, lab, _ in tools:
        rep, cor, p, rc, den = vals(n, key, real); b = ' style="font-weight:600"' if key == 'Rustle' else ''
        out.append(f'<text x="160" y="{y + 15}" text-anchor="end"{b}>{lab}</text>'
                   f'<rect class="{cls}" x="170" y="{y + 2}" width="{520 * p:.0f}" height="9" rx="2"><title>{lab}: {cor:,} correct of {rep:,} reported, precision {p:.3f}</title></rect><text class="m" x="{176 + 520 * p:.0f}" y="{y + 10}">{p:.3f}</text>'
                   f'<rect class="{cls} pale" x="170" y="{y + 12}" width="{520 * rc:.0f}" height="9" rx="2"><title>{lab}: {cor:,} of {den:,} found, {rc:.3f}</title></rect><text class="m" x="{176 + 520 * rc:.0f}" y="{y + 21}">{rc:.3f} · {cor:,}</text>')
        y += 26
    y += 6
H = y + 22
grid = ''.join(f'<path class="grid" d="M{170 + 130 * i} 8V{H - 18}"/><text class="m" x="{170 + 130 * i}" y="{H - 4}" text-anchor="middle">{v}</text>' for i, v in enumerate(('0', '0.25', '0.5', '0.75', '1')))
bars = f'<svg viewBox="0 0 760 {H}" role="img" aria-label="Precision and share found for four assemblers on each dataset, as bars." style="min-width:36rem">{grid}{"".join(out)}</svg>'
# scatter: the comparison page's panel (precision right, share found up), axes cut to the data, labels pushed apart with leader lines
import math
W, Hh, L, R, T, B = 460, 380, 52, 16, 28, 44
def axis(vs):
    lo, hi = min(vs), max(vs); span = max(hi - lo, 0.02); step = next(s for s in (0.01, 0.02, 0.05, 0.1, 0.2) if span * 1.3 / s <= 6)
    a = max(0.0, math.floor((lo - span * 0.15) / step) * step); b = min(1.0, math.ceil((hi + span * 0.15) / step) * step)
    return a, b, step
def repel(P, ws):
    """P = [(x, y)], ws = label widths -> label boxes (x, y, w, h): start right of the point, then push overlapping boxes and points apart"""
    h = 20; bx = [[x + 12, y - 10, w, h] for (x, y), w in zip(P, ws)]
    for it in range(600):
        moved = False
        for i, b in enumerate(bx):
            for j, o in enumerate(bx):
                if i < j and b[0] < o[0] + o[2] + 4 and o[0] < b[0] + b[2] + 4 and b[1] < o[1] + o[3] + 3 and o[1] < b[1] + b[3] + 3:
                    dy = 1.5 if b[1] + b[3] / 2 >= o[1] + o[3] / 2 else -1.5; b[1] += dy; o[1] -= dy; moved = True
            for x, y in P:
                if b[0] < x + 10 and x - 10 < b[0] + b[2] and b[1] < y + 10 and y - 10 < b[1] + b[3]:
                    cx, cy = b[0] + b[2] / 2 - x, b[1] + b[3] / 2 - y; n = math.hypot(cx, cy) or 1; b[0] += 2 * cx / n if cx else 2; b[1] += 2 * cy / n; moved = True
            ax, ay = P[i]; b[0] += 0.02 * (ax + 12 - b[0]); b[1] += 0.02 * (ay - 10 - b[1])
            if b[0] + b[2] > W - 3: b[0] = ax - 11 - b[2] if ax - 11 - b[2] > L + 2 and it == 0 else min(b[0], W - 3 - b[2])
            b[0] = max(L + 3, b[0]); b[1] = min(max(T, b[1]), Hh - B - h - 2)
        if not moved and it > 50: break
    return bx
CV = {'t1': 's1', 't2': 's2', 't3': 't3', 't4': 't4', 't5': 't5'}
panels = []
for n, title, real in sets:
    V = [vals(n, t[0], real) for t in tools]
    ps = sorted(v[2] for v in V); off = ps[0] if ps[1] - ps[0] > 1.5 * (ps[-1] - ps[1]) else -1   # one tool far to the left: drawn at the edge with its value
    x0, x1, xs = axis([v[2] for v in V if v[2] != off]); y0, y1, ys = axis([v[3] for v in V])
    X = lambda v: L + (v - x0) / (x1 - x0) * (W - L - R); Y = lambda v: Hh - B - (v - y0) / (y1 - y0) * (Hh - T - B)
    fmt = lambda v, s: f'{v:.2f}' if s < 0.1 else f'{v:.1f}'
    s = f'<svg viewBox="0 0 {W} {Hh}" role="img" aria-label="{title}: share found against precision, one point per tool; axes cut to the data.">'
    v = x0
    while v <= x1 + 1e-9: s += f'<path class="grid" d="M{X(v):.1f} {T}V{Hh - B}"/><text class="m" x="{X(v):.1f}" y="{Hh - B + 18}" text-anchor="middle">{fmt(v, xs)}</text>'; v += xs
    v = y0
    while v <= y1 + 1e-9: s += f'<path class="grid" d="M{L} {Y(v):.1f}H{W - R}"/><text class="m" x="{L - 8}" y="{Y(v) + 4:.1f}" text-anchor="end">{fmt(v, ys)}</text>'; v += ys
    s += f'<text class="m" x="{(L + W - R) / 2}" y="{Hh - 6}" text-anchor="middle">precision</text><text class="m" x="{L}" y="14">' + ('sensitivity (of transcripts found by any tool)' if real else 'recall (of the simulated transcripts)') + '</text>'
    P = [(L + 9 if v[2] == off else X(v[2]), Y(v[3])) for v in V]; names = [t[3] + (f' {v[2]:.3f}, off the axis' if v[2] == off else '') for t, v in zip(tools, V)]; bx = repel(P, [len(q) * 10.4 + 8 for q in names])
    for (x, yv), b, (key, cls, lab, short), (rep, cor, p, rc, den) in zip(P, bx, tools, V):
        tx = min(max(x, b[0]), b[0] + b[2]); ty = min(max(yv, b[1]), b[1] + b[3])
        if math.hypot(tx - x, ty - yv) > 14: s += f'<path d="M{x:.1f} {yv:.1f}L{tx:.1f} {ty:.1f}" stroke="var(--{CV[cls]})" stroke-width="1" fill="none" opacity="0.7"/>'
    for (x, yv), b, (key, cls, lab, short), (rep, cor, p, rc, den), short2 in zip(P, bx, tools, V, names):
        tt = f'{lab}: {cor:,} correct of {rep:,} reported, precision {p:.3f}, found {rc:.3f}'
        s += (f'<path class="{cls}" d="M{x - 8:.1f} {yv:.1f}l12 -7v14z"><title>{tt}</title></path>' if p == off
              else f'<circle class="{cls}" cx="{x:.1f}" cy="{yv:.1f}" r="6.5" stroke="var(--panel)" stroke-width="1.5"><title>{tt}</title></circle>')
        s += f'<text x="{b[0] + 3:.1f}" y="{b[1] + 15:.1f}" style="fill:var(--{CV[cls]});font-size:16px;font-weight:{700 if short == "Rustle" else 600}"' + f'>{short2}</text>'
    s += '</svg>'; xml.dom.minidom.parseString(s); panels.append(f'<div class="plot"><h3>{title}</h3>{s}</div>')
    ov = [(names[i], names[j]) for i in range(len(bx)) for j in range(i) if bx[i][0] < bx[j][0] + bx[j][2] and bx[j][0] < bx[i][0] + bx[i][2] and bx[i][1] < bx[j][1] + bx[j][3] and bx[j][1] < bx[i][1] + bx[i][3]]
    print(n, 'x', x0, x1, 'y', y0, y1, 'label overlaps', ov, 'min point distance', round(min(math.hypot(P[i][0] - P[j][0], P[i][1] - P[j][1]) for i in range(len(P)) for j in range(i)), 1))
xml.dom.minidom.parseString(bars)
real_names = ' and '.join(t.split(',')[0].lower().replace('mouse es cells', 'mouse ES') for _, t, r in sets if r)
fig = ('<figure class="card" id="main-fig"><div class="segw"><span>View</span><div class="seg" role="group" aria-label="View"><button type="button" data-v="bars" aria-pressed="true">Bars</button><button type="button" data-v="scat" aria-pressed="false">Scatter</button></div></div>'
       '<div id="v-bars"><div class="leg"><span><i style="background:var(--muted)"></i>solid = precision</span><span><i style="background:var(--muted);opacity:0.45"></i>pale = share found, with the number of correct transcripts</span></div>'
       f'<div class="scroll">{bars}</div></div>'
       '<div id="v-scat" hidden><div class="leg"><span><i style="background:var(--s1)"></i>Rustle</span><span><i style="background:var(--s2)"></i>StringTie</span><span><i style="background:var(--t3)"></i>FLAIR</span><span><i style="background:var(--t4)"></i>IsoQuant</span></div>'
       f'<div class="plots">{"".join(panels)}</div></div>'
       '<figcaption>Same reads and alignments for every tool. Simulated sets: the answer key is exact. On fly, mouse and zebrafish no tool is ahead of Rustle on both precision and recall; FLAIR finds more on mouse at about half the precision. Yeast (added 14 Dec) has few spliced genes: 109 of its 2,280 simulated transcripts have an intron, so its panel rests on about 50 transcripts per tool: Rustle finds the most (54, one false), IsoQuant 4 fewer with no false one, StringTie 3 fewer. Every tool misses the same 53 of the 109: most have a first exon shorter than 30 bases or only a few reads (median 4). On the 2,171 single-exon yeast transcripts, which this figure does not count, Rustle reports few: by gffcompare, all transcripts, Rustle finds 23% at precision 95%, StringTie 29% (98%), FLAIR 67% (95%), IsoQuant 2% (100%). Rustle ran at the defaults of 15 Dec 2026 on primary alignments, as the other tools; the other tools\' runs are unchanged. One default changed since 14 Dec: a first or last exon of 6-34 bases that the aligner clipped off the read, or ran into the intron, is now placed back from the read\'s own bases (register rows 2420, 2431, 2435); it adds 5 found transcripts on yeast, 9 on fly, 49 on mouse and 63 on zebrafish, and on the real mouse sets loses 12 (ES) and 1 (heart); on ES about half of the lost ones became a longer annotated transcript. '
       f'Real ({real_names}): precision is a lower bound because the annotation is incomplete, and the share found is of the annotated transcripts that any tool found, as on the assembler comparison page. '
       'In the scatter view the axes are cut to the data and differ between panels; a tool far to the left is drawn as an arrow at the edge with its precision written out. The mouse ES library has the SIRV spike-ins in the tube; its block counts mouse chromosomes only, and the spike-ins are scored on their own below.</figcaption></figure>')
a = h.index('<figure class="card" id="main-fig">') if 'id="main-fig"' in h else h.index('<figure class="card"><div class="leg"><span><i style="background:var(--s1)"></i>precision = correct / reported')
k = h.index('<figure class="card"><div class="plot"><h3>SIRV spike-ins'); b = h.rindex('</figure>', a, k) + 9
h = h[:a] + fig + h[b:]
if '.seg {' not in h:
    h = h.replace('footer { color:', '.segw { display: flex; align-items: center; gap: 0.6rem; color: var(--muted); font-size: 0.85rem; }\n.seg { display: inline-flex; border: 1px solid var(--line); border-radius: 6px; overflow: hidden; }\n.seg button { font: inherit; background: none; border: 0; color: var(--muted); padding: 0.3rem 0.8rem; cursor: pointer; }\n.seg button[aria-pressed=true] { background: var(--ink); color: var(--paper); }\nfooter { color:', 1)
    h = h.replace('</main>\n</body>', '</main>\n<script>\ndocument.querySelectorAll(".seg button").forEach(b => b.onclick = () => { for (const c of document.querySelectorAll(".seg button")) c.setAttribute("aria-pressed", c === b); for (const v of ["bars", "scat"]) document.getElementById("v-" + v).hidden = v !== b.dataset.v; });\n</script>\n</body>', 1)
assert '<script>' in h and '.seg {' in h
open(sys.argv[2], 'w').write(h); print([s[0] for s in sets], len(h))
