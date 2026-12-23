#!/usr/bin/env python3
"""draw.py [--check]: the real-gene figures of the steps tab, families.svg and copies.svg, from the tables beside this file.
families.tsv: family, locus a, locus b, class of their best alignment (identity >=0.99 | 0.90-0.99 | 0.83-0.85 | outside = a short alignment to a
locus that is not in the family, numbered o0...). copies.tsv: the CT47 copies' bases at the 4 positions where they differ (bp in the 3,675 bp copy).
Both tables were read back from the drawing of 2026-11-09 (A119b), whose script was not kept: identities are known by class only, positions to about 1 bp.
haplotypes.svg is a schematic: no data behind it."""
import math, os, sys
H = os.path.dirname(os.path.abspath(__file__)); rows = lambda n: [l.rstrip('\n').split('\t') for l in open(f'{H}/{n}') if l.strip() and l[0] != '#']
def T(x, y, s, a, st): return f'<text x="{x:.1f}" y="{y:.1f}" class="track-label" text-anchor="{a}" style="fill:{st}">{s}</text>'
B = ';font-weight:600'; INK, MU = 'var(--ink)', 'var(--muted);'
LINE = {'0.83-0.85': 'style="stroke:var(--muted)" stroke-width="0.9" stroke-dasharray="4,3"', '0.90-0.99': 'style="stroke:var(--exonA)" stroke-width="1.3"', '>=0.99': 'style="stroke:var(--good)" stroke-width="2.2"',
        'outside': 'style="stroke:var(--rule-strong)" stroke-width="0.6" stroke-dasharray="2,3"'}
def families():
    o = '<svg width="960" height="410" viewBox="0 0 960 410">'
    for fam, cx, r, n, title, sub in (('CT47', 235, 105, 9, 'CT47 family · 9 loci on chrX', 'every pair aligned (36 of 36); locus 0 is the distal copy, 2 Mb away'),
                                      ('CT45', 705, 78, 8, 'CT45 family · 8 loci on chrX', '19 other loci align to a member over ≤ 823 bp: none is in the family')):
        E = [x[1:] for x in rows('families.tsv') if x[0] == fam]; k = len({a for a, b, c in E if c == 'outside'})
        def at(v):
            if v[0] == 'o': t = 2 * math.pi * int(v[1:]) / k; return cx + 140 * math.cos(t), 200 + 140 * math.sin(t)
            t = 2 * math.pi * int(v) / n; return cx + r * math.sin(t), 200 - r * math.cos(t)
        for i, (a, b, c) in enumerate(E):
            (x1, y1), (x2, y2) = at(a), at(b); o += f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" {LINE[c]}' + ('/>' if c == 'outside' else ' opacity="0.75"/>')
            if c == 'outside' and (i + 1 == len(E) or E[i + 1][0] != a): o += f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="4" style="fill:var(--surface-2);stroke:var(--rule-strong)"/>'
        for v in range(n): x, y = at(str(v)); o += f'<circle cx="{x:.1f}" cy="{y:.1f}" r="11" style="fill:var(--exonA)"/>' + T(x, y + 3.5, v, 'middle', '#fff' + B)
        o += T(cx, 18, title, 'middle', INK + B) + T(cx, 33, sub, 'middle', MU)
    for y, c, s in ((330, '>=0.99', 'identity ≥ 0.99'), (345, '0.90-0.99', '0.90 – 0.99'), (360, '0.83-0.85', '0.83 – 0.85'), (375, 'outside', 'short alignment, locus outside')):
        o += f'<line x1="400" y1="{y}" x2="430" y2="{y}" {LINE[c]}/>' + T(438, y + 3.5, s, 'start', MU)
    return o + T(480, 400, 'node = one locus · line = best alignment between two loci · both panels are real MCL families of the A119b run', 'middle', MU) + '</svg>'
def copies():
    R = rows('copies.tsv'); pos = [int(x) for x in R[0][1:]]; X = lambda p: 170 + 660 * p / 3675; XS = lambda p: max(X(p), 180); EX = [(0, 464), (1602, 1758), (2645, 3675)]; PL = R[1][1:]; C = R[2:]
    maj = [max('ACGT–', key=[c[j + 1] for c in C].count) for j in range(4)]; S = 'stroke:var(--rule-strong)'
    def box(j, v, y): d = v != maj[j]; return f'<rect x="{XS(pos[j]) - 9:.1f}" y="{y - 7}" width="18" height="14" rx="3" style="fill:{"var(--read-outlier)" if d else "var(--surface)"};{S}"/>' + T(XS(pos[j]), y + 3.5, v, 'middle', ('#fff' if d else 'var(--muted)') + B)
    o = '<svg width="960" height="356" viewBox="0 0 960 356">' + T(170, 14, f'the {len(C)} copies of the CT47 tandem array (3,675 bp each, − strand), aligned: they differ at 4 positions only', 'start', INK + B)
    for p, w in zip(pos, PL): o += T(XS(p), 34, w, 'middle', f'var(--{"bad" if w == "intron" else "good"});')
    for i, c in enumerate(C):
        y = 54 + 19 * i; o += T(158, y + 4, 'copy ' + c[0], 'end', 'var(--ink);') + f'<line x1="170" y1="{y}" x2="830" y2="{y}" style="{S}" stroke-width="1"/>'
        o += ''.join(f'<rect x="{X(a):.1f}" y="{y - 5}" width="{X(b) - X(a):.1f}" height="10" rx="2" style="fill:var(--exonA)" opacity="0.35"/>' for a, b in EX) + ''.join(box(j, v, y) for j, v in enumerate(c[1:]))
    o += '<path d="M 840 85 h 6 v 52 h -6" fill="none" style="stroke:var(--muted)"/>' + T(852, 114, 'identical', 'start', MU) + T(170, 208, f'three spliced reads that align equally well to all {len(C)} copies (drawn schematically on the real positions)', 'start', INK + B)
    for y, a, b, bases, verdict, col, note in ((232, 0, 3675, '– CT', 'carries copy 2', 'good', 'carries the T that only copy 2 has'), (278, 0, 3675, '– CC', 'fits 4 copies', 'muted', 'fits copies 4, 5, 6 and 7: they differ only in the intron, which a spliced read does not cover'),
                                               (324, 1602, 3100, '  CC', 'fits 5 copies', 'bad', 'a shorter read: rules out copies 2 and 8, but does not reach the position that marks copy 3')):
        o += f'<line x1="{X(a):.1f}" y1="{y}" x2="{X(b):.1f}" y2="{y}" style="stroke:var(--arc)" stroke-width="1"/>' + ''.join(f'<rect x="{X(max(p, a)):.1f}" y="{y - 4}" width="{X(min(q, b)) - X(max(p, a)):.1f}" height="8" style="fill:var(--read)"/>' for p, q in EX if q > a)
        o += ''.join(box(j, v, y) for j, v in enumerate(bases) if v != ' ') + T(852, y + 4, verdict, 'start', f'var(--{col})' + B) + T(170, y + 20, note, 'start', MU)
    return o + '</svg>'
if __name__ == '__main__':
    for n, f in (('families', families), ('copies', copies)):
        s = f(); p = f'{H}/{n}.svg'
        if '--check' in sys.argv: old = open(p).read().rstrip('\n'); i = next((i for i, (a, b) in enumerate(zip(old, s)) if a != b), min(len(old), len(s))); print(n, 'same' if old == s else f'DIFFERS at {i}: {old[i-60:i+90]!r} / {s[i-60:i+90]!r}')
        else: open(p, 'w').write(s)
