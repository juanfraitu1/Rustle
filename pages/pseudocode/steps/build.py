#!/usr/bin/env python3
"""build.py SHELL.html OUT.html: the "Pipeline steps" tab. Writes the steps panel (one schematic per rule, a one-line
caption with the default value, A119b counts from counts.tsv) into the entry page SHELL.html, replacing what is
inside <div id="panel-steps"> ... up to the rules panel. The three real-data figures are fig/*.svg.
Schematics are drawn here from native SVG shapes; every one is marked as a schematic by the legend line of the tab."""
import json, os, re, sys
H = os.path.dirname(os.path.abspath(__file__))
C = dict(l.rstrip('\n').split('\t')[:2] for l in open(f'{H}/counts.tsv') if l.strip() and not l.startswith('#'))
A, B, G, R, O, M, K = 'var(--exonA)', 'var(--exonB)', 'var(--good)', 'var(--bad)', 'var(--read-outlier)', 'var(--muted)', 'var(--ink)'
rect = lambda x, y, w, h, f, op=1, rx=2: f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" style="fill:{f}" opacity="{op}"/>'
line = lambda x1, y1, x2, y2, s='var(--arc)', w=1, d='': f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" style="stroke:{s}" stroke-width="{w}"' + (f' stroke-dasharray="{d}"' if d else '') + '/>'
def text(x, y, s, a='start', f=M, b=0): return f'<text x="{x}" y="{y}" class="track-label" text-anchor="{a}" style="fill:{f}' + (';font-weight:600' if b else '') + f'">{s}</text>'
def read(y, segs, c='var(--read)', h=5):      # one read: blocks joined by a thin line
    return line(segs[0][0], y + h / 2, segs[-1][1], y + h / 2, 'var(--arc)', .8) + ''.join(rect(a, y, b - a, h, c, 1, 1) for a, b in segs)
def model(y, segs, c=A, op=1):                # one transcript model
    return line(segs[0][0], y + 5, segs[-1][1], y + 5, c, 1.1) + ''.join(rect(a, y, b - a, 10, c, op) for a, b in segs)
yes = lambda x, y: text(x, y, '✓', 'middle', G, 1); no = lambda x, y: text(x, y, '✕', 'middle', R, 1)
def fig(h, body, label): return f'<svg viewBox="0 0 320 {h}" role="img" aria-label="{label}">{body}</svg>'
def card(svg, title, cap): return f'<figure class="rc">{svg}<figcaption><b>{title}</b> {cap}</figcaption></figure>'
E3 = [(30, 90), (140, 190), (240, 290)]       # a three-exon gene on the 320-wide canvas

# ---- step 1, 2
f1 = fig(96, ''.join(rect(70, 22 + 17 * i, w, 9, c) + text(64, 30 + 17 * i, n, 'end') + (yes if ok else no)(300, 31 + 17 * i)
     for i, (n, w, c, ok) in enumerate([('primary', 200, A, 1), ('second', 190, 'var(--read)', 1), ('third', 166, 'var(--read)', 1), ('fourth', 110, 'var(--rule-strong)', 0)]))
     + line(230, 16, 230, 92, O, 1.2, '3,2') + text(226, 12, '0.8 × the primary score', 'end', O), 'Secondary alignments from 0.8 of the primary score are kept')
f2 = fig(104, ''.join(text(20, 22 + 30 * i, n, 'start', K, 1) + line(70, 18 + 30 * i, 250, 18 + 30 * i, 'var(--rule-strong)', 3) + read(24 + 30 * i, [(100, 150), (180, 220)], c) + text(256, 31 + 30 * i, s, 'start', G if ok else M) + (yes if ok else no)(306, 31 + 30 * i)
     for i, (n, c, s, ok) in enumerate([('copy A', A, '1,570', 1), ('copy B', A, '1,570', 1), ('copy C', 'var(--rule-strong)', '1,567', 0)])) + text(256, 12, 'ms'), 'Every primary alignment and every place that ties exactly for the best score are used')
# ---- step 3
f3a = fig(92, ''.join(read(12 + 11 * i, [(30 + d, 90), (140, 190), (240, 290 - e)]) for i, (d, e) in enumerate([(0, 0), (8, 4), (3, 10)])) + model(58, E3) + text(160, 86, 'one isoform, 3 reads', 'middle', A), 'Reads with one intron chain become one isoform')
f3b = fig(92, read(12, [(30, 90), (140, 190)]) + read(24, [(140, 190), (240, 290)]) + read(44, [(40, 90), (140, 190), (240, 280)], O) + text(160, 66, 'its junctions are each in another read', 'middle') + text(160, 82, 'no read contains the whole chain', 'middle'), 'A one-read isoform whose junctions are confirmed by other reads')
f3c = fig(92, model(14, [(30, 80), (120, 165), (205, 250)]) + text(262, 23, '1,000', 'start', K) + model(40, [(30, 80), (120, 145), (205, 250)], 'var(--rule-strong)') + text(262, 49, '8', 'start', R) + no(282, 49) + text(160, 76, 'reads; 8 is under 1% of 1,000', 'middle'), 'An isoform with under 1% of the reads of the main isoform is dropped')
f3d = fig(100, model(12, E3) + ''.join(read(34 + 8 * i, [(34 + 3 * i, 90), (140, 190), (190, 214)], O) for i in range(5)) + line(214, 8, 214, 78, G, 1.2, '3,2') + text(160, 92, '5 reads stop together inside the intron', 'middle', G), 'A shorter isoform is kept when its reads stop together inside an intron of the longer one')
f3e = fig(96, model(12, E3) + ''.join(read(34 + 7 * i, [(30, 90), (140, 290)], O, 4) for i in range(4)) + text(160, 76, 'intron left in: dropped under a tenth of the', 'middle') + text(160, 90, 'spliced reads, unless 8 start and stop together', 'middle'), 'Retained-intron form')
f3f = fig(100, ''.join(read(12 + 8 * i, [(s, 90), (140, 190), (240, e)], O if i == 0 else 'var(--read)') for i, (s, e) in enumerate([(12, 290), (30, 290), (32, 286), (30, 288), (36, 280), (31, 290)])) + line(30, 6, 30, 76, G, 1.2, '3,2') + line(290, 6, 290, 76, G, 1.2, '3,2') + model(66, E3) + text(12, 94, 'one read reaches further: not followed', 'start', O), 'A transcript ends at the furthest position a tenth of its reads reach')
f3g = fig(96, ''.join(read(12 + 8 * i, [(30, 90), (140, 190), (240, e)]) for i, e in enumerate([290, 288, 262, 262, 261, 262])) + line(262, 6, 262, 62, G, 1.2, '3,2') + text(262, 74, 'AATAAA', 'middle', G) + model(80, [(30, 90), (140, 190), (240, 262)], B), 'A second 3′ end where half of the reads end together')
f3j = fig(92, model(14, E3) + text(306, 24, '✓', 'middle', G, 1) + ''.join(read(y, [(165, 190), (240, x)]) for y, x in ((46, 290), (56, 286))) + line(165, 30, 165, 66, M, 1, '3 3')
    + text(160, 58, 'starts inside the exon', 'end') + no(306, 60) + text(30, 86, 'broken RNA: under 5 reads'), 'A transcript of few reads that starts in the middle of an exon of a longer transcript is dropped')
f3k = fig(92, ''.join(read(y, [(40, 130), (200, 280)]) + rect(x, y - 1, 3, 7, R) for y, x in ((18, 126), (30, 202), (42, 125))) + no(306, 34) + text(165, 66, 'every read: mismatch or gap', 'middle') + text(165, 82, 'within 3 bases of the intron', 'middle'),
    'A transcript with one intron is dropped when every read has a mismatch or gap within three bases of the intron')
f3h = fig(92, model(14, [(30, 80), (250, 290)], 'var(--rule-strong)') + text(165, 12, 'intron over 200 kb', 'middle') + no(306, 24) + read(44, [(30, 80), (86, 126)], O) + read(54, [(30, 80), (86, 126)], O) + text(165, 76, 'half of its reads align almost as well without it', 'middle'), 'A transcript with a very long intron that its own reads do not need is dropped')
f3i = fig(100, ''.join(read(14 + 8 * i, [(60 + d, 250 - e)]) for i, (d, e) in enumerate([(0, 0), (6, 4), (3, 8)])) + line(56, 8, 56, 40, G, 1, '3,2') + line(70, 8, 70, 40, G, 1, '3,2') + line(238, 8, 238, 40, G, 1, '3,2') + line(254, 8, 254, 40, G, 1, '3,2') + text(63, 52, '50 bp', 'middle', G) + text(246, 52, '50 bp', 'middle', G) + model(62, [(63, 246)], B) + text(160, 90, '3 unspliced reads → one single-exon model', 'middle', B), 'Single-exon model from reads that start and end together')
# ---- step 6: family-wise assembly (src/annot_utils/family_wise.rs); f4a..f4o: the default step, fold-out of step 3 (src/bam_tables/family_members.rs)
def pair(name):                               # a locus and its relative, from the read tracks of the tab Family-wise assembly
    d = [x for _, v in json.load(open(f'{H}/../../family/tables/loci.json'))['view'] for x in v if x['name'] == name][0]; rel = d['family']['loci'][0]; o = ''; y = 4
    for g, kept, n in ((d, d['added'][0], 6), (rel, rel['model'], 9)):
        a, b = kept[0][0], kept[-1][1]; m = .02 * (b - a); x = lambda p: round(170 + (p - a + m) / (b - a + 2 * m) * 780, 1); px = lambda e: [(x(p), max(x(q), x(p) + 1.5)) for p, q in e]
        whole = [r for r in g['reads'] if r[1] == g['strand'] and len(r[0]) > 1 and r[0][0][0] >= a - m and r[0][-1][1] <= b + m]; whole.sort(key=lambda r: -r[3]); new = g is d
        o += text(0, y + 10, g['name'], 'start', K, 1) + text(0, y + 25, f"{min(n, len(whole))} of its {g['n']} reads") + ''.join(read(y + 3 + 9 * i, px(r[0]), O if r[3] and new else 'var(--read)', 6) for i, r in enumerate(whole[:n])); y += 9 * min(n, len(whole)) + 10
        if new: o += text(0, y + 9, 'before this step') + text(170, y + 9, 'no transcript'); y += 18
        o += text(0, y + 9, 'candidate member' if new else 'its transcript', 'start', B if new else M, new) + model(y, px(kept), B if new else A); y += 34
    return f'<svg role="img" aria-label="{name}: its spliced reads and the candidate member; the reads and transcript of its closest match {rel["name"]}" viewBox="0 0 960 {y - 14}">{o}</svg>'
f4a = fig(112, text(10, 14, 'left out in step 3', 'start', K) + read(20, [(180, 215), (240, 262), (285, 310)], O) + text(10, 40, '3 reads, odd splice site', 'start', K) + ''.join(read(32 + 7 * i, [(180, 224), (262, 310)], O) for i in range(3))
      + text(160, 80, 'two kinds of candidates, three or more exons', 'middle'), 'Two kinds of candidates, both of three or more exons: spliced transcripts left out, reads with an unusual splice site')
f4e = fig(112, text(10, 14, 'candidate', 'start', O) + model(20, E3, O) + text(10, 48, 'final transcripts', 'start', K) + text(10, 68, 'none') + yes(306, 68) + model(76, E3) + no(306, 86) + text(160, 106, 'half of it already covered: no', 'middle'), 'A candidate counts only where no final transcript covers half of it')
frame = lambda y, a, b, c: rect(a, y, b - a, 10, c, .25) 
f4p = fig(112, text(10, 14, 'candidate, reading frame', 'start', O) + frame(20, 30, 290, O) + rect(70, 20, 170, 10, O) + ''.join(line(x, 31, x, 53, G, 1, '2,2') for x in range(74, 240, 18)) + rect(70, 54, 170, 10, A) + frame(54, 50, 270, A) + text(10, 80, 'transcribed locus elsewhere, reading frame', 'start', A) + text(160, 104, 'half of the candidate’s frame aligns', 'middle', G), 'Half of the reading frame of the candidate aligns to that of a transcribed locus elsewhere')
f4s = fig(112, text(10, 14, 'candidate, one read', 'start', O) + rect(30, 20, 260, 10, O) + rect(50, 54, 240, 10, A) + ''.join(line(x, 14, x, 36, K, 1.6) + line(x, 48, x, 70, K, 1.6) + line(x, 37, x, 47, G, 1.2, '2,2') for x in (110, 205)) + text(10, 84, 'transcript of the closest match', 'start', A) + text(160, 104, '| = intron, at the same point in both', 'middle', G), 'Spliced sequences align and an intron falls at the same point')
f4r = fig(112, text(10, 14, 'aligned part', 'start', K) + rect(30, 20, 260, 10, O) + rect(70, 20, 50, 10, 'var(--rule-strong)') + yes(306, 30) + rect(30, 48, 260, 10, O) + rect(50, 48, 190, 10, 'var(--rule-strong)') + no(306, 58) + rect(30, 76, 12, 8, 'var(--rule-strong)') + text(48, 84, 'repeat (soft-masked)') + text(160, 104, 'more than half repeat: no', 'middle'), 'An alignment that is mostly repeat does not count')
f4u = fig(112, text(10, 14, 'final transcript', 'start', K) + model(20, [(30, 70), (100, 140), (180, 220), (250, 290)]) + text(10, 50, 'keeps an intron', 'start', O) + model(54, [(30, 140), (180, 220), (250, 290)], O) + no(306, 64) + text(10, 84, 'part of its introns', 'start', O) + model(88, [(100, 140), (180, 220), (250, 290)], O) + no(306, 98), 'A candidate that keeps an intron of a final transcript, or whose introns are a part of its introns, is left out')
f4o = fig(112, text(10, 14, 'three candidates, one place', 'start', K) + model(22, E3, B) + yes(306, 32) + model(44, [(30, 90), (150, 190), (240, 290)], 'var(--rule-strong)') + no(306, 54) + model(66, [(60, 90), (140, 190), (240, 270)], 'var(--rule-strong)') + no(306, 76) + text(160, 104, 'most reads (up to 3), then longest alignment', 'middle'), 'One transcript at most per place')
# ---- step 4, 5
f4 = fig(96, ''.join(text(20, 20 + 26 * i, f'locus {i + 1}') + line(70, 16 + 26 * i, 300, 16 + 26 * i, 'var(--rule-strong)', 2) + ''.join(rect(a, 11 + 26 * i, b - a, 10, A, .8) for a, b in ex)
     for i, ex in enumerate([[(80, 120), (170, 205), (255, 295)], [(84, 124), (174, 209), (250, 290)], [(90, 150), (220, 280)]])) + line(100, 22, 104, 37, G, 1.5) + line(187, 22, 191, 37, G, 1.5) + line(275, 22, 270, 37, G, 1.5) + text(185, 92, 'every locus against every other', 'middle'), 'Each locus is compared with every other as one sequence')
f4b = fig(124, text(20, 24, 'locus 1', 'start', K) + rect(80, 15, 60, 12, A, .8) + rect(200, 15, 60, 12, A, .8) + text(20, 60, 'locus 2', 'start', K) + rect(92, 51, 62, 12, B, .8) + rect(246, 51, 62, 12, B, .8)
      + rect(92, 29, 48, 20, G, .25) + rect(246, 29, 14, 20, R, .25) + text(116, 82, '80% and 77%', 'middle', K, 1) + text(116, 96, 'matched', 'middle', G) + text(253, 82, '23% and 23%', 'middle', K, 1) + text(253, 96, 'not matched', 'middle', R)
      + text(160, 117, '1 of 2 exons matched: half, enough', 'middle'), 'Two exons match when their overlap is at least half of each; at least half of the exons must match')
f4c = fig(124, text(20, 24, 'longer', 'start', K) + rect(80, 15, 210, 12, A, .3) + rect(80, 15, 84, 12, A, .9) + text(20, 60, 'shorter', 'start', K) + rect(80, 51, 100, 12, B, .3) + rect(80, 51, 84, 12, B, .9)
      + rect(80, 29, 84, 20, G, .25) + text(296, 42, 'aligned: 840 bases', 'end', G) + text(20, 86, 'longer: 840 of 2,100 = 40%, 30% needed', 'start') + text(20, 104, 'or shorter: 840 of 1,000 = 84%, 70% needed', 'start') + text(20, 120, 'one of the two is enough', 'start', G),
      'The alignment covers at least 30 % of the longer locus or 70 % of the shorter')
f4d = fig(124, rect(40, 10, 100, 26, G, .15) + rect(200, 10, 100, 26, G, .15) + text(90, 48, 'duplication, copy 1', 'middle', G) + text(250, 48, 'duplication, copy 2', 'middle', G) + model(18, [(60, 85), (100, 125)]) + model(18, [(220, 245), (260, 285)]) + line(128, 23, 217, 23, G, 3) + text(172, 17, '× 1', 'middle', G, 1)
      + model(74, [(60, 85), (100, 125)]) + model(74, [(220, 245), (260, 285)], B) + line(128, 79, 217, 79, M, 1, '4,3') + text(172, 73, '× 0.25', 'middle', R, 1) + text(160, 102, 'no duplication holds both loci:', 'middle') + text(160, 116, 'the link stays, but weaker', 'middle'), 'A link keeps its weight when one segmental duplication holds both loci, otherwise its weight is multiplied by 0.25')
# every threshold of steps 4 and 5 changed alone (register row 2629; tables/family_parameters.json = hits, false pairs, truth pairs)
FP = __import__('json').load(open(f'{H}/tables/family_parameters.json')); FS = [('a1', 'Human testis A119b'), ('hg', 'Human HG002'), ('wtc', 'Human WTC11'), ('enc', 'Human ENCODE'), ('or', 'Gorilla testis'), ('kb', 'Gorilla fibroblast')]
def pr(k, a): x = FP[f'{k}.{a}']; return f"{x['hit'] / (x['hit'] + x['false']):.2f} / {x['hit'] / x['truth']:.2f}"
FR = [('Defaults', 'base'), ('Down-weighting off (1, not 0.25)', 'sd1'), ('Down-weighting: 0.5', 'sd.5'), ('Down-weighting: 0.1', 'sd.1'), ('Exons matched: 0.25, not 0.5', 'share.25'), ('Exons matched: 0.75', 'share.75'), ('Coverage of the longer: 0.10, not 0.30', 'longer.1'), ('Coverage of the longer: 0.50', 'longer.5'), ('No rule for the shorter (0.70)', 'shorter0'),
      ('Aligned bases: 100, not 300', 'bp100'), ('Aligned bases: 1,000', 'bp1000'), ('Identity: 0.50, not 0.70', 'id.5'), ('Identity: 0.90', 'id.9'), ('Inflation: 1.4, not 2.0', 'I1.4'), ('Inflation: 2.8', 'I2.8'), ('Down-weighting off and inflation 4', 'sd1I4')]
df, dt = (sum(FP[f'{k}.sd1'][x] - FP[f'{k}.base'][x] for k, _ in FS) for x in ('false', 'hit')); assert (df, dt) == (121, 34) and all(FP[f'{k}.sd1']['false'] > FP[f'{k}.base']['false'] for k, _ in FS)
PT = ('<details class="pt"><summary>Is any of these settings harmful? Each one changed alone, in six samples</summary><div style="overflow-x:auto"><table><tr><th>Pair precision / recall v Compara</th>' + ''.join(f'<th>{n}<br>{FP[k + ".base"]["truth"]:,} true pairs</th>' for k, n in FS) + '</tr>'
      + ''.join(f'<tr{" class=d" if a == "base" else ""}><td>{n}</td>' + ''.join(f'<td>{pr(k, a)}</td>' for k, _ in FS) + '</tr>' for n, a in FR) + '</table></div>'
      + '<p class="lim">A setting counts as harmful when another value is better at no cost (precision or recall higher by 0.005 or more, the other not lower) in four or more samples; this was fixed before the test. None is. Most settings trade one for the other; the two coverage rules, the 300 bases and the identity floor change little when loosened.</p>'
      + '<p class="lim">Down-weighting: a stricter clustering without it (last row) does about as well in ENCODE and in both gorilla samples; in A119b, HG002 and WTC11 it is less precise. The gorilla samples have few true pairs, so one pair moves a number by 0.01 or more. A119b is the sample the settings were chosen on. Scored before the unspliced members are added, so the A119b default differs from the figure in step 5. Alignments the first search did not keep cannot come back in this test.</p></details>')
f5b = fig(96, line(30, 20, 290, 20, 'var(--rule-strong)', 2) + line(30, 64, 290, 64, 'var(--rule-strong)', 2) + ''.join(rect(a, 15, b - a, 10, A, .8) + rect(a + 6, 59, b - a, 10, A, .8) + f'<polygon points="{a},25 {b},25 {b + 6},59 {a + 6},59" style="fill:{G}" opacity="0.18"/>' for a, b in [(50, 110), (160, 200)])
      + rect(244, 59, 40, 10, A, .8) + rect(240, 15, 40, 10, A, .25) + text(160, 46, 'identity ≥ 0.70', 'middle', G) + text(160, 88, '≥ 300 bp, over half of the exons of the smaller locus', 'middle'), 'Two loci are linked when their exons align')
f5c = fig(84, line(30, 40, 290, 40, K, 1.2) + ''.join(line(x, 35, x, 45, K, 1.2) + text(x, 58, t, 'middle') for x, t in [(30, '0.70'), (160, '0.90'), (258, '0.995'), (290, '1')]) + rect(30, 26, 228, 8, A, .7) + rect(258, 26, 32, 8, O)
      + text(144, 18, 'paralog', 'middle', A, 1) + text(274, 18, 'copy', 'middle', O, 1) + text(160, 76, 'identity to the closest family member', 'middle'), 'A copy is a member with a partner at identity 0.995 or more')
f5d = fig(92, ''.join(text(20, 24 + 30 * i, n, 'start', K) + rect(70, 15 + 30 * i, w, 10, B, .8) for i, (n, w) in enumerate([('ORF 1', 220), ('ORF 2', 180)])) + ''.join(line(x, 26, x, 44, G, 1, '2,2') for x in range(84, 240, 14))
      + text(185, 72, '≥ 50% similar positions, over 0.35 of the longer', 'middle', G) + text(185, 86, 'score ≥ 80; ORF ≥ 100 amino acids', 'middle'), 'Older relatives are joined by their proteins')
f6r = fig(112, text(10, 14, 'left-out transcript', 'start', O) + rect(30, 20, 260, 10, O) + rect(50, 54, 240, 10, A) + ''.join(line(x, 31, x, 53, G, 1, '2,2') for x in range(56, 288, 18)) + text(10, 80, 'another transcribed locus', 'start', A) + text(160, 104, 'minimap2 asm20, ≥ half and ≥ 300 bp', 'middle', G), 'Half of the spliced sequence aligns to another transcribed locus')
dot = lambda x, y, c: f'<circle cx="{x}" cy="{y}" r="8" style="fill:{c}"/>'
f6s = fig(112, ''.join(line(*p, 'var(--rule-strong)', 1.6) for p in [(60, 34, 104, 24), (104, 24, 96, 62), (60, 34, 96, 62), (226, 30, 268, 52)]) + ''.join(line(*p, O, 1.6, '3,2') for p in [(150, 50, 104, 24), (150, 50, 96, 62)]) + ''.join(dot(x, y, A) for x, y in [(60, 34), (104, 24), (96, 62), (226, 30), (268, 52)]) + dot(150, 50, O) + text(162, 70, 'left out', 'middle', O) + text(160, 104, 'all against all, then MCL', 'middle'), 'The left-out transcript is compared with all loci and clustered with them')
ring = lambda x, y, rx, ry, d='': f'<ellipse cx="{x}" cy="{y}" rx="{rx}" ry="{ry}" style="fill:none;stroke:{G}" stroke-width="1.3"' + (f' stroke-dasharray="{d}"' if d else '') + '/>'
f6t = fig(112, ring(84, 44, 70, 34) + ''.join(dot(x, y, A) for x, y in [(48, 40), (80, 26), (80, 60)]) + dot(120, 46, B) + ring(238, 44, 56, 26, '4,3') + dot(216, 44, A) + dot(260, 44, B) + text(84, 98, 'called family', 'middle') + text(238, 98, 'new family', 'middle'), 'The candidate member joins a called family or forms a new one')
# ---- step 7
f6b = fig(96, text(20, 14, 'shared', 'start', A, 1) + ''.join(line(70, 10 + 14 * i, 290, 10 + 14 * i, 'var(--rule-strong)', 2) for i in (0, 1)) + read(8, [(120, 240)], A) + read(22, [(120, 240)], A) + text(300, 22, '=', 'middle', A, 1)
      + text(20, 62, 'contested', 'start', O, 1) + ''.join(line(70, 58 + 14 * i, 290, 58 + 14 * i, 'var(--rule-strong)', 2) for i in (0, 1)) + read(56, [(120, 240)], O) + read(70, [(120, 240)], 'var(--read)') + rect(196, 68, 4, 9, R) + text(300, 70, '≠', 'middle', R, 1)
      + text(180, 44, 'the other place differs in no base', 'middle') + text(180, 92, 'it differs: the read stays at its primary', 'middle'), 'A read with a nearly as good place elsewhere is shared or contested')
chip = lambda x, y, t, c: f'<rect x="{x}" y="{y}" width="92" height="18" rx="9" style="fill:none;stroke:{c}" stroke-width="1.3"/>' + text(x + 46, y + 12.5, t, 'middle', c, 1)
f6c = fig(96, chip(20, 8, 'supported', G) + text(120, 21, '2 or more reads carry it alone') + chip(20, 30, 'identical', A) + text(120, 43, 'its reads fit another copy too') + chip(20, 52, 'not carried', R) + text(120, 65, 'none fits, 59 or more lack it')
      + chip(20, 74, 'unconfirmed', M) + text(120, 87, 'too few reads'), 'Each copy gets one of four labels from its near-tied reads')
f6d = fig(104, text(20, 14, 'expressed copy', 'start', K, 1) + model(20, E3) + text(20, 52, 'other copy, built from near-tied reads', 'start', K, 1) + model(58, E3, 'var(--rule-strong)') + read(76, [(30, 90), (140, 190), (240, 290)], G) + text(160, 98, 'stays only with one uncontested read of its own', 'middle', G), 'A transcript at another copy needs one uncontested read of its own')
base = lambda x, y, t, c: rect(x - 8, y - 4, 16, 18, c, 1, 3) + text(x, y + 9, t, 'middle', 'var(--surface)', 1)
rows6 = lambda names, dy=24: ''.join(text(20, 19 + dy * i, n, 'start', K) + rect(74, 10 + dy * i, 216, 10, 'var(--read)' if n == 'read' else 'var(--rule-strong)', .55) for i, n in enumerate(names))
f6i = fig(108, ''.join(text(20, 19 + 24 * i, n, 'start', K) + line(74, 15 + 24 * i, 290, 15 + 24 * i, 'var(--rule-strong)', 2) + rect(74, 10 + 24 * i, 86, 10, 'var(--rule-strong)', .8) + rect(230, 10 + 24 * i, 60, 10, 'var(--rule-strong)', .8) for i, n in enumerate(['copy A', 'copy B', 'copy C']))
      + ''.join(base(x, 10 + 24 * i, t, M if x == 195 else A if t == s[0] else O) for x, s in ((95, 'GGA'), (140, 'CTT'), (195, 'TCC'), (260, 'AAG')) for i, t in enumerate(s)) + ''.join(text(x, 90, 'PSV', 'middle', A, 1) for x in (95, 140, 260)) + text(195, 90, 'intron:', 'middle') + text(195, 102, 'not counted', 'middle'), 'The exons of the copies compared with each other: a PSV is an exonic position where their bases differ; a difference in an intron is not counted')
f6e = fig(124, rows6(['read', 'copy A', 'copy B', 'copy C']) + ''.join(base(130, 10 + 24 * i, t, c) for i, (t, c) in enumerate([('G', A), ('G', A), ('G', A), ('A', O)]))
      + ''.join(base(230, 10 + 24 * i, t, c) for i, (t, c) in enumerate([('T', R), ('C', M), ('C', M), ('C', M)])) + text(130, 116, 'PSV', 'middle', A, 1) + text(230, 116, 'read error: skipped', 'middle', R), 'One read lines the copies up: at a PSV it matches some of them; where it matches none, the position is skipped')
f6g = fig(124, rows6(['read', 'copy A', 'copy B', 'copy C']) + ''.join(base(x, 10 + 24 * i, t, A if t == s[0] else O) for x, s in ((120, 'GGGA'), (170, 'CCTT'), (220, 'AAAG')) for i, t in enumerate(s)) + ''.join(text(300, 19 + 24 * i, t, 'middle', c, 1) for i, t, c in ((1, '0', G), (2, '1', M), (3, '3', M)))
      + text(160, 116, 'mismatches at the PSVs: copy A has 0', 'middle', G), 'The read carries the copy with the fewest mismatches at the PSVs')
f6h = fig(124, text(20, 14, 'copy against copy', 'start', K, 1) + rect(30, 24, 260, 8, A, .7) + rect(30, 38, 260, 8, B, .7) + ''.join(rect(x, 22, 3, 26, R) for x in (92, 205)) + text(160, 62, '2 PSVs between two transcripts', 'middle')
      + text(20, 84, 'copy A in 96 haplotypes', 'start', K, 1) + ''.join(base(40 + 22 * i, 94, t, A if t == 'G' else O) for i, t in enumerate('GGGGAGGGGAG')) + text(296, 103, '…', 'middle'), 'On request: PSVs between two transcripts, or the alleles of each copy in many haplotypes')
# ---- step 9
f8a = fig(100, text(20, 14, 'isoform 1', 'start', K) + model(8, [(80, 130), (170, 210), (250, 296)]) + text(20, 36, 'isoform 2', 'start', K) + model(30, [(80, 130), (250, 296)], B) + read(58, [(86, 130), (170, 210)], A) + text(300, 64, '→ 1', 'end', A)
     + read(70, [(250, 290)], O) + text(240, 76, 'shared by EM between 1 and 2 →', 'end', O) + text(160, 94, 'each read counts once, at its primary alignment', 'middle'), 'A read is shared among the isoforms it fits')
f8b = fig(92, ''.join(text(20, 22 + 28 * i, n, 'start', K) + line(80, 18 + 28 * i, 290, 18 + 28 * i, 'var(--rule-strong)', 2) for i, n in enumerate(['copy A', 'copy B'])) + read(24, [(120, 240)], A) + read(52, [(120, 240)], A, 5).replace('opacity="1"', 'opacity="0.45"')
     + text(185, 76, 'near-tied reads are shared between loci', 'middle') + text(185, 88, 'in a separate count, not in the TPM', 'middle'), 'Near-tied reads between copies go into a separate count')

FIX = [('9 of 10 linking reads agree', '9 of 10 reads agree'), ('7 of 10 linking reads agree', '7 of 10 reads agree'), ('every pair aligned (36 of 36); locus 0 is the distal copy, 2 Mb away', 'every pair aligned (36 of 36)'), ('19 other loci align to a member over ≤ 823 bp: none is in the family', '19 other loci align only over ≤ 823 bp: not in the family')]   # labels that ran into each other
def real(n):
    x = open(f'{H}/fig/{n}.svg').read().replace('width="960" height=', 'data-h=').replace('<svg ', '<svg role="img" ', 1)
    for a, b in FIX: x = x.replace(a, b)
    return x
tile = lambda *kv: '<div class="stat-row">' + ''.join(f'<div class="stat"><div class="n">{C[k]}</div><div class="lbl">{l}</div></div>' for k, l in kv) + '</div>'
def step(n, title, cmd, body): return (f'<div class="step"><div class="chip">{n}</div><div class="step-body"><h3>{title}</h3>' + (f'<div class="mono-line">{cmd}</div>' if cmd else '') + body + '</div></div>')
grid = lambda *c: '<div class="rg">' + ''.join(c) + '</div>'
lim = lambda s: f'<p class="lim">{s}</p>'
q = lambda s: f'<p class="q">{s}</p>'

# every minimap2 call of `map` and `all`, recorded with a wrapper in front of minimap2 (25 Dec 2026): test_data/usage_example, and A119b chr15-17, which has families (workspace mm2_commands_2026-12-25)
MM_ALL = 'minimap2 -x asm10 -c -X -N 50 -p 0.1 --secondary=yes -K 4G loci.fa loci.fa'   # the stock command (user 2026-12-25); with tools/minimap2_gate installed Rustle runs that build, same families
MM = [('Step 1', 'reads to the genome', 'minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.8 -G 400k --secondary=yes genome.fa flnc.fq', 'Introns up to 400 kb (-G 400k) for the libraries of these pages; <code>rustle_pipeline.sh map</code> leaves -G at the preset’s 200 kb.'),
      ('Step 3, relatives', 'candidate transcripts to the transcripts of other loci', 'minimap2 -x map-ont -k13 -c --for-only -N 50 -p 0.1 transcripts.fa candidates.fa', 'A small seed (-k13) for diverged relatives. The reading frames are compared with mmseqs2.'),
      ('Step 4', 'all loci against all loci', MM_ALL, '-X keeps every alignment of every pair of loci: minimap2 then ignores -N and -p, so large families are not cut (tested on six samples).'),
      ('Step 4, again', 'the same with extra representative transcripts per locus', MM_ALL.replace('loci', 'more_loci'), 'Adds these transcripts to the table of copies; the families stay as the first run made them.'),
      ('Step 5', 'loci without introns to the transcripts of spliced loci', 'minimap2 -x asm20 -c -N 50 spliced_transcripts.fa unspliced_loci.fa', 'Adds intronless copies to the family of their gene.'),
      ('Step 5', 'transcripts of the copies against each other', 'minimap2 -x asm20 -c -X --eqx copies.fa copies.fa', 'Gives the identity that separates a copy (0.995 or more) from a paralog.'),
      ('Step 6', 'left-out transcripts to the transcripts of other loci', 'minimap2 -x asm20 -c --for-only -N 50 -p 0.1 transcripts.fa candidates.fa', 'Opt-in.'),
      ('Step 6', 'all loci and these transcripts against each other', MM_ALL.replace('loci', 'loci_with_candidates'), 'Opt-in. The command of step 4.'),
      ('Step 7', 'all loci against all loci, once more', MM_ALL.replace('loci', 'loci_with_added_copies'), 'After near-tied reads have added transcripts at other copies.'),
      ('Step 9', 'transcripts of the copies against each other', 'minimap2 -x asm20 -c -X --eqx copies.fa copies.fa', 'The command of step 5, for the read counts per group of near-identical copies.'),
      ('Family graphs', 'loci of one family against each other', 'minimap2 -c -x asm20 --secondary=no locus.fa -', 'One call per locus; the family’s remaining loci are piped in (-). Runs only when seqwish and vg are installed.'),
      ('Missing copies', 'read clusters that fit no locus well, to the genome', 'minimap2 -x splice:hq -c --eqx -N 20 --split-prefix TMP genome.mmi clusters.fa', 'A label; it changes no transcript or family. genome.mmi: minimap2 -x splice -I 8G -d genome.mmi genome.fa')]
MT = [('Gene projection', 'Rustle', 'minimap2 -c --eqx --end-bonus 5 -N 50 -p 0.5 target.fa genes.fa'), ('Gene projection', 'Liftoff', 'minimap2 -a --end-bonus 5 --eqx -N 50 -p 0.5 target.fa genes.fa'),
      ('SD genes', 'shared exons, as Soto et al.', 'minimap2 -c --end-bonus 5 --eqx -N 50 -p 0.5 genome.fa exons.fa'), ('SD genes', 'coding sequences, to measure partial copies', 'minimap2 -c -x splice -uf -G 200k -N 300 -p 0.02 -f 2000 genome.fa cds.fa'),
      ('Primary alignment and PSVs', 'simulated reads to the genome; preset splice:hq or splice', 'minimap2 -ax splice:hq -uf --eqx -Y -N 50 --secondary=yes -p 0.1 genome.mmi reads.fa'),
      ('LRGASP', 'reads to the genome', 'minimap2 -ax splice:hq --eqx -Y -N 50 -p 0.8 --secondary=yes genome.fa reads.fq')]
mmt = lambda h, R: '<div style="overflow-x:auto"><table><tr>' + ''.join(f'<th>{x}</th>' for x in h) + '</tr>' + ''.join('<tr>' + ''.join(f'<td>{x}</td>' for x in r) + '</tr>' for r in R) + '</table></div>'
MMP = ('<details class="pt mm" id="minimap2"><summary>Every minimap2 command of the pipeline, in full</summary>' + mmt(('Where', 'What is aligned', 'Command', ''), [(a, b, f'<code>{c}</code>', d) for a, b, c, d in MM])
       + '<p class="lim">Version 2.30. The number of threads (-t) is left out: it does not change the result. Steps 2, 3, 6, 7, 8 and 9 take their reads from the alignments of step 1; no read is aligned to the genome again.</p><p style="font-weight:600;margin:12px 0 0;font-size:13.5px">On other tabs</p>' + mmt(('Tab', 'What is aligned', 'Command'), [(a, b, f'<code>{c}</code>') for a, b, c in MT]) + '</details>')
panel = ('<h1>From reads to copies: what the pipeline does</h1>\n<p class="subtitle">Rustle at its defaults (tools/rustle_pipeline.sh all) · drawings are schematic unless they name a gene · counts: human testis A119b on CHM13</p>\n'
 + q('Assembly')
 + step(1, 'Align the reads', 'minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.8 -G 400k --secondary=yes genome.fa flnc.fq', grid(card(f1, 'Kept in the BAM:', 'the primary and every secondary alignment from 0.8 of its score.')))
 + step(2, 'Choose the alignments', '', grid(card(f2, 'Used:', 'every primary, and every place whose score (minimap2 ms) ties exactly with the read’s best. Nothing else.')) + lim('Limit: an unexpressed copy identical to an expressed one still gets a transcript.'))
 + step(3, 'Assemble isoforms', '', grid(
     card(f3a, 'Isoform', '= reads with one intron chain, 2 or more.'),
     card(f3b, 'One read is enough', 'when no read contains its chain, every junction is in another read, it has an open reading frame, and its score is 0.25 or more.'),
     card(f3c, 'Rare isoform:', 'dropped under 1% of the main isoform’s reads; kept and tagged when its chain score is 0.2 or more.'),
     card(f3d, 'Part of a longer isoform:', 'dropped; kept when 5 reads stop together 20 bp or more inside an intron of the longer one.'),
     card(f3e, 'Retained intron:', 'dropped under a tenth of the spliced form’s reads; kept when 8 reads start and stop together.'),
     card(f3f, 'Ends:', 'the furthest start and end that a tenth of the reads (at least 2) reach within 10 bp.'),
     card(f3g, 'Second 3′ end:', 'half of the reads (at least 3) end together 50 bp or more inside, after a polyA signal, not before an A-rich stretch.'),
     card(f3h, 'Intron over 200 kb:', 'the transcript is dropped when half of that intron’s reads align almost as well without it.'),
     card(f3j, 'Short piece of a longer isoform:', 'under 5 reads, its introns in a row in the longer one, cut in the middle of the longer one’s exons: dropped.'),
     card(f3k, 'Misaligned intron:', 'a transcript of one intron is dropped when every read of it has a mismatch or gap within 3 bases of the intron.'),
     card(f3i, 'Single-exon model:', '3 unspliced reads starting within 50 bp and ending within 50 bp. Dropped under 200 bp, inside a longer one, touching a spliced exon of its strand, or at an A-rich end without a polyA signal; the A run that ends the reference sequence itself does not count.'))
   + tile(('main', 'transcripts, main assembly'), ('final', 'in the final GTF'), ('refseq', 'exact RefSeq chains (precision ' + C['refseq_p'] + ')'))
   + '<details class="pt"><summary>Experimental, off by default: candidate members, left-out transcripts similar to another locus by protein or sequence</summary><div class="mono-line">rustle family-members sample.final.gtf sample.ranked.gtf reads.bam genome.fa sample.family_members.gtf</div>' + grid(
     card(f4a, '1. Candidates:', 'transcripts of three or more exons that the rules above left out; 3 reads with the same introns, where an intron lacks the usual splice site (GT-AG, GC-AG, AT-AC).'),
     card(f4e, '2. Empty place:', 'no final transcript of that strand covers half of the candidate, and it is no other isoform of a gene that has one.'),
     card(f4p, '3. Closest match, by protein:', 'half of its reading frame (80 amino acids or more) aligns to the frame of one transcribed locus elsewhere (mmseqs2, E ≤ 1e-5). For a one-read candidate, by protein or sequence, that locus has a final transcript, or both places have 3 reads.'),
     card(f4s, '… or by sequence:', 'half of its spliced sequence aligns in the same direction. With one read: one intron at the same point (3 bases) as in the closest match.'),
     card(f4r, '4. Not a repeat:', 'half of the frame, or of the aligned bases, is not soft-masked.'),
     card(f4o, '5. One per place:', 'the best candidate is added to the final GTF, tagged rescued "family". family_like names the closest match; family_dna_identity, family_dna_aligned and family_protein_identity say how similar the two are.'),
     card(f4u, '6. Not a fragment:', 'left out when one of its exons holds a whole intron of a final transcript, or when its introns are a consecutive part of that transcript’s.'))
   + tile(('members', 'candidate members, when it is on'))
   + lim('Runs before the families are called; the family tables of step 5 do not list these transcripts. RUSTLE_FAMILY_MEMBERS=1 turns it on; =dna replaces it with step 6. Nearly all of these transcripts rest on one read.') + '</details>')
 + q('Families')
 + step(4, 'Compare the loci', MM_ALL + '<br>mcl_families --from-gtf sample.gtf --fasta genome.fa --min-exon-share 0.5 --inflation 2.0 --sd-down-weight-bed sedef.bed --sd-down-weight 0.25',
     grid(card(f4, 'All against all, one sequence per locus:', 'minimap2 with the preset asm10 aligns the file of all loci to itself; -X skips a locus against itself and takes each pair once. The sequence is the span of the locus, with the exons of its most-supported isoform. All isoforms stay in the GTF.'),
     card(f4b, 'Exons, reciprocal coverage:', 'two exons match when they overlap by 50% or more of both lengths. At least half of the exons of the locus with fewer exons must match in one alignment.'),
     card(f4c, 'Whole locus, coverage:', 'aligned bases (introns count) over the exon length: 0.30 or more of the longer locus, or 0.70 or more of the shorter. Link weight = identity × this coverage.'),
     card(f4d, 'Down-weighting (--sd-down-weight 0.25):', f'links outside segmental duplications count less. The BED file lists the genome’s duplications, found by SEDEF from the DNA alone. A link counts in full when the two loci lie in the two copies of one duplication (half of the exons and of the span, or more). Any other link keeps a quarter of its weight: it is not removed. Without the file every link counts in full. Turned off in six samples: {df} more false pairs and {dt} more true ones.')) + PT + tile(('loci', 'loci compared')))
 + step(5, 'Group them into families', '', '<figure class="card real">' + real('families') + '</figure>' + grid(
     card(f5b, 'Link:', '300 bp or more aligned on exons at identity 0.70 or more, over half of the exons of the smaller locus. Weight × 0.25 unless the two loci lie in the two copies of one segmental duplication (step 4). Family = MCL cluster (inflation 2.0).'),
     card(f5c, 'Copy:', 'a member with a partner at identity 0.995 or more over 0.8 of the shorter. Any other member is a paralog.'),
     card(f5d, 'Gene family:', 'older relatives join by protein. ORF of 100 amino acids or more; 50% similar positions over 0.35 of the longer protein, score 80 or more; MCL 2.0.'))
   + tile(('families', 'families'), ('fam_members', 'member loci'), ('copies', 'of them copies'), ('pair_pr', 'pair precision / recall v Compara'))
   + lim('Human HG002: 0.825 / 0.331.'))
 + step(6, 'Family-wise assembly', 'RUSTLE_FAMILY_MEMBERS=dna rustle_pipeline.sh all --bam reads.bam --fasta genome.fa --out PREFIX', '<figure class="card real">' + pair('ZNF679') + '<figcaption><b>ZNF679 and its closest match ZNF733P.</b> Real reads. Orange: reads with all introns of the candidate member.</figcaption></figure>' + grid(
     card(f4e, '1. Empty place:', 'a transcript left out in step 3, at a place without a final transcript. Three or more exons, not a fragment of a final transcript (step 3).'),
     card(f6r, '2. Similar in DNA:', 'half of its spliced sequence, and 300 bp or more, aligns to another transcribed locus; half of that is not soft-masked.'),
     card(f6s, '3. Compared with all loci:', 'steps 4 and 5 once more, with these transcripts among the loci.'),
     card(f6t, '4. Added:', 'when it shares a family with a locus elsewhere. It joins the called family, or forms a new one with a locus that had none. Called families keep every member.'))
   + tile(('fw_added', 'candidate members'), ('fw_joined', 'new members of called families'), ('fw_new', 'new families'))
   + lim('Experimental, off by default; the numbers of the other steps are without it. Nearly all of these transcripts rest on one read. A paralog without reads gets nothing. The known loci are compared twice. Results: tab “Family-wise assembly”.'))
 + q('Copies')
 + step(7, 'Label every copy by what its reads show', 'rustle_pipeline.sh copies --bam reads.bam --fasta genome.fa --out PREFIX', '<figure class="card real">' + real('copies') + '</figure>' + grid(
     card(f6d, 'More copies first:', 'near-tied reads also build transcripts at the family’s other copies. One stays only with an uncontested primary read of its own.'),
     card(f6i, 'PSV (paralog-specific variant):', 'a position in an exon where the copies have different bases when their loci are compared with each other. It is a difference in the genome, not a variant called from reads.'),
     card(f6e, 'Compare the copies under a read:', 'a near-tied read (minimap2 ms within 10 of the read’s best) is read at its alignments to every one of its copies (from step 1, no new alignment), so each read base points to one base in each copy. Where the read matches some copies and mismatches others, the copies differ. It counts as a PSV only in an exon of one of these copies or more.'),
     card(f6g, 'Use the PSVs:', 'the read carries the copy with the fewest mismatches at its PSVs. If several copies share the fewest, it fits them all and carries none.'),
     card(f6h, 'On request:', 'PSVs of each copy to its closest copy, from their aligned transcripts (RUSTLE_COPY_PARTNER_PSV=1), or known human alleles of each copy, which can move a primary (RUSTLE_PANEL_PSV=1).'),
     card(f6b, 'Per read:', 'shared when the other place differs in no base, contested when it differs.'),
     card(f6c, 'Per copy:', 'supported, identical, not carried or unconfirmed.'))
   + tile(('multi_reads', 'reads at two or more loci'), ('shared', 'shared'), ('contested', 'contested'), ('supported', 'copies supported'), ('identical', 'identical'), ('notcarried', 'not carried'), ('unconfirmed', 'unconfirmed'))
   + lim('The copies are compared only where near-tied reads cover them. Exons are those of the assembled transcripts; one copy’s model is enough, because another copy’s model can lack the exon. On HG002, 10% of the differences the reads show lie in no assembled exon and are left out. The bases are the reference’s: a base that another person carries differently can point to the wrong copy (tab “Reads by number of PSVs”). It counts single-base differences only, at positions aligned in every copy; insertions, deletions and introns count in shared / contested. The extra base of copy 3 in the CT47 drawing would therefore not rule a copy out in this test.')
   + lim('No read is assigned to a copy. “Supported” is evidence, not proof: on another individual (HG002 on CHM13) 220 of 349 supported places are right.'))
 + q('Haplotypes')
 + step(8, 'Two haplotypes per gene', 'rustle hap-phase report sample.final.gtf reads.bam PREFIX THREADS --fam sample.fam.loci.tsv --extra', '<figure class="card real">' + real('haplotypes') + '<figcaption><b>Site:</b> 20–80% of the covering reads carry the same base change, in a gene outside the families with 20 reads or more. <b>It joins</b> when agreeing minus disagreeing linking reads is 3 or more and 0.8 of them agree.</figcaption></figure>'
   + tile(('hap_genes', 'genes with 20 reads or more'), ('hap_two', 'with two haplotypes'), ('hap_iso', 'genes where isoform use differs'))
   + lim('The joining rule was chosen on HG002, gorilla KB3781 and WTC11 and has not been checked outside them.'))
 + q('Amounts')
 + step(9, 'Count the reads', 'utilities gtf-tpm sample.final.gtf OUT.gtf --bam reads.bam', grid(
     card(f8a, 'Per transcript:', 'a read counts once, shared by EM among the isoforms it fits. If it fits several places equally well, each of those places with a transcript it fits gets an equal part. TPM = count / all counts × 1,000,000, no division by length.'),
     card(f8b, 'Per locus:', 'near-tied reads (minimap2 ms within 10 of the read’s best) are shared between loci in a second count, which labels each locus expressed, shared or homology only.'))
   + lim('An equal split does not show which of the tied copies is expressed: read the group of near-identical copies, not the single copy.')) + MMP)
css = ('<style>.pt{margin:10px 0;background:var(--surface);border:1px solid var(--rule);border-radius:12px;padding:10px 12px}.pt summary{cursor:pointer;font-size:15px;font-weight:600}.pt table{border-collapse:collapse;font-size:14px;margin-top:8px;font-variant-numeric:tabular-nums}.pt td,.pt th{padding:4px 12px 4px 0;border-top:1px solid var(--rule);text-align:left;white-space:nowrap;vertical-align:bottom}.pt .d td{font-weight:600}.mm td{white-space:normal;vertical-align:top}.mm code{font-size:13px;overflow-wrap:anywhere}.mm td:nth-child(3){min-width:340px}.mm td:first-child{white-space:nowrap}'
       '.rg{display:grid;grid-template-columns:repeat(auto-fill,minmax(min(100%,300px),1fr));gap:12px;margin:10px 0}.rc{margin:0;background:var(--surface);border:1px solid var(--rule);border-radius:12px;padding:10px 12px}'
       '.rc svg,.real svg{width:100%;height:auto}.rc figcaption,.real figcaption{font-size:14.5px;line-height:1.4;color:var(--ink-soft);margin-top:6px}.rc figcaption b,.real figcaption b{color:var(--ink)}'
       '.real{margin:10px 0;padding:12px 16px}.lim{font-size:14px;color:var(--muted);margin:8px 0 0}</style>')
shell, out = sys.argv[1:3]; s = open(shell).read()
a = s.index('<div class="panel active" id="panel-steps">') + len('<div class="panel active" id="panel-steps">'); b = s.index('<div class="panel" id="panel-rules">')
s = s[:a] + '\n' + css + panel + '\n  </div>\n  ' + s[b:]
i = s.find('(function(){\n  "use strict";\n  function css(v)')      # the old drawing script of steps 2 and 3
if i >= 0: s = s[:i] + s[s.index('</script>', i):]
open(out, 'w').write(s); print(out, len(s), 'words in panel', len(re.sub(r'<svg.*?</svg>|<[^>]+>', ' ', panel, flags=re.S).split()))
