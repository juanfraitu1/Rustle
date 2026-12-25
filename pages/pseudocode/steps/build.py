#!/usr/bin/env python3
"""build.py SHELL.html OUT.html: the "Pipeline steps" tab. Writes the steps panel (one schematic per rule, a one-line
caption with the default value, A119b counts from counts.tsv) into the entry page SHELL.html, replacing what is
inside <div id="panel-steps"> ... up to the rules panel. The three real-data figures are fig/*.svg.
Schematics are drawn here from native SVG shapes; every one is marked as a schematic by the legend line of the tab."""
import os, re, sys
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
f3h = fig(92, model(14, [(30, 80), (250, 290)], 'var(--rule-strong)') + text(165, 12, 'intron over 200 kb', 'middle') + no(306, 24) + read(44, [(30, 80), (86, 126)], O) + read(54, [(30, 80), (86, 126)], O) + text(165, 76, 'half of its reads align almost as well without it', 'middle'), 'A transcript with a very long intron that its own reads do not need is dropped')
f3i = fig(100, ''.join(read(14 + 8 * i, [(60 + d, 250 - e)]) for i, (d, e) in enumerate([(0, 0), (6, 4), (3, 8)])) + line(56, 8, 56, 40, G, 1, '3,2') + line(70, 8, 70, 40, G, 1, '3,2') + line(238, 8, 238, 40, G, 1, '3,2') + line(254, 8, 254, 40, G, 1, '3,2') + text(63, 52, '50 bp', 'middle', G) + text(246, 52, '50 bp', 'middle', G) + model(62, [(63, 246)], B) + text(160, 90, '3 unspliced reads → one single-exon model', 'middle', B), 'Single-exon model from reads that start and end together')
f3j = fig(100, text(20, 14, 'gene with a transcript', 'start', K, 1) + model(20, E3) + text(20, 56, 'paralog: reads, no transcript', 'start', K, 1) + read(62, [(30, 90), (140, 190)], O) + read(70, [(140, 190), (240, 290)], O) + ''.join(line(x, 32, x, 60, G, 1, '2,2') for x in (60, 165, 265)) + text(160, 94, 'reading frames align → the paralog gets a model', 'middle', G), 'A paralog with reads but no transcript gets a model')
# ---- step 4, 5
f4 = fig(96, ''.join(text(20, 20 + 26 * i, f'locus {i + 1}') + line(70, 16 + 26 * i, 300, 16 + 26 * i, 'var(--rule-strong)', 2) + ''.join(rect(a, 11 + 26 * i, b - a, 10, A, .8) for a, b in ex)
     for i, ex in enumerate([[(80, 120), (170, 205), (255, 295)], [(84, 124), (174, 209), (250, 290)], [(90, 150), (220, 280)]])) + line(100, 22, 104, 37, G, 1.5) + line(187, 22, 191, 37, G, 1.5) + line(275, 22, 270, 37, G, 1.5) + text(185, 92, 'every locus against every other', 'middle'), 'Each locus is compared with every other as one sequence')
f5b = fig(96, line(30, 20, 290, 20, 'var(--rule-strong)', 2) + line(30, 64, 290, 64, 'var(--rule-strong)', 2) + ''.join(rect(a, 15, b - a, 10, A, .8) + rect(a + 6, 59, b - a, 10, A, .8) + f'<polygon points="{a},25 {b},25 {b + 6},59 {a + 6},59" style="fill:{G}" opacity="0.18"/>' for a, b in [(50, 110), (160, 200)])
      + rect(244, 59, 40, 10, A, .8) + rect(240, 15, 40, 10, A, .25) + text(160, 46, 'identity ≥ 0.70', 'middle', G) + text(160, 88, '≥ 300 bp, over half of the exons of the smaller locus', 'middle'), 'Two loci are linked when their exons align')
f5c = fig(84, line(30, 40, 290, 40, K, 1.2) + ''.join(line(x, 35, x, 45, K, 1.2) + text(x, 58, t, 'middle') for x, t in [(30, '0.70'), (160, '0.90'), (258, '0.995'), (290, '1')]) + rect(30, 26, 228, 8, A, .7) + rect(258, 26, 32, 8, O)
      + text(144, 18, 'paralog', 'middle', A, 1) + text(274, 18, 'copy', 'middle', O, 1) + text(160, 76, 'identity to the closest family member', 'middle'), 'A copy is a member with a partner at identity 0.995 or more')
f5d = fig(92, ''.join(text(20, 24 + 30 * i, n, 'start', K) + rect(70, 15 + 30 * i, w, 10, B, .8) for i, (n, w) in enumerate([('ORF 1', 220), ('ORF 2', 180)])) + ''.join(line(x, 26, x, 44, G, 1, '2,2') for x in range(84, 240, 14))
      + text(185, 72, '≥ 50% similar positions, over 0.35 of the longer', 'middle', G) + text(185, 86, 'score ≥ 80; ORF ≥ 100 amino acids', 'middle'), 'Older relatives are joined by their proteins')
# ---- step 6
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
# ---- step 8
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

panel = ('<h1>From reads to copies: what the pipeline does</h1>\n<p class="subtitle">Rustle at its defaults (tools/rustle_pipeline.sh all) · drawings are schematic unless they name a gene · counts: human testis A119b on CHM13</p>\n'
 + q('Assembly')
 + step(1, 'Align the reads', 'minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.8 --secondary=yes genome.fa flnc.fq', grid(card(f1, 'Kept in the BAM:', 'the primary and every secondary alignment from 0.8 of its score.')))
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
     card(f3i, 'Single-exon model:', '3 unspliced reads starting within 50 bp and ending within 50 bp. Dropped under 200 bp, inside a longer one, touching a spliced exon of its strand, or at an A-rich end without a polyA signal; the A run that ends the reference sequence itself does not count.'),
     card(f3j, 'Paralog without a transcript:', 'gets a model when its reading frame aligns to that of another transcribed locus.'))
   + tile(('main', 'transcripts, main assembly'), ('final', 'in the final GTF'), ('members', 'of them family-member models'), ('refseq', 'exact RefSeq chains (precision ' + C['refseq_p'] + ')')))
 + q('Families')
 + step(4, 'Compare the loci', 'mcl_families --from-gtf sample.gtf --fasta genome.fa --min-exon-share 0.5 --inflation 2.0 --sd-damp-bed sedef.bed --sd-damp 0.25',
     grid(card(f4, 'One sequence per locus:', 'its span, with the exons of its most-supported isoform. All isoforms stay in the GTF.')) + tile(('loci', 'loci compared')))
 + step(5, 'Group them into families', '', '<figure class="card real">' + real('families') + '</figure>' + grid(
     card(f5b, 'Link:', '300 bp or more aligned on exons at identity 0.70 or more, over half of the exons of the smaller locus. Weight × 0.25 unless both lie in one annotated segmental duplication. Family = MCL cluster (inflation 2.0).'),
     card(f5c, 'Copy:', 'a member with a partner at identity 0.995 or more over 0.8 of the shorter. Any other member is a paralog.'),
     card(f5d, 'Gene family:', 'older relatives join by protein. ORF of 100 amino acids or more; 50% similar positions over 0.35 of the longer protein, score 80 or more; MCL 2.0.'))
   + tile(('families', 'families'), ('fam_members', 'member loci'), ('copies', 'of them copies'), ('pair_pr', 'pair precision / recall v Compara'))
   + lim('Held-out HG002 scored 0.703 / 0.355 in November and has not been scored again.'))
 + q('Copies')
 + step(6, 'Label every copy by what its reads show', 'rustle_pipeline.sh copies --bam reads.bam --fasta genome.fa --out PREFIX', '<figure class="card real">' + real('copies') + '</figure>' + grid(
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
 + step(7, 'Two haplotypes per gene', 'rustle hap-phase report sample.final.gtf reads.bam PREFIX THREADS --fam sample.fam.loci.tsv --extra', '<figure class="card real">' + real('haplotypes') + '<figcaption><b>Site:</b> 20–80% of the covering reads carry the same base change, in a gene outside the families with 20 reads or more. <b>It joins</b> when agreeing minus disagreeing linking reads is 3 or more and 0.8 of them agree.</figcaption></figure>'
   + tile(('hap_genes', 'genes with 20 reads or more'), ('hap_two', 'with two haplotypes'), ('hap_iso', 'genes where isoform use differs'))
   + lim('The joining rule was chosen on HG002, gorilla KB3781 and WTC11 and has not been checked outside them.'))
 + q('Amounts')
 + step(8, 'Count the reads', 'utilities gtf-tpm sample.final.gtf OUT.gtf --bam reads.bam', grid(
     card(f8a, 'Per transcript:', 'a read counts once, at its primary alignment, shared by EM among the isoforms it fits. TPM = count / all counts × 1,000,000, no division by length.'),
     card(f8b, 'Per locus:', 'near-tied reads (within 10 of the best score) are shared between loci in a second count, which labels each locus expressed, shared or homology only.'))
   + lim('Between exactly tied copies the primary is arbitrary: read the family or the merged gene, not the single copy.')))
css = ('<style>.rg{display:grid;grid-template-columns:repeat(auto-fill,minmax(290px,1fr));gap:12px;margin:10px 0}.rc{margin:0;background:var(--surface);border:1px solid var(--rule);border-radius:12px;padding:10px 12px}'
       '.rc svg,.real svg{width:100%;height:auto}.rc figcaption,.real figcaption{font-size:12.5px;color:var(--ink-soft);margin-top:6px}.rc figcaption b,.real figcaption b{color:var(--ink)}'
       '.real{margin:10px 0;padding:12px 16px}.lim{font-size:12.5px;color:var(--muted);margin:8px 0 0;padding-left:10px;border-left:3px solid var(--rule-strong)}</style>')
shell, out = sys.argv[1:3]; s = open(shell).read()
a = s.index('<div class="panel active" id="panel-steps">') + len('<div class="panel active" id="panel-steps">'); b = s.index('<div class="panel" id="panel-rules">')
s = s[:a] + '\n' + css + panel + '\n  </div>\n  ' + s[b:]
i = s.find('(function(){\n  "use strict";\n  function css(v)')      # the old drawing script of steps 2 and 3
if i >= 0: s = s[:i] + s[s.index('</script>', i):]
open(out, 'w').write(s); print(out, len(s), 'words in panel', len(re.sub(r'<svg.*?</svg>|<[^>]+>', ' ', panel, flags=re.S).split()))
