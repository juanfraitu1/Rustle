#!/usr/bin/env python3
"""build.py OUT.html: the tab "Rules": every rule of the assembler with its cost, from tables/score.SET.txt (spliced transcripts),
tables/single.tsv (single-exon models) and tables/others.tsv (what the other assemblers do). Stylesheet = head.html."""
import os, re, statistics, sys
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
def wc(T, n, a): return T[n, a] if T is one else (T[n, a][0] - T[n, a][1], T[n, a][1])   # wrong, correct
def change(on, off, T):    # percent change of (wrong, correct) per dataset when the rule is on
    out = []
    for n in N:
        out.append(tuple(100 * (x / y - 1) if y else 0.0 for x, y in zip(wc(T, n, on), wc(T, n, off))))
    return out
def fmt(v): return '0' if abs(v) < 0.05 else f'{v:+.0f}%'.replace('-', '−') if abs(v) >= 9.95 else f'{v:+.1f}%'.replace('-', '−')
def cell(vals, good):     # large: middle of the three real datasets; small: of the three simulated ones
    sim, m = statistics.median(vals[:3]), statistics.median(vals[3:]); c = 'z' if fmt(m) == '0' else 'g' if (m < 0) == good else 'b'
    side = ('l' if m < 0 else 'r') + (' cut' if abs(m) > 100 else '')
    return f'<td class="{c}"><b>{fmt(m)}</b><i class="{side}" style="--w:{min(100, abs(m)) / 2:.2f}%"></i><small>{fmt(sim)}</small></td>'
MARK = {'y': ('●', 'yes'), 's': ('◐', 'similar'), 'n': ('–', 'no'), '?': ('?', 'not checked')}
marks = lambda s: ''.join(f'<td class="k" title="{MARK[x][1]}"><span aria-label="{MARK[x][1]}">{MARK[x][0]}</span></td>' for x in s)
assert all(len(r[5]) == 3 and set(r[5]) <= set(MARK) for _, _, g in GROUPS for r in g)
body, wide = '', ''
for title, unit, g in GROUPS:
    g = [(r, change(*r[2:5])) for r in g]; g.sort(key=lambda x: -abs(statistics.median(v[0] for v in x[1][3:])))
    body += f'<tr class="h"><th colspan="6">{title} <span>counted on {unit}</span></th></tr>'
    for r, e in g:
        body += f'<tr><td><b>{r[0]}</b><p>{r[1]}</p></td>{cell([v[0] for v in e], True)}{cell([v[1] for v in e], False)}{marks(r[5])}</tr>'
        d = [[x - y for x, y in zip(wc(r[4], n, r[2]), wc(r[4], n, r[3]))] for n in N]
        wide += f'<tr><td><b>{r[0]}</b></td>' + ''.join('<td>' + '<br>'.join(f'{x:+,}'.replace('-', '−') if x else '0' for x in v) + '</td>' for v in d) + '</tr>'
        print(f'{r[0]:34}', 'wrong', fmt(statistics.median(v[0] for v in e[3:])), 'correct', fmt(statistics.median(v[1] for v in e[3:])), ' '.join(f'{v[0]:+.1f}/{v[1]:+.1f}' for v in e))
nrules = sum(len(g) for *_, g in GROUPS)
head_cells = '<th>Rule</th><th>Wrong transcripts</th><th>Correct transcripts</th><th class="k">String&shy;Tie</th><th class="k">FLAIR</th><th class="k">Iso&shy;Quant</th>'
main = (f'<h2>Each rule, switched on with all the others on</h2><p class="key"><span class="g">better</span> <span class="b">worse</span> Bars: left of the line = fewer transcripts, right = more; the half width is 100 %, and ▸ marks a longer bar that is cut. Bar and large number: real reads. Small number: simulated reads. Middle of three datasets each. Other tools: ● has it, ◐ similar, – no, ? not checked.</p>'
        f'<div class="card scroll"><table class="rt"><thead><tr>{head_cells}</tr></thead><tbody>{body}</tbody></table></div>')
# rules that move an end or set something aside: intron chains cannot judge them. rule, what, effect, cost, marks (register rows 1992, 2427, 1993, 1994; 1717, 1720-1722; 2129)
nb = [int(l.split("\t")[1]) for l in open(f"{R}/bridges.tsv") if not l.startswith("#")]
ENDS = [
 ('Start', 'The furthest start that a tenth of the reads (at least 2) reach.', 'at an annotated or CAGE start: human 0.78 → 0.94, mouse 0.62 → 0.82', 'gorilla, within 50 bp of the annotated start: 0.60 → 0.47', 'sss'),
 ('End', 'The furthest end that a tenth of the reads (at least 2) reach.', 'at a polyA site: 0.75 → 0.80', 'simulated reads without noise: −0.005', 'sss'),
 ('Second 3′ end', 'Reported when half of the reads (at least 3) end together 50 bp or more inside, after a polyA signal.', '3 to 5% of transcripts gain one; 0.66 to 0.70 of them at a polyA site', 'the other third are at none', 'nyy'),
 ('Read-through', 'A transcript that alone joins two genes does not merge them into one.', f'{min(nb)} to {max(nb)} transcripts per dataset', 'stays in the list; effect not scored', '???'),
 ('Nested starts and early ends', 'Dropped ones with a cap or polyA signature go to side files.', 'human: 0.45 to 0.71 at a known start or end', 'precision −0.001 to −0.005 if merged', '???'),
 ('Dropped transcripts', 'Listed after the main list, each with the rule that dropped it.', 'nothing is lost for good', 'none: main list unchanged', '???')]
ends = ('<h2>Ends, and what is set aside</h2><div class="card scroll"><table class="rt"><thead><tr><th>Rule</th><th>Effect</th><th>Cost</th><th class="k">String&shy;Tie</th><th class="k">FLAIR</th><th class="k">Iso&shy;Quant</th></tr></thead><tbody>'
        + ''.join(f'<tr><td><b>{a}</b><p>{b}</p></td><td class="g"><small>{c}</small></td><td class="b"><small>{d}</small></td>{marks(m)}</tr>' for a, b, c, d, m in ENDS) + '</tbody></table></div>')
LAD = [('L0', 'No rule'), ('L1', '+ two reads, identical reads count'), ('L2', '+ splice-site motif'), ('L3', '+ junction snap'), ('L4', '+ junction replacement'), ('L5', '+ rare isoform, rarely spliced intron'),
       ('L6', '+ part of a longer one, retained intron'), ('csr', '+ last check, cut 5′ end'), ('resc_off', '+ chain score'), ('base', '+ rules that give back')]
step = lambda n, a: arm[n, 'base'] if a == 'base' else lad[n, a]
ladder = ('<details><summary>Rules added one group at a time</summary><div class="scroll"><table class="dt"><thead><tr><th>Precision / sensitivity</th>' + ''.join(f'<th>{l}</th>' for _, l in SETS) + '</tr></thead><tbody>'
          + ''.join(f'<tr><td><b>{t}</b></td>' + ''.join('<td>{:.3f}<br>{:.3f}</td>'.format(step(n, a)[1] / step(n, a)[0], step(n, a)[1] / lad[n, 'truth'][0]) for n in N) + '</tr>' for a, t in LAD) + '</tbody></table></div></details>')
per = ('<details><summary>Every rule in every dataset, in transcripts</summary><div class="scroll"><table class="dt"><thead><tr><th>Wrong, then correct</th>' + ''.join(f'<th>{l}</th>' for _, l in SETS) + f'</tr></thead><tbody>{wide}</tbody></table></div></details>')
o = [l.rstrip('\n').split('\t') for l in open(f'{R}/others.tsv') if not l.startswith('#')]; assert all(len(r) == 4 for r in o)
oth = ('<details><summary>What the other assemblers do</summary><div class="scroll"><table class="dt"><thead><tr><th>Rule</th><th>StringTie -L</th><th>FLAIR</th><th>IsoQuant</th></tr></thead><tbody>'
       + ''.join('<tr><td><b>' + r[0] + '</b></td>' + ''.join(f'<td>{x}</td>' for x in r[1:]) + '</tr>' for r in o) + '</tbody></table></div></details>')
css = ('<style>main{max-width:1400px;gap:1.6rem}p,footer{max-width:75ch}section{gap:.7rem}h2{margin-top:1rem}table{border-collapse:collapse;width:100%}th,td{text-align:left;vertical-align:top;padding:.5rem .6rem;border-bottom:1px solid var(--line)}tbody tr:last-child td{border-bottom:0}th{font-weight:600;font-size:.85rem;color:var(--muted)}'
       '.rt td:first-child{width:44%}.rt p{margin:.1rem 0 0;color:var(--muted);font-size:.88rem;line-height:1.35}.rt small{display:block;color:var(--muted);font-size:.82rem}.rt td>b{font-variant-numeric:tabular-nums}.rt td>i{display:block;position:relative;height:9px;margin:.25rem 0;max-width:16rem;background:linear-gradient(var(--muted),var(--muted)) 50% 0/1px 100% no-repeat}.rt td>i::before{content:"";position:absolute;top:1px;height:7px;width:max(var(--w),1px);background:currentColor}.rt td>i.l::before{right:50%}.rt td>i.r::before{left:50%}.rt td>i.cut::after{content:"▸";position:absolute;left:100%;top:-6px;font:normal 14px/20px var(--body)}'
       '.rt .g>b,.rt .g>i,.key .g{color:var(--accent)}.rt .b>b,.rt .b>i,.key .b{color:var(--warn)}.rt .z>b{color:var(--muted)}.rt .z>i::before{content:none}.rt .k{text-align:center;width:4rem}.rt td.k{color:var(--muted)}'
       '.rt .h th{padding-top:1.5rem;color:var(--ink);font:500 1.05rem/1.2 var(--display);border-bottom:2px solid var(--line)}.rt .h span{font:400 .85rem var(--body);color:var(--muted);margin-left:.4rem}'
       '.key{margin:0;color:var(--muted);font-size:.9rem}.key .g,.key .b{font-weight:600;margin-right:.4rem}details{background:var(--panel);border:1px solid var(--line);border-radius:8px}summary{cursor:pointer;padding:.8rem .9rem;font-weight:600}.dt{font-size:.82rem;min-width:44rem}.dt td{font-variant-numeric:tabular-nums}.dt .mu{color:var(--muted)}'
       '@media(max-width:640px){.card{padding:.3rem}.rt{font-size:.88rem}th,td{padding:.45rem .35rem}.rt .k{width:auto}.rt td:first-child{width:38%}.rt small{font-size:.75rem}.rt th{font-size:.75rem}.rt p{font-size:.8rem}}</style>')
h = open(f'{H}/head.html').read() + '</head>'   # head.html = the <head> of the Simulations page, up to </head>
head = re.sub(r'<meta name="claude:search"[^>]*>', f'<meta name="claude:search" content="Every rule of the Rustle long-read transcript assembler and what it costs: the change in wrong and in correct transcripts when the rule is switched on, on three simulated and three real read sets, and whether StringTie, FLAIR and IsoQuant have the rule too. One table with bars; details fold out.">', h[:h.index('</head>')]).replace('<title>Simulations</title>', '<title>Rustle: rules and their cost</title>')
out = head + css + '</head>\n<body>\n<main>\n<header>\n  <h1>What each assembly rule costs</h1>\n</header>\n<section>\n' + '\n'.join((main, ends, per, oth, ladder)) + '\n</section>\n<footer>Wrong = not in the answer key (simulated) or the annotation (real reads), so some may be real. Correct single-exon model = half overlap with an annotated one, each counted once. Gorilla testis was used for tuning, and all six sets for checking the defaults. The rules for families, copies and haplotypes are on the Pipeline steps tab.</footer>\n</main>\n</body>\n</html>\n'
open(sys.argv[1], 'w').write(out)
seen = re.sub(r'<details>.*?</details>|<style.*?</style>|<head>.*?</head>', ' ', out, flags=re.S); print(nrules + len(ENDS), 'rules;', len(re.sub(r'<[^>]+>', ' ', seen).split()), 'words in view')
