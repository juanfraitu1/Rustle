#!/usr/bin/env python3
"""gen3.py PAGE.html: add (or refresh) the gffcompare class-code figure and the SQANTI3 figure, from ../tables/class_codes.tsv and
../tables/sqanti_categories.tsv (jobs/reduce_class_codes.py, jobs/reduce_sqanti.py). Same grouping and colours as the class-code tab of the comparison page. Run after gen2.py."""
import collections, os, re, sys
T_ = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tables')
SETS = [('dme', 'Fly, simulated'), ('mmu', 'Mouse, simulated'), ('dre', 'Zebrafish, simulated'), ('es', 'Mouse ES cells, real'), ('heart', 'Mouse heart, real')]
TOOLS = [('rustle', 'Rustle'), ('stringtie', 'StringTie'), ('flair', 'FLAIR'), ('isoquant', 'IsoQuant')]   # no bambu (user 2026-12-09)
SEG = [('=', 'exact intron chain match', '='), ('c k', 'contains or is contained in a true transcript', 'ck'), ('j', 'shares at least one junction', 'j'), ('m n', 'retained intron', 'mn'),
       ('o e', 'other overlap, same strand', 'oe'), ('x s', 'opposite strand', 'xs'), ('i y', 'intronic', 'iy'), ('u p', 'intergenic', 'up')]
def table(name):   # {(set, tool): Counter(class -> multi-exon transcripts)}
    d = collections.defaultdict(collections.Counter)
    for l in open(f'{T_}/{name}').read().splitlines()[1:]:
        n, t, k, v = l.split('\t'); d[n, t][k] = int(v)
    return d
CC = table('class_codes.tsv'); SQ = table('sqanti_categories.tsv')
out = ['<!--GFFC--><figure class="card"><div class="plot"><h3>gffcompare class codes: what each tool\'s transcripts are, when they are not an exact match</h3></div>',
       '<div class="leg">' + ''.join(f'<span><i style="background:var(--k{i + 1})"></i><b style="font-family:var(--mono)">{a}</b>&nbsp;{b}</span>' for i, (a, b, _) in enumerate(SEG)) + '</div>', '<div class="cc">']
for n, name in SETS:
    out.append(f'<h4>{name}</h4>')
    for t, lab in TOOLS:
        c = CC[n, t]; T = sum(c.values()); other = T - sum(c[k] for _, _, ks in SEG for k in ks)
        assert other <= 0.002 * T, (n, t, other, c)   # codes outside the eight groups (r, . ...) are negligible
        segs = ''.join(f'<i style="flex:{x} 1 0;background:var(--k{i + 1})" title="{lab}: {a} {b}: {x:,} ({100 * x / T:.1f}%)"></i>'
                       for i, (a, b, ks) in enumerate(SEG) for x in [sum(c[k] for k in ks)] if x)
        out.append(f'<div class="cr"><span class="n"{" style=font-weight:600" if t == "rustle" else ""}>{lab}</span><div class="b" role="img" aria-label="{lab}: {100 * c["="] / T:.1f}% exact of {T:,}">{segs}</div><span class="t">{100 * c["="] / T:.1f}% exact of {T:,}</span></div>')
        print(n, t, T, f'{c["="] / T:.3f}', dict(c.most_common(4)), sep='\t')
out += ['</div>', '<figcaption>gffcompare 0.12.10 compares every multi-exon transcript with the answer key (simulated) or the mouse annotation (real; spike-in contigs left out) and gives it one code. '
        'Bars are shares of each tool\'s own output; the number at the right is the size of that output. Hover a segment for its count.</figcaption></figure>']
# SQANTI3 6.1 (../sqanti/SET/TOOL/x_classification.txt, ../sqanti/sq.sbatch), categories and colours of the comparison page
CAT = [('full-splice_match', 'Full splice match', '#2f6fb5'), ('incomplete-splice_match', 'Incomplete splice match', '#8ab6e0'), ('novel_in_catalog', 'Novel in catalog', '#3a9a6b'),
       ('novel_not_in_catalog', 'Novel not in catalog', '#e0a13a'), ('genic', 'Genic', '#8d6cc0'), ('antisense', 'Antisense', '#c9578c'), ('fusion', 'Fusion', '#b5482f'),
       ('intergenic', 'Intergenic', '#7c7c7c'), ('genic_intron', 'Genic intron', '#b9b9b9')]
if all((n, t) in SQ for n, _ in SETS for t, _ in TOOLS):
    out += ['<figure class="card"><div class="plot"><h3>SQANTI3 structural categories: the same transcripts, sorted by how they differ from the answer key</h3></div>',
            '<div class="leg">' + ''.join(f'<span><i style="background:{c}"></i>{b}</span>' for _, b, c in CAT) + '</div>', '<div class="cc">']
    for n, name in SETS:
        out.append(f'<h4>{name}</h4>')
        for t, lab in TOOLS:
            c = SQ[n, t]
            T = sum(c.values()); assert not set(c) - {k for k, _, _ in CAT}, set(c)
            segs = ''.join(f'<i style="flex:{c[k]} 1 0;background:{col}" title="{lab}: {b}: {c[k]:,} ({100 * c[k] / T:.1f}%)"></i>' for k, b, col in CAT if c[k])
            f = c['full-splice_match']
            out.append(f'<div class="cr"><span class="n"{" style=font-weight:600" if t == "rustle" else ""}>{lab}</span><div class="b" role="img" aria-label="{lab}: {100 * f / T:.1f}% full splice match of {T:,}">{segs}</div><span class="t">{100 * f / T:.1f}% FSM of {T:,}</span></div>')
            print('sqanti', n, t, T, f'{f / T:.3f}', sep='\t')
    out += ['</div>', '<figcaption>SQANTI3 6.1 against the same answer key or annotation, multi-exon transcripts, without ORF prediction, short reads or CAGE data. Full splice match (FSM) = every intron matches one true transcript. '
            'Incomplete splice match = a contiguous part of one. Novel in catalog = a new combination of known splice sites. Novel not in catalog = at least one unknown splice site. '
            'Totals count transcripts as each tool wrote them (minus a few without a strand), so they differ slightly from the distinct intron chains counted elsewhere on the page.</figcaption></figure>']
else:
    out += ['<figure class="card"><div class="plot"><h3>SQANTI3 structural categories</h3></div><p style="color:var(--muted);margin:.6rem 0 0">Placeholder: the SQANTI3 runs for these five datasets are not finished yet.</p></figure>']
out[-1] += '<!--/GFFC-->'
CSS = ('<style id="cc-css">:root{--k1:#2a78d6;--k2:#eb6834;--k3:#1baf7a;--k4:#eda100;--k5:#e87ba4;--k6:#008300;--k7:#6250d6;--k8:#e34948}'
       '.cc h4{margin:.9rem 0 .25rem;font:600 .9rem/1.3 var(--body)}.cr{display:grid;grid-template-columns:5.5rem 1fr 10.5rem;gap:.6rem;align-items:center;margin:.2rem 0;font-size:.85rem}'
       '.cr .n{text-align:right}.cr .t{color:var(--muted);font-variant-numeric:tabular-nums}.cr .b{display:flex;gap:2px;height:1.15rem;border-radius:3px;overflow:hidden}.cr .b i{min-width:0}'
       '@media(max-width:640px){.cr{grid-template-columns:4.6rem 1fr 6.5rem}}</style>')
p = sys.argv[1]; h = open(p).read()
h = re.sub(r'\n?<!--GFFC-->.*?<!--/GFFC-->', '', h, flags=re.S)
if 'id="cc-css"' not in h: h = h.replace('</head>', CSS + '</head>', 1)
a = h.index('</section>', h.index('SIRV spike-ins:')); h = h[:a] + '\n'.join(out) + '\n' + h[a:]
open(p, 'w').write(h); print(len(h))
