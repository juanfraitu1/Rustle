#!/usr/bin/env python3
"""gen6.py PAGE.html: the ERCC spike-in table (../tables/ercc.es.txt, ercc.heart.txt from jobs/ercc.py), put after the missing-SIRV table. Run after gen5.py, before tabs.py."""
import os, re, sys
T = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tables')
def read(n):
    L = [l.rstrip('\n').split('\t') for l in open(f'{T}/ercc.{n}.txt')]; return L[0][0], {f[0]: f[1:] for f in L[2:]}
(he, es), (hh, ht) = read('es'), read('heart'); ne, nh = es['Rustle'][1], ht['Rustle'][1]
cell = lambda d, t: f'<td><b>{d[t][0]}</b> of {d[t][1]}<br><span class="mu">{d[t][2]} other models</span></td>' if t in d else '<td><span class="mu">not run</span></td>'
fig = ('<!--ERCC--><figure class="card"><div class="plot"><h3>ERCC spike-ins (unspliced): Rustle finds ' + f'{es["Rustle"][0]} of {ne} in mouse ES and {ht["Rustle"][0]} of {nh} in mouse heart' + '</h3></div><div class="scroll"><table class="wt"><thead><tr><th>Tool</th>'
       f'<th>Mouse ES, {ne} ERCCs with 3 or more reads</th><th>Mouse heart, {nh} ERCCs with 3 or more reads</th></tr></thead><tbody>'
       + ''.join(f'<tr><td>{t}</td>{cell(es, t)}{cell(ht, t)}</tr>' for t in ('Rustle', 'StringTie', 'IsoQuant', 'FLAIR')) + '</tbody></table></div>'
       '<figcaption>The ERCC controls are unspliced synthetic RNAs, each its own sequence in the reference (96 here), so the charts above (multi-exon transcripts) do not see them. Found = a single-exon transcript on the + strand covering 0.8 of the ERCC; other models = every further transcript on an ERCC sequence (a piece, the other strand, or spliced). '
       'Why heart is empty: the ERCC reference sequences end in their poly-A tail. In the heart library the tails were trimmed from the reads, so every read stops just before a run of A in the reference, and Rustle\'s internal-priming filter removes the transcript (checked with the code of 22 Dec on the heart reads: all 44 candidates removed for that reason). In the ES library the tails are still on the reads and align onto that run, so the filter does not fire. '
       'This is a false alarm of the filter on sequences whose reference includes the tail; it is not corrected here. Rustle as in the charts above (defaults of 15 Dec 2026); with the single-exon rule of 22 Dec it finds 42 of 49 and 5 of 42. FLAIR was not run on mouse heart.</figcaption></figure>'
       '<style>.wt{border-collapse:collapse;width:100%;font-size:.85rem}.wt th,.wt td{text-align:left;vertical-align:top;padding:.4rem .6rem;border-bottom:1px solid var(--line)}.wt th{font-weight:600;color:var(--muted)}.wt .mu{color:var(--muted)}</style><!--/ERCC-->')
p = sys.argv[1]; h = open(p).read(); h = re.sub(r'\n?<!--ERCC-->.*?<!--/ERCC-->', '', h, flags=re.S)
a = h.index('<!--/MISS-->') + len('<!--/MISS-->'); h = h[:a] + '\n' + fig + h[a:]
open(p, 'w').write(h); print(len(h))
