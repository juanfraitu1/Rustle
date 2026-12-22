#!/usr/bin/env python3
"""gen4.py PAGE.html: the Guided figure from ../tables/guided/SET.{guided,union}.txt (jobs/02_rustle_set.sbatch). Sets without a table
are named as still running. Run after gen3.py and before tabs.py."""
import os, re, sys
D = os.path.dirname(os.path.abspath(__file__)); G = os.path.join(D, '..', 'tables', 'guided')
SETS = [('dme', 'Fly, simulated'), ('mmu', 'Mouse, simulated'), ('dre', 'Zebrafish, simulated'), ('es', 'Mouse ES cells, real'), ('heart', 'Mouse heart, real')]
ARMS = [('ours guided', 'Rustle', 's1'), ('StringTie -G', 'StringTie -G', 's2'), ('FLAIR guided', 'FLAIR', 't3'), ('IsoQuant guided', 'IsoQuant', 't4')]   # no bambu (user 2026-12-09)
body = []; top = []; prec = []; wait = []; beat = []
for n, name in SETS:
    if not os.path.exists(f'{G}/{n}.guided.txt'): wait.append(name); continue
    L = open(f'{G}/{n}.guided.txt').read().splitlines(); hid = int(re.search(r'hidden chains (\d+)', L[0]).group(1)); u = int(open(f'{G}/{n}.union.txt').read().split()[1])
    R = {f[0]: (int(f[4]), int(f[5]), float(f[6])) for f in (l.split('\t') for l in L[2:]) if len(f) >= 7}
    body.append(f'<h4>{name} <span style="font-weight:400;color:var(--muted)">· {hid:,} hidden transcripts, {u:,} found by at least one tool</span></h4>')
    for k, lab, c in ARMS:
        h, out, p = R[k]
        body.append(f'<div class="gr"><span class="n"{" style=font-weight:600" if lab == "Rustle" else ""}>{lab}</span><div><i style="width:{100 * p:.1f}%;background:var(--{c})"></i><i style="width:{100 * h / u:.1f}%;background:var(--{c});opacity:.45"></i></div>'
                    f'<span class="t">{p:.3f}<br>{h / u:.3f} · {h:,}</span></div>')
    top.append(max(ARMS, key=lambda a: R[a[0]][0])[1]); prec.append(max(ARMS, key=lambda a: R[a[0]][2])[1])
    beat.append([lab for k, lab, c in ARMS[1:] if R[k][0] > R['ours guided'][0] and R[k][2] > R['ours guided'][2]])
    dn = R['ours de novo']; body.append(f'<p class="gn">Rustle without a guide, for reference: {dn[0]:,} hidden found, precision outside the guide {dn[2]:.3f}.</p>')
    print(n, 'most hidden', top[-1], '| most precise', prec[-1], '| ahead of Rustle on both', beat[-1], '|', {lab: R[k] for k, lab, c in ARMS})
sim = [b for (n, _), b in zip([s for s in SETS if s[1] not in wait], beat) if n in ('dme', 'mmu', 'dre')]; real = beat[len(sim):]
head = ('With a guide, IsoQuant is ahead of Rustle on both measures on the %d simulated sets; on the real mouse librar%s no tool is' % (len(sim), 'ies' if len(real) > 1 else 'y')
        if all(b == ['IsoQuant'] for b in sim) and real and not any(real) else 'Guided mode: hidden transcripts found against precision outside the guide')
fig = ('<!--GUIDED--><figure class="card" data-guided><div class="plot"><h3>' + head + '</h3></div>'
       '<div class="leg"><span><i style="background:var(--muted)"></i>solid = precision outside the guide</span><span><i style="background:var(--muted);opacity:.45"></i>pale = share of the hidden transcripts found (of those any tool found), with the number</span></div>'
       '<div class="cc">' + ''.join(body) + '</div>'
       '<figcaption>Every tool gets the same guide: the answer key (simulated) or the mouse annotation (real) with 31% of its transcripts taken out. A hidden transcript can only be reported by building it from the reads. '
       'Precision is over everything a tool reports outside the guide. Rustle guided ran at the defaults of 14 Dec (since 10 Dec a guide transcript is also added when every one of its introns is in a read and a read fits it); StringTie, FLAIR and IsoQuant guided on fly, mouse simulated and mouse ES are runs of 17 Nov. '
       'Real libraries: mouse chromosomes only.' + (' Still running: ' + ', '.join(wait) + '.' if wait else '') + '</figcaption></figure>'
       '<style>.gr{display:grid;grid-template-columns:6rem 1fr 8.5rem;gap:.6rem;align-items:center;margin:.3rem 0;font-size:.85rem}.gr .n{text-align:right}.gr div i{display:block;height:.55rem;border-radius:2px;margin:2px 0;min-width:1px}'
       '.gr .t{color:var(--muted);font:500 .72rem/1.25 var(--mono)}.gn{color:var(--muted);font-size:.82rem;margin:.2rem 0 .2rem 6.6rem}</style><!--/GUIDED-->')
p = sys.argv[1]; h = open(p).read(); h = re.sub(r'<!--GUIDED-->.*?<!--/GUIDED-->\n?', '', h, flags=re.S)
a = h.index('<!--GFFC-->'); open(p, 'w').write(h[:a] + fig + '\n' + h[a:]); print(head, '| waiting:', wait)
