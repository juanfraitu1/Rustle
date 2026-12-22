#!/usr/bin/env python3
"""tabs.py PAGE.html: put the Results figures of index.html into tabs (user 2026-12-08). Idempotent; run LAST, after gen2.py / gen3.py.
A figure's tab is decided by its heading; the tab bar lists only tabs that have a figure."""
import re, sys
TABS = [('accuracy', 'Accuracy'), ('guided', 'Guided'), ('decisions', 'Which decisions matter'), ('class-codes', 'gffcompare class codes'), ('sqanti', 'SQANTI3 categories')]
def tab_of(fig):
    if 'gffcompare class codes' in fig[:400]: return 'class-codes'
    if 'SQANTI3 structural' in fig[:400]: return 'sqanti'
    if 'data-guided' in fig[:200]: return 'guided'
    if 'data-why' in fig[:200]: return 'decisions'
    return 'accuracy'
p = sys.argv[1]; h = open(p).read()
h = re.sub(r'\n?<!--RTABS-->.*?<!--/RTABS-->', '', h, flags=re.S); h = re.sub(r'(<figure class="card"[^>]*?) data-tab="[^"]*"', r'\1', h)
a = h.index('<small>Results</small>'); a = h.index('</h2>', a) + 5; b = h.index('</section>', h.index('SQANTI3 structural'))
sec = h[a:b]; used = []
def mark(m):
    t = tab_of(sec[m.start():]); used.append(t); return m.group(1) + f' data-tab="{t}"' + m.group(2)
sec = re.sub(r'(<figure class="card"[^>]*)(>)', mark, sec)
nav = ('\n<!--RTABS--><nav class="rtabs" role="tablist" aria-label="Results">' + ''.join(f'<button type="button" role="tab" data-t="{k}">{lab}</button>' for k, lab in TABS if k in used) + '</nav>'
       '<style>.rtabs{display:flex;flex-wrap:wrap;gap:.4rem;margin:.2rem 0 .9rem;border-bottom:1px solid var(--line)}.rtabs button{font:inherit;font-weight:600;background:none;border:0;border-bottom:3px solid transparent;color:var(--muted);padding:.45rem .8rem;cursor:pointer}'
       '.rtabs button[aria-selected=true]{color:var(--ink);border-bottom-color:var(--accent)}figure[data-tab][hidden]{display:none}</style><!--/RTABS-->')
js = ('<!--RTABS--><script>{const B=[...document.querySelectorAll(".rtabs button")],show=(t,go)=>{if(!B.some(b=>b.dataset.t==t))t=B[0].dataset.t;B.forEach(b=>b.setAttribute("aria-selected",b.dataset.t==t));'
      'document.querySelectorAll("figure[data-tab]").forEach(f=>f.hidden=f.dataset.tab!=t);if(go)document.querySelector(".rtabs").scrollIntoView()};'
      'B.forEach(b=>b.onclick=()=>{show(b.dataset.t);location.hash=b.dataset.t});const r=()=>{const x=location.hash.slice(1);show(x,B.some(b=>b.dataset.t==x))};addEventListener("hashchange",r);r()}</script><!--/RTABS-->')
h = h[:a] + nav + sec + h[b:]; h = h.replace('</body>', js + '</body>', 1)
open(p, 'w').write(h); print(used)
