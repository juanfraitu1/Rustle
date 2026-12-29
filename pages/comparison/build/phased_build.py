#!/usr/bin/env python3
"""phased.html = the artifact 'Phased transcript tools compared' (86334071, version 1797922961-d6e4) as a tab of the comparison page: same text and numbers,
the page's look (type, ground, tabs), tool colours of the page (Rustle blue, FLAIR green), hashes SPECIES[-cat]-VIEW.
phased_build.py OUT.html; the page itself comes from phased_page.py + ../tables/phased. build.py runs this and writes the tab bar."""
import re, os, sys
import phased_page; src=s=phased_page.page
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a[:90]); s=s.replace(a,b)
L='--bg:#fcfcfb;--ink:#0b0b0b;--mute:#52514e;--rule:#e4e3df;--track:#eeedea;--bad:#b3261e;--R:#2a78d6;--F:#1baf7a;--I:#c2369a;--H:#a88400'; K='--bg:#1a1a19;--ink:#f0efec;--mute:#c3c2b7;--rule:#383835;--track:#2a2a28;--bad:#ff8a80;--R:#3987e5;--F:#199e70;--I:#e062bb;--H:#d4aa1e'
rep('--bg:#ffffff;--ink:#191919;--mute:#666666;--rule:#dfe3e7;--track:#f0f2f4;--bad:#b3261e;--key:#ffd84a;--R:#257de0;--F:#f47230;--I:#00b894;--H:#f2a600',L)
rep('--bg:#191919;--ink:#efefef;--mute:#9c9c9c;--rule:#34383c;--track:#24282c;--bad:#ff8a80;--R:#338ced;--F:#e76624;--I:#00a888;--H:#d28e05',K,2)
s,n=re.subn(r'<link rel="preconnect"[^>]*><link href="https://fonts.googleapis.com[^>]*>\n','',s); assert n==1
s,n=re.subn(r'<meta name="claude:search"[^>]*>\n','',s); assert n==1
rep('font:16px/1.5 Manrope,system-ui,sans-serif','font:15px/1.5 system-ui,sans-serif;padding:24px'); rep('font:13px Manrope,system-ui,sans-serif','font:13px system-ui,sans-serif')
rep('header,main{max-width:1180px;margin:0 auto;padding:0 max(4vw,16px)}','header,main{max-width:1400px;margin:0 auto}')
rep('h1{font-size:clamp(26px,3.6vw,38px);line-height:1.1;font-weight:800;margin:26px 0 6px;text-wrap:balance}','h1{font-size:22px;margin:0 0 4px}')
rep('nav{display:flex;flex-wrap:wrap;gap:4px;border-bottom:1px solid var(--rule)}','nav{display:flex;flex-wrap:wrap;gap:8px;margin:14px 0 18px;border-bottom:1px solid var(--rule)}')
rep('nav a{font-weight:700;color:var(--mute);text-decoration:none;padding:10px 14px;','nav a{color:var(--mute);text-decoration:none;padding:8px 12px;')
rep('nav a[aria-current=page]{color:var(--ink);border-bottom-color:var(--ink)}','nav a[aria-current=page]{color:var(--ink);border-bottom-color:var(--R);font-weight:600}')
rep('section{display:none;padding:8px 0 48px}','section{display:none;padding:0 0 12px}')
rep('h2{font-size:clamp(19px,2.2vw,24px);font-weight:800;margin:30px 0 10px;text-wrap:balance}','h2{font-size:19px;margin:6px 0 10px}h2:not(:first-child){margin-top:28px}')
rep('.fig{padding:16px 18px;border-top:2px solid var(--ink)}.fig.key{background:var(--key);color:#191919;border-top-color:#191919}','.fig{padding:10px 12px;border:1px solid var(--rule);border-radius:8px}')
rep('.fig b{display:block;font-size:clamp(32px,4vw,44px);line-height:1;font-weight:800}','.fig b{display:block;font-size:28px;line-height:1.2}')
rep('.st h3{font-size:18px;line-height:1.25}','.st h3{font-size:16px;line-height:1.3}')
rep('T(X(910)+14,288,"×: 1 read","start"','T(720,288,"×: 1 read","end"')
rep('repeat(auto-fit,minmax(min(100%,320px),1fr));gap:26px 36px','repeat(auto-fit,minmax(min(100%,280px),1fr));gap:26px 28px')
rep('grid-template-columns:8.5em minmax(0,1fr) 10.5em','grid-template-columns:9.6em minmax(0,1fr) 12.4em')
# one species-prefixed hash, as the other tabs have; the parent page reads it back
i=s.index('const ids=[...document'); j=s.index('</script>',i)
s=s[:i]+'''const ids=[...document.querySelectorAll("nav a")].map(a=>a.dataset.t);let pre="human";
function show(){const h=location.hash.slice(1),t=ids.find(k=>h==k||h.endsWith("-"+k))||ids[0],m=/^(human|gorilla|chimp|bonobo|bornean|sumatran)(-cat)?(?=-|$)/.exec(h);if(m)pre=m[0];
  for(const k of ids)document.getElementById("v-"+k).classList.toggle("on",k==t);
  document.querySelectorAll("nav a").forEach(a=>a.dataset.t==t?a.setAttribute("aria-current","page"):a.removeAttribute("aria-current"))}
document.querySelectorAll("nav a").forEach(a=>a.onclick=e=>{e.preventDefault();location.hash=pre+"-"+a.dataset.t});
addEventListener("hashchange",show);show();
'''+s[j:]
rep('</script>\n</body></html>','</script><script>if(parent!==window){const post=()=>parent.postMessage({h:Math.ceil(document.body.getBoundingClientRect().height),hash:location.hash.slice(1)},"*");new ResizeObserver(post).observe(document.body);addEventListener("hashchange",post);post()}</script>\n</body></html>')
body=lambda x:re.sub(r'\s+','',re.sub(r'<[^>]+>','',x[x.index('<main>'):x.index('</main>')])); assert body(s)==body(src),'the text changed'
# user 2026-12-28: only the two result views stay; step 8 of the tab Pipeline steps explains the method. The cut views are still made by phased_page.py
for k in ('path','tools','method'):
    s,n=re.subn(rf'<a href="#{k}" data-t="{k}">[^<]*</a>','',s); assert n==1,k
    s,n=re.subn(rf'\n<section id="v-{k}">.*?</section>','',s,flags=re.S); assert n==1,k
s,n=re.subn(r'<script>\n\{ // "From GTF to reads" tab.*?\n\}\n</script>\n?','',s,flags=re.S); assert n==1   # drawings of the cut view
rep(' (Method tab)','',s.count(' (Method tab)'))
rep('One fresh human sample with both parents assembled. Every tool reads the same primary alignments.','One fresh human sample (HG03050) with both parents assembled. Every tool reads the same primary alignments. A site is real when exactly one parent carries the changed base; for every tool, sites are judged only inside Rustle’s callable spans.')
# user 2026-12-29: first the two copies of a gene, drawn; the comparison of the tools behind it
import copies_view
rep('<h1>Phasing long RNA reads: Rustle, FLAIR2, IsoPhase, HapIso</h1>','<h1>Phasing: which parent does each RNA read come from?</h1>')
lede=re.search(r'\n<p class="lede">(.*?)</p>',s,re.S); rep(lede[0],''); lede='<p class="cap">'+lede[1]+'</p>'
rep('<a href="#whole" data-t="whole">Whole sample</a><a href="#panel" data-t="panel">Gene panel</a>','<a href="#copies" data-t="copies">Both copies of a gene</a><a href="#whole" data-t="whole">Tools compared: whole sample</a><a href="#panel" data-t="panel">Tools compared: gene panel</a>')
rep('<section id="v-panel">','<section id="v-panel">'+lede); rep('<section id="v-whole">',copies_view.view+'\n<section id="v-whole">'+lede); rep('</style>',copies_view.css+'</style>')
open(sys.argv[1],'w').write(s)
