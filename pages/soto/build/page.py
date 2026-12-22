#!/usr/bin/env python3
"""Step 2 of build.sh (was r2605_family_members/page/edits.py). page.py PATCH.json OUTDIR -> OUTDIR/index.html, OUTDIR/default22.js
base.html = the page as it was live before the default of 22 December 2026 (version 1797932818-ecd6); every change since is one (old text, new text) pair below,
each must match base.html exactly once. Numbers in the new wording are typed in, see HOWTO.txt for where each comes from."""
import json,re,os,sys
H=os.path.dirname(os.path.abspath(__file__))+'/'; T=H+'../tables/'; OUT=sys.argv[2]
a=m=open(H+'base.html').read(); P=open(sys.argv[1]).read(); DS=json.loads(re.search(r'const DS = (\[\[.*?\]\]);?\n',a,re.S)[1])
B='0123456789abcdefghijklmnopqrstuvwxyz'
def b36(n):
    s=''
    while n: n,r=divmod(n,36); s=B[r]+s
    return s or '0'
A={k:set(open(T+k+'.s1c').read().split()) for k in('a1','hg')}; F={k:{tuple(l.split('\t')[:3]) for l in open(T+k+'.f80')} for k in('a1','hg')}
def new(di,g,k):
    if di: return g[0] in A[k]
    c,r=g[3].split(':'); x,b=r.split('-'); return any((c,y,b) in F[k] for y in (x,str(int(x)-1)))
L=[]
for di,d in enumerate(DS):
    G={g[0]:g for f in d for g in f['g']}
    for k in ('a1','hg'):
        f=[g for g in G if new(di,G[g],k)]; inv=len(f)>len(G)/2; ids=[g for g in G if g not in set(f)] if inv else f
        L.append([int(inv),' '.join(b36(int(g[7:])) if re.fullmatch(r'CHM13_G\d{7}',g) else '!'+g for g in ids)])
cells={'a1':[(164,19,195),(121,13,147),(112,57,195)],'hg':[(70,28,115),(66,11,100),(52,40,126)]}
chk=[l.split('\t') for l in open(T+'cells.tsv')]; assert [[tuple(map(int,re.findall(r'\d+',x))) for x in r[3:6]] for r in chk]==[cells['a1'],cells['hg']]
def row(c): return '<span>Rustle</span>'+''.join(f'<div><div class="stack" style="height:18px"><i class="f" style="width:{100*h/n:.1f}%"></i><i class="o" style="width:{100*t/n:.1f}%"></i><i class="m" style="width:{100*(n-h-t)/n:.1f}%"></i></div><span class="num muted" style="font-size:12px">{h} + {t} of {n}</span></div>' for h,t,n in c)
rows=[]; i=0
for _ in range(2): i=a.index('<span>Rustle</span><div>',i); j=a.index('<span>Rustle, rules off</span>',i); rows.append(a[i:j]); i=j
E=[]; e=lambda w,o,n: E.append((w,o,n))
# ---- Soto tab
e('a','let D = DS[0];','''// found flags of the default of 22 December 2026, from default22.js: [inverted, gene numbers in base 36] per table and sample
if (window.DEFAULT22) DS.forEach((d, t) => [4, 6].forEach((c, s) => { const [inv, ids] = DEFAULT22.found[2 * t + s], z = new Set(ids.split(" ").map(x => x[0] === "!" ? x.slice(1) : "CHM13_G" + String(parseInt(x, 36)).padStart(7, "0")));
  d.forEach(f => f.g.forEach(g => g[c] = +(z.has(g[0]) !== !!inv))); }));
let D = DS[0];''')
e('a',rows[0],row(cells['a1'])); e('a',rows[1],row(cells['hg']))
e('a','<div class="bar" role="group" aria-label="Gene set">','''<section class="panel"><h2>New default, 22 December 2026</h2>
<p>Rustle now also gives a model to a gene that has reads but got no transcript, when its protein matches that of another transcribed gene. In testis, 318 of the 342 genes with 5 or more reads are found, against 279 in the run of 18 December; in HG002, 177 of 215 against 157.</p>
<p class="muted" style="margin-top:8px">The cost of this step alone: transcript-level precision against RefSeq falls from 21.0 to 20.4 % in testis and from 28.3 to 27.5 % in HG002, and most added models rest on a single read. The counts, the family list and the Rustle bars below use the new default. The table "The same, family by family", the two genes looked at by hand and the list of 63 missed genes are from the runs of 18 to 20 December, before it.</p></section>
<div class="bar" role="group" aria-label="Gene set">''')
e('a','At defaults Rustle in testis covers 132 of 195 full-length family genes, 92 of 147 partial copies and 87 of 195 lncRNAs; with the rules off 184 of 195, 130 of 147 and 168 of 195. On HG002 at defaults it is behind FLAIR and StringTie in every column.','At defaults Rustle in testis covers 164 of 195 full-length family genes, 121 of 147 partial copies and 112 of 195 lncRNAs (132, 92 and 87 in the run of 18 December); with the rules off 184 of 195, 130 of 147 and 168 of 195. On HG002 at defaults it is behind FLAIR and StringTie on full-length genes and lncRNAs, and ahead of both on partial copies.')
e('a','<h2>The same, family by family</h2>','<h2>The same, family by family (runs of 18 to 20 December)</h2>')
e('a','<h2>Two genes looked at by hand</h2>','<h2>Two genes looked at by hand (runs of 18 to 20 December)</h2>')
e('a','<h2>Testis: the 63 genes with reads on their span and no model</h2>','<h2>Testis before the new default: the 63 genes with reads and no model</h2>\n<p class="muted" style="margin-bottom:8px">24 genes with reads are still without a model today.</p>')
os.makedirs(OUT,exist_ok=True); open(OUT+'/default22.js','w').write('// Rustle rescored with its default of 22 December 2026 (A119b, HG002). found: Soto genes; families: Compara and hand-picked families. Built by r2605_family_members/page/edits.py\nwindow.DEFAULT22={found:'+json.dumps(L,separators=(',',':'))+',families:'+P+'};\n')
e('a','<main id="core">','<script src="default22.js"></script>\n<main id="core">')
# ---- Multicopy tab
e('m','m={l:44,r:14,t:28,b:40}','m={l:44,r:14,t:44,b:40}')
e('m',"const T=['Rustle','StringTie','FLAIR','IsoQuant'];",'''// Rustle rescored with the default of 22 December 2026, both views; expressed = modeled by any run, so the totals move too. v = [expressed, primary-only m,j,s, default m,j,s]
if(window.DEFAULT22){const U=DEFAULT22.families;
const put=(f,v)=>{f.ex=v[0];f.arms.Rustle_primary={m:v[1],j:v[2],s:v[3]};f.arms.Rustle_default_1218={m:v[4],j:v[5],s:v[6]}},none={m:0,j:0,s:0};
for(const k in D.sets){const s=D.sets[k],u=U[k];s.fams=s.fams.filter(f=>!u.gone.includes(f.id));for(const f of s.fams)if(u.f[f.id])put(f,u.f[f.id]);
  for(const n of u.add){const f={id:n.id,lab:n.lab,arms:{StringTie:none,FLAIR:none,FLAIR_paralogs:none,IsoQuant:none,IsoQuant_secondary:none}};put(f,n.v);s.fams.push(f)}
  put(s.tot,u.tot);const x=D.sex[k];[x.ex,x.arms.Rustle_primary,x.arms.Rustle_default_1218]=U.sex[k]}
D.wins=U.wins;D.miss=U.miss}
const T=['Rustle','StringTie','FLAIR','IsoQuant'];''')
e('m',"<h1>Same picture on every family set: Rustle's junctions are more precise than StringTie's and FLAIR's; single-exon copies are its weak spot</h1>","<h1>Rustle now finds single-exon copies such as RAB6C and RAB6D, and its junctions stay more precise than StringTie's and FLAIR's</h1>")
e('m',"Three ways to pick them: all of them, 10 drawn at random, the hand-picked mainstays.</p>","Three ways to pick them: all of them, 10 drawn at random, the hand-picked mainstays. Rustle is scored with its default of 22 December 2026, which also gives a model to family genes that have reads but got no transcript.</p>")
h=re.search(r'<div class="figs">\n<div><b>337 families.*?</div>\n</div>',m,re.S)[0]
e('m',h.split('\n')[1],'<div><b>784 of 807</b><span>family genes with 3 or more reads over half of the gene that Rustle finds, up from 707; FLAIR 777, StringTie 758 (Compara, hand-picked and Soto families)</span></div>')
e('m',h.split('\n')[2],'<div><b>0.53 v 0.49 · 0.25</b><span>junction precision, all families, switches on: Rustle v StringTie · FLAIR (IsoQuant 0.57, on far fewer copies). Rustle was at 0.56 in the run of 18 December</span></div>')
e('m',h.split('\n')[3],'<div><b>9 → 40</b><span>single-exon family copies Rustle models, of the 58 that any tool models; StringTie 22, FLAIR 43</span></div>')
e('m','<h2>Why StringTie leads on copies overall but trails on correct transcripts</h2>','<h2>Reaching a copy is not the same as getting it right</h2>')
e('m','On the same sample, StringTie reaches more genes and Rustle gets more transcripts exactly right.</p>','On the same sample Rustle reaches more family copies and gets more transcripts exactly right, while StringTie misses fewer RefSeq genes overall.</p>')
R=[('<tr><td>Family copies with any spliced transcript, of 897</td><td>772</td><td>740</td><td class="best">835</td></tr>','<tr><td>Family copies with any spliced transcript, of 975</td><td class="best">936</td><td>899</td><td>835</td></tr>'),
('<tr><td>Genes with no known paralog, same test, of 16,326</td>','<tr><td>Genes with no known paralog, same test, of 16,326 (18 Dec run)</td>'),
('<tr><td>RefSeq introns found, whole sample</td><td>n/a</td><td>59.3%</td><td class="best">63.5%</td></tr>','<tr><td>RefSeq introns found, whole sample</td><td class="best">64.0%</td><td>63.9%</td><td>63.5%</td></tr>'),
('<tr><td>RefSeq loci missed, whole sample (lower is better)</td><td>n/a</td><td>46.9%</td><td class="best">39.8%</td></tr>','<tr><td>RefSeq loci missed, whole sample (lower is better)</td><td>41.3%</td><td>42.5%</td><td class="best">39.8%</td></tr>'),
('<tr><td>RefSeq transcripts found exactly, whole sample</td><td class="best">36,173</td><td>36,146</td><td>31,781</td></tr>','<tr><td>RefSeq transcripts found exactly, whole sample</td><td class="best">39,036</td><td>38,940</td><td>32,006</td></tr>'),
("<tr><td>Share of the tool's transcripts that match, whole sample</td><td>0.234</td><td class=\"best\">0.235</td><td>0.150</td></tr>","<tr><td>Share of the tool's transcripts that match, whole sample</td><td>0.204</td><td class=\"best\">0.207</td><td>0.128</td></tr>"),
('<tr><td>RefSeq transcripts found exactly, Y-ampliconic genes, of 93</td>','<tr><td>RefSeq transcripts found exactly, Y-ampliconic genes, of 93 (10 Dec run)</td>')]
for o,n in R: e('m',o,n)
e('m','so a copy that only StringTie reaches is counted as expressed even if that model is wrong. In 27 families Rustle default has no model and StringTie has one or more (31 copies); in 9 of those families none of StringTie\'s junctions sits on an annotated exon boundary.','so a copy that only one tool reaches counts as expressed even if that model is wrong, and a tool that adds models lowers every other tool\'s share: the total rose from 897 to 975 with the new Rustle default. The count at the top of the page, 784 of 807, rests on the reads instead and does not have this problem. In 9 families Rustle has no model and StringTie has one (9 copies); in 23 families it is the other way round (31 copies, and in 12 of those families none of Rustle\'s junctions sits on an annotated exon boundary).')
e('m','Copy counts for Rustle default are from the 18 Dec run, RefSeq counts from the 10 Dec run. n/a = not reported on the accuracy page for that run.','Rustle runs of 22 Dec unless marked. RefSeq rows: gffcompare on all transcripts, so they differ slightly from the accuracy page. The share that matches was 0.210 for the default without the new step.')
e('m','<h2>Single-exon copies: Rustle finds the fewest</h2>','<h2>Single-exon copies: Rustle goes from 9 to 40</h2>')
e('m','298 family copies are annotated with one exon; 53 are modeled by some tool.','298 family copies are annotated with one exon; 58 are modeled by some tool.')
e('m','<h2>Why Rustle misses 44 of them</h2>','<h2>Why Rustle still misses 18 of them</h2>')
p=re.search(r'<p style="font-size:15px;color:var\(--soft\)">Shadow rule:.*?</p>',m)[0]
e('m',p,'<p style="font-size:15px;color:var(--soft)">Shadow rule: a single-exon model is removed when it overlaps an exon of any spliced model, either strand. It used to remove RAB6C (61 reads) because of a 2-read antisense model. Such a gene now gets a model back when its protein matches that of another transcribed gene. It was 44 missed copies before 22 December. Whole-sample cost of that step: transcript precision against RefSeq falls from 21.0 to 20.4 %, and of the added single-exon models only about 3 in 10 match an annotated gene closely.</p>')
e('m','<h2>Family by family, all 337</h2>','<h2>Family by family, all 350</h2>')
e('m','The copy order is not: StringTie reaches the most copies in three of six panels (all families in both runs, hand-picked with primary alignments) and ties FLAIR on the random 10 with primary alignments. With switches on, FLAIR is first on the random 10 and Rustle is first on the hand-picked set (109 v FLAIR 108 and StringTie 107; TSPY array: 9 → 23 copies). IsoQuant passes Rustle on the random 10 with primary alignments.','Rustle reaches the most copies in all six panels since 22 December; part of that lead comes from how "expressed" is counted (see above). By reads it is level with FLAIR: 784 v 777 of 807 genes. Its junction precision fell with the new models, most on the hand-picked set (0.56 → 0.50).')
e('m','(419; 337 with an expressed copy)','(419; 350 with an expressed copy)')
e('m','Switches on: Rustle default (18 Dec: every primary + alignments within 3 ms)','Switches on: Rustle default (22 Dec: every primary + alignments with an equal score)')
e('m','Rustle <code>--seed-pool primary</code> (10 Dec)','Rustle <code>--seed-pool primary</code> (22 Dec)')
for w,o,n in E:
    assert a.count(o)==1,(a.count(o),o[:90]); a=a.replace(o,n)
open(OUT+'/index.html','w').write(a); print('edits',len(E),'index.html',len(a.encode()),'bytes')
