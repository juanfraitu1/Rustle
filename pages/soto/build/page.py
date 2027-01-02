#!/usr/bin/env python3
"""Step 2 of build.sh (was r2605_family_members/page/edits.py). page.py PATCH.json OUTDIR -> OUTDIR/index.html, OUTDIR/default22.js
base.html = the page as it was live before the default of 22 December 2026 (version 1797932818-ecd6); every change since is one (old text, new text) pair below,
each must match base.html exactly once. Most numbers in the new wording are read from the tables (block "numbers of the sentences")."""
import html,json,re,os,sys
H=os.path.dirname(os.path.abspath(__file__))+'/'; T=H+'../tables/'; OUT=sys.argv[2]
import base; a=m=base.load(); P=open(sys.argv[1]).read(); DS=json.loads(re.search(r'const DS = (\[\[.*?\]\]);?\n',a,re.S)[1])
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
cells=dict(zip(('a1','hg'),([tuple(map(int,re.findall(r'\d+',x))) for x in l.rstrip('\n').split('\t')[3:6]] for l in open(T+'cells.tsv'))))
# ---- numbers of the sentences, read from the tables; what a sentence CLAIMS about them is asserted beside it
Q=json.loads(P); al=Q['all']['tot']; n0=lambda x:f'{int(x):,}'; tab=lambda f:{x[0]:x[1:] for x in (l.rstrip('\n').split('\t') for l in open(T+f))}
SP,YA=tab('older/spectrum.tsv'),tab('older/yag.tsv'); sp=lambda r:[int(SP[r][1])]+[x.split(' / ') for x in SP[r][2:]]   # expressed, then per run modeled / junction precision / transcripts: Rustle primary, default, StringTie, FLAIR, FLAIR --allow_paralogs
top,nop=sp('>= 99.5 %'),sp('no paralog'); yag=[YA['ALL'][i].split(' / ')[0] for i in (4,3,5)]
GF={k:open(T+f'gffcompare.{k}.stats').read() for k in ('default','primary')}; gf=lambda k,r:re.search(r,GF[k])[1]
RD=[l.rstrip('\n').split('\t') for l in open(T+'reads.tsv')]; RH=RD[0]; RQ=[r for r in RD[1:] if r[RH.index('full')].isdigit() and int(r[RH.index('full')])>=3]; got=lambda c:sum(r[RH.index(c)] in ('F','c') for r in RQ)   # as copy-score member-totals
offn,dfn=(int(open(T+f).readline().split('\t')[2]) for f in ('older/cells.off.tsv','cells.tsv')); SO=Q['solo']
def row(c): return '<span>Rustle</span>'+''.join(f'<div><div class="stack" style="height:18px"><i class="f" style="width:{100*h/n:.1f}%"></i><i class="o" style="width:{100*t/n:.1f}%"></i><i class="m" style="width:{100*(n-h-t)/n:.1f}%"></i></div><span class="num muted" style="font-size:12px">{h} + {t} of {n}</span></div>' for h,t,n in c)
rows=[]; i=0
for _ in range(2): i=a.index('<span>Rustle</span><div>',i); j=a.index('<span>Rustle, rules off</span>',i); rows.append(a[i:j]); i=j
E=[]; e=lambda w,o,n: E.append((w,o,n))
def x(w,s,t,n=''):
    """pair that replaces base.html from s through the next t by n (s must be unique)"""
    assert a.count(s)==1,(a.count(s),s[:90]); i=a.index(s); e(w,a[i:a.index(t,i)+len(t)],n)
# ---- Soto tab
e('a','let D = DS[0];','''// found flags of the default of 22 December 2026, from default22.js: [inverted, gene numbers in base 36] per table and sample
if (window.DEFAULT22) DS.forEach((d, t) => [4, 6].forEach((c, s) => { const [inv, ids] = DEFAULT22.found[2 * t + s], z = new Set(ids.split(" ").map(x => x[0] === "!" ? x.slice(1) : "CHM13_G" + String(parseInt(x, 36)).padStart(7, "0")));
  d.forEach(f => f.g.forEach(g => g[c] = +(z.has(g[0]) !== !!inv))); }));
let D = DS[0];''')
e('a',rows[0],row(cells['a1'])); e('a',rows[1],row(cells['hg']))
# "rules off" bars, the grid family by family and the list of missed genes, from tables/older (jobs/older_tables.py)
off=[[tuple(map(int,re.findall(r'\d+',c))) for c in l.rstrip('\n').split('\t')[3:6]] for l in open(T+'older/cells.off.tsv')]; i=0
for c in off: i=a.index('<span>Rustle, rules off</span>',i); j=a.index('<span',a.rindex('</span></div>',i,min(x for x in (a.find('<span style="grid-column:1/-1',i),a.find('<span>FLAIR</span>',i)) if x>0))+7); e('a',a[i:j],row(c).replace('<span>Rustle</span>','<span>Rustle, rules off</span>')); i=j
V=[{l.split('\t')[3].strip() for l in open(T+f)} for f in ('a1.f80','older/a1.off.f80','hg.f80','older/hg.off.f80')]
def share(x,n): return '<span class="muted" style="text-align:center">–</span>' if not n else f'<span class="num" style="text-align:center;border-radius:3px;background:color-mix(in srgb,var(--found) {round(100*x/n)}%,var(--panel));border:1px solid var(--line)">{x}/{n}</span>'
def family(m):   # one family of the grid: the four Rustle columns again, reads and the other tools as they are
    t=m[0]; fid=re.search(r'>(ID_\d+)</span>',t)[1]; N=[[0,0] for _ in V]
    def gene(q):
        c=re.findall(r'<td.*?</td>',q[0]); name=html.unescape(re.sub('<[^>]+>','',c[0]))
        for k,F in enumerate(V):
            f=f'{name}|{fid}' in F; c[6+k]='<td>'+('<i class="sw f"></i>' if f else '<span class="muted">–</span>')+'</td>'
            if int(re.sub('<[^>]+>','',c[4+k//2]))>=5: N[k][1]+=1; N[k][0]+=f
        return '<tr>'+''.join(c)+'</tr>'
    t=re.sub(r'<tr><td.*?</tr>',gene,t); i=t.index('genes</span>')+12; q=re.findall(r'<span class="(?:num|muted)" style="text-align:center.*?</span>',t[i:t.index('</summary>')]); assert len(q)==7
    return t[:i]+''.join([share(*n) for n in N]+q[4:])+t[t.index('</summary>'):]
i=a.index('<h2>The same, family by family</h2>'); j=a.index('</section>',i); g,n=re.subn(r'<details.*?</details>',family,a[i:j],flags=re.S); assert n==len({l.split('|')[1].split('\t')[0].strip() for l in open(T+'truth/80_fams.chr.bed')}),n; e('a',a[i:j],g)
M=json.load(open(T+'older/missed.json')); WHY=dict(own='under 5 reads of its own (the reads on its span belong to other genes or are multimappers)',none='nothing assembled there'); nm=sum(len(v) for _,v in M)
i=a.index('<h2>Testis: the 63 genes with reads on their span and no model</h2>'); j=a.index('</table>',i); h=a.index('</tr>',i)+5
e('a',a[i:j],a[i:h].replace('the 63 genes',f'the {nm} genes')+''.join(f"<tr><td class='r num'>{len(v)}</td><td style='white-space:normal'>{WHY.get(k,'removed by rule: '+k)}</td><td style='white-space:normal' class='muted'>{', '.join(v)}</td></tr>" for k,v in M))
x('a','The Soto table comes from the genome','behind FLAIR and StringTie in every column.','On HG002 FLAIR and StringTie find more of the genes than Rustle in every column.')
e('a','Cost of rules off in testis: 411,223 transcripts against 164,629; of the 246,594 extra, 99.6 % are single-exon and about 75 % have',f'Cost of rules off in testis: {n0(offn)} transcripts against {n0(dfn)}; the {n0(offn-dfn)} extra are all single-exon, and about 80 % have')
e('a','two single-exon models with the rules off, one on the opposite strand.','one single-exon model with the rules off, on the opposite strand; in HG002 it has one with the rules off, from two reads whose primary alignments lie elsewhere.')
e('a','HG002: Rustle has one single-exon model of 10 kbp and FLAIR two of 1.2 and 2.7 kbp, all on the minus strand; StringTie and IsoQuant have none. Testis: no Rustle model at defaults, one of 15.5 kbp on the plus strand with the rules off.','HG002: FLAIR has two single-exon models of 1.2 and 2.7 kbp on the minus strand; Rustle, StringTie and IsoQuant have none. Testis: Rustle has one of 2.5 kbp on the plus strand, with the rules on or off.')
os.makedirs(OUT,exist_ok=True); open(OUT+'/default22.js','w').write('// Rustle rescored with its default of 22 December 2026 (A119b, HG002). found: Soto genes; families: Compara and hand-picked families. Built by pages/soto/build in the Rustle repository\nwindow.DEFAULT22={found:'+json.dumps(L,separators=(',',':'))+',families:'+json.dumps({k:v for k,v in Q.items() if k!='solo'},separators=(',',':'))+'};\n')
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
e('m',"<h1>Same picture on every family set: Rustle's junctions are more precise than StringTie's and FLAIR's; single-exon copies are its weak spot</h1>","<h1>Rustle finds single-exon copies such as RAB6C and RAB6D, and its junctions are more precise than StringTie's and FLAIR's</h1>")
h=re.search(r'<div class="figs">\n<div><b>337 families.*?</div>\n</div>',m,re.S)[0]
e('m',h.split('\n')[1],f'<div><b>{got("with")} of {len(RQ)}</b><span>family genes with 3 or more reads over half of the gene that Rustle finds; FLAIR {got("FLAIR_paralogs")}, StringTie {got("StringTie")} (Compara, hand-picked and Soto families)</span></div>')
e('m',h.split('\n')[2],f'<div><b>{al[5]:.2f} v 0.49 · 0.25</b><span>junction precision, all families, switches on: Rustle v StringTie · FLAIR (IsoQuant 0.57, on far fewer copies)</span></div>')
e('m',h.split('\n')[3],'<div><b>33 of 55</b><span>single-exon family copies Rustle models, of those that any tool models; StringTie 22, FLAIR 43</span></div>')
e('m','<h2>Why StringTie leads on copies overall but trails on correct transcripts</h2>','<h2>Reaching a copy is not the same as getting it right</h2>')
x('m','The two results measure different things.','On the same sample, StringTie reaches more genes and Rustle gets more transcripts exactly right.</p>','On the same sample StringTie reaches more family copies and misses fewer RefSeq genes, while Rustle gets more transcripts exactly right.</p>')
R=[('<tr><td>Family copies with any spliced transcript, of 897</td><td>772</td><td>740</td><td class="best">835</td></tr>','<tr><td>Family copies with any spliced transcript, of '+f'{al[0]}</td><td>{al[4]}</td><td>{al[1]}</td>'+'<td class="best">835</td></tr>'),
('<tr><td>Genes with no known paralog, same test, of 16,326</td>','<tr><td>Genes with no known paralog, same test, of '+n0(nop[0])+'</td>'),
('<td>15,079</td><td>15,067</td><td class="best">15,637</td></tr>',f'<td>{n0(nop[2][0])}</td><td>{n0(nop[1][0])}</td>'+'<td class="best">15,637</td></tr>'),
('<tr><td>RefSeq introns found, whole sample</td><td>n/a</td><td>59.3%</td><td class="best">63.5%</td></tr>','<tr><td>RefSeq introns found, whole sample</td>'+''.join(f'<td>{gf(k,r"Intron level: +([0-9.]+)")}%</td>' for k in ('default','primary'))+'<td class="best">63.5%</td></tr>'),
('<tr><td>RefSeq loci missed, whole sample (lower is better)</td><td>n/a</td><td>46.9%</td><td class="best">39.8%</td></tr>','<tr><td>RefSeq loci missed, whole sample (lower is better)</td>'+''.join(f'<td>{gf(k,r"Missed loci: .*?([0-9.]+)%")}%</td>' for k in ('default','primary'))+'<td class="best">39.8%</td></tr>'),
('<tr><td>RefSeq transcripts found exactly, whole sample</td><td class="best">36,173</td><td>36,146</td><td>31,781</td></tr>','<tr><td>RefSeq transcripts found exactly, whole sample</td><td class="best">'+n0(gf('default',r'Matching transcripts: +([0-9]+)'))+'</td><td>'+n0(gf('primary',r'Matching transcripts: +([0-9]+)'))+'</td><td>32,006</td></tr>'),
("<tr><td>Share of the tool's transcripts that match, whole sample</td><td>0.234</td><td class=\"best\">0.235</td><td>0.150</td></tr>","<tr><td>Share of the tool's transcripts that match, whole sample</td>"+'<td>{:.3f}</td><td class="best">{:.3f}</td>'.format(*(float(gf(k,r'Transcript level: +[0-9.]+ +[|] +([0-9.]+)'))/100 for k in ('default','primary')))+"<td>0.128</td></tr>"),
('<tr><td>RefSeq transcripts found exactly, Y-ampliconic genes, of 93</td>','<tr><td>RefSeq transcripts found exactly, Y-ampliconic genes, of 93</td>'),
('<td class="best">34</td><td>28</td><td>28</td></tr>','<td class="best">{}</td><td>{}</td><td>{}</td></tr>'.format(*yag))]
for o,n in R: e('m',o,n)
e('m','so a copy that only StringTie reaches is counted as expressed even if that model is wrong. In 27 families Rustle default has no model and StringTie has one or more (31 copies); in 9 of those families none of StringTie\'s junctions sits on an annotated exon boundary.','so a copy that only one tool reaches counts as expressed even if that model is wrong, and a tool that adds models lowers every other tool\'s share. The count at the top of the page, '+f'{got("with")} of {len(RQ)}'+', rests on the reads instead and does not have this problem. In '+'{} families Rustle has no model and StringTie has one or more ({} copies, and in {}'.format(*SO[0])+' of those families none of StringTie\'s junctions sits on an annotated exon boundary); in '+'{} families it is the other way round ({} copies, and in {}'.format(*SO[1])+' of those none of Rustle\'s).')
e('m','Copy counts for Rustle default are from the 18 Dec run, RefSeq counts from the 10 Dec run. n/a = not reported on the accuracy page for that run.','RefSeq rows: gffcompare on all transcripts, so they differ slightly from the accuracy page.')
e('m','<h2>Single-exon copies: Rustle finds the fewest</h2>','<h2>Single-exon copies: Rustle models 33 of 55</h2>')
e('m','298 family copies are annotated with one exon; 53 are modeled by some tool.','298 family copies are annotated with one exon; 55 are modeled by some tool.')
e('m','<h2>Why Rustle misses 44 of them</h2>','<h2>Why Rustle misses 22 of them</h2>')
p=re.search(r'<p style="font-size:15px;color:var\(--soft\)">Shadow rule:.*?</p>',m)[0]
e('m',p,'<p style="font-size:15px;color:var(--soft)">Overlap rule: a single-exon model is removed when it overlaps an exon of any spliced model, either strand.</p>')
e('m','<h2>Family by family, all 337</h2>','<h2>Family by family, all 336</h2>')
e('m','The copy order is not: StringTie reaches the most copies in three of six panels (all families in both runs, hand-picked with primary alignments) and ties FLAIR on the random 10 with primary alignments. With switches on, FLAIR is first on the random 10 and Rustle is first on the hand-picked set (109 v FLAIR 108 and StringTie 107; TSPY array: 9 → 23 copies). IsoQuant passes Rustle on the random 10 with primary alignments.','StringTie reaches the most copies over all families in both runs and on the hand-picked set with primary alignments, and ties FLAIR on the random 10 with primary alignments. With switches on, FLAIR is first on the random 10 and Rustle on the hand-picked set.')
e('m','(419; 337 with an expressed copy)','(419; 336 with an expressed copy)')
e('m','Switches on: Rustle default (18 Dec: every primary + alignments within 3 ms)','Switches on: Rustle default')
e('m','Rustle <code>--seed-pool primary</code> (10 Dec)','Rustle <code>--seed-pool primary</code>')
# ---- text cut to the minimum, 22 December 2026 (defaults are described on the Pipeline steps tab only). No number, table or script changed.
# Soto tab
x('a',' Green = the assembly covers','amber = no model.'); x('a',' lncRNAs come from the whole Soto table','(80_fams.bed has none).'); x('a',' (not the default)',')')
x('a',' Of the 352 family genes with a model','five Rustle runs together 296.')
x('a',' No assembler has a model in HG002, as there','are no reads.')
x('a','Cause from the per-gene accounting of row 2493','run of 18 December). ')
x('a',"; a gene with few reads cannot be assembled",'to v2.0 by gene id.','.')
# HGNC / Compara tab
x('a','Both are core reference resources of human genomics','Ensembl release 116). '); x('a','<p>HGNC is the committee that assigns','relied on both.</p>\n')
x('a','<p>HGNC, the HUGO Gene Nomenclature Committee','OMIM and journals.</p>\n'); x('a',' In the curators\' words, genes are placed','specialist advisors.')
x('a',' The groups are arranged in a hierarchy','Globin family).')
x('a','<p>Compara is the comparative genomics part','citations in Europe PMC.</p>\n'); x('a','<li>Take the canonical protein','(M-Coffee or MAFFT).</li>\n')
x('a','Where the two differ, the cause is visible in the records. ','records. ')
x('a',' Compara splits old or large families','the stricter of the two.')
x('a','A trustworthy family resource must also keep','unrelated genes apart. ')
x('a','<p>A pseudogene has no working protein','of that gene, its parent.</p>\n'); x('a','<p>HGNC then names the pseudogene','names','<p>HGNC names')
x('a','The retrieved records are consistent with this. ','with this. ')
x('a'," Compara's protein trees hold only genes with a protein",'appear in HGNC alone.')
x('a',' Two genes in "Long independently transcribed','serve as family truth.'); x('a',' lncRNAs mostly lack a conserved structure model','outside the pipeline.')
x('a','. This shows the databases behave correctly','It is not',': not'); x('a',' GOLGA8A, for example, is also in','as homology truth.')
x('a','<li>Compara paralogues cover protein-coding genes','copies are absent.</li>\n'); x('a',' The pseudogene-to-parent sequence match','recomputed here.')
# Multicopy tab
x('m','Axes as on the <a','precision across','Precision across'); x('m',' The measures are not the same as there: sensitivity here','sensitivity here',' Sensitivity here')
x('m','Copies another tool models and Rustle does not, all families, Rustle default.','default.','Copies another tool models and Rustle does not, all families.')
x('m',' Modeled copy = the tool has a spliced transcript','Expressed = modeled by any run.')
x('m',' Hand-picked = the regex sets used since October','both shown).'); x('m','; prediction and its check in','NOTE.md</code>')
# identity tab
x('a',' StringTie and FLAIR with <code>--allow_paralogs</code> come close','falls off on copies.')
x('a','Rustle of 10 Dec 2026: primary only, and default seeding (every primary + alignments',"read's best).","Rustle: primary only, and its default, where tied reads also seed.")
e('a','<b>+21</b><span>copies Rustle adds at ≥ 99.5 % when reads tied within 3 ms also seed (151 → 172 of 185)</span>',f'<b>+{int(top[2][0])-int(top[1][0])}</b><span>copies Rustle adds at ≥ 99.5 % when tied reads also seed ({top[1][0]} → {top[2][0]} of {top[0]})</span>')
e('a','<b>169 of 185</b>',f'<b>{top[3][0]} of {top[0]}</b>'); e('a','<b>0.66 · 0.60 · 0.34</b>','<b>'+' · '.join(top[i][1] for i in (2,3,5))+'</b>')
e('a','adding the tied reads lifts Rustle by +21 copies, to the most copies of any run, with the most precise junctions among the runs that reach nine in ten copies.',f'adding the tied reads lifts Rustle by {int(top[2][0])-int(top[1][0])} copies, to {top[2][0]} of {top[0]}; StringTie models {top[3][0]} and FLAIR with <code>--allow_paralogs</code> {top[5][0]}.')
x('a',' Switched-on runs are shown','as they come out.')
# nucmer tab
x('a',' The genome is synthetic and seeded','not invented.'); x('a','<p>The faint main diagonal is every base','<code>--maxmatch</code>.</p>')
x('a',' The diagonal may drift by up to','insertion or deletion.'); x('a',' Lone anchors are chance matches','old repeats.')
x('a',' The result goes to a <code>.delta</code> file','(table below).'); x('a',' In a real genome they are counted in millions','the plot drowns.')
x('a',' <code>mummerplot</code> draws forward hits','hits blue.'); x('a',' SEDEF and WGAC also handle repeat masking','are built from.')
# ---- tab "What a Soto family is" (row 2619), first and open by default; text and drawing in families.html, numbers in tables/family_meaning.json
import families
e('a','<body>\n','<body data-tab="fam">\n'); e('a','<button id="t0" aria-pressed="true">','<button id="tf" aria-pressed="true">What a Soto family is</button><button id="t0" aria-pressed="false">')
e('a',"['', 'db', 'mc', 'id', 'nm'][i]","['fam', '', 'db', 'mc', 'id', 'nm'][i]")
e('a','<div id="dbtab">\n',families.fragment()+'<div id="dbtab">\n')
e('a','Further tabs check','A first tab compares what a Soto family is with a protein family. Further tabs check')
for w,o,n in E:
    assert a.count(o)==1,(a.count(o),o[:90]); a=a.replace(o,n)
open(OUT+'/index.html','w').write(a); print('edits',len(E),'index.html',len(a.encode()),'bytes')
