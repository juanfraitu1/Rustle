#!/usr/bin/env python3
"""quant_build.py OUT.html: the Quantification tab (row 2607) from ../tables/quant/*.json and *.nomt.loci.tsv (jobs/quant) and src/quant.html. build.py runs this and writes the tab bar."""
import json, csv, math, collections, os, sys
H=os.path.dirname(os.path.abspath(__file__)); J=H+'/../tables/quant'; SP=[('human','Human','HSA'),('gorilla','Gorilla','GGO'),('chimp','Chimpanzee','PTR'),('bonobo','Bonobo','PPA'),('bornean','Bornean orangutan','PPY'),('sumatran','Sumatran orangutan','PAB')]
TOOLS=['Rustle','StringTie','FLAIR','IsoQuant'];   # user 2026-12-22: one Rustle, with the counted amounts (what final.gtf carries since 27a25806)
def one(d): d=dict(d); d['Rustle']=d.pop('Rustle counted'); return d
r3=lambda x:None if x is None else round(x,4)
def pack(m): return dict(n=m['n'],q=m['quantified'],w=m['within20'],r=m['within20rel'],x=m['within2x'],scc=r3(m['SCC']),mrd=r3(m['MRD']),nr=r3(m['NRMSE']),k=r3(m['scale']))
D={}
for key,name,t in SP:
    d={}
    for v,sfx in (('all',''),('nomt','.nomt')):
        o=json.load(open(f'{J}/{t}{sfx}.json')); d[v]=dict(loci=o['loci'],tx=o['spliced'],similar=o['similar'],mito=r3(o['mito_share']),
            **{s:{n:dict(L=pack(R['locus']),T=pack(R['transcript']),mis=r3(R['misplaced']),by={b:[R['by'][b]['n'],R['by'][b]['within20'],R['by'][b]['within2x'],R['by'][b]['quantified'],r3(R['by'][b]['sum_est']/R['by'][b]['sum_true'])] for b in R['by']}) for n,R in one(o['settings'][s]).items()} for s in 'PM'})
    B={n:collections.Counter() for n in TOOLS}; bn=lambda x:-1 if x<=0 else min(49,int(math.log10(max(x,1))*10))
    for r in csv.DictReader(open(f'{J}/{t}.nomt.loci.tsv'),delimiter='\t'):
        for n in TOOLS: B[n][bn(float(r['true'])),bn(float(r[('Rustle counted' if n=='Rustle' else n)+'.P']))]+=1
    d['grid']={n:[x for (a,b),c in sorted(B[n].items()) for x in (a,b,c)] for n in TOOLS}; D[key]=d
W=json.load(open(J+'/wtc.json')); W={k:one(v) for k,v in W.items()}
# registered claims, printed for the text
# the typed counts of species in src/quant.html ("Tests set before the runs"): primary alignments, without mitochondrial genes
_X=[json.load(open(f'{J}/{t}.nomt.json'))['settings']['P'] for t in ('HSA','GGO','PTR','PPA','PPY','PAB')]; _T=('StringTie','FLAIR','IsoQuant'); _r='Rustle counted'
assert [[sum(x[_r][k]['quantified']>=.99*x[t][k]['quantified'] for x in _X) for t in _T] for k in ('transcript','locus')]==[[4,6,6],[0,3,5]]
assert [sum(all(x[_r]['locus']['within20']>=x[t]['locus']['within20'] for t in _T) for x in _X),sum(all(x[_r]['misplaced']<=x[t]['misplaced'] for t in _T) for x in _X)]==[5,6]
for v in ('all','nomt'):
    for lev,l in (('loci','L'),('transcripts','T')):
        print(v,lev,'Rustle >= each other tool - 1 %:',{o:sum(D[k][v]['P']['Rustle'][l]['q']>=.99*D[k][v]['P'][o][l]['q'] for k in D) for o in TOOLS[1:]},'most quantified:',collections.Counter(max((D[k][v]['P'][n][l]['q'],n) for n in TOOLS)[1] for k in D))
        for s in 'PM':
            print('   ',s,'best within 20 %',collections.Counter(max((D[k][v][s][n][l]['w'],n) for n in TOOLS)[1] for k in D),'best relative',collections.Counter(max((D[k][v][s][n][l]['r'],n) for n in TOOLS)[1] for k in D),'best SCC',collections.Counter(max((D[k][v][s][n][l]['scc'],n) for n in TOOLS)[1] for k in D),'lowest MRD',collections.Counter(min((D[k][v][s][n][l]['mrd'],n) for n in TOOLS)[1] for k in D))
    for s in 'PM': print('  misplaced least',v,s,[min((D[k][v][s][n]['mis'],n) for n in TOOLS) for k in D]); print('  similar within 2x best',v,s,collections.Counter(max((D[k][v][s][n]['by']['similar'][2],n) for n in TOOLS)[1] for k in D))
h=open(H+'/src/quant.html').read(); open(sys.argv[1],'w').write(h.replace('/*D*/',json.dumps(D,separators=(',',':'))).replace('/*W*/',json.dumps(W,separators=(',',':'))))
