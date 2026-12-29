#!/usr/bin/env python3
"""l.py : row 2662, parts L and M1 from row 1785's tables, M2 from the simulated reads of row 2601 -> lm.json"""
import bisect, collections, csv, json, sys, glob
W='/anvme/workspace/v138da13-rustle'; R=f'{W}/pages_runs_2026-12-29b/rest/fam'
B=[('<0',-9**9,-1),('0',0,0),('1-5',1,5),('6-9',6,9),('10-20',10,20),('21-50',21,50),('51-200',51,200),('>200',201,9**9)]
bn=lambda x:next(n for n,a,b in B if a<=x<=b)
def reads(t):
    for d in csv.DictReader(open(f'{W}/r1785_truth_repair/{t}/reads.tsv'),delimiter='\t'):
        L=[]
        for x in d['loci'].split(';'):
            i,c,p,s,a=x.split(':'); p,q=p.split('-'); L.append((c,int(p),int(q),s,int(a[2:])))
        if int(d['picks'].split(';')[0].split('=')[1])>=len(L): continue   # 3 reads: the primary is not among the 12 places kept
        yield d,L,int(d['picks'].split(';')[0].split('=')[1]),{int(i) for i in d['origin_loci'].split(',') if i}
out={'L':{},'M1':{},'M2':{}}
for t in ('hg','kb'):
    c=collections.defaultdict(lambda:[0,0])
    for d,L,p,o in reads(t):
        if d['status']!='decidable': continue
        k='one place' if len(L)==1 else bn(L[p][4]-max(l[4] for i,l in enumerate(L) if i!=p)); c[k][0]+=1; c[k][1]+=p in o
    out['L'][t]={k:c[k] for k in ['one place']+[b[0] for b in B]}
class Fam:
    def __init__(s,run,table):
        s.f=collections.defaultdict(list); s.l=collections.defaultdict(list); s.n=collections.Counter(); seen={}
        for d in csv.DictReader(open(f'{R}/{run}/base/{table}'),delimiter='\t'):
            a,b=(int(d['locus_start']),int(d['locus_end'])) if (d['locus_start'] or 'NA')!='NA' else (int(d['start']),int(d['end']))
            s.f[d['chrom']].append((min(a,int(d['start'])),max(b,int(d['end'])),d['strand'],d['family_id'],[tuple(map(int,x.split('-'))) for x in d['exons'].split(',')])); s.n[d['family_id']]+=1
        g={}
        for l in open(f'{R}/{run}/base/x.families.gtf'):
            f=l.split('\t',8)
            if len(f)>8 and f[2]=='exon':
                k=f[8].split('gene_id "')[1].split('"')[0]; x=g.get(k); a,b=int(f[3])-1,int(f[4]); g[k]=(f[0],min(a,x[1]),max(b,x[2]),f[6],x[4]|{(a,b)}) if x else (f[0],a,b,f[6],{(a,b)})
        for c,a,b,st,e in g.values(): s.l[c].append((a,b,st,None,list(e)))
        for D in (s.f,s.l):
            for c in D: D[c].sort(key=lambda x:x[:3])
        s.N=sum(s.n.values())
        s.w={id(D):{c:max(x[1]-x[0] for x in D[c]) for c in D} for D in (s.f,s.l)}
    def hits(s,D,c,a,b,st):
        v=D.get(c,[]); i=bisect.bisect_left(v,(b,)); lo=bisect.bisect_left(v,(a-s.w[id(D)].get(c,0),))
        return [x for x in v[lo:i] if x[1]>a and (st is None or x[2] in (st,'.')) and any(p<b+(20 if st is None else 0) and q>a-(20 if st is None else 0) for p,q in x[4])]
    def fam(s,c,a,b,st):   # family of the member with the largest overlap; None = locus without family; '' = no locus
        h=s.hits(s.f,c,a,b,st)
        if h: return max(h,key=lambda x:(min(x[1],b)-max(x[0],a))/(max(x[1],b)-min(x[0],a)))[3]
        return None if s.hits(s.l,c,a,b,st) else ''
def judge(F,pf,x,c):
    q=F.fam(*x); c['same' if q==pf else 'other family' if q else 'single locus' if q is None else 'no locus']+=1
    c['chance']+=(F.n[pf]-1)/(F.N-1)
for tab in ('x.fam.copies.mingled.tsv','x.fam.copies.tsv'):
    F=Fam('hg',tab); c=collections.Counter(); w=collections.Counter(); fams=collections.defaultdict(collections.Counter)
    for d,L,p,o in reads('hg'):
        pf=F.fam(*L[p][:4])
        if not pf or len(L)<2: continue
        i=max((i for i in range(len(L)) if i!=p),key=lambda i:L[i][4])
        if L[p][4]-L[i][4]<=10 and L[i][4]>=L[p][4]-10: judge(F,pf,L[i][:4],c); judge(F,pf,L[i][:4],fams[pf])
        if d['status']=='decidable' and p not in o: judge(F,pf,L[min(o)][:4],w)
    out['M1'][tab]={'rival':dict(c),'families':len(fams),'share_per_family':sorted(round(v['same']/max(1,v['same']+v['other family']+v['single locus']),3) for v in fams.values()),'true_when_wrong':dict(w)}
    F=Fam('a1',tab); r={}
    for s in 'BH':
        c=collections.Counter(); ri=collections.Counter(); fm=set()
        for l in open(f'{W}/psv_as_2026-12-22/run/tops/splice_hq.0.005.tsv'):
            f=l.rstrip('\n').split('\t')
            if f[1]!=s or f[2]=='NA' or not f[4]: continue
            P=f[4].split(':'); pf=F.fam(P[0],int(P[1])-1,int(P[1]),None); O=[x.split(':') for x in f[5].split(';') if x]
            if pf and O and int(f[2])-int(O[0][0])<=10: q=O[0]; judge(F,pf,(q[2],int(q[3])-1,int(q[3]),None),ri)
            if f[3]=='1' or not pf: continue
            t=[x for x in O if x[1]=='1']
            if not t: c['true place not among the five best']+=1; continue
            fm.add(pf); judge(F,pf,(t[0][2],int(t[0][3])-1,int(t[0][3]),None),c)
        r[s]={'true_when_wrong':dict(c),'families':len(fm),'rival':dict(ri)}
    out['M2'][tab]=r
json.dump(out,open('lm2.json','w'),indent=1); print(json.dumps(out,indent=None)[:6000])
