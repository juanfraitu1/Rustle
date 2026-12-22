# the "What each assembly recovers" cells (covered >= half of exon bases / touched / none of the genes with >= 5 reads): recalc.py SAMPLE=LABEL=GTF ...  (SAMPLE a119b | hg002)
import json,collections,sys,os
from multiprocessing import Pool
J=os.path.dirname(os.path.abspath(__file__))+'/../tables/truth/'
R=[]
def merge(iv):
    o=[]
    for s,e in sorted(iv):
        if o and s<=o[-1][1]: o[-1][1]=max(o[-1][1],e)
        else: o.append([s,e])
    return o
ex={}
for pre in('f80','lnc'):
    for l in open(J+pre+'.exons.m.bed'):
        c,s,e,g=l.rstrip('\n').split('\t')[:4]; ex.setdefault((pre,g),[]).append((c,int(s),int(e)))
bins=collections.defaultdict(list)
for k,v in ex.items():
    for c,s,e in v:
        for b in range(s>>14,(e>>14)+1): bins[c,b].append((s,e,k))
P=json.load(open(J+'partial.json'))
G=[('full',[('f80',g) for g in P if not P[g]['partial']]),('partial',[('f80',g) for g in P if P[g]['partial']]),('lnc',[k for k in ex if k[0]=='lnc'])]
RD={s:dict(l.split() for l in open(J+s+'.reads.tsv')) for s in('a119b','hg002')}
def one(r):
    cov=collections.defaultdict(set); n=0
    for l in open(r[2]):
        if l[0]=='#': continue
        f=l.split('\t',5)
        if f[2]=='transcript': n+=1
        if f[2]!='exon': continue
        a,b=int(f[3])-1,int(f[4])
        for i in range(a>>14,(b>>14)+1):
            for s,e,k in bins.get((f[0],i),()):
                if s<b and e>a: cov[k].add((max(s,a),min(e,b)))
    out=[]
    for _,gs in G:
        e=[k for k in gs if int(RD[r[0]].get(k[1],0))>=5]; fr=[sum(y-x for x,y in merge(cov[k]))/sum(y-x for x,y in merge([(s,t) for _,s,t in ex[k]])) if k in cov else 0 for k in e]
        out.append((sum(x>=.5 for x in fr),sum(0<x<.5 for x in fr),len(e)))
    return r,n,out
if __name__=='__main__':
    for r,n,o in Pool(8).imap(one,R+[tuple(a.split('=')) for a in sys.argv[1:]]): print(r[0],r[1],n,*('%d + %d of %d'%x for x in o),sep='\t')
