"""effect.py LABEL PREFIX REFSEQ.gtf.gz : what the two family steps add. final.gtf: transcripts tagged rescued "family"; copies.gtf: transcripts absent from PREFIX.gtf.
exact = every intron of a RefSeq transcript, same strand; on a gene = >= half of the model's exon bases in one annotated gene's exons, same strand;
gene new = no other model of the file has >= half of ITS exon bases on that gene"""
import gzip,re,sys
from collections import defaultdict
lab,P,ref=sys.argv[1:]
gid=lambda a,t:(re.search(r'(?:gene_name|gene_id|gene) "([^"]+)"',a) or [0,t])[1]
def load(p):
    T={};ex=defaultdict(list)
    for l in (gzip.open(p,'rt') if p.endswith('gz') else open(p)):
        if l[0]=='#':continue
        f=l.rstrip('\n').split('\t')
        if f[2]=='exon':
            t=re.search(r'transcript_id "([^"]+)"',f[8])[1];ex[t].append((int(f[3]),int(f[4])))
            if t not in T:T[t]=[f[0],f[6],gid(f[8],t),False]
        elif f[2]=='transcript':
            t=re.search(r'transcript_id "([^"]+)"',f[8])[1];T[t]=[f[0],f[6],gid(f[8],t),'rescued "family"' in f[8]]
    return {t:(*v,sorted(ex[t])) for t,v in T.items() if ex[t]}
chain=lambda e:tuple((e[i][1],e[i+1][0]) for i in range(len(e)-1))
R=load(ref);K={(c,s,chain(e)) for c,s,g,_,e in R.values() if len(e)>1};G=defaultdict(list)
for c,s,g,_,e in R.values():G[g,c,s]+=e
bins=defaultdict(list);U={}
for k,v in G.items():
    m=[]
    for a,b in sorted(v):
        if m and a<=m[-1][1]+1:m[-1][1]=max(m[-1][1],b)
        else:m.append([a,b])
    U[k]=m
    for x in range(m[0][0]>>16,(m[-1][1]>>16)+1):bins[k[1],k[2],x].append(k)
def gene(c,s,e):
    L=sum(b-a+1 for a,b in e);best=(0,None)
    for k in {k for x in range(e[0][0]>>16,(e[-1][1]>>16)+1) for k in bins.get((c,s,x),())}:
        o=sum(max(0,min(b,y)-max(a,x)+1) for a,b in e for x,y in U[k]);best=max(best,(o,k),key=lambda z:z[0])
    return best[1] if 2*best[0]>=L else None
def report(name,base,add):
    bk={(c,s,chain(e)) for c,s,g,_,e in base if len(e)>1};bg={gene(c,s,e) for c,s,g,_,e in base}-{None}
    sp=[x for x in add if len(x[4])>1];one=[x for x in add if len(x[4])==1]
    hit={(c,s,chain(e)) for c,s,g,_,e in sp}&K;g=[gene(c,s,e) for c,s,_,_,e in add];new={x for x in g if x}-bg
    bs=[x for x in base if len(x[4])>1];print(lab,name,f'base {len(base)} models, spliced exact {sum((c,s,chain(e)) in K for c,s,_,_,e in bs)}/{len(bs)} = {sum((c,s,chain(e)) in K for c,s,_,_,e in bs)/len(bs):.3f}, genes {len(bg)}',f'| added {len(add)} ({len(sp)} spliced, {len(one)} single-exon): exact {len(hit)} = {len(hit)/max(1,len(sp)):.3f}, of them new chains {len(hit-bk)}; on a gene {sum(x is not None for x in g)}; genes that had none {len(new)}',sep='\t')
    return new
F=load(P+'.final.gtf');n1=report('final',[v for v in F.values() if not v[3]],[v for v in F.values() if v[3]]);A=load(P+'.gtf');C=load(P+'.copies.gtf')
n2=report('copies',list(A.values()),[v for t,v in C.items() if t not in A]);print(lab,'examples final',sorted(k[0] for k in n1)[:25]);print(lab,'examples copies',sorted(k[0] for k in n2)[:25])
