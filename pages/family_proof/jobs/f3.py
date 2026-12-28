#!/usr/bin/env python3
"""f3.py : 20 families of A119b's table drawn with seed 2662; annotated names and Ensembl's verdict added afterwards -> f3.json"""
import csv,collections,json,random,itertools
from mini import gene,ens,par,RUN
fam=collections.OrderedDict()
for d in csv.DictReader(open(RUN+'.fam.copies.tsv'),delimiter='\t'): fam.setdefault(d['family_id'],[]).append(d)
ann={}
def a(d):
    k=(d['chrom'],d['exons'],d['strand'])
    if k not in ann:
        m=gene(d['chrom'],d['strand'],[tuple(map(int,x.split('-'))) for x in d['exons'].split(',')]); ann[k]=(m[1],m[2],m[3]) if m else None
    return ann[k]
def pairs(v):
    r=collections.Counter()
    for x,y in itertools.combinations({m[0] for m in map(a,v) if m and m[2]=='protein_coding'},2):
        X,Y=ens.get(x,set()),ens.get(y,set())
        if not X or not Y or not (X|Y)<=set(par): r['not in Ensembl']+=1
        elif X&Y or any(q in par[p] or p in par[q] for p in X for q in Y): r['related']+=1
        else: r['not related']+=1
    return r
ids=random.Random(2662).sample(sorted(fam),20); out=[]
for f in sorted(ids,key=lambda f:-len(fam[f])):
    v=fam[f]; n=collections.Counter(m[1] if m else None for m in map(a,v)); out.append({'id':f,'n':len(v),'chrom':sorted({d['chrom'] for d in v}),'exons':sorted({int(d['n_exon']) for d in v}),'names':[[k,c] for k,c in n.most_common()],'pairs':dict(pairs(v)),'ident':max(float(d['max_family_identity']) for d in v)})
S=collections.Counter(min(len(v),6) for v in fam.values()); T=collections.Counter(); W=0
for f,v in fam.items():
    p=pairs(v); T.update(p); k=p['related']+p['not related']; 
    if k: W+=1; T['families with a judged pair']+=1; T['families without a wrong pair']+=p['not related']==0
json.dump({'sample':out,'sizes':S,'all':T,'families':len(fam),'members':sum(map(len,fam.values()))},open('f3.json','w'),indent=1)
for o in out: print(o['id'],o['n'],o['chrom'],o['exons'][:4],o['names'][:9],o['pairs'],o['ident'])
print(S,dict(T))
