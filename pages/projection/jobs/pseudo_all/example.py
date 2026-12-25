"""example.py GENE OUT.json : human model (longest coding transcript) and its Rustle copies that meet an NCBI pseudogene, per ape (row 2625)"""
import json,re,sys
from collections import defaultdict
import pysam
gene,out=sys.argv[1:];I='/anvme/workspace/v138da13-rustle/r2620_projection/in/'
at=lambda s:dict(x.split('=',1) for x in s.rstrip(';\n').split(';') if '=' in x);COMP=str.maketrans('ACGTN','TGCAN')
def models(p):
    par,P,g={},defaultdict(lambda:defaultdict(list)),{}
    for l in open(p):
        if l[0]=='#' or f'gene_name={gene};' not in l+';':continue
        f=l.rstrip('\n').split('\t');a=at(f[8])
        if f[2]=='gene':g[a['ID']]=(f[0],f[6],a)
        elif f[2]=='transcript':par[a['ID']]=a['Parent']
        elif f[2] in('exon','CDS'):P[a['Parent']][f[2]].append((int(f[3]),int(f[4])))
    return g,par,P
def rep(fa,c,s,p):
    F=pysam.FastaFile(fa);r=lambda x:x.translate(COMP)[::-1] if s=='-' else x
    e,cd=sorted(p['exon']),sorted(p['CDS']);d=r(''.join(F.fetch(c,a-1,b) for a,b in cd).upper())
    stop=next((i//3+1 for i in range(0,len(d)-2,3) if d[i:i+3] in('TAA','TAG','TGA')),0)
    pos=[q for a,b in cd for q in range(a,b+1)];pos=pos[::-1] if s=='-' else pos
    site=[r((F.fetch(c,a[1],a[1]+2)+F.fetch(c,b[0]-3,b[0]-1)).upper()) for a,b in zip(e,e[1:])]
    return dict(place=[c,e[0][0],e[-1][1],s],exons=e,cds=cd,len=len(d),stop=stop,stop_pos=pos[3*stop-2] if stop else 0,sites=site[::-1] if s=='-' else site)
g,par,P=models(I+'human.gff3');gi=next(iter(g));t=max((t for t in par if P[t]['CDS']),key=lambda t:(sum(b-a+1 for a,b in P[t]['CDS']),t))
R=[dict(sp='Human',ncbi=gene,id=None,**rep(I+'human.fa',*g[gi][:2],P[t]))]
for T in('PTR','GGO','PAB'):
    g2,par2,P2=models(f'runs/{T}.rustle.gff3')
    for l in open(f'runs/{T}.rustle_only.Rustle.copies.tsv'):
        f=l.rstrip('\n').split('\t')
        if f[1]!=gene or f[9]!='pseudogene':continue
        i=next(i for i,(c,s,a) in g2.items() if c==f[2] and s==f[3] and a.get('extra_copy_number','0')!='0' and min(e[0] for x,p in par2.items() if p==i for e in P2[x]['exon'])==int(f[4]))
        x=next(x for x,p in par2.items() if p==i and x.startswith(t))
        R.append(dict(sp=T,ncbi=f[10],id=round(float(f[6]),3),**rep(I+T+'.fa',*g2[i][:2],P2[x])))
json.dump(dict(gene=gene,tx=t,rows=R),open(out,'w'),separators=(',',':'))
print(gene,t)
for r in R:print({k:v for k,v in r.items() if k not in('exons','cds')},len(r['exons']),len(r['cds']))
