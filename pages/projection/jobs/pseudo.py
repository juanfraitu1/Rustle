"""pseudo.py T tool=gff ...: every extra copy written in copies mode, and the NCBI gene (symbol, type) sharing most bases with its exons on that strand"""
import os, re, sys
from collections import defaultdict
D=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); T=sys.argv[1]
at=lambda s: dict(x.split('=',1) for x in s.rstrip(';\n').split(';') if '=' in x)
name={b:a for t,a,_,b in (l.rstrip('\n').split('\t') for l in open(f'{D}/in/contigs.tsv')) if t==T and b!='-'}
truth=f'{os.environ["APE_GENOMES"]}/{T}/{T}_genomic.gff' if T!='GGO' else os.path.expanduser('~/data/denovo_eval/GGO_genomic.gff')
G=defaultdict(list)
for l in open(truth):
    if l[0]=='#': continue
    f=l.rstrip('\n').split('\t')
    if f[2] in ('gene','pseudogene') and f[0] in name: a=at(f[8]); G[name[f[0]],f[6]].append((int(f[3]),int(f[4]),a.get('gene',a.get('Name')),a.get('gene_biotype'),a.get('description','')))
for arg in sys.argv[2:]:
    tool,p=arg.split('=',1); g={}; ex=defaultdict(set); par={}
    for l in open(p):
        if l[0]=='#': continue
        f=l.rstrip('\n').split('\t'); a=at(f[8])
        if f[2]=='gene': g[a['ID']]=(f[0],f[6],int(f[3]),int(f[4]),a)
        elif f[2]=='transcript': par[a['ID']]=a['Parent']
        elif f[2]=='exon': ex[par.get(a['Parent'])].add((int(f[3]),int(f[4])))
    for i,(c,s,x,y,a) in sorted(g.items(), key=lambda k:(k[1][4]['Name'],k[0])):
        ov=[(sum(max(0,min(q,v)-max(p_,u)+1) for p_,q in ex[i]),n,b,d) for u,v,n,b,d in G[c,s] if u<=y and x<=v]; ov=max(ov,default=(0,'-','nothing annotated',''))
        print(T,tool,a['Name'],'copy '+a.get('extra_copy_number','0'),f'{c}:{x}-{y}{s}','cov',a.get('coverage','?'),'id',a.get('sequence_ID','?'),'->',ov[1],ov[2],ov[3][:70],f'{ov[0]}b',sep='\t')
