"""pick.py TOOLS : example rule of PREREG.md. Genes whose copies meet a pseudogene in >= 2 apes, both tools with identical exons there; 3-15 coding exons; longest human CDS first"""
import re,sys
from collections import defaultdict
at=lambda s:dict(x.split('=',1) for x in s.rstrip(';\n').split(';') if '=' in x)
tools=sys.argv[1:]
WANT={l.split('\t')[0] for T in('PTR','GGO','PAB') for l in open(f'runs/{T}.rustle_only.Rustle.copies.tsv') if l.split('\t')[9]=='pseudogene'}
def ex(p):
    par,x={},defaultdict(set)
    for l in open(p):
        if l[0]=='#':continue
        f=l.rstrip('\n').split('\t')
        if f[2]=='transcript':
            a=at(f[8])
            if re.match(r'G\d+',a['Parent'])[0] in WANT:par[a['ID']]=a['Parent']
        elif f[2]=='exon' and at(f[8])['Parent'] in par:x[par[at(f[8])['Parent']]].add((f[0],f[6],int(f[3]),int(f[4])))
    return {re.match(r'G\d+',i)[0]+str(sorted(v)) for i,v in x.items()}
cds=defaultdict(list);tx={};nm={}
for l in open('/anvme/workspace/v138da13-rustle/r2620_projection/in/human.gff3'):
    f=l.rstrip('\n').split('\t')
    if len(f)<9:continue
    if f[2]=='transcript':a=at(f[8]);tx[a['ID']]=a['Parent']
    elif f[2]=='CDS':cds[at(f[8])['Parent']].append((int(f[3]),int(f[4])))
best=defaultdict(lambda:(0,0))
for t,v in cds.items():best[tx[t]]=max(best[tx[t]],(sum(b-a+1 for a,b in v),len(v)))
hit=defaultdict(dict)
def ape(T):
    hit={}
    E=[ex(f'runs/{T}.{t}.gff3') for t in tools];both=set.intersection(*E) if len(E)>1 else None
    # exons of each Rustle copy, by gene and span
    span=defaultdict(set)
    for k in E[-1]:
        g=re.match(r'G\d+',k)[0];q=eval(k[len(g):]);span[g,q[0][0],q[0][1],min(e[2] for e in q),max(e[3] for e in q)].add(k)
    for l in open(f'runs/{T}.rustle_only.Rustle.copies.tsv'):
        f=l.rstrip('\n').split('\t');nm[f[0]]=f[1]
        if f[9]=='pseudogene' and (both is None or span[f[0],f[2],f[3],int(f[4]),int(f[5])]&both):hit.setdefault(f[0],[]).append((f[10],f[11],f[6],f'{f[2]}:{f[4]}-{f[5]}{f[3]}'))
    return T,hit,dict(nm)
from multiprocessing import Pool
with Pool(3) as p:
    for T,h,n in p.map(ape,('PTR','GGO','PAB')):
        nm.update(n)
        for g,v in h.items():hit[g][T]=v
c=[(best[g],nm[g],g,h) for g,h in hit.items() if len(h)>=2 and 3<=best[g][1]<=15 and nm[g]!='SBDS'];c.sort(key=lambda x:(-x[0][0],x[1]))
print(sum(len(h)>=2 for h in hit.values()),'genes in >= 2 apes;',len(c),'eligible')
for x in c[:12]:print(*x)
