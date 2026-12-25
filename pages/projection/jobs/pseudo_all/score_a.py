"""score_a.py OUT.json T TOOL=lift.gff3 ... : part A of PREREG.md for one target (human / PTR / GGO / PAB)"""
import gzip,json,os,re,sys
from bisect import bisect_right
from collections import Counter,defaultdict
W='/anvme/workspace/v138da13-rustle'; T=sys.argv[2]; at=lambda s:dict(x.split('=',1) for x in s.rstrip(';\n').split(';') if '=' in x)
def merge(v):
    o=[]
    for a,b in sorted(v):
        if o and a<=o[-1][1]+1:o[-1][1]=max(o[-1][1],b)
        else:o.append([a,b])
    return o
size=lambda v:sum(b-a+1 for a,b in v)
def shared(x,y):
    i=j=n=0
    while i<len(x) and j<len(y):
        n+=max(0,min(x[i][1],y[j][1])-max(x[i][0],y[j][0])+1)
        if x[i][1]<y[j][1]:i+=1
        else:j+=1
    return n
gid=lambda a:(re.search(r'GeneID:(\d+)',a.get('Dbxref','')) or [0,None])[1]
# NCBI genes of the target
if T=='human': src,nm=gzip.open(f'{W}/r2620_projection/dl/hs1.refseq.gff.gz','rt'),{}
else:
    p=f'{W}/genomes/{T}/{T}_genomic.gff'; src=open(p if os.path.exists(p) else os.path.expanduser('~/data/denovo_eval/GGO_genomic.gff'))
    nm={b:a for t,a,_,b in (l.rstrip('\n').split('\t') for l in open(f'{W}/r2620_projection/in/contigs.tsv')) if t==T and b!='-'}
G={};up={};ex=defaultdict(list)
for l in src:
    if l[0]=='#':continue
    f=l.rstrip('\n').split('\t');a=at(f[8])
    if T=='human' and f[2]=='region' and a.get('genome')=='chromosome' and 'chromosome' in a:nm[f[0]]='chr'+a['chromosome']
    if f[0] not in nm:continue
    if a.get('gbkey')=='Gene':G[a['ID']]=dict(c=nm[f[0]],s=f[6],a=int(f[3]),b=int(f[4]),bt='pseudogene' if 'pseudogene' in a.get('gene_biotype','') else a.get('gene_biotype'),name=a.get('gene',a.get('Name')),desc=a.get('description',''),id=gid(a))
    elif f[2]=='exon':ex[a['Parent']].append((int(f[3]),int(f[4])))
    elif 'Parent' in a and f[2]!='CDS':up[a['ID']]=a['Parent']
E=defaultdict(list)
for p,v in ex.items():
    while p in up:p=up[p]
    if p in G:E[p]+=v
grid=defaultdict(list);B=100000
for i,g in G.items():
    g['ex']=merge(E.get(i) or [(g['a'],g['b'])])
    for k in range(g['a']//B,g['b']//B+1):grid[g['c'],g['s'],k].append(i)
def met(c,s,x):
    ids={i for k in range(x[0][0]//B,x[-1][1]//B+1) for i in grid[c,s,k]}
    r=[(shared(x,G[i]['ex']),i) for i in ids]
    return sorted(((n,i) for n,i in r if n>=.5*min(size(x),size(G[i]['ex']))),reverse=True)
parent={};kids=defaultdict(set)
for l in gzip.open(f'{W}/annot_related/gene_group.gz','rt'):
    f=l.rstrip('\n').split('\t')
    if f[0]=='9606' and f[2]=='Related functional gene':parent[f[1]]=f[4]
inp={}
for l in open(f'{W}/r2620_projection/in/human.gff3'):
    f=l.split('\t')
    if len(f)>8 and f[2]=='gene':a=at(f[8]);inp[a['ID']]=(a['gene_name'],a['gene_biotype'])
def read(p):
    g,par,x,cd={},{},defaultdict(list),defaultdict(int)
    for l in open(p):
        if l[0]=='#':continue
        f=l.rstrip('\n').split('\t');a=at(f[8])
        if f[2]=='gene':
            if a.get('extra_copy_number','0')!='0':g[a['ID']]=(f[0],f[6],re.match(r'G\d+',a['ID'])[0],float(a['sequence_ID']),float(a['coverage']))
        elif f[2]=='transcript':par[a['ID']]=a['Parent']
        elif f[2]=='exon' and par.get(a['Parent']) in g:x[par[a['Parent']]].append((int(f[3]),int(f[4])))
    return {i:v+(merge(x[i]),) for i,v in g.items() if inp[v[2]][1]=='protein_coding'}
if T=='human': # GENCODE type at the same place: most shared span on the strand
    gc=defaultdict(list)
    for l in open(os.path.expanduser('~/data/denovo_eval/chm13v2.0_gencode.genes.gff3')):
        f=l.split('\t')
        if len(f)>8 and f[2]=='gene' and 'pseudogene' in f[8]:
            t=at(f[8])['gene_biotype'];gc[f[0],f[6]].append((int(f[3]),int(f[4]),'unprocessed' if 'unprocessed' in t else 'processed' if 'processed' in t else 'other'))
    def typ(g):
        r=max(((min(g['b'],b)-max(g['a'],a),t) for a,b,t in gc[g['c'],g['s']]),default=(0,''));return r[1] if r[0]>0 else 'no type'
res={'T':T}
for arg in sys.argv[3:]:
    tool,p=arg.split('=',1);C=read(p);cl=Counter();par_n=set();hit=set();ok=tot=0;rows=[]
    for i,(c,s,g,idn,cov,x) in C.items():
        m=met(c,s,x);k=G[m[0][1]] if m else None;bt=k['bt'] if k else 'nothing annotated';bt=bt if bt in('pseudogene','protein_coding','nothing annotated') else 'other gene';cl[bt]+=1
        rows.append((g,inp[g][0],c,s,x[0][0],x[-1][1],idn,cov,len(x),bt,k['name'] if k else '-',k['desc'] if k else '-',hash(str(x))))
        for n,j in m:
            if G[j]['bt']=='pseudogene' and parent.get(G[j]['id'])==g[1:]:hit.add(j)
        if bt=='pseudogene':
            par_n.add(g)
            if k['id'] in parent:tot+=1;ok+=parent[k['id']]==g[1:]
    r=dict(copies=len(C),classes=dict(cl),parents_with_pseudogene=len(par_n),with_ncbi_parent=tot,parent_right=ok)
    if T=='human':
        el=[i for i,g in G.items() if g['bt']=='pseudogene' and parent.get(g['id']) and inp.get('G'+parent[g['id']],('',''))[1]=='protein_coding'];ty={i:typ(G[i]) for i in el}
        r['recall']={t:[sum(i in hit for i in el if ty[i]==t),sum(v==t for v in ty.values())] for t in sorted(set(ty.values()))}
        assert sum(v[1] for v in r['recall'].values())==len(el)
    res[tool]=r;print(T,tool,json.dumps(r))
    with open(sys.argv[1].replace('.json',f'.{tool}.copies.tsv'),'w') as o:
        for q in rows:print(*q,sep='\t',file=o)
json.dump(res,open(sys.argv[1],'w'),indent=1)
