"""score_b.py LIFT.gff3 MIN_ID OUTPREFIX : part B of PREREG.md (families from copies meeting other genes), writes the table `soto score` reads"""
import csv,os,re,sys
from collections import defaultdict,Counter
sys.argv,argv=['x','x','x'],sys.argv
at=lambda s:dict(x.split('=',1) for x in s.rstrip(';\n').split(';') if '=' in x)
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
def models(p):
    g,par,x={},{},defaultdict(list)
    for l in open(p):
        if l[0]=='#':continue
        f=l.rstrip('\n').split('\t');a=at(f[8])
        if f[2]=='gene':g[a['ID']]=(f[0],f[6],a)
        elif f[2]=='transcript':par[a['ID']]=a['Parent']
        elif f[2]=='exon':x[par[a['Parent']]].append((int(f[3]),int(f[4])))
    return {i:(c,s,a,merge(x[i])) for i,(c,s,a) in g.items()}
S=models('soto.gff3');grid=defaultdict(list);B=100000
for i,(c,s,a,x) in S.items():
    for k in range(x[0][0]//B,x[-1][1]//B+1):grid[c,s,k].append(i)
p={i:i for i in S}
def f(x):
    while p[x]!=x:p[x]=p[p[x]];x=p[x]
    return x
ne=0
for i,(c,s,a,x) in models(argv[1]).items():
    if a.get('extra_copy_number','0')=='0' or float(a['sequence_ID'])<float(argv[2]):continue
    src=re.match(r'CHM13_G\d+|LOFF_G\d+',i)[0]
    for j in {j for k in range(x[0][0]//B,x[-1][1]//B+1) for j in grid[c,s,k]}:
        if j!=src and shared(x,S[j][3])>=.5*min(size(x),size(S[j][3])):p[f(src)]=f(j);ne+=1
fam=defaultdict(set)
for i in S:fam[f(i)].add(i)
T=defaultdict(set);el=set()
for r in csv.DictReader(open(os.path.expanduser('~/Rustle/bench/soto/soto_famCN_S1C.tsv')),delimiter='\t'):
    if r['In Table S1 (SD98 gene set)']=='Yes':
        el.add(r['Gene ID'])
        if r['Family ID'].startswith('ID_'):T[r['Family ID']].add(r['Gene ID'])
T={k:v for k,v in T.items() if len(v)>1};whole=alone=0
for v in T.values():
    c={f(i) if i in p else i for i in v}
    if len(c)==1:whole+=1;alone+=(fam[c.pop()]&el)==v
out={i for i in S if i not in el and fam[f(i)]&el}
print(f'id>={argv[2]} edges {ne}; Soto families >=2 eligible: {len(T)}, complete {whole}, complete and alone {alone}; eligible genes missing in input {len(el-set(S))}; genes outside S1C joined {len(out)}; largest family (eligible) {max(len(v&el) for v in fam.values())}')
with open(argv[3]+'.families.tsv','w') as o:
    print('gene_id\tbiotype\tfamily_id\tn_members\tfamCN\tstatus',file=o)
    for r,v in fam.items():
        e=v&el
        for i in e:print(i,S[i][2]['gene_biotype'],r if len(e)>1 else '',len(e),'','family' if len(e)>1 else 'single',sep='\t',file=o)
