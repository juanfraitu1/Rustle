import csv,collections,json,os
W='/anvme/workspace/v138da13-rustle'; RUN=f'{W}/pages_runs_2026-12-29b/rest/fam/a1/base/x'
fam=lambda a:{d['chrom']:d['cluster_id'] for d in csv.DictReader(open(f'{a}.fam.clusters.tsv'),delimiter='\t')}
n=lambda a:sum(l[0]=='>' for l in open(a+'.fa')); out={}
for a in 'SN': f=fam(a); out[a]={'loci':n(a),'in_family':len(f),'families':len(set(f.values()))}
f=fam('S'); g=collections.defaultdict(list); [g[v].append(k) for k,v in f.items()]; nm={}
P=[l.rstrip('\n').split('\t') for l in open('pairs.tsv')]; nm={p[0]:p[3] for p in P}; out['S']['which']=[[nm[x] for x in v] for v in g.values()]
f=fam('P'); d=collections.defaultdict(lambda:[0,0]); 
for a,b,k,_ in P: d[int(k)][0]+=1; d[int(k)][1]+=a in f and f[a]==f.get(b)
g=collections.defaultdict(set); [g[v].add(k[1:]) for k,v in f.items()]; mixed=[[nm['s'+x] for x in v] for v in g.values() if len(v)>1]
out['P']={'by_change':{k:d[k] for k in sorted(d)},'families':len(g),'mixed':mixed}
# R: the same pairs together as in the whole-genome run?
import re
if not os.path.exists('R.fam.clusters.tsv'): print(json.dumps(out)); raise SystemExit
f=fam('R'); loc={}
for l in open('R.gtf'):
    x=l.split('\t',8)
    if x[2]=='transcript': loc.setdefault(x[0],0)
out['R']={'loci':n('R'),'in_family':len(f),'families':len(set(f.values()))}
json.dump(out,open('f1.json','w'),indent=1); print(json.dumps(out))
