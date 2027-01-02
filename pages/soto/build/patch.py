#!/usr/bin/env python3
"""Step 1 of build.sh (was r2605_family_members/page/build2.py). patch.py OUT.json
Multicopy tab: what differs from the data embedded in base.html when Rustle is rescored (per family [expressed, primary m,j,s, default m,j,s]), from ../tables only."""
import json, re, os, sys
H = os.path.dirname(os.path.abspath(__file__)) + '/'; T = H + '../tables/'
import base
from multicopy_sets import S, wins as W, SEX
old = json.loads(re.search(r'const D=(\{.*?\});\n', base.load(), re.S)[1])
def fams(k): return {f['id']: f for f in S[k]['fams']}

V=lambda f:[f['ex']]+[x for a in ('Rustle_primary','Rustle_today') for x in f['arms'][a].values()]
OV=lambda f:[f['ex']]+[x for a in ('Rustle_primary','Rustle_default_1218') for x in f['arms'][a].values()]
P={}
for k in S:
    o={f['id']:f for f in old['sets'][k]['fams']}; n=fams(k); gone=sorted(set(o)-set(n)); print(k,'no longer modelled by any run',[(o[i]['lab'],o[i]['ex']) for i in gone])
    for i in gone: assert all(o[i]['arms'][a]['m']==0 for a in ('StringTie','FLAIR','FLAIR_paralogs','IsoQuant','IsoQuant_secondary')); o.pop(i)
    for i in o:
        for a in ('StringTie','FLAIR','FLAIR_paralogs','IsoQuant','IsoQuant_secondary'): assert o[i]['arms'][a]==n[i]['arms'][a]
    P[k]={'gone':gone,'tot':V(S[k]['tot']),'f':{i:V(f) for i,f in n.items() if i in o and V(f)!=OV(o[i])},'add':[{'id':f['id'],'lab':f['lab'],'v':V(f)} for i,f in n.items() if i not in o]}
    assert all(all(f['arms'][a]['m']==0 for a in ('StringTie','FLAIR','FLAIR_paralogs','IsoQuant','IsoQuant_secondary')) for i,f in n.items() if i not in o)
P['wins']=W; P['sex']={k:[v['ex'],v['arms']['Rustle_primary'],v['arms']['Rustle_today']] for k,v in SEX.items()}
import collections as c; m=c.Counter()
for l in open(T+'ledger.tsv'):
    w=l.split('\t')[3]; m['removed by the overlap rule' if 'shadow' in w or 'overlap' in w else 'below the read floor' if 'floor' in w else 'model only on the other strand' if 'other strand' in w else 'other']+=1
P['miss']=m.most_common()
_F=S['all']['fams']; _a,_b='Rustle_today','StringTie'; P['solo']=[(lambda z:[len(z),sum(f['arms'][y]['m'] for f in z),sum(f['arms'][y]['j']==0 for f in z)])([f for f in _F if f['arms'][x]['m']==0 and f['arms'][y]['m']>0]) for x,y in((_a,_b),(_b,_a))]   # [families, copies, without a correct junction] only StringTie / only Rustle has; for page.py
json.dump(P,open(sys.argv[1],'w'),separators=(',',':')); print(os.path.getsize(sys.argv[1]),P['sex'],P['miss'],P['wins'])
F=S['all']['fams']; z=[f for f in F if f['arms']['Rustle_today']['m']==0 and f['arms']['StringTie']['m']>0]; print('Rustle none, StringTie some:',len(z),'families',sum(f['arms']['StringTie']['m'] for f in z),'copies; j=0 in',sum(f['arms']['StringTie']['j']==0 for f in z))
only=[f for f in F if f['arms']['StringTie']['m']==0 and f['arms']['Rustle_today']['m']>0]; print('StringTie none, Rustle some',len(only),sum(f['arms']['Rustle_today']['m'] for f in only),'j=0 in',sum(f['arms']['Rustle_today']['j']==0 for f in only)); print({k:(len(S[k]['fams']),S[k]['tot']['ex'],S[k]['tot']['arms']['Rustle_primary'],S[k]['tot']['arms']['Rustle_today']) for k in S}); print([f['arms']['Rustle_today'] for f in S['hand']['fams'] if 'TSPY' in f['id']])
