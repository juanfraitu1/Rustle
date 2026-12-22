"""page data: sweep (preset, set, rate, band -> counts), real gaps, real HG002 gap v votes, causes"""
import sys, json, collections; O = sys.argv[1]            # run from the run root: data.py TABLES_DIR
from agg import table, B
out={'rates':[0,.1,.5,1,2,5,10,15],'sweep':{}}
for p in ('splice_hq','splice'):
    for r in ('0','0.001','0.005','0.01','0.02','0.05','0.10','0.15'):
        D=table(f'full/{p}.{r}.tsv')
        for s in 'ABH':
            nt=[sum(D[s,b][i] for b in B if b not in('0','unmapped')) for i in range(12)]; t=D[s,'0']
            out['sweep'].setdefault(p+'|'+s,[]).append(dict(n=nt[0],ok=nt[1],fix=[nt[6],nt[8],nt[10]],brk=[nt[7],nt[9],nt[11]],tied=t[0],tok=t[1],tch=round(t[5],1),tin=t[2],teq=t[3],un=D[s,'unmapped'][0],bands={b:D[s,b][:2] for b in B[:7]}))
g={}
for f in ('WTC11_r1','A119b','HG002'):
    c=collections.Counter()
    for l in open(f'real/{f}.tsv'):
        k,n=l.split(); n=int(n); c['none' if k=='NA' else '<0' if int(k)<0 else '0' if k=='0' else '1-3' if int(k)<4 else '4-10' if int(k)<11 else '11-50' if int(k)<51 else '>50']+=n
    g[f]=c
out['gaps']=g
R=[l.split('\t') for l in list(open('real/hg_truth.tsv'))[1:]]; v=collections.Counter()
for a,f,m,n,w in R:
    a,m=int(a),-int(m)
    if -20<=a<=60 and -6<=m<=14: v[a,m]+=int(n)
out['votes']=[[a,m,n] for (a,m),n in sorted(v.items())]
json.dump(out,open(O+'/page.json','w'),separators=(',',':')); print(len(open(O+'/page.json').read()))
for k in ('splice_hq|A','splice_hq|B','splice_hq|H','splice|A','splice|B','splice|H'):
    print(k,[round(x['ok']/x['n']*100,2) for x in out['sweep'][k]],'after PSV m1',[round((x['ok']+x['fix'][0]-x['brk'][0])/x['n']*100,2) for x in out['sweep'][k]])
    print('   gap1-10',[round((x['bands']['1-3'][1]+x['bands']['4-10'][1])/(x['bands']['1-3'][0]+x['bands']['4-10'][0])*100,2) for x in out['sweep'][k]])
print(sum(x[2] for x in out['votes']))
