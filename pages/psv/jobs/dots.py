"""page files: dots_SET_i.csv (every read with another place: primary ms, runner-up ms, right), reads_SET.json (1,500 random molecules), hist.json"""
import sys, json, random, pickle, collections; O = sys.argv[1]   # run from the run root: dots.py TABLES_DIR
from multiprocessing import Pool
R=['0','0.001','0.005','0.01','0.02','0.05','0.10','0.15']; E=[('tie',0,0),('1-3',1,3),('4-5',4,5),('6-10',6,10),('11-20',11,20),('21-50',21,50),('51-200',51,200),('>200',201,10**9),('<0',-10**9,-1)]
def one(i):
    old={}  # the header line is one entry
    for l in open(f'full/splice_hq.{R[i]}.tsv'):
        f=l.split('\t'); old[f[0]]=(f[2],f[3])
    D={}; bad=0; w={s:open(f'{O}/dots_{s}_{i}.csv','w') for s in 'ABH'}; H={s:[[0,0] for _ in E] for s in 'ABH'}; no={s:[0,0] for s in 'ABH'}
    for l in open(f'tops/splice_hq.{R[i]}.tsv'):
        q,s,p,r,loc,o=l.rstrip('\n').split('\t')
        if p=='NA': bad+=old[q][0]!='unmapped'; continue
        p,r=int(p),int(r); o=[x.split(':') for x in o.split(';') if x]; g=str(p-int(o[0][0])) if o else 'NA'; bad+=(g,str(r))!=old[q]
        if o:
            w[s].write(f'{p},{o[0][0]},{r}\n'); k=next(j for j,(_,a,b) in enumerate(E) if a<=int(g)<=b); H[s][k][0]+=1; H[s][k][1]+=r
        else: no[s][0]+=1; no[s][1]+=r
        D[q]=[p,r,loc]+[[int(x[0]),int(x[1]),x[2]+':'+x[3]] for x in o]
    assert len(old)==192124 and not bad,(R[i],bad)
    return D,H,no
if __name__=='__main__':
    with Pool(8) as P: X=P.map(one,range(8))
    T=pickle.load(open('tpl.pkl','rb')); json.dump(dict(bins=[e[0] for e in E],h={s:[x[1][s] for x in X] for s in 'ABH'},none={s:[x[2][s] for x in X] for s in 'ABH'}),open(O+'/hist.json','w'),separators=(',',':'))
    mb=lambda c:(lambda a,b:f'{a}:{int(b)/1e6:.2f}')(*c.split(':'))
    for s in 'ABH':
        c=sorted((q for q in X[0][0] if T[int(q.split('.')[0])][0]==s and len(X[0][0][q])>3),key=lambda q:tuple(map(int,q.split('.')))); n=len(c); c=random.Random(2601).sample(c,1500); out=[]
        for q in c:
            t=T[int(q.split('.')[0])]; pl=[]; ix=lambda v:pl.index(v) if v in pl else (pl.append(v),len(pl)-1)[1]; rs=[]
            for x in X:
                d=x[0].get(q); rs.append(0 if d is None else [d[0],d[1],ix(mb(d[2]))]+[y for o in d[3:7] for y in (o[0],o[1],ix(mb(o[2])))])
            out.append([q,t[2] if s!='A' else t[1],mb(f'{t[4]}:{t[5][0][0]+1}'),pl,rs])
        json.dump(dict(of=n,reads=out),open(f'{O}/reads_{s}.json','w'),separators=(',',':'))
        print(s,n,[(sum(a for a,b in x[1][s])+x[2][s][0]) for x in X][:2])
