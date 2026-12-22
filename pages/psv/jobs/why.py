import pickle, collections, json, random
from agg import load
T=pickle.load(open('tpl.pkl','rb')); own={l.split('\t')[0]:tuple(map(int,l.split('\t')[1:])) for l in list(open('own/own.tsv'))[1:]}
R={f[0]:f for f in load('full/splice_hq.0.tsv') if f[1]=='H'}
g=lambda q:T[int(q.split('.')[0])]
def cls(q):
    o,e,u=own[q]; return 'same sequence at another HG002 copy' if e else 'unclear' if u or not o else 'unique in HG002'
nt=[f for f in R.values() if f[2] not in('0','unmapped')]; ti=[f for f in R.values() if f[2]=='0']
print('not tied, right / wrong by class'); C=collections.Counter((cls(f[0]),f[3]) for f in nt)
for c in sorted({k[0] for k in C}): print(' ',c,'right',C[c,'1'],'wrong',C[c,'0'],round(C[c,'1']/(C[c,'0']+C[c,'1']),4))
print('tied',collections.Counter((cls(f[0]),'in tied '+f[5]) for f in ti))
b=[f for f in nt if f[3]=='0']; print('wrong',len(b),'genes',len({g(f[0])[1] for f in b}),'of',len({g(q)[1] for q in R}))
print(collections.Counter(g(f[0])[2] for f in b).most_common(30))
print('PSV rule on wrong: no vote against primary',sum(f[7]=='0' for f in b),'true place reported',sum(f[9]=='1' for f in b))
# per gene accuracy distribution and gene bootstrap
for s in 'ABH':
    for rate in ('0','0.01'):
        G=collections.defaultdict(lambda:[0,0])
        for f in load(f'full/splice_hq.{rate}.tsv'):
            if f[1]==s and f[2] not in('0','unmapped'): x=G[g(f[0])[1]]; x[0]+=1; x[1]+=int(f[3])
        v=list(G.values()); rng=random.Random(1); bs=[]
        for _ in range(1000):
            y=rng.choices(v,k=len(v)); bs.append(sum(a[1] for a in y)/sum(a[0] for a in y))
        bs.sort(); print(s,rate,'right',round(sum(a[1] for a in v)/sum(a[0] for a in v),4),'gene bootstrap 95%',round(bs[25],4),round(bs[974],4),'genes with all right',sum(a[0]==a[1] for a in v),'of',len(v),'mostly wrong',sum(a[1]<a[0]/2 for a in v))
bB=[f for f in load('full/splice_hq.0.tsv') if f[1] in 'AB' and f[2] not in('0','unmapped') and f[3]=='0']
print('ref-drawn errorfree wrong',collections.Counter((f[1],g(f[0])[2],f[2]) for f in bB).most_common(25))
