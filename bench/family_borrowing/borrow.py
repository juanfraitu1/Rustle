import collections,csv,glob,json,os,sys
import numpy as np
from math import comb
D='/anvme/workspace/v138da13-rustle/r1802_crosscopy_sites/run/';DEV=('A119b','OR6737_devcheck');GRID=np.linspace(0,1,51);rng=np.random.default_rng(2630);DEP=(3,5,10,20)
def units(lib):
    R=collections.defaultdict(lambda:collections.defaultdict(lambda:collections.defaultdict(lambda:[0,0])))
    for r in csv.DictReader(open(f'{D}{lib}/x.fam.psi.tsv'),delimiter='\t'):
        site=r['end'] if (r['anchor']=='donor')==(r['strand']=='-') else r['start']      # the shared site of the bunch
        x=R[r['family'],r['anchor'],r['col_anchor'],r['col_other']][r['member']][site];x[0]+=int(r['placed_w']);x[1]=max(x[1],int(r['bunch_placed_w']))
    U=[]
    for key,M in R.items():
        C={m:max(s.values(),key=lambda x:x[1]) for m,s in M.items()};C={m:(min(k,n),n) for m,(k,n) in C.items() if n>0};keep={}
        for m in sorted(C,key=lambda m:-C[m][1]):
            c,s=m.rsplit(':',1);a,b=map(int,s.split('-'))
            if not any(c==c2 and a<b2 and a2<b for c2,a2,b2 in keep.values()):keep[m]=(c,a,b)
        C={m:C[m] for m in keep};K=sum(k for k,_ in C.values());N=sum(n for _,n in C.values())
        for m,(k,n) in C.items():
            if n>=60 and N-n>=20:U.append(dict(lib=lib,fam=key[0],key='|'.join(key)+'|'+m,k=k,n=n,r=(K-k)/(N-n),alt=.05<K/N<.95,rel=len(C)-1))
    by=collections.defaultdict(list)
    for u in sorted(U,key=lambda u:u['key']):by[u['fam']].append(u)
    return [v[i] for f,v in sorted(by.items()) for i in (range(len(v)) if len(v)<=20 else sorted(rng.choice(len(v),20,replace=False)))]
L=sorted(os.path.basename(p) for p in glob.glob(D+'*'));U={l:units(l) for l in L};rb=lambda r:int(round(r*10));ix=lambda q:int(round(q*50))
tr=[u for l in DEV for u in U[l]];G=np.full(51,.02);F=np.zeros((11,51))
for u in tr:G[ix(u['k']/u['n'])]+=1;F[rb(u['r']),ix(u['k']/u['n'])]+=1
G/=G.sum();F=F+10*G;F/=F.sum(1,keepdims=True)      # 10 pseudo-units of the all-genes distribution per bin
LK={d:np.array([[comb(d,k)*q**k*(1-q)**(d-k) for q in GRID] for k in range(d+1)]) for d in DEP}
def post(P,d):w=LK[d]*P;return (w*GRID).sum(1)/np.maximum(w.sum(1),1e-300)
PG={d:post(G,d) for d in DEP};PF={d:np.array([post(F[b],d) for b in range(11)]) for d in DEP}
for l in L:
    o=rng.permutation(len(U[l]))
    for u,j in zip(U[l],o):
        u['err']={}
        for d in DEP:
            k=rng.hypergeometric(u['k'],u['n']-u['k'],d,20);t=(u['k']-k)/(u['n']-d)
            u['err'][d]=[float(np.abs(e-t).mean()) for e in (k/d,PG[d][k],PF[d][rb(u['r'])][k],PF[d][rb(U[l][j]['r'])][k])]
T=[l for l in L if l not in DEV]
def m(V,d):return np.array([u['err'][d] for u in V]).mean(0)
def ci(V,d,a,b):
    by=collections.defaultdict(list)
    for u in V:by[u['lib'],u['fam']].append(u['err'][d])
    S=[(np.sum(v,0),len(v)) for v in by.values()];s=np.array([x for x,_ in S]);g=np.random.default_rng(1);r=[]
    for _ in range(1000):z=s[g.integers(0,len(s),len(s))].sum(0);r.append(z[a]/z[b])
    return [round(float(x),3) for x in np.percentile(r,[2.5,97.5])]
print('units per library (all / alternative / families):',{l:(len(U[l]),sum(u['alt'] for u in U[l]),len({u['fam'] for u in U[l]})) for l in L})
for lab,sel in (('alternative',lambda u:u['alt']),('all',lambda u:True)):
    V=[u for l in T for u in U[l] if sel(u)];print(f'\n{lab}, 9 judged libraries, {len(V)} units; mean absolute error own / all-genes / family / swapped')
    for d in DEP:e=m(V,d);print(d,'reads',*e.round(4),'| family/all-genes %.3f'%(e[2]/e[1]),ci(V,d,2,1),'| family/own %.3f'%(e[2]/e[0]),'| swapped/all-genes %.3f'%(e[3]/e[1]))
print('\nper library, alternative, 5 reads');g1=g2=0
for l in T:
    V=[u for u in U[l] if u['alt']];e=m(V,5);g1+=e[2]<=.9*e[1];g2+=e[2]<=.75*e[0];print(l,len(V),*e.round(4),'family/all-genes %.3f family/own %.3f'%(e[2]/e[1],e[2]/e[0]))
A=[u for l in T for u in U[l] if u['alt']];q=lambda u:abs(u['k']/u['n']-u['r']);print('\ncopies by true distance from their relatives (alternative, 10 reads; own / all-genes / family)')
for a,b in ((-1,.05),(.05,.1),(.1,.3),(.3,2)):V=[u for u in A if a<q(u)<=b];e=m(V,10);print(f'{max(a,0)}-{b}',len(V),*e[:3].round(4),'family/own %.3f'%(e[2]/e[0]))
V=[u for u in A if q(u)>.3];e10=m(V,10);e=m(A,5);c=ci(A,5,2,1)
print('\nG1',g1,'of 9, interval',c,'->',g1>=7 and c[1]<1);print('G2',g2,'of 9 ->',g2>=7);print('G3 %.3f ->'%(e10[2]/e10[0]),e10[2]<=1.25*e10[0]);print('G4 %.3f ->'%(e[3]/e[1]),abs(e[3]/e[1]-1)<=.03)
json.dump([{k:v for k,v in u.items()} for l in L for u in U[l]],open('units.json','w'))
