"""repeat.py > both.json = tables/repeat.json; run in the workspace folder r2693_copy_independence (its score.py and counts). Cell line -> families and share with the same leading copy for the replicate pairs 1-2, 1-3, 2-3; both = each copy has >= 10 clear reads in both libraries"""
import json,sys,numpy as np
src=open('score.py').read().split("\nprint('hg38 separable")[0]; exec(src)
def q(a,b,mn):
    ca,cb=C[a][0],C[b][0]
    ok=[p for p in H[1] if min(ca[p[0]]+ca[p[1]],cb[p[0]]+cb[p[1]])>=20 and ca[p[0]]!=ca[p[1]] and cb[p[0]]!=cb[p[1]] and min(ca[p[0]],ca[p[1]],cb[p[0]],cb[p[1]])>=mn]
    F=fam(ok); s=[np.mean([(ca[x]>ca[y])==(cb[x]>cb[y]) for x,y,*_ in L]) for L in one_each(F)]
    return len(F),float(np.mean(s))
N=dict(wtc='WTC11',h1_='H1',de='Endoderm from H1')
json.dump({N[c]:{k:[q(f'{c}{i}',f'{c}{j}',mn) for i,j in ((1,2),(1,3),(2,3))] for k,mn in (('all',0),('both',10))} for c in N},open('both.json','w'))
