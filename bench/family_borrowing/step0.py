import re,sys
from multiprocessing import Pool
sys.argv,av=[sys.argv[0],*sys.argv[1:4]],sys.argv
exec(open('effect.py').read().split('def gene(')[0])
import pysam,parasail
FA=pysam.FastaFile(av[4]);CM=str.maketrans('ACGTN','TGCAN');b='TCAG';AA=dict(zip([x+y+z for x in b for y in b for z in b],'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def prot(c,st,e):
    q=''.join(FA.fetch(c,a-1,b) for a,b in e).upper();L=[b-a+1 for a,b in e]
    if st=='-':q=q.translate(CM)[::-1];L=L[::-1]
    best=(0,0)
    for f in range(3):
        n=None
        for i in range(f,len(q)-2,3):
            w=q[i:i+3]
            if w=='ATG' and n is None:n=i
            elif w in('TAA','TAG','TGA'):
                if n is not None:best=max(best,(i-n,n))
                n=None
    ln,s=best;p=''.join(AA.get(q[i:i+3],'X') for i in range(s,s+ln,3));j=[];x=0
    for l in L[:-1]:
        x+=l
        if s<x<s+ln:j.append(((x-s)//3,(x-s)%3))
    return p,j
def one(z):
    (c,s,e),(c2,s2,e2)=z;p,j=prot(c,s,e);q,k=prot(c2,s2,e2)
    if len(p)<30 or len(q)<30 or not j:return None
    r=parasail.sg_trace_striped_16(p,q,11,1,parasail.blosum62).traceback;m={};a=b=-1
    for x,y in zip(r.query,r.ref):
        a+=x!='-';b+=y!='-'
        if x!='-' and y!='-':m[a]=b
    hit=sum(any(i in m and abs(m[i]-u)<=3 and ph==v for u,v in k) for i,ph in j);return hit,len(j)
if __name__=='__main__':
    F=load(P+'.final.gtf');like={}
    for l in open(P+'.final.gtf'):
        if '\ttranscript\t' in l and 'family_like' in l:like[re.search(r'transcript_id "([^"]+)"',l)[1]]=re.search(r'family_like "([^"]+)"',l)[1]
    A=[(t,F[t]) for t in like if len(F[t][4])>1];need={like[t] for t,_ in A}-set(F);
    key=lambda v:(v[0],v[1],v[4]);J=[(key(v),key(F[like[t]])) for t,v in A if like[t] in F];ok=[(v[0],v[1],chain(v[4])) in K for t,v in A if like[t] in F]
    with Pool(16) as p:R=p.map(one,J,20)
    print(lab,'added spliced',len(A),'relative in the final file',len(J),'exact',sum(ok))
    D=defaultdict(lambda:[0,0])
    for r,o in zip(R,ok):
        n='no coding intron' if r is None else 'none' if r[0]==0 else 'under half' if 2*r[0]<r[1] else 'half or more' if r[0]<r[1] else 'all (1 intron)' if r[1]==1 else 'all (2-3)' if r[1]<4 else 'all (4+)';D[n][0]+=o;D[n][1]+=1
    for n in('no coding intron','none','under half','half or more','all (1 intron)','all (2-3)','all (4+)'):x=D[n];print(lab,n,f'{x[0]}/{x[1]} = {x[0]/max(1,x[1]):.3f}',sep='\t')
