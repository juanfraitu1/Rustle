"""typed.py FINAL.gtf BAM : the counts typed in 'Definitions and limits' of the Family-wise tab, for the spliced transcripts tagged rescued "family"."""
import re,sys,pysam
from collections import defaultdict
ex=defaultdict(list);at={}
for l in open(sys.argv[1]):
    f=l.rstrip('\n').split('\t')
    if len(f)<9: continue
    t=re.search(r'transcript_id "([^"]+)"',f[8])[1]
    if f[2]=='exon': ex[t].append((int(f[3])-1,int(f[4]))); at.setdefault(t,(f[0],f[6],''))
    elif f[2]=='transcript': at[t]=(f[0],f[6],f[8])
T={t:(at[t][0],at[t][1],sorted(e),'rescued "family"' in at[t][2]) for t,e in ex.items() if len(e)>1}
I=lambda e:tuple((a[1],b[0]) for a,b in zip(e,e[1:]))
by=defaultdict(list)
for t,v in T.items():
    for k in range(v[2][0][0]//100000,v[2][-1][1]//100000+1): by[v[0],v[1],k].append(t)
B=pysam.AlignmentFile(sys.argv[2])
def blocks(x):
    p=s=x.reference_start;e=[]
    for o,k in x.cigartuples:
        if o==3:e.append((s,p));s=p+k
        if o in(0,2,3,7,8):p+=k
    return e+[(s,p)]
n=ov=ret=none=notboth=0
for t,(c,st,e,fam) in T.items():
    if not fam: continue
    n+=1;O={u for k in range(e[0][0]//100000,e[-1][1]//100000+1) for u in by[c,st,k]}-{t}
    hit=lambda u:any(a<q and p<b for a,b in T[u][2] for p,q in e)
    O=[u for u in O if hit(u) and not T[u][3]];ov+=bool(O)
    ret+=any(a<=p and q<=b for u in O for p,q in I(T[u][2]) for a,b in e)
    R=[b for x in B.fetch(c,e[0][0],e[-1][1]) if not(x.is_secondary or x.is_supplementary) for b in [blocks(x)] if I(b)==I(e)]
    if not R:none+=1
    elif not any(abs(b[0][0]-e[0][0])<=100 and abs(b[-1][1]-e[-1][1])<=100 for b in R):notboth+=1
print(dict(n=n,overlap=ov,retains=ret,not_both_ends=notboth,no_exact_read=none))
