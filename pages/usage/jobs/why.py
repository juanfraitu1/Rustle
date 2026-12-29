"""why.py SET: genes called without a switch: did the tool's own gene (locus) join several true genes, one of which switched or changed in amount?"""
import sys, score, st, collections, math
from score import *
s=sys.argv[1]; D=f'{N}/sets/{s}'; out={}
for t in TOOLS:
    if not os.path.exists(f'{D}/{t}.gtf') : continue
    M=st.models(f'{D}/{t}.gtf')
    for d in ('d0','d10','d30'):
        p=f'{D}/u.{d}/{t}'
        if not os.path.exists(p+'.DEXSeq.tsv'): continue
        T=rows(f'{D}/deal.{d}.tsv'); L=['A1','A2','A3','B1','B2','B3']; C=collections.defaultdict(lambda:[0]*6)
        for x in T: x['reads']=sum(int(x[l]) for l in L); C[x['gene']]=[a+int(x[l]) for a,l in zip(C[x['gene']],L)]
        sw={x['gene'] for x in rows(f'{D}/genes.{d}.tsv') if x['switch']=='1'}; tr=Truth(T); tab=rows(p+'.table.tsv'); loc=collections.defaultdict(set)
        for x in tab: loc[x['gene_id']].add(tr.gene(M[x['transcript_id']])[0])
        for q in ('satuRn','DEXSeq'):
            c=called(p,q); F=collections.defaultdict(list)
            for (x,g),u in c.items():
                k=tr.gene(M[x])
                if k[0] not in sw: F[k[0] or 'none:'+g].append((x,g,u,k[1]))
            n=collections.Counter()
            for g,v in F.items():
                o=set().union(*(loc[x[1]] for x in v))
                n['locus also holds a switched gene' if o&sw else 'locus joins several true genes' if len(o-{None})>1 else 'no true gene' if g.startswith('none') else 'one gene']+=1
                if t=='rustle' and d=='d10' and q=='satuRn' and len(o)==1: print('   ',g,[(x[0],round(x[2],2),'exact' if x[3] else 'part') for x in v],C[g])
            out.setdefault(t,{}).setdefault(d,{})[q]=n; print(s,t,d,q,dict(n))
dump('why.'+s,out)
