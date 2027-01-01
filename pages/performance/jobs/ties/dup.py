#!/usr/bin/env python3
"""dup.py SET: transcripts of 2 to 4 whole reads that Rustle never built, and as many it reports (150 drawn of each): do all their reads start and end at the same bases (= one molecule for Rustle)? Inputs as why.py."""
import sys,os,gzip,collections,random,subprocess
sys.path.insert(0,os.path.expanduser('~/Rustle/bench/improvement_log')); import chain_log as L
n=sys.argv[1]; os.chdir(os.path.dirname(os.path.abspath(__file__))) if os.path.exists(os.path.dirname(os.path.abspath(__file__))+'/sets.txt') else None; _,kind,bam,_,truth,keep,_,own=next(l.rstrip('\n').split('|') for l in open('sets.txt') if l.startswith(n+'|'))
rep=L.chains(own,keep); drop=L.dropped(own[:-10],keep); A,B=[],[]
with gzip.open(f'../improvement_log_2026-12-28/{n}.chains.tsv.gz','rt') as h:
    H={k:i for i,k in enumerate(next(h).rstrip('\n').split('\t'))}
    for l in h:
        f=l.rstrip('\n').split('\t')
        if f[H['class']]!='true' or not 2<=int(f[H['exact_primary']])<=4 or int(f[H['noncanonical_introns']]): continue
        ch=tuple(tuple(map(int,x.split('-'))) for x in f[2].split(',')); k=(f[1],ch)
        if k in rep.get(f[0],()): B.append((f[0],ch))
        elif k not in drop.get(f[0],{}): A.append((f[0],ch))
random.seed(1)
for nm,S in (('not made',random.sample(A,min(150,len(A)))),('reported',random.sample(B,150))):
    c=collections.Counter()
    for q,ch in S:
        e=set();m=0;st=set()
        for l in subprocess.run(['samtools','view','-F','0x904',bam,f'{q}:{ch[0][0]}-{ch[0][0]+1}'],capture_output=True,text=True).stdout.splitlines():
            f=l.split('\t',6);p=int(f[3])-1;en,x=L.aligned(p,f[5])
            if x==ch: m+=1;e.add((p,en)); t=L.TS.search(l); st.add((int(f[1])&16>0,t and t[1]))
        c['one distinct start and end' if len(e)==1 else 'several, spread <=10' if max(a for a,_ in e)-min(a for a,_ in e)<=10 and max(b for _,b in e)-min(b for _,b in e)<=10 else 'several']+=1
    print(n,nm,len(S),dict(c))
