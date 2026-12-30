#!/usr/bin/env python3
"""mini.py : small genomes with a known answer for the family step (row 2662, F1). Writes {S,P,R,N}.fa / .gtf and pairs.tsv."""
import collections, csv, os, random, re, sys, bisect, gzip
W='/anvme/workspace/v138da13-rustle'; H=os.path.expanduser('~'); RUN=f'{W}/pages_runs_2026-12-29c/rest/fam/a1/base/x'; FA=f'{W}/home_moved/data/chm13/chm13v2.0.fa'
PAD=1000; rng=random.Random(2662)
fai={l.split('\t')[0]:list(map(int,l.split('\t')[1:5])) for l in open(FA+'.fai')}; fh=open(FA,'rb')
def seq(c,a,b):
    n,off,lb,lw=fai[c]; a=max(0,a); b=min(n,b); fh.seek(off+a//lb*lw+a%lb); s=fh.read((b//lb*lw+b%lb)-(a//lb*lw+a%lb)); return s.replace(b'\n',b'').decode().upper()
# loci of the assembly = gene_id groups
T=collections.OrderedDict(); G={}
for l in open(RUN+'.families.gtf'):
    f=l.rstrip('\n').split('\t')
    if len(f)<9 or f[2] not in('transcript','exon'): continue
    t=re.search(r'transcript_id "([^"]+)"',f[8]).group(1)
    if f[2]=='transcript':
        g=re.search(r'gene_id "([^"]+)"',f[8]).group(1); r=re.search(r' reads "(\d+)"',f[8]); T[t]=[g,f[0],f[6],int(r.group(1)) if r else 1,[]]
    else: T[t][4].append((int(f[3])-1,int(f[4])))
loc=collections.OrderedDict()
for t,(g,c,s,r,ex) in T.items(): loc.setdefault(g,[c,s,[]])[2].append((t,r,sorted(ex)))
L={g:(c,min(e[0][0] for _,_,e in ts),max(e[-1][1] for _,_,e in ts),s,ts) for g,(c,s,ts) in loc.items()}
byc=collections.defaultdict(list)
for g,v in L.items(): byc[v[0]].append((v[1],v[2],g))
for c in byc: byc[c].sort()
def alone(g,pool=None):
    c,a,b=L[g][:3]; return not any(x<b and y>a and h!=g and (pool is None or h in pool) for x,y,h in byc[c][:bisect.bisect_left(byc[c],(b,0,''))])
rep=lambda g:max(L[g][4],key=lambda x:(x[1],x[2][-1][1]-x[2][0][0]))
# Ensembl genes without any paralogue
par=collections.defaultdict(set)
for i,l in enumerate(open(H+'/data/denovo_eval/paralogs.tsv')):
    if i: f=l.rstrip('\n').split('\t'); par[f[0]].add(f[1] if len(f)>1 else '')
none={g for g,v in par.items() if v=={''}}
ens={}
for l in open(H+'/data/denovo_eval/chm13v2.0_gencode.genes.gff3'):
    f=l.rstrip('\n').split('\t')
    if len(f)>8 and f[2]=='gene':
        a=dict(x.split('=',1) for x in f[8].split(';') if '=' in x); ids={x.split('.')[0] for x in (a.get('collapsed_gene_ids','')+','+a.get('source_gene','')).split(',')}; ens[a['gene_id']]={x for x in ids if x.startswith('ENSG')}
A=collections.defaultdict(list)
for d in csv.DictReader(open(H+'/work/jfim/rustle_data/annotation/chm13v2.0_CAT_Liftoff.genes.tsv'),delimiter='\t'):
    A[d['chrom']].append((int(d['start0']),int(d['end']),d['strand'],d['gene_id'],d['gene_name'],d['gene_biotype'],[tuple(map(int,x.split('-'))) for x in d['exon_blocks'].split(',')]))
def gene(c,s,ex):
    best=None
    for a,b,st,gid,nm,bt,ge in A[c]:
        if st==s and a<ex[-1][1] and b>ex[0][0]:
            o=sum(max(0,min(y,q)-max(x,p)) for x,y in ex for p,q in ge)
            if o and (best is None or (bt=='protein_coding',o)>best[0]): best=((bt=='protein_coding',o),gid,nm,bt)
    return best
if __name__=='__main__':
    cand=[]
    for g,(c,a,b,s,ts) in L.items():
        e=rep(g)[2]
        if len(e)<3 or b-a>60000 or c=='chrM' or not alone(g): continue
        m=gene(c,s,e)
        if m and m[3]=='protein_coding' and m[0][1]>=0.5*sum(y-x for x,y in e) and ens.get(m[1]) and ens[m[1]]<=none: cand.append((g,m[1],m[2]))
    seen=set(); S=[]                       # one locus per gene
    for g,i,n in cand:
        if i not in seen: seen.add(i); S.append((g,i,n))
    rng.shuffle(S); print('single genes',len(S),flush=True)
    def mutate(s,d):                       # returns sequence and map of old position -> new position
        o=[]; m=[0]*(len(s)+1); n=0
        for i,ch in enumerate(s):
            m[i]=n
            if rng.random()<d:
                k=rng.random()
                if k<0.9: o.append(rng.choice([x for x in 'ACGT' if x!=ch])); n+=1
                elif k<0.95: o.append(ch+rng.choice('ACGT')); n+=2
            else: o.append(ch); n+=1
        m[len(s)]=n; return ''.join(o),m
    def markov(s):                         # random sequence with the same dinucleotide frequencies
        nx=collections.defaultdict(list)
        for x,y in zip(s,s[1:]): nx[x].append(y)
        o=[s[0]]
        for _ in range(len(s)-1): o.append(rng.choice(nx.get(o[-1]) or s))
        return ''.join(o)
    def emit(arm,items):                   # items: (name, locus, sequence, map)
        with open(arm+'.fa','w') as f,open(arm+'.gtf','w') as g:
            for name,l,s,m in items:
                f.write(f'>{name}\n'+'\n'.join(s[i:i+80] for i in range(0,len(s),80))+'\n'); c,a,b,st,ts=L[l]; o=max(0,a-PAD)
                for k,(t,r,ex) in enumerate(ts):
                    e=[(m[x-o],m[y-o]) if m else (x-o,y-o) for x,y in ex]; at=f'gene_id "{name}"; transcript_id "{name}.{k}"; reads "{r}";'
                    g.write(f'{name}\trustle\ttranscript\t{e[0][0]+1}\t{e[-1][1]}\t.\t{st}\t.\t{at}\n'); [g.write(f'{name}\trustle\texon\t{x+1}\t{y}\t.\t{st}\t.\t{at}\n') for x,y in e if y>x]
        print(arm,len(items),'contigs',flush=True)
    sq=lambda g:seq(L[g][0],L[g][1]-PAD,L[g][2]+PAD); D=[1,3,5,10,15,20,25,30]
    own=[(f's{i}',g,sq(g),None) for i,(g,_,_) in enumerate(S)]; emit('S',own)
    cop=[]; w=open('pairs.tsv','w')
    for i,(g,gi,n) in enumerate(S): s,m=mutate(own[i][2],D[i%8]/100); cop.append((f'c{i}',g,s,m)); w.write(f's{i}\tc{i}\t{D[i%8]}\t{n}\n')
    w.close(); emit('P',own+cop)
    mem=[]
    for d in csv.DictReader(open(RUN+'.fam.copies.tsv'),delimiter='\t'):
        if d['gene_id'] in L and d['gene_id'] not in mem: mem.append(d['gene_id'])
    ms=set(mem); mem=[g for g in mem if alone(g,ms) and L[g][2]-L[g][1]<=300000]
    R=[(f'm{i}',g,sq(g),None) for i,g in enumerate(mem)]; emit('R',R); emit('N',[(n,g,markov(s),None) for n,g,s,_ in R])
