#!/usr/bin/env python3
"""Is a sequence the genome lacks (stage `placed`, PLACED_i) an allele or an extra copy? (register 2590, opt-in)

    placed_label.py PREFIX GENOME.fa BAM PANEL.txt [--threads N]     -> PREFIX.placed.labels.tsv
    placed_label.py --selftest

PANEL.txt: one assembled haplotype per line (FASTA, may be bgzip; other people than the sample). Needs minimap2, pysam.
The spliced form of each sequence (exon blocks of its best cluster read, linked substitutions written in) is searched
in every haplotype (`minimap2 -x splice:hq`; a hit carries it at >= 0.8 of the linked sites covered, >= 0.9 of those
matched). The best hit's place is carried to the genome through 200 kb flanks: `same` = the sequence's own locus (or a
piece missing inside it), `other` = another locus of the genome, `new` = a place where the genome has nothing.
label: allele = >= 0.8 of the votes same + other; extra copy = >= 0.8 new; under 2 votes or neither = undecided.
Measured (FAMILIES.md, "Allele or extra copy, looked up by exons only"): labels right 58 / 59, removed copies called
17 / 18, 0.62 of the sequences labelled; a rare extra copy that few haplotypes carry is called allele or undecided.
"""
import sys,re,collections,os,subprocess,tempfile
from concurrent.futures import ThreadPoolExecutor
FL=200000
def at(bl,d,pos):
    """target position and match of each query position in pos"""
    r={}
    for b in bl:
        a,z=(b[0],b[0]+b[2]-1) if d==1 else (b[0]-b[2]+1,b[0])
        for p in pos:
            if a<=p<=z: r[p]=(b[1]+abs(p-b[0]),b[3])
    return r
def tag(f,k): return next((x[5:] for x in f[12:] if x.startswith(k)),None)
def mm(*a): return subprocess.run(['minimap2',*map(str,a)],capture_output=True,text=True,check=True).stdout.splitlines()
def rs(p): return {l.split('\t')[0]:l.rstrip('\n').split('\t') for l in list(open(p))[1:]}
CS=re.compile(r'(:\d+|\*[a-z][a-z]|[+-][a-z]+|~[a-z]{2}\d+[a-z]{2})')
def walk(f,cs):
    q=int(f[2]) if f[4]=='+' else int(f[3])-1; d=1 if f[4]=='+' else -1; t=int(f[7]); out=[]
    for o in CS.findall(cs):
        if o[0]==':': n=int(o[1:]); out.append((q,t,n,True)); q+=d*n; t+=n
        elif o[0]=='*': out.append((q,t,1,False)); q+=d; t+=1
        elif o[0]=='+': q+=d*(len(o)-1)
        elif o[0]=='-': t+=len(o)-1
        else: t+=int(o[3:-2])
    return out,d
def splice(blocks,subs,fetch):
    """blocks [(a,b)] 0-based, subs {pos: base} -> sequence with the bases written in, positions of the bases in it"""
    s='';P=[]
    for a,b in blocks:
        x=list(fetch(a,b).upper())
        for p,v in subs.items():
            if a<=p<b: x[p-a]=v; P.append(len(s)+p-a)
        s+=''.join(x)
    return s,sorted(P)
def _one(j):
    import pysam
    genome,bam,name,c,locus,sub,want=j; G=pysam.FastaFile(genome); ch=re.match(r'(?:MC_)?DN_(.+)_\d+_\d+',locus).group(1); best=None; seen=0
    with pysam.AlignmentFile(bam) as B:
        for x in B.fetch(ch,min(sub),max(sub)+1):
            if x.query_name not in want or x.is_secondary or x.is_supplementary: continue
            seen+=1; bl=[]
            for a,b in x.get_blocks():
                if bl and a-bl[-1][1]<50: bl[-1][1]=b
                else: bl.append([a,b])
            v=(sum(any(a<=p<b for a,b in bl) for p in sub),sum(b-a for a,b in bl),x.query_name,bl)
            if best is None or v[:3]>best[:3]: best=v
            if seen==len(want): break
    if not best or not best[0]: return None
    q,P=splice(best[3],sub,lambda a,b:G.fetch(ch,a,b))
    return f'>{name}|{c}\n{q}\n',f"{name}|{c}\t{locus}\t{ch}\t{best[3][0][0]}\t{best[3][-1][1]}\t{','.join(map(str,P))}\n"
def query(out,genome,sets):
    from multiprocessing import Pool
    J=[]; n=0
    for s in sets:
        name,calls,tsv,bam=s.split(':'); L=[l.rstrip('\n').split('\t') for l in open(calls)]; h=L[0]
        for l in list(open(tsv))[1:]:
            n+=1; c,_,locus=l.split('\t')[:3]; r=L[1+int(c.split('_')[1])]
            key='rep_sites' if 'rep_sites' in h and r[h.index('rep_sites')] else 'sites'
            sub={int(m.group(1))-1:m.group(2) for t in r[h.index(key)].split(',') for m in [re.fullmatch(r'(\d+)S([ACGT])',t)] if m}
            if sub: J.append((genome,bam,name,c,locus,sub,set(r[h.index('read_names')].split(','))))
    with Pool(int(os.environ.get('JOBS',16))) as p: R=p.map(_one,J,chunksize=1)
    with open(out+'.fa','w') as g, open(out+'.sites.tsv','w') as w:
        w.write('name\tlocus\tchrom\tstart\tend\tsites\n')
        for r in R:
            if r: g.write(r[0]); w.write(r[1])
    print(n,'sequences,',sum(r is not None for r in R),'with a spliced form')
def hits(sf,paf,hap,fa,out):
    import pysam
    S=rs(sf); F=pysam.FastaFile(fa); H=collections.defaultdict(list)
    for l in open(paf):
        f=l.rstrip('\n').split('\t'); pos=[int(x) for x in S[f[0]][5].split(',')]; r=at(*walk(f,tag(f,'cs:Z:')),pos); ok=[p for p in r if r[p][1]]
        if len(r)<0.8*len(pos) or len(ok)<0.9*len(r): continue
        t=[r[p][0] for p in r]; a,z=min(t),max(t)+1; pad=max(0,2000-(z-a))//2+1; H[f[0]].append((len(ok),int(f[9])/int(f[10]),f[5],max(0,a-pad),min(int(f[6]),z+pad)))
    with open(out+'.hits.tsv','w') as w, open(out+'.win.fa','w') as g:
        for n,v in H.items():
            for k,(m,i,c,a,z) in enumerate(sorted(v,reverse=True)[:10]):
                lo=max(0,a-FL); hi=min(F.get_reference_length(c),z+FL); id=f'{hap}~{n}~{k}'
                w.write(f'{id}\t{hap}\t{n}\t{k}\t{m}\t{i:.5f}\t{c}\t{a}\t{z}\t{a-lo}\t{z-lo}\n'); g.write(f'>{id}\n{F.fetch(c,lo,hi)}\n')
def lift(hf,paf,out):
    """as look.lift; a gap also gets its CHM13 position (where the core would start)"""
    A=collections.defaultdict(list)
    for l in open(paf): f=l.rstrip('\n').split('\t'); A[f[0]].append(f)
    with open(out,'w') as w:
        for l in open(hf):
            l=l.rstrip('\n'); h=l.split('\t'); a,z=int(h[9]),int(h[10]); P=[f for f in A[h[0]] if int(f[2])<=max(0,a-5000) and int(f[3])>=min(int(f[1]),z+5000)]
            if not P: w.write(l+'\tnone\t.\t.\t.\n'); continue
            f=max(P,key=lambda f:int(f[9])); up=f[4]=='+'; q=int(f[2]) if up else int(f[3]); t=int(f[7]); n=0; T=[]; g=None; m=(a+z)//2
            for k,o in re.findall(r'(\d+)([MIDNX=])',tag(f,'cg:Z:')):
                k=int(k); s,e=((q,q+k) if up else (q-k,q)) if o in 'MI=X' else (q,q)
                if o in 'MI=X' and s<=m<e: g=t+(((m-s) if up else (e-m)) if o!='I' else 0)
                if o in 'M=X':
                    x,y=max(s,a),min(e,z)
                    if y>x: n+=y-x; T+=[t+x-s,t+y-s] if up else [t+e-y,t+e-x]
                if o in 'MI=X': q+=k if up else -k
                if o!='I': t+=k
            w.write(l+(f'\tref\t{f[5]}\t{min(T)}\t{max(T)}\n' if n>=0.5*(z-a) else f'\tgap\t{f[5]}\t{g}\t{g}\n'))
def cls(p,s):
    """place row p of a sequence s -> same (own locus, or a piece missing inside it) / other / new / none"""
    if p[11]=='none': return 'none'
    c,a,z=p[12],int(p[13]) if p[13]!='None' else -1,int(p[14]) if p[14]!='None' else -1; own=c==s[2]
    if p[11]=='gap': return 'same' if own and int(s[3])<=a<=int(s[4]) else 'new'
    return 'same' if own and min(z,int(s[4]))-max(a,int(s[3]))>=0.5*min(z-a,int(s[4])-int(s[3])) else 'other'
def label(S,rows,out):
    V=collections.defaultdict(collections.Counter)
    for f in rows:
        if f[3]=='0' and f[2] in S: V[f[2]][cls(f,S[f[2]])]+=1
    n=collections.Counter()
    with open(out+'.tmp','w') as w:
        w.write('sequence\tlocus\tspan\tsites\tsame\tother\tnew\tno_place\tlabel\n')
        for k,s in S.items():
            c=V[k]; v=c['same']+c['other']+c['new']; x='undecided' if v<2 else 'allele' if c['same']+c['other']>=0.8*v else 'extra copy' if c['new']>=0.8*v else 'undecided'; n[x]+=1
            w.write('\t'.join(map(str,[k.split('|')[1],s[1],f'{s[2]}:{s[3]}-{s[4]}',s[5].count(',')+1,c['same'],c['other'],c['new'],c['none'],x]))+'\n')
    os.replace(out+'.tmp',out); return n
def main(P,genome,bam,panel,threads):
    for f in (P+'.placed.calls.tsv',P+'.placed.d/contigs.tsv',genome,bam,panel):
        if not os.path.exists(f): sys.exit(f'placed_label: missing {f}'+(' (run stage placed first)' if 'placed' in f else ''))
    H=[l.strip() for l in open(panel) if l.strip() and l[0]!='#']; miss=[h for h in H if not os.path.exists(h)]
    if miss or len(H)<2: sys.exit(f'placed_label: {panel}: '+(f'no file {miss[0]}' if miss else 'needs at least 2 haplotypes'))
    mm2=os.environ.get('RUSTLE_MINIMAP2','minimap2'); per=min(14,threads); os.environ['JOBS']=str(threads)
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(P))) as d:
        query(d+'/q',genome,[f'x:{P}.placed.calls.tsv:{P}.placed.d/contigs.tsv:{bam}']); S=rs(d+'/q.sites.tsv')
        if not S: sys.exit('placed_label: no sequence has a linked substitution; nothing to label')
        def one(i):
            o=f'{d}/h{i}'
            with open(o+'.paf','w') as w: subprocess.run([mm2,'-x','splice:hq','-N','50','-p','0.3','-c','--cs','-I','8G','-t',str(per),H[i],d+'/q.fa'],stdout=w,stderr=subprocess.DEVNULL,check=True)
            hits(d+'/q.sites.tsv',o+'.paf',f'h{i}',H[i],o); os.remove(o+'.paf')
        with ThreadPoolExecutor(max(1,threads//per)) as e: list(e.map(one,range(len(H))))
        with open(d+'/all.fa','w') as g, open(d+'/all.hits','w') as w:
            for i in range(len(H)): g.write(open(f'{d}/h{i}.win.fa').read()); w.write(open(f'{d}/h{i}.hits.tsv').read())
        with open(d+'/all.paf','w') as w: subprocess.run([mm2,'-x','asm5','-r2k,200k','-c','--secondary=no','-I','8G','-t',str(threads),genome,d+'/all.fa'],stdout=w,stderr=subprocess.DEVNULL,check=True)
        lift(d+'/all.hits',d+'/all.paf',d+'/places.tsv'); n=label(S,[l.rstrip('\n').split('\t') for l in open(d+'/places.tsv')],P+'.placed.labels.tsv')
    print(f"placed_label: {len(S)} sequences in {len(H)} haplotypes: allele {n['allele']}, extra copy {n['extra copy']}, undecided {n['undecided']} -> {P}.placed.labels.tsv")
def selftest():
    import random,pysam
    R=random.Random(3); rnd=lambda n:''.join(R.choice('ACGT') for _ in range(n)); W={'A':'C','C':'G','G':'T','T':'A'}
    ex=[rnd(300) for _ in range(6)]; gene=lambda E,I:''.join(e+(i and 'GT'+i+'AG') for e,i in zip(E,I)); I1=[rnd(1500) for _ in range(5)]+['']; I2=[rnd(1700) for _ in range(5)]+['']
    left,mid,right=rnd(230000),rnd(40000),rnd(240000); A=gene(ex,I1); ref=left+A+mid+right
    pos=[]; mex=[]
    for e in ex: mex.append(''.join(W[c] if i in(50,170) else c for i,c in enumerate(e)))
    sub={}; o=230000
    for e,m,i in zip(ex,mex,I1):
        sub.update({o+j:m[j] for j in(50,170)}); pos.append((o,o+300)); o+=300+len(i)+4
    q,P=splice(pos,sub,lambda a,b:ref[a:b]); assert q==''.join(mex) and len(P)==12
    rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1]
    # new: the copy has introns of its own (what row 2589 missed); own: the allele; gone: not there; tail: a repeated piece inside the gene
    H={'own':left+gene(mex,I1)+mid+right,'new':left+A+mid[:20000]+gene(mex,I2)+mid[20000:]+right,'rev':rc(left+A+mid[:20000]+gene(mex,I2)+mid[20000:]+right),'gone':ref}
    here=os.getcwd()
    with tempfile.TemporaryDirectory() as d:
        os.chdir(d); w=lambda n,x:open(n,'w').write(x); w('r.fa',f'>c\n{ref}\n'); w('q.fa',f'>P\n{q}\n'); w('s.tsv',f'h\nP\tL\tc\t230000\t{230000+len(A)}\t{",".join(map(str,P))}\n'); got={}
        for h,s in H.items():
            w(h+'.fa',f'>x\n{s}\n'); w(h+'.paf','\n'.join(mm('-x','splice:hq','-c','--cs','-N50','-p0.3',h+'.fa','q.fa'))+'\n'); hits('s.tsv',h+'.paf',h,h+'.fa',h)
            w(h+'.w','\n'.join(mm('-x','asm5','-r2k,200k','-c','--secondary=no','r.fa',h+'.win.fa'))+'\n' if os.path.getsize(h+'.win.fa') else ''); lift(h+'.hits.tsv',h+'.w',h+'.o')
            got[h]=[cls(l.rstrip('\n').split('\t'),rs('s.tsv')['P']) for l in open(h+'.o')]
        os.chdir(here)
    assert got=={'own':['same'],'new':['new'],'rev':['new'],'gone':[]},got
    s=['','','c','100','900']; g=lambda p:['']*11+['gap','c',str(p),str(p)]; assert cls(g(500),s)=='same' and cls(g(950),s)=='new'
    S={'x|P':['x|P','L','c','100','900','1,2']}; r=lambda k,c,p:['','','x|P',k,'','','','','','','',*c]
    with tempfile.TemporaryDirectory() as d:
        n=label(S,[r('0',['gap','c','950','950'],0)]*5+[r('1',['ref','c','100','900'],0)]*9,d+'/o'); assert n['extra copy']==1,n
        n=label(S,[r('0',['ref','c','100','900'],0)]*4+[r('0',['gap','c','950','950'],0)],d+'/o'); assert n['allele']==1,n
        n=label(S,[r('0',['ref','c','100','900'],0)],d+'/o'); assert n['undecided']==1,n
    print('placed_label: selftest ok')
if __name__=='__main__':
    a=sys.argv[1:]
    if a==['--selftest']: selftest()
    elif len(a) in (4,6) and (len(a)==4 or a[4]=='--threads'): main(a[0],a[1],a[2],a[3],int(a[5]) if len(a)==6 else 8)
    else: sys.exit(__doc__)
