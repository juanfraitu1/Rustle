import sys,re,glob,numpy as np; sys.path.insert(0,sys.path[0]); import pars
run=sys.argv[1]; ch=sys.argv[2]; n=0; w={}
for l in open(run+'/chosen.gtf'):
    if '\ttranscript\t' in l and l.startswith(ch+'\t'):
        g=re.search('transcript_id "([^"]+)"',l).group(1)
        try: a=pars.read(f'{run}/ape_loci/{g}.aln')
        except FileNotFoundError: continue
        L=len(next(iter(a.values()))); m=np.stack([pars.LUT[np.frombuffer(a[t].encode(),np.uint8)] if t in a else np.full(L,15,np.uint8) for t in pars.T])
        n+=int(pars.fitch(pars.TREES[pars.TI],m).astype(int).sum())
print(ch,'steps on the accepted tree, all columns:',n)
