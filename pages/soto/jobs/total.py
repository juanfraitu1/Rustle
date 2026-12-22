import csv,sys
R=list(csv.DictReader(open(sys.argv[1]),delimiter='\t')); A=list(R[0])[14:]
for s in ('all','compara','hand','soto'):
  for n in (3,10):
    D=[r for r in R if int(r['full'])>=n and (s=='all' or s in r['sets'])]
    if D: print(f'{s} full>={n}: {len(D)}',*[f"{a} {sum(r[a] in 'Fc' for r in D)} ({sum(r[a] in 'Fc' for r in D)/len(D):.3f})" for a in A],sep='  ')
D=[r for r in R if int(r['full'])>=3 and r['exons']=='1']
if D: print('single-exon',len(D),*[f"{a} {sum(r[a] in 'Fc' for r in D)}" for a in A])
print('members',len(R),'detectable (>=3 full reads)',sum(int(r['full'])>=3 for r in R),'no full read',sum(int(r['full'])==0 for r in R))
