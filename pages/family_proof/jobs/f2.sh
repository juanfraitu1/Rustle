. /anvme/workspace/v138da13-rustle/r1662_edgemiss/env.sh; cd /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/rest/proof; mkdir -p f2; B=/anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/bin/rustle; R=../fam
for s in a1 hg; do python3 - $s <<'P'
import sys,random
s=sys.argv[1]; L=open(f'../fam/{s}/base/x.fam.copies.tsv').read().splitlines(); h,L=L[0],[l.split('\t',1) for l in L[1:]]
for k in range(1,21):
    f=[a for a,_ in L]; random.Random(k).shuffle(f); open(f'f2/{s}.{k}.tsv','w').write('\n'.join([h]+[a+'\t'+b for a,(_,b) in zip(f,L)])+'\n')
P
cat ../../comparison/runs/$([ $s = a1 ] && echo A119b || echo HG002_kinnex.t2t)/def/x.families.gtf $R/$s/dna/x.family_members.gtf > f2/$s.gtf
$B pair-score --species human --wide-level eutheria --gtf f2/$s.gtf $R/$s/base/x.fam.copies.tsv f2/$s.*.tsv > f2/$s.score 2> f2/$s.err & done; wait; head -5 f2/*.score
