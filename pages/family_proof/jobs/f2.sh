. /anvme/workspace/v138da13-rustle/r1662_edgemiss/env.sh; cd /anvme/workspace/v138da13-rustle/r2662_family_proof; mkdir -p f2; B=~/rustle_target/release/rustle; R=../r2643_family_wise_switch/runs
for s in a1 hg; do python3 - $s <<'P'
import sys,random
s=sys.argv[1]; L=open(f'../r2643_family_wise_switch/runs/{s}/def/x.fam.copies.tsv').read().splitlines(); h,L=L[0],[l.split('\t',1) for l in L[1:]]
for k in range(1,21):
    f=[a for a,_ in L]; random.Random(k).shuffle(f); open(f'f2/{s}.{k}.tsv','w').write('\n'.join([h]+[a+'\t'+b for a,(_,b) in zip(f,L)])+'\n')
P
cat ../pages_runs_2026-12-23b/comparison/runs/$([ $s = a1 ] && echo A119b || echo HG002_kinnex.t2t)/def/x.families.gtf $R/$s/dna/x.family_members.gtf > f2/$s.gtf
$B pair-score --species human --wide-level eutheria --gtf f2/$s.gtf $R/$s/def/x.fam.copies.tsv f2/$s.*.tsv > f2/$s.score 2> f2/$s.err & done; wait; head -5 f2/*.score
