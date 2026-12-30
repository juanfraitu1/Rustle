#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 01:00:00 -J rest_missed -o /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/rest/log/%x.%j.out
# reads and bases at the parents' heterozygous sites without a call (row 2577 step 0): the old site list as a check of the command, then today's
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$PATH; X=/anvme/workspace/v138da13-rustle/r2577_haplotypes_recall; F=/anvme/workspace/v138da13-rustle/r2501_phased_fresh_hg03050; G=/anvme/workspace/v138da13-rustle/home_moved/data/chm13/chm13v2.0.fa; mkdir -p /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/rest/missed; cd /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/rest/missed
cp $X/sub.dump.tsv old.dump; awk -F'\t' '$1=="truth"&&$6=="missed"' /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/rest/phase/dev/base/dump.tsv > new.dump; wc -l new.dump
export F G; one() { samtools mpileup -d 100000 -q 20 -Q 0 -B -r $2 -l $1.bed -f $G $F/pri.bam 2> /dev/null > $1.$2.pile; }; export -f one
for k in old new; do awk '{print $2"\t"$3"\t"$3+1}' $k.dump | sort -k1,1 -k2,2n > $k.bed; done
for k in old new; do for c in $(seq -f 'chr%.0f' 1 22); do echo $k $c; done; done | xargs -P 44 -L1 bash -c 'one $0 $1'
for k in old new; do for c in $(seq -f 'chr%.0f' 1 22); do cat $k.$c.pile; done | python3 $X/step0.py $k.dump > $k.missed.tsv; done; rm -f *.pile
for k in old new; do mkdir -p $k; cp $k.missed.tsv $k/missed.tsv; ( cd $k; echo "== $k"; python3 $X/s0tab.py ); done; ( mkdir -p asof; cp $X/missed.tsv asof/; cd asof; echo "== stored"; python3 $X/s0tab.py ); echo finished
