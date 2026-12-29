#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 03:00:00 -o /anvme/workspace/v138da13-rustle/usage_page_2026-12-29/log/%x.%j.out
# 2b_flair_quant.sbatch SET SHARD(0-5) | SET join : the flair quantify step of 2_tool.sbatch, three libraries per node (each library is counted on its own)
set -euo pipefail; . /anvme/workspace/v138da13-rustle/usage_page_2026-12-29/jobs/env.sh; D=$N/sets/$1; cd $D; PATH=$FLAIR_PATH:$PATH; L=($(cat libs))
if [ $2 = join ]; then python3 - "${L[@]}" <<'P'
import sys
C={};H=[]
for k in range(6):
    f=open(f'flq{k}.counts.tsv');h=next(f).rstrip('\n').split('\t')[1:];H+=h
    for l in f: x=l.rstrip('\n').split('\t');C.setdefault(x[0],{}).update(zip(h,x[1:]))
assert sorted(H)==sorted(sys.argv[1:])
with open('fl.quant.counts.tsv','w') as o:
    o.write('ID\t'+'\t'.join(H)+'\n');o.writelines(i+'\t'+'\t'.join(v.get(h,'0') for h in H)+'\n' for i,v in C.items())
P
python3 $J/st.py flair fl.isoforms.gtf fl.quant.counts.tsv flair.gtf flair.counts.tsv; exit; fi
X=$D/tmp.flq$2; mkdir -p $X/t; trap 'rm -rf $X' EXIT; for l in ${L[@]:$(($2*3)):3}; do printf '%s\tc\tb\t%s\n' $l $D/lib/$l.fastq; done > $X/man.tsv
flair quantify -r $X/man.tsv -i $D/fl.isoforms.fa -o $D/flq$2 -t 72 --sample_id_only --temp_dir $X/t > flq$2.log 2>&1; echo "$1 $2 done $SECONDS s"
