#!/bin/bash
#SBATCH -p singlenode -N1 -t 01:00:00 -J psv_own
# error-free H molecules on HG002's own haplotypes: is the same sequence at a second HG002 copy? -> $PSV_RUN/own/own.tsv (read by why.py)
set -euo pipefail
source ${SLURM_SUBMIT_DIR:-.}/env.sh
mkdir -p $PSV_RUN/own; cd $PSV_RUN/own
python3 - $J <<'P'
import sys; sys.path.insert(0, sys.argv[1]); from sweep import draw, REPS; import pickle
with open('h.fa', 'w') as w:
    for i, t in enumerate(pickle.load(open('../tpl.pkl', 'rb'))):
        if t[0] == 'H':
            for k in range(REPS['H']): w.write(f'>{i}.{k}\n{draw(t[6], 0, (2600, i, k))}\n')
P
for h in mat pat; do minimap2 -ax splice:hq $MM -p 0.5 -t 36 $PSV_HG002/$h.mmi h.fa 2> $h.log | samtools view -b -o $h.bam - & done; wait
python3 $J/own.py $PSV_RUN/tpl.pkl own.tsv mat=mat.bam pat=pat.bam; awk '{k=$2" "$3" "$4;n[k]++} END{for(k in n)print k,n[k]}' own.tsv; echo done $SECONDS
