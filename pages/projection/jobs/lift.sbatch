#!/bin/bash -l
# sbatch lift.sbatch TARGET: Liftoff and Rustle on the same files, one after the other, 32 threads each
#SBATCH -J p_lift -N1 -p singlenode -t 6:00:00 -o %x.%j.log
unset SLURM_EXPORT_ENV; set -euo pipefail
D=${PROJECTION_DIR:?}; T=$1; R=$D/runs/$T; mkdir -p $R/lo $R/ru; cd $R
E=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs; export PATH=$E/default/bin:$PATH:$E/bench/bin
for x in lo ru; do cp $D/in/{human,$T}.fa $D/in/human.gff3 $x/; samtools faidx $x/human.fa; samtools faidx $x/$T.fa; done   # own copies: no shared index
TM=$HOME/.pixi/bin/time
$TM -v liftoff -g lo/human.gff3 -o liftoff.gff3 -u liftoff.unmapped.txt -dir lo/inter -p 32 lo/$T.fa lo/human.fa 2> liftoff.log
$TM -v ~/rustle_target/release/rustle minilift lift ru/human.fa ru/human.gff3 ru/$T.fa rustle.gff3 --threads 32 --keep ru/inter 2> rustle.log
grep -hE 'Elapsed|Maximum res|User time' liftoff.log rustle.log; wc -l *.gff3; rm -r lo ru; echo LIFT_DONE $T
