#!/bin/bash -l
#SBATCH -J r2625 -N1 -p singlenode -t 5:00:00 -o %x.%j.log
unset SLURM_EXPORT_ENV; set -euo pipefail; W=/anvme/workspace/v138da13-rustle; cd $W/r2625_lift_copies_pseudogenes_soto; P=$W/r2620_projection/in; I=$W/soto_inputs
E=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs; export PATH=$E/default/bin:$PATH:$E/bench/bin
RU="${RUSTLE:-$HOME/rustle_target/release/rustle}"; md5sum $RU
python3 soto_gff.py $I/cat_v4.bed soto.gff3
$RU minilift lift $I/t2t-chm13-v1.0.fa soto.gff3 $I/t2t-chm13-v1.0.fa runs/soto.rustle.gff3 --copies --copy-id 0.9 --threads 72 > runs/soto.log 2>&1; echo SOTO_DONE
for t in human PTR GGO PAB; do
 $RU minilift lift $P/human.fa $P/human.gff3 $P/$t.fa runs/$t.rustle.gff3 --copies --copy-id 0.9 --threads 72 > runs/$t.rustle.log 2>&1; echo rustle $t; done
lo(){ local t=$1 d=$TMPDIR/$1; mkdir -p $d; cp $P/human.gff3 $d/; cp $P/$t.fa $d/target.fa; cp $P/human.fa $d/source.fa; samtools faidx $d/target.fa; samtools faidx $d/source.fa
 liftoff -g $d/human.gff3 -o runs/$t.liftoff.gff3 -u runs/$t.liftoff.unmapped -dir $d/inter -copies -sc 0.9 -p 36 $d/target.fa $d/source.fa > runs/$t.liftoff.log 2>&1; echo liftoff $t; rm -r $d; }
lo human & lo PTR & wait %1; wait %2; lo GGO & lo PAB & wait %1; wait %2; echo ALL_DONE
