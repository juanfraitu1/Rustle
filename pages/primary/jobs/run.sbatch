#!/bin/bash
#SBATCH -p singlenode -N1 -t 3:00:00 -J hash_pry -o run.%j.out
# sbatch from an empty folder. Every public human testis read (PRJNA911852) with an alignment at PRY or PRY2:
#   1 minimap2 2.30 with three printing lines (print_hash.patch) -> 2 mm_hash.py must give the same numbers, predictions are written
#   3 only then unmodified minimap2 2.30: as sequenced, seeds 1 to 20, 100 other names per read, names ignored -> 4 check.py
set -euo pipefail
export PATH=~/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$PATH
J=~/Rustle/pages/primary/jobs; export PYTHONPATH=$J FAI=$(realpath ~/data/chm13/chm13v2.0.fa.fai); T=~/ws/reads_targeted_yag_PRJNA911852/bam
# before sbatch, on a login node (compute nodes have no internet):
#   git clone --depth 1 -b v2.30 https://github.com/lh3/minimap2 mm230_print && git -C mm230_print apply $J/print_hash.patch
make -C mm230_print -j 16 >/dev/null 2>&1
: > names.txt; for n in HSA_A119c HSA_A014a; do samtools view $T/$n.bam chrY:22907275-22931519 chrY:23326036-23350287 | cut -f1; done | sort -u > names.txt
samtools cat $T/HSA_A119c.bam $T/HSA_A014a.bam | samtools view -b -N names.txt -o all.bam -
samtools view -F 0x900 -b all.bam | samtools fastq - > reads.fq     # fastq turns reverse alignments back
cp ~/data/chm13/chm13v2.0.fa.splice.I8G.mmi $TMPDIR/ref.mmi; I=$TMPDIR/ref.mmi
O="-ax splice:hq -uf --eqx -Y -N 50 -p 0.8 -G 400k --secondary=yes"
mm230_print/minimap2 $O -t 1 $I reads.fq > print.sam 2> print.err
python3 $J/predict.py; sha256sum predictions.tsv; date
which minimap2; minimap2 --version
minimap2 $O -t 64 $I reads.fq > default.sam 2>/dev/null
for s in $(seq 1 20); do minimap2 $O -t 64 --seed $s $I reads.fq > seed$s.sam 2>/dev/null; done
minimap2 $O -t 64 $I renamed.fq | awk '/^@/||int($2/256)%2==0&&int($2/2048)%2==0' | cut -f1-9 > rename.sam 2>/dev/null
minimap2 $O -t 64 --no-hash-name $I renamed.fq | awk '/^@/||int($2/256)%2==0&&int($2/2048)%2==0' | cut -f1-9 > nohash.sam 2>/dev/null
date; python3 $J/check.py > check.txt; cat check.txt; echo DONE
