#!/bin/bash
#SBATCH -p singlenode -N1 -t 00:30:00 -J psv_self
# set H's reads (0, 1, 5 % error) on the HG002 haplotype each was drawn from -> $PSV_RUN/self/self.tsv; the table it prints is the page's last section
set -eo pipefail
source ${SLURM_SUBMIT_DIR:-.}/env.sh
mkdir -p $PSV_RUN/self; cd $PSV_RUN/self
one() { python3 $J/self.py reads $1 $1.fa; minimap2 -ax splice:hq $MM -p 0.1 -t 36 $PSV_HG002/$1.mmi $1.fa 2> $1.log | samtools view -b -o $1.bam -; for i in $(seq 0 29); do python3 $J/self.py score $1 $1.bam $1.p$i $i 30 & done; wait; }
one mat & one pat & wait
cat mat.p* pat.p* > self.tsv; echo "reads $(cat mat.fa pat.fa | grep -c '>') rows $(wc -l < self.tsv)"; python3 $J/self.py table; echo "done $SECONDS"
