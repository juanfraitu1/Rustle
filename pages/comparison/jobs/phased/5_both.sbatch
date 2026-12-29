#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 01:00:00 -J both_hap -o /anvme/workspace/v138da13-rustle/phase_both_2026-12-29/%x.%j.out
# 5_both.sbatch BASE OUT : after 2_phase.sbatch dev (BASE = phase/dev/base): both.py's reads aligned to each parent's assembly
set -euo pipefail; W=/anvme/workspace/v138da13-rustle; . $W/r1662_edgemiss/env.sh; F=$W/r2501_phased_fresh_hg03050; J=$W/phase_both_2026-12-29; B=$1 O=$2
python3 -B $J/both.py pick $B $O; samtools view -@ 16 -u -F 0x900 -N $O/names $F/pri.bam | samtools fasta -@ 4 - > $O/reads.fa 2> $O/fasta.log; echo "reads $(grep -c '>' $O/reads.fa) $SECONDS s"
for h in mat pat; do minimap2 -cx splice:hq -uf --secondary=no -G 400k -t ${T:-34} $F/data/HG03050_${h}_hprc_r2_v1.0.1.fa.gz $O/reads.fa > $O/$h.paf 2> $O/$h.log & P="${P:-} $!"; done; for p in $P; do wait $p; done; echo "aligned $SECONDS s"
python3 -B $J/both.py score $O; echo finished
