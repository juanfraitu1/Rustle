#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 04:00:00
# usage: sbatch -J lr_NAME 01_map.sbatch NAME   (wtc | es | hsim | msim)   reads -> $LRGASP_RUN/map/NAME/x.bam, the BAMs of the scorecard.
# Run ONCE (row 2413, 14 Dec 2026); a change of a Rustle default does not need it unless the `map` defaults changed.
# wtc = the three WTC11 replicates together; ES_READS = the LRGASP mouse ES cDNA-PacBio reads (fastq.gz), not fetched by 00_fetch.sh.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); [ -f "$H/config.sh" ] || H=$SLURM_SUBMIT_DIR; . $H/config.sh; n=$1; D=$LRGASP_RUN/map/$n; mkdir -p $D; cd $D; X=$LRGASP_DATA
fq() { seqkit seq -w 0 -j 8 | awk 'BEGIN{Q=sprintf("%3000000s",""); gsub(/ /,"I",Q)} NR%2==1{print "@" substr($0,2); next} {print; print "+"; print substr(Q,1,length($0))}'; }   # the simulated reads are FASTA
case $n in
  wtc)  FA=$R/grch38.fa; gzip -dc $X/reads/ENCFF563QZR.fastq.gz $X/reads/ENCFF245IPA.fastq.gz $X/reads/ENCFF370NFS.fastq.gz > $TMPDIR/reads.fq;;
  es)   FA=$R/grcm39.fa; gzip -dc ${ES_READS:?} > $TMPDIR/reads.fq;;
  hsim) FA=$R/grch38.fa; gzip -dc $X/sim/human.PacBio.simulated.fasta.gz | fq > $TMPDIR/reads.fq;;
  msim) FA=$R/grcm39.fa; gzip -dc $X/sim/mouse.PacBio.simulated.fasta.gz | fq > $TMPDIR/reads.fq;;
  *) echo "unknown $n"; exit 2;;
esac
$DR map --reads $TMPDIR/reads.fq --reads-type ccs --fasta $FA --out $D/x --bin $RUSTLE_BIN --threads $T 2> map.log; echo "map exit $? at $SECONDS s; $(tail -1 map.log)"
