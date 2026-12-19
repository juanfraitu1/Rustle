#!/bin/bash
#SBATCH --account=open --partition=basic -N1 -n1 -c 32 --mem=96G -t 03:00:00 -o a1.%x.%j.out
# a1.sbatch TAG(hg|wtc1|or) ARM(off|all|long): families stage only, on the assembled GTF of r_sdfit_defaults, then pairscore
set -u; source /scratch/jxi21/fritz_2026-12-15/env.sh
W=$SCR/ws; J=$W/r_sddiag_2026-12-16; R=$W/r_sdfit_defaults_2026-12-16; G=/storage/group/kdm16/default/jxi21; t=$1; arm=$2; O=$J/a1_${t}_$arm; mkdir -p $O
case $t in hg) B=$W/reads/HSA/HG002_kinnex.t2t.bam;; wtc1) B=$W/reads/HSA/WTC11_r1_mm.bam;; or) B=$W/reads/GGO/GGO_mm.bam;; esac
case $t in or) FA=$W/genomes/GGO/GGO.fa; ALL=$G/sd_biser/sedef_out/final.bed; LONG=$J/ggo.sedef.segmental.bed; SP="--species gorilla";;
  *) FA=$HOME/data/chm13/chm13v2.0.fa; ALL=$FRITZ/data/chm13/chm13v2.0.fa.sedef.bed; LONG=$J/sedef.segmental.bed; SP=;; esac
case $arm in off) S=;; all) S=$ALL;; long) S=$LONG;; esac
cp $R/$t/x.gtf $R/$t/x.families.gtf $O/
RUSTLE_SEDEF_BED=$S bash $SCR/Rustle/tools/rustle_pipeline.sh families --bam $B --fasta $FA --out $O/x --bin $SCR/rustle_target/release --threads $SLURM_CPUS_PER_TASK > $O/log 2>&1
echo "$t $arm families exit $? at $SECONDS s"; grep -P "^sd_damp_bed\t" $O/x.fam.params.tsv || echo "sd_damp_bed absent (= off)"
(cd $SCR/Rustle/bench/denovo_eval && python3 pairscore.py $SP --gtf $O/x.families.gtf $O/x.fam.copies.tsv 2> $O/pairscore.err | tee $O/pairscore.txt | tail -2)
