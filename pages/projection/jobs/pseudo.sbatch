#!/bin/bash -l
#SBATCH -J p_pseudo -N1 -p singlenode -t 1:30:00 -o %x.%j.log
unset SLURM_EXPORT_ENV; cd ${PROJECTION_DIR:?}
E=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs; export PATH=$E/default/bin:$PATH:$E/bench/bin
S='GBA1|CYP21A2|PMS2|NCF1|VWF|PKD1|CHEK2|SBDS|ABCD1|STRC|OTOA|IDS|PTEN|GAPDH|FTH1|KRT18'
awk -F'\t' -v s="^($S)\$" '{split($9,a,";"); n=""; for(i in a) if(a[i]~/^gene_name=/) n=substr(a[i],11); if(n~s) print}' in/human.gff3 > runs/pseudo/panel.gff3; grep -cP '\tgene\t' runs/pseudo/panel.gff3
for t in PTR GGO PAB; do R=runs/pseudo/$t; mkdir -p $R/lo $R/ru; for x in lo ru; do cp in/$t.fa in/human.fa runs/pseudo/panel.gff3 $R/$x/; samtools faidx $R/$x/$t.fa; samtools faidx $R/$x/human.fa; done
 ~/rustle_target/release/rustle minilift lift $R/ru/human.fa $R/ru/panel.gff3 $R/ru/$t.fa $R/rustle.gff3 --copies --copy-id 0.9 --threads 32 > $R/rustle.log 2>&1; echo rustle $?
 liftoff -g $R/lo/panel.gff3 -o $R/liftoff.gff3 -u $R/unmapped.txt -dir $R/lo/inter -copies -sc 0.9 -p 32 $R/lo/$t.fa $R/lo/human.fa > $R/liftoff.log 2>&1; echo liftoff $?
 python3 jobs/pseudo.py $t Liftoff=$R/liftoff.gff3 Rustle=$R/rustle.gff3 > $R/table.tsv; rm -r $R/lo $R/ru; done; echo PSEUDO_DONE
