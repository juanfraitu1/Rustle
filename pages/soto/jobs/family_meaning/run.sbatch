#!/bin/bash
#SBATCH -J r2619 -N1 -t 2:00:00 -o %x.%j.out
# row 2619: exon links of Soto's recipe at three SD conditions; every coding sequence aligned to the genome
set -euo pipefail
cd /anvme/workspace/v138da13-rustle/r2619_soto_family_meaning
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$PATH
I=/anvme/workspace/v138da13-rustle/soto_inputs; R="$HOME/rustle_target/release/rustle soto"; G=$I/t2t-chm13-v1.0.fa; S1C=$HOME/Rustle/bench/soto/soto_famCN_S1C.tsv; n=$(nproc)
mkdir -p tmp
$I/bigBedToBed $I/sd.bb stdout | awk -F'\t' -v OFS='\t' '$1 !~ /^chr[XYM]$/{print $1,$2,$3}' | sort -k1,1 -k2,2n | awk -v OFS='\t' '$1==c&&$2<=e{if($3>e)e=$3;next}{if(c!="")print c,s,e;c=$1;s=$2;e=$3}END{print c,s,e}' > sd90.bed
awk -v OFS='\t' '$1 !~ /^chr[XYM]$/{print $1,0,$2}' $G.fai > all.bed
cp $I/sd98_v1.bed sd98.bed
awk '{t+=$3-$2}END{print FILENAME,NR,t}' sd98.bed; awk '{t+=$3-$2}END{print FILENAME,NR,t}' sd90.bed
$R genesets --truth $S1C --out-eligible s1c.eligible.tsv --out-full s1c.full.tsv
for k in sd98 sd90 all; do
  $R edges --annot $I/cat_v4.bed --sd98-bed $k.bed --x-chrom chrX --skip-chroms chrY,chrM --genome $G --threads $n --work tmp/$k --out-shared $k.edges.tsv
done
python3 cds.py $I/cat_v4.bed $HOME/data/denovo_eval/chm13_readthrough.ids $G > cds.fa
grep -c '>' cds.fa
minimap2 -c -x splice -uf -G 200k -N 300 -p 0.02 -f 2000 -t $n $G cds.fa > cds.paf
wc -l cds.paf; echo DONE
