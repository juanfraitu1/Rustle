#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 08:00:00 -J tc_B -p singlenode -o %x.%j.out
set -uo pipefail; . ~/trees_check/jobs/env.sh; O=$H/out/B; mkdir -p $O; cd $O
one() { c=$1; f=$W/r2450_ren_paralogs/b/results/cluster_$c/msa/msa.shared_region.trimal.fa
  awk '/^>/{k=($1 ~ /^>(CHM13|PTR|PPA|GGO|PPY|PAB|SSY|MFA)_/); gsub(/:/,"_",$1); if(k)print $1; next} k{print toupper($0)}' $f > $c.fa
  iqtree3 -s $c.fa -m MFP -B 1000 --alrt 1000 -T 4 --prefix $c.ml -redo --quiet
  iqtree3 -s $c.fa -m JC -T 4 --prefix $c.jc -redo --quiet
  mpboot -s $c.fa -bb 1000 -pre $c.mp > /dev/null 2>&1
  mkdir -p phi.$c; (cd phi.$c; Phi -f ../$c.fa -p 1000 > ../$c.phi 2>&1)
  $RS -e "suppressMessages(library(ape)); x<-read.dna('$c.fa','fasta'); d<-dist.dna(x,'K80',pairwise.deletion=TRUE); d[!is.finite(d)]<-max(d[is.finite(d)]); f<-function(x){d<-dist.dna(x,'K80',pairwise.deletion=TRUE); d[!is.finite(d)]<-max(d[is.finite(d)]); nj(d)}; tr<-nj(d); set.seed(1); tr\$node.label<-boot.phylo(tr,as.matrix(x),f,B=200,quiet=TRUE)/2; write.tree(tr,'$c.nj.nwk')" > $c.nj.log 2>&1
  echo "$c done $SECONDS s"; }
export -f one; export W H RS
ls $W/r2450_ren_paralogs/b/results/*/msa/msa.shared_region.trimal.fa | sed 's/.*cluster_//;s/\/.*//' | xargs -P 18 -I{} bash -c 'one {}'
cat *.ml.treefile > fam.ml.trees; grep -oh '[A-Z0-9]*_h1_[A-Za-z0-9_.-]*' fam.ml.trees | sort -u | awk '{split($1,a,"_"); print $1"\t"(a[1]=="CHM13"?"HSA":a[1])}' > fam.map
astral-pro3 -t 16 -u 2 --root MFA -a fam.map -o fam.astralpro.tre fam.ml.trees > fam.astralpro.log 2>&1; cat fam.astralpro.tre
