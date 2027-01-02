#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 08:00:00 -J tc_orang -p singlenode -o %x.%j.out
set -uo pipefail; C=/anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/trees; . $C/config.sh; P0=$PATH; . ~/trees_check/jobs/env.sh; TP=$PATH; PATH=$P0
cd ~/trees_check/uneven; T="python3 $C/../code/pages/trees/jobs/tree.py"; O=orang; mkdir -p $O fa; D=/dev/shm/tcO.$$; mkdir -p $D; trap 'rm -rf $D' EXIT
g() { case $1 in SSY) echo $SSY_FA;; MFA) echo $MFA_FA;; *) fa $1;; esac; }
S="PPY HSA PTR PPA GGO PAB SSY MFA"
for a in $S; do [ -s lift/$a/x.lift.tsv ] || { echo "no lift $a"; exit 1; }; done
$T select $C/asm/PPY/g.final.gtf $O/chosen.gtf lift/{PPY,HSA,PTR,PPA,GGO,PAB}/x || exit 1
for a in $S; do $T seqs lift/$a/x $O/chosen.gtf "$(g $a)" fa/$a.fa || exit 1; done
$T split $D/loci --need PPY,HSA,PTR,PPA,GGO,PAB $(for a in $S; do echo $a=fa/$a.fa; done) || exit 1
find $D/loci -name '*.fa' | xargs -P 72 -I{} sh -c 'mafft --auto --quiet --thread 1 {} > {}.aln'
( cd $D/loci; for f in *.fa.aln; do mv $f ${f%.fa.aln}.aln; done ); echo "mafft $SECONDS s"
tar czf $O/loci.tar.gz -C $D loci
export PATH=$TP
python3 uneven.py sites $D/loci $O/chosen.gtf orang.sites.tsv || exit 1
python3 ../jobs/pars.py $D/loci $O/chosen.gtf $O/pars || echo "pars failed"   # chromosome table is for human names
# gene trees as for the page (genes with all eight species), without the bootstrap, which does not change the tree
mkdir $D/g; python3 - $D <<'P'
import sys,glob,os; sys.path.insert(0,os.path.expanduser('~/trees_check/jobs')); from pars import read,T
for p in glob.glob(sys.argv[1]+'/loci/*.aln'):
    a=read(p)
    if len(a)==8: open(sys.argv[1]+'/g/'+os.path.basename(p)[:-4]+'.fa','w').write(''.join(f'>{t}\n{a[t].upper()}\n' for t in T))
P
cd $D; iqtree3 -S g -m MFP -mset HKY,TN,GTR -mrate E,G,I -T 72 --prefix genes -redo --quiet
cd ~/trees_check/uneven; cp $D/genes.treefile $O/; awk -F'\t' '$2=="DNA" && $NF ~ /\.fa$/{sub(/\.fa$/,"",$NF); print $NF}' $D/genes.iqtree > $O/genes.names; wc -l $O/genes.names $O/genes.treefile; echo "trees $SECONDS s"
