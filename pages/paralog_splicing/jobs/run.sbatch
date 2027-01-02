#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 02:00:00
# sbatch -J STEM -o log/%x.%j.out run.sbatch STEM FASTA : stages families, exonmap, psi on the assemblies of the Assembly tab
set -uo pipefail
for v in $(env | grep -o '^RUSTLE_[A-Z0-9_]*'); do unset $v; done
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH
W=/anvme/workspace/v138da13-rustle; N=$W/pages_runs/paralog; C=$W/pages_runs; n=$1; D=$N/run/$n; p=$C/comparison/runs/$n/def/x; bam=$C/comparison/bam/$n.bam
mkdir -p $D; cp $p.gtf $p.families.gtf $p.final.gtf $D/ || exit 1; touch $D/x.families.gtf
ln -sfn $bam.as_table.tsv $D/x.molecules.tsv; ln -sfn $bam.as_table.tsv.asbin $D/x.molecules.tsv.asbin
for st in families exonmap psi; do
  bash $C/code/tools/rustle_pipeline.sh $st --bam $bam --fasta $2 --out $D/x --threads 72 --bin $C/bin > $D/$st.out 2>&1; r=$?; echo "$st exit $r $SECONDS s"; [ $r = 0 ] || { tail -5 $D/$st.out; exit 1; }
done
cat $D/x.fam.psi.log; [ -s $D/x.fam.psi.tsv ] && echo finished || echo "psi FAILED"
