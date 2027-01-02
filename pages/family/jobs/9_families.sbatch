#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 03:00:00 -J rest_fam -o /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/rest/log/%x.%j.out
# fam.sbatch SHORT SAMPLE GENOME SEDEF [dna] : stage families on the main assembly (base), and family-wise assembly (dna, as family_three_exons_page one.sbatch)
# The switch names are those of the copy of Rustle it runs (5f111084); a newer one stops on them and prints the new word (header of tools/rustle_pipeline.sh).
W=/anvme/workspace/v138da13-rustle; R=/anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c; D=$R/rest; C=$R/comparison; . $W/r1662_edgemiss/env.sh; export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1; for v in $(env | grep -o '^RUSTLE_[A-Z0-9_]*'); do unset $v; done; S=$1 n=$2 f=$(readlink -f $3) sd=$4; p=$C/runs/$n/def/x
go() { d=$D/fam/$S/$1; shift; rm -rf $d; mkdir -p $d; cp $p.gtf $p.ranked.gtf $p.families.gtf $p.final.gtf $d/; touch $d/x.families.gtf; ( [ $sd = - ] || export RUSTLE_SEDEF_BED=$sd; env "$@" bash $R/code/tools/rustle_pipeline.sh families --bam $C/bam/$n.bam --fasta $f --out $d/x --bin $R/bin --threads 72 > $d.log 2>&1 ); r=$?; echo "$S $(basename $d) exit $r $SECONDS s"; grep -iE 'family-wise|WARN|FAILED' $d.log | cut -c1-300; [ $r = 0 ] && [ -s $d/x.fam.loci.tsv ]; }
go base RUSTLE_FAMILY_MEMBERS=0 || exit 1
[ "${5:-}" = dna ] || { echo finished; exit 0; }
go dna RUSTLE_FAMILY_MEMBERS=dna RUSTLE_FAMILY_PRIMED_DROP=1 && [ -s $d/x.family_members.gtf ] || exit 1
cat $p.families.gtf $d/x.family_members.gtf $(ls $d/x.family_members.primed.gtf 2>/dev/null) > $d/truth.gtf; echo "$S added $(grep -cP '\ttranscript\t' $d/x.family_members.gtf)"; echo finished
