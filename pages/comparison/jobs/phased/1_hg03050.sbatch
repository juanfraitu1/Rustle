#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 06:00:00 -J rest_hg03050 -o /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/rest/log/%x.%j.out
# HG03050 (row 2501's alignments): assembly and families at the defaults
W=/anvme/workspace/v138da13-rustle; R=/anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c; D=$R/rest; C=$R/comparison; . $W/r1662_edgemiss/env.sh; export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1; for v in $(env | grep -o '^RUSTLE_[A-Z0-9_]*'); do unset $v; done; o=$D/hg03050; for e in bam bam.bai; do ln -sf $W/r2501_phased_fresh_hg03050/run/hg.$e $o/hg.$e; done
bash $R/code/tools/rustle_pipeline.sh all --to families --no-flag --bam $o/hg.bam --fasta $W/home_moved/data/chm13/chm13v2.0.fa --out $o/x --bin $R/bin --threads 72 > $o/all.log 2>&1; echo "exit $? $SECONDS s transcripts $(grep -cP '\ttranscript\t' $o/x.final.gtf)"; ls -la $o/x.fam.loci.tsv; echo finished
