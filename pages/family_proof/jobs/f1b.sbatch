#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 00:30:00 -J r2662q -o /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/rest/proof/%x.%j.out
cd /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/rest/proof; export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$HOME/Rustle/.pixi/envs/bench/bin:$PATH
python3 mini2.py || exit 1; samtools faidx Q.fa
for x in 10 20; do ( RUSTLE_FAMILIES_PRESET=asm$x /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/bin/rustle mcl-families --from-gtf Q.gtf --fasta Q.fa --threads 36 --min-exonic-bp 1 --min-shared-exon-frac 0.0 --min-exon-share 0.5 --inflation 2.0 --emit-units --out Q$x.fam > Q$x.log 2>&1; echo "Q$x exit $? $SECONDS s" ) & done; wait
