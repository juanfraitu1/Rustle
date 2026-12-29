#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 01:00:00 -J r2662f1 -o /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29b/rest/proof/%x.%j.out
cd /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29b/rest/proof; export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$HOME/Rustle/.pixi/envs/bench/bin:$PATH
python3 mini.py || exit 1; echo "made $SECONDS s"
for a in S P R N; do ( samtools faidx $a.fa; RUSTLE_FAMILIES_PRESET=asm10 /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29b/bin/rustle mcl-families --from-gtf $a.gtf --fasta $a.fa --threads 18 --min-exonic-bp 1 --min-shared-exon-frac 0.0 --min-exon-share 0.5 --inflation 2.0 --emit-units --out $a.fam > $a.log 2>&1; echo "$a exit $? $SECONDS s" ) & done; wait
