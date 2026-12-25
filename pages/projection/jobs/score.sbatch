#!/bin/bash -l
# sbatch score.sbatch TOOL=FILE_PATTERN ... ({T} = target): scores the three targets
#SBATCH -J p_score -N1 -p singlenode -t 1:00:00 -o %x.%j.log
unset SLURM_EXPORT_ENV; cd ${PROJECTION_DIR:?}
P=~/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin/python3
for x in PTR:9598:GCA_028858775.2 GGO:9595:GCA_029281585.2 PAB:9601:GCA_028885655.2; do IFS=: read t tax g <<< $x
 a=(); for p in "$@"; do p=${p//'{T}'/$t}; a+=("${p//'{G}'/$g}"); done; $P jobs/score.py $t $tax runs/$t "${a[@]}" > runs/$t/score.log 2>&1 & done; wait; tail -n 3 runs/*/score.log; echo SCORE_DONE
