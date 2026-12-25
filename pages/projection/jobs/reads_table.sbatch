#!/bin/bash -l
#SBATCH -J p_rt -N1 -p singlenode -t 1:00:00 -o %x.%j.log
unset SLURM_EXPORT_ENV; W=${WORK_ROOT:?}; cd ${PROJECTION_DIR:?}; export APE_GENOMES=$W/genomes
for t in PTR GGO PAB; do ~/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin/python3 jobs/reads_table.py $t $W/reads/$t/${t}_slim.bam runs/reads/$t/reads.json & done; wait; echo RT_DONE
