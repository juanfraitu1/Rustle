#!/bin/bash -l
# sbatch cat.sbatch NAME [--augustus]: CAT on the three targets at once
#SBATCH -J p_cat -N1 -p singlenode -t 24:00:00 -o %x.%j.log
unset SLURM_EXPORT_ENV; export TMPDIR=${TMPDIR:-/tmp/$USER}; mkdir -p $TMPDIR
source ${PROJECTION_DIR:?}/jobs/cat_env.sh
N=$1; shift; T=$D/runs/$N; mkdir -p $T; printf '[ANNOTATION]\nhs1 = %s/in/human.gff3\n' $D > $T/config
S=$(date +%s)
cat_run --hal=$D/dl/apes8.hal --ref-genome=hs1 --target-genomes='("GCA_028858775.2","GCA_029281585.2","GCA_028885655.2")' \
 --workers=${W:-12} --maxCores=${M:-24} --config=$T/config --work-dir $T/work --out-dir $T/out "$@"; X=$?
echo "CAT_END $N exit $X seconds $(( $(date +%s)-S ))"; find $T/out -type f | head -40
