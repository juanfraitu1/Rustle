#!/bin/bash
#SBATCH -p singlenode -N1 -t 03:00:00 -J psv_real
# real reads: ms lead of the primary in three samples (gaps.py) and the PSV votes of HG002 reads of known origin (real_hg.py) -> $PSV_RUN/real
set -euo pipefail
source ${SLURM_SUBMIT_DIR:-.}/env.sh
: "${PSV_REAL_READS:?}" "${PSV_REAL_BAM:?}" "${PSV_WTC11_BAM:?}" "${PSV_A119B_BAM:?}" "${PSV_HG002_BAM:?}"; export PSV_REAL_READS PSV_REAL_BAM
mkdir -p $PSV_RUN/real; cd $PSV_RUN/real
python3 $J/real_hg.py > hg_truth.tsv & python3 $J/gaps.py $PSV_WTC11_BAM 1 WTC11_r1.tsv & python3 $J/gaps.py $PSV_A119B_BAM 20 A119b.tsv & python3 $J/gaps.py $PSV_HG002_BAM 20 HG002.tsv &
wait; echo done $SECONDS; wc -l *.tsv
