#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 06:00:00 -o /anvme/workspace/v138da13-rustle/yag_depth_2026-12-29/log/%x.%j.out
# sbatch -J LIB asm.sbatch: Rustle (all, defaults of code/COMMIT) and StringTie -L without annotation; targeted libraries also on random parts of their reads (3 seeds)
set -uo pipefail
W=/anvme/workspace/v138da13-rustle; O=$W/yag_depth_2026-12-29; . $W/pages_runs_2026-12-23b/lrgasp/tools/env; export RUSTLE_BIN=$O/bin PATH=$TOOLS_BIN:$PATH PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1
cd $O; n=$SLURM_JOB_NAME; IFS=$'\t' read B FA < <(python3 -c "import lib; print(lib.BAM['$n'], lib.FA('$n'[:3]), sep='\t')" | tail -1)
one() { # TAG BAM THREADS
  local D=$O/run/$n/$1; mkdir -p $D; [ -s $D/rustle.gtf ] && [ -s $D/st.gtf ] && return
  $STRINGTIE -L -p 4 -o $D/st.gtf $2 2> $D/st.log || echo "FAILED st $n $1"
  bash $O/code/tools/rustle_pipeline.sh all --bam $2 --fasta $FA --out $TMPDIR/$1/x --bin $RUSTLE_BIN --threads $3 > $D/rustle.log 2>&1 && cp $TMPDIR/$1/x.final.gtf $D/rustle.gtf || echo "FAILED rustle $n $1"
}
case $n in *_untargeted) mkdir -p $TMPDIR/full; one full $B 64;; *)
  mkdir -p $TMPDIR/full; one full $B 32
  for f in 0.03125 0.0625 0.125 0.25 0.5; do for s in 1 2 3; do t=p$f.s$s; mkdir -p $TMPDIR/$t; samtools view -@4 -b -s $s${f#0} -o $TMPDIR/$t.bam $B; samtools index $TMPDIR/$t.bam; done; for s in 1 2 3; do one p$f.s$s $TMPDIR/p$f.s$s.bam 20 & done; wait; done;; esac
ls run/$n/*/rustle.gtf | wc -l; echo "end $SECONDS s"
