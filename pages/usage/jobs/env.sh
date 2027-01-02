W=/anvme/workspace/v138da13-rustle; N=$W/pages_runs/usage; J=$N/jobs; . $W/pages_runs_2026-12-23b/lrgasp/tools/env
export RUSTLE_BIN=$N/bin PATH=$TOOLS_BIN:$PATH PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
R=$LRGASP_DATA/ref; DR="bash /anvme/workspace/v138da13-rustle/pages_runs/code/tools/rustle_pipeline.sh"
fa() { case $1 in cells) echo $R/grch38.fa;; testis) echo $HOME/data/chm13/chm13v2.0.fa;; ont|lb) echo $W/r2345_usage_sequins/ref/ref.fa;; esac; }
