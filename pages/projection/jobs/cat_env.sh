# source me: cat_run ARGS... = CAT's luigi entry in its container (binaries) with the pixi python (CAT 598c5979)
D=${PROJECTION_DIR:?}
PY=${CAT_PYTHON_ENV:?}   # pixi environment with CAT 598c5979 (pip install --no-deps -e), python 3.7, toil 5.0.0, ucsc-fasize, ucsc-hgloadchain
cat_run() { apptainer exec --cleanenv -B ${BIND:?},$TMPDIR --env "PREPEND_PATH=$PY/bin,PYTHONNOUSERSITE=1,TMPDIR=$TMPDIR,MPLBACKEND=Agg,LUIGI_CONFIG_PATH=$D/cat_src/luigi.cfg,OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1" --pwd $D/cat_src $D/cat.sif "$PY/bin/luigi" --module cat RunCat --binary-mode local --local-scheduler "$@"; }
