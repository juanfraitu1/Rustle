# config.sh: sourced by every job here. Set these for your site; nothing else in jobs/ holds a path.
: "${LRGASP_DATA:?set LRGASP_DATA: downloads and references (00_fetch.sh fills ref/ eval/ sub/ reads/; see HOWTO for fig/ sim/ supp/ x/ qref/)}"
: "${LRGASP_RUN:?set LRGASP_RUN: run root (large; map/ c1/ run/ are made under it)}"
: "${RUSTLE:?set RUSTLE to a checkout of the Rustle repository (tools/rustle_pipeline.sh)}"
: "${RUSTLE_BIN:?set RUSTLE_BIN to the folder with the Rustle release binaries}"
# TOOLS_BIN: samtools, minimap2, seqkit, python3 (put first on PATH when set). SQANTI_BIN: SQANTI3 6.1 (sqanti3_qc.py), used only around its call.
# PYTHON: a python3 with numpy, pandas, scipy, statsmodels (05_tables.sbatch); PYTHON_XLSX: one with pandas + openpyxl, when that is another (build_quant.py).
[ -n "${TOOLS_BIN:-}" ] && PATH=$TOOLS_BIN:$PATH; export PATH PYTHONDONTWRITEBYTECODE=1 LRGASP_DATA LRGASP_RUN; PYTHON=${PYTHON:-python3}
R=$LRGASP_DATA/ref; DR="bash $RUSTLE/tools/rustle_pipeline.sh"; T=${SLURM_CPUS_PER_TASK:-16}; BASEPATH=$PATH
# sq NAME IN.gtf REF.gtf GENOME [SQANTI3 options]: SQANTI3 on one GTF, in the current run folder $D
sq() { local k=$1 in=$2 ref=$3 fa=$4; shift 4; $RUSTLE_BIN/rustle chain-eval prep $in $D/$k.in.gtf 2> $D/$k.prep.log
  (cd $D && PATH=${SQANTI_BIN:+$SQANTI_BIN:}$BASEPATH sqanti3_qc.py --isoforms $D/$k.in.gtf --refGTF $ref --refFasta $fa "$@" --report skip -t 22 -d $D/sq_$k -o x > $D/$k.sq.log 2>&1); echo "sqanti $k exit $? at $SECONDS s"; }
