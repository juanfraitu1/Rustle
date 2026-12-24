# config.sh: sourced by every job here. Set these for your site; nothing else in jobs/ holds a path.
: "${RUN:?set RUN to the run root (large; runs/, gffc/, guided/, sqanti/, other/ are made under it)}"
: "${RUSTLE:?set RUSTLE to a checkout of the Rustle repository (tools/rustle_pipeline.sh)}"
: "${RUSTLE_BIN:?set RUSTLE_BIN to the folder with the Rustle release binaries}"
PL=$RUSTLE/pages/lib   # the scorers shared by the tabs
SETS=${SETS:-$(dirname "${BASH_SOURCE[0]}")/sets.tsv}   # one line per dataset, see sets.tsv
# Tool folders, put first on PATH when set: samtools + python3 with pysam (TOOLS_BIN), gffcompare 0.12.10 (GFFCOMPARE_BIN),
# SQANTI3 6.1 sqanti3_qc.py (SQANTI_BIN, used only around the SQANTI3 call), StringTie (STRINGTIE_BIN), FLAIR (FLAIR_BIN);
# ISOQUANT = the command that starts IsoQuant.
for d in "${TOOLS_BIN:-}" "${GFFCOMPARE_BIN:-}"; do [ -n "$d" ] && PATH=$d:$PATH; done; export PATH
ISOQUANT=${ISOQUANT:-isoquant}
row() { awk -F'\t' -v n="$1" '$1==n' "$SETS"; }   # the sets.tsv line of one dataset
keep() { if [ "$3" = - ]; then cat "$1"; else awk -F'\t' -v k="$3" 'index($1,k)==1' "$1"; fi > "$2"; }   # keep IN OUT PREFIX: contigs starting with PREFIX (chr = no spike-ins)
