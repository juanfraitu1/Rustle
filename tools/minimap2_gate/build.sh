#!/usr/bin/env bash
# tools/minimap2_gate/build.sh -- build `minimap2-gate`: minimap2 2.30 (r1287) + gate.patch, the exon gate that
# `mcl_families --from-gtf` uses for its all-vs-all (docs/archive/2026-11/LEDGER_FAMILIES.md:5797 (FAMILIES_FAST_2026-10-21.md)).
#
#   tools/minimap2_gate/build.sh [BIN_DIR]        default BIN_DIR = ~/.local/bin; needs git, make, a C compiler, zlib headers
#
# The patch adds `--gate FILE` (`name<TAB>start<TAB>end` per exon, 0-based half-open, in the sequence's own coordinates) and
# `--gate-margin INT`: the chains between a query and a target are aligned at base level only when one of them touches a
# listed interval on both sides (+-margin), and `--dp-memo`: a chain whose window bases and seeds equal an earlier chain's
# reuses that alignment, and a DP call whose arguments and sequences equal an earlier call's reuses that result
# (overlapping loci present the same windows many times). On CPUs with AVX2 the dual-affine DP runs an AVX2 build of
# minimap2's SSE4.1 kernel with identical results (MM_KSW_NO_AVX2=1 forces the SSE kernel); the build checks the two
# kernels against each other on 20,000 random cases. gate8: on CPUs with AVX-512BW (and an OS that saves its registers)
# an AVX-512 build of the same kernel runs instead, four 16-cell blocks per register (MM_KSW_NO_AVX512=1 = the AVX2 one;
# about 12 % less all-vs-all CPU on mouse); the build checks it against the SSE4.1 kernel the same way. With --gate, each batch's longest queries are mapped first and a
# query whose chains span >= 10 Mb has its chains aligned on all threads (results identical, written in input order).
# Without the Rustle options the binary writes the stock output byte
# for byte; its version is 2.30-r1287-gate10 (gate7: the index sketches each batch on all threads, same index; gate8: the AVX-512 kernel;
# gate9: the index packs, adds and counts on all threads and, with --gate, the first query batch is read while the index
# is built: same index, same output, human all-vs-all index ready in 7 s instead of 13.5 s; gate10: with --dp-memo,
# MM_DPM_SAVE=F writes the DP call table at the end and MM_DPM_LOAD=F reads one of the same build first, so a second
# all-vs-all of one run reuses the first one's alignments: same output, famreps' CPU 1,885 -> 431 s on human). mcl_families finds it as `minimap2-gate` on PATH (or RUSTLE_MINIMAP2), and
# tools/mm2_shard.sh runs it for any command line carrying --gate.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BIN=${1:-$HOME/.local/bin}
COMMIT=79c9cc186b95f50bd899f69b48eba995ced810c6   # tag v2.30
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
git clone -q https://github.com/lh3/minimap2 "$WORK/minimap2"
git -C "$WORK/minimap2" checkout -q "$COMMIT"
git -C "$WORK/minimap2" apply "$HERE/gate.patch"
# minimap2's Makefile sets INCLUDES / LIBS itself and its link line has no LDFLAGS: a pixi / conda zlib is named here
ZF=(); [ -z "${CONDA_PREFIX:-}" ] || ZF=(INCLUDES="-I$CONDA_PREFIX/include" LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lm -lz -lpthread")
make -C "$WORK/minimap2" -j"${JOBS:-4}" "${ZF[@]}" minimap2 > "$WORK/build.log" 2>&1 || { tail -20 "$WORK/build.log" >&2; exit 1; }
if grep -qw avx2 /proc/cpuinfo 2>/dev/null; then   # the AVX2 DP kernel must return exactly what the SSE4.1 kernel returns
	make -C "$WORK/minimap2" "${ZF[@]}" ksw2_avx2_test >> "$WORK/build.log" 2>&1 || { tail -20 "$WORK/build.log" >&2; exit 1; }
	"$WORK/minimap2/ksw2_avx2_test" 20000 11 || { echo "AVX2 DP kernel differs from the SSE4.1 kernel; not installed" >&2; exit 1; }
fi
if grep -qw avx512bw /proc/cpuinfo 2>/dev/null; then   # and so must the AVX-512 one
	make -C "$WORK/minimap2" "${ZF[@]}" ksw2_avx512_test >> "$WORK/build.log" 2>&1 || { tail -20 "$WORK/build.log" >&2; exit 1; }
	"$WORK/minimap2/ksw2_avx512_test" 20000 11 || { echo "AVX-512 DP kernel differs from the SSE4.1 kernel; not installed" >&2; exit 1; }
fi
mkdir -p "$BIN"
# gate10: a DP call table saved by one run and loaded by the next gives the same PAF with every call reused
( cd "$WORK" && awk 'BEGIN{srand(7); s=""; for(i=0;i<60000;i++) s=s substr("ACGT",int(rand()*4)+1,1); t=""; for(i=1;i<=length(s);i++){c=substr(s,i,1); r=rand(); if(r<0.02) c=substr("ACGT",int(rand()*4)+1,1); else if(r<0.025) c=""; else if(r<0.03) c=c "A"; t=t c}; print ">a\n" s "\n>b\n" t}' > memo.fa \
  && MM_DPM_SAVE=$WORK/memo.dpm minimap2/minimap2 -x asm10 -c --dp-memo -t 4 memo.fa memo.fa > memo1.paf 2> /dev/null \
  && MM_DPM_LOAD=$WORK/memo.dpm minimap2/minimap2 -x asm10 -c --dp-memo -t 4 memo.fa memo.fa > memo2.paf 2> memo2.err \
  && [ -s memo1.paf ] && cmp -s memo1.paf memo2.paf && grep -q " 0 computed" memo2.err ) \
  || { echo "saved DP call table not reused or output differs; not installed" >&2; exit 1; }
install -m 755 "$WORK/minimap2/minimap2" "$BIN/minimap2-gate"
echo "installed $BIN/minimap2-gate ($("$BIN/minimap2-gate" --gate /dev/null --version))"
