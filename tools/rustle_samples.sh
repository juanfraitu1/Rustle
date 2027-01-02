#!/bin/bash
# rustle_samples.sh — multi-sample runs: pool, then split (docs/superpowers/specs/2026-11-02-multi-sample-design.md).
# Called by tools/rustle_pipeline.sh when --bam holds a comma; the same arguments plus --samples:
#   tools/rustle_pipeline.sh all  --bam a.bam,b.bam [--samples A,B] --fasta G --out PREFIX [options]
#   tools/rustle_pipeline.sh pool --bam a.bam,b.bam [--samples A,B] --out PREFIX            (the pooled BAM only)
# copy-table --samples A,B --out PREFIX rebuilds PREFIX.copy_counts.tsv from PREFIX.samples/.
# all = pool -> `all --to families` on PREFIX.pooled.bam (seeded as one sample is) -> assign once per sample on the shared catalog
# (PREFIX.samples/<S>.assign.*) -> PREFIX.counts.tsv (rustle sample-counts on PREFIX.final.gtf, else PREFIX.gtf) ->
# PREFIX.copy_counts.tsv. BAMs must share the genome (@SQ lines), be indexed, hold mapped reads and share no read name.
# v1 limits: no --candidates, --legacy-catalog, --as-table, --to / --from; the flag stage is not run.
set -euo pipefail
export LC_ALL=C
# run a copy of this script, so an edit or `git pull` during a multi-hour run cannot change the lines bash has yet to read
# (round 14 audit; the driver does the same, round 9)
if [ "${RS_SNAPSHOT:-}" != "$0" ]; then
  export RS_DIR RS_SNAPSHOT RS_OWNER_PID=$$; RS_DIR=$(cd "$(dirname "$0")" && pwd)
  RS_SNAPSHOT=$(mktemp "${TMPDIR:-/tmp}/rustle_samples.XXXXXX") && cp -p "$0" "$RS_SNAPSHOT" && exec bash "$RS_SNAPSHOT" "$@"
fi
if [ "${RS_OWNER_PID:-}" = "$$" ]; then trap 'rm -f "$RS_SNAPSHOT"' EXIT; fi
STAGE=${1:?stage}; shift
say() { echo "[rustle_samples] $*" >&2; [ -n "${OUT:-}" ] && echo "$(date '+%F %T') $*" >> "$OUT.samples.log"; return 0; }
die() { echo "[rustle_samples] $*" >&2; exit 2; }
BAMS=""; AVOID=""; AVOID_REPEATS=""; AVOID_CLASSES=SINE,LINE; NAMES=""; OUT=""; BIN="${RUSTLE_BIN:-$RS_DIR/../target/release}"; THREADS=4; REST=()
while [ $# -gt 0 ]; do
  case "$1" in
    --bam) BAMS=$2; shift 2;; --avoid) AVOID=$2; [ -s "$AVOID" ] || die "--avoid: no such BED, or an empty one: '$AVOID'"; shift 2;; --samples) NAMES=$2; shift 2;; --out) OUT=$2; shift 2;;
    --avoid-repeats) AVOID_REPEATS=$2; [ -s "$AVOID_REPEATS" ] || die "--avoid-repeats: no such file, or an empty one: '$AVOID_REPEATS'"; shift 2;; --avoid-classes) AVOID_CLASSES=$2; shift 2;;
    --bin) BIN=$2; REST+=("$1" "$2"); shift 2;; --threads) THREADS=$2; REST+=("$1" "$2"); shift 2;;
    --candidates|--legacy-catalog|--to|--from|--as-table) die "$1 is not supported in multi-sample runs (v1; the as-table is built from the pooled BAM)";;
    *) REST+=("$1"); shift;;
  esac
done
case "$STAGE" in all|pool|copy-table) ;; *) die "multi-sample runs use the stages all or pool (got '$STAGE')";; esac
[ -n "$OUT" ] || die "need --out"
# PREFIX.copy_counts.tsv from PREFIX.samples/<S>.assign.quant.tsv: family_id copy_index copy_tid, then <S>_reads <S>_abundance
# (n_reads_hard, abundance); a sample without a quant file (or a copy it lacks) gets 0, a family on that sample's assign skip
# list (PREFIX.samples/<S>.assign.skipped.txt: --max-window-records on ITS reads, --low-mem, RUSTLE_ANNOTATED_ONLY,
# RUSTLE_EXCLUDE_BED) gets NA: it was not assigned, which is not zero reads.
copy_table() {
  local names=$1 SD=$OUT.samples tmp=$OUT.copy_counts.tsv.tmp n i=0
  : > "$tmp.ids"
  IFS=',' read -r -a NM <<< "$names"
  for n in "${NM[@]}"; do
    i=$((i + 1)); f=$SD/$n.assign.quant.tsv
    if [ -s "$f" ]; then
      awk -F'\t' -v OFS='\t' -v k=$i 'FNR == 1 { for (j = 1; j <= NF; j++) c[$j] = j; next }
        { print $c["family_id"], $c["copy_index"], $c["copy_tid"], k, $c["n_reads_hard"], $c["abundance"] }' "$f" >> "$tmp.ids"
    else
      say "copy table: no $f, sample $n counted 0"
    fi
    if [ -s "$SD/$n.assign.skipped.txt" ]; then awk -v OFS='\t' -v k=$i 'NF { print "#skip", $1, k }' "$SD/$n.assign.skipped.txt" >> "$tmp.ids"; fi
  done
  awk -F'\t' -v OFS='\t' -v m=$i -v names="$names" '
    $1 == "#skip" { sk[$2, $3] = 1; next }
    { id = $1 OFS $2 OFS $3; if (!(id in seen)) { seen[id] = 1; order[++n] = id; fam[id] = $1 }; r[id, $4] = $5; a[id, $4] = $6 }
    END { split(names, nm, ","); h = "family_id" OFS "copy_index" OFS "copy_tid"
          for (j = 1; j <= m; j++) h = h OFS nm[j] "_reads" OFS nm[j] "_abundance"; print h
          for (x = 1; x <= n; x++) { l = order[x]
            for (j = 1; j <= m; j++) { z = ((fam[order[x]], j) in sk) ? "NA" : 0
              l = l OFS ((order[x], j) in r ? r[order[x], j] : z) OFS ((order[x], j) in a ? a[order[x], j] : z) }
            print l } }' "$tmp.ids" > "$tmp"
  rm -f "$tmp.ids"; mv -f "$tmp" "$OUT.copy_counts.tsv"
}
if [ "$STAGE" = copy-table ]; then [ -n "$NAMES" ] || die "copy-table needs --samples"; copy_table "$NAMES"; exit 0; fi
[ -x "$BIN/rustle" ] || die "no program rustle in $BIN: run \`cargo build --release\`, or name the binaries with --bin or RUSTLE_BIN"
IFS=',' read -r -a B <<< "$BAMS"
if [ -n "$NAMES" ]; then IFS=',' read -r -a S <<< "$NAMES"
else S=(); for b in "${B[@]}"; do n=$(basename "$b"); S+=("${n%.bam}"); done; fi
[ "${#S[@]}" = "${#B[@]}" ] || die "--samples names ${#S[@]} samples for ${#B[@]} BAMs"
declare -A SEEN=()
for n in "${S[@]}"; do
  [[ "$n" =~ ^[A-Za-z0-9._-]+$ ]] || die "sample name '$n' must match [A-Za-z0-9._-]+"
  [ -z "${SEEN[$n]:-}" ] || die "sample name '$n' is used twice (BAM basenames collide: pass --samples)"
  SEEN[$n]=1
done
# the driver locks PREFIX.lock only as the snapshot's owner, which its calls here are not: one lock for the whole run, inherited
mkdir -p "$(dirname "$OUT")"; exec 7>> "$OUT.lock"; flock -n 7 || die "another run is writing $OUT.* (lock $OUT.lock)"
sq0=""
for i in "${!B[@]}"; do
  b=${B[$i]}
  [ -r "$b" ] || die "cannot read BAM '$b'"
  # the binaries open BAM.bai and nothing else (a .csi or x.bai passed here, then failed in every per-sample stage)
  [ -f "$b.bai" ] || "$BIN/rustle" bam-index "$b" --threads "$THREADS" || die "BAM '$b' has no $b.bai and none could be made (above): is it sorted by coordinate?"
  sq=$("$BIN/rustle" bam-contigs "$b") || die "cannot read the header or the index of '$b'"
  n=$(awk -F'\t' '{m += $3} END {print m + 0}' <<< "$sq"); sq=$(cut -f1,2 <<< "$sq" | md5sum)
  [ -z "$sq0" ] || [ "$sq" = "$sq0" ] || die "BAM '$b' (${S[$i]}) has other contigs than '${B[0]}': samples must share the genome"
  sq0=$sq
  [ "$n" -gt 0 ] || die "BAM '$b' (${S[$i]}) holds no mapped reads"
  # long reads only (user 2026-12-19): short reads refused, missing multimappers warned (the driver's check, per sample)
  rc=0; "$BIN/rustle" check-bam "$b" > /dev/null || rc=$?
  [ "$rc" != 3 ] || die "refused: Rustle works on long reads only and '$b' (${S[$i]}) holds short reads"
  [ "$rc" != 4 ] || say "WARNING: '$b' (${S[$i]}) lacks multimappers or =/X CIGARs (above); realign it Rustle's way with: $RS_DIR/rustle_pipeline.sh map --reads $b --reads-type TYPE --fasta FASTA --out NEW"
done
# --avoid BED, --avoid-repeats FILE: each sample without the reads of those regions, before pooling, so assembly, counts and assign read the same reads
[ -z "$AVOID_REPEATS" ] || export RP_AVOID_REPEATS=$AVOID_REPEATS RP_AVOID_CLASSES=$AVOID_CLASSES   # RUSTLE_ON=repeat-links
if [ -n "$AVOID$AVOID_REPEATS" ]; then
  for i in "${!B[@]}"; do
    "$BIN/rustle" avoid-regions "${B[$i]}" "${AVOID:--}" "$OUT.${S[$i]}.avoid.bam" --threads "$THREADS" ${AVOID_REPEATS:+--repeats "$AVOID_REPEATS" --classes "$AVOID_CLASSES"} || die "--avoid / --avoid-repeats $AVOID $AVOID_REPEATS failed on ${B[$i]} (${S[$i]}; above)"
    B[i]=$OUT.${S[$i]}.avoid.bam
  done
fi
key=$(for b in "${B[@]}"; do printf '%s\t%s\t%s\n' "$(readlink -f "$b")" "$(stat -Lc %s "$b")" "$(stat -Lc %Y "$b")"; done)
POOLED=$OUT.pooled.bam
if [ -s "$POOLED" ] && [ -f "$POOLED.bai" ] && [ "$(cat "$OUT.pool.key" 2>/dev/null)" = "$key" ]; then
  say "pool: $POOLED reused (same BAMs)"
else
  say "pool: read-name check over ${#B[@]} samples"
  # `|| exit 3` per BAM: the loop's status is its LAST iteration's, and set -e is off inside $(...)
  dup=$(for i in "${!B[@]}"; do "$BIN/rustle" bam-fastq "${B[$i]}" --threads "$THREADS" --names | sort -u -S 2G --parallel=4 -T "${TMPDIR:-/tmp}" | awk -v s="${S[$i]}" '{print $1 "\t" s}' || exit 3; done |
        sort -k1,1 -S 2G --parallel=4 -T "${TMPDIR:-/tmp}" | awk -F'\t' '!hit && $1 == p && $2 != q {hit = $1 " in " q " and " $2} {p = $1; q = $2} END {print hit}') \
    || die "read-name check failed (see above)"
  [ -z "$dup" ] || die "read name $dup: samples must not share read names"
  rm -f "$OUT.pool.key"
  # `a && b` is exempt from set -e: without the die a failed merge went on to index and key the OLD pool
  # a per-process temporary name (audit 2026-11-19): two runs on one prefix must not write the same .tmp
  trap 'rm -f "$RS_SNAPSHOT" "$POOLED.tmp.$$" "$POOLED.tmp.$$.bai"' EXIT   # a stopped run leaves no half-written copy of all the reads
  { "$BIN/rustle" bam-merge "$POOLED.tmp.$$" "${B[@]}" --threads "$THREADS" && mv -f "$POOLED.tmp.$$" "$POOLED" && mv -f "$POOLED.tmp.$$.bai" "$POOLED.bai"; } || { rm -f "$POOLED.tmp.$$" "$POOLED.tmp.$$.bai"; die "bam-merge failed: $POOLED not updated"; }
  printf '%s\n' "$key" > "$OUT.pool.key"
  say "pool: $POOLED from ${S[*]}"
fi
[ "$STAGE" = pool ] && exit 0

# one snapshot of the driver for every call below (the pooled `all` and each sample's `assign`): a `git pull` during the run
# cannot give them different driver code. The driver sees $0 = RP_SNAPSHOT and runs it as it is; this script removes it.
export RP_DRIVER_DIR=$RS_DIR RP_SNAPSHOT RP_OWNER_PID=$$
RP_SNAPSHOT=$(mktemp "${TMPDIR:-/tmp}/rustle_pipeline.XXXXXX") && cp -p "$RS_DIR/rustle_pipeline.sh" "$RP_SNAPSHOT" || die "cannot write a copy of the driver to ${TMPDIR:-/tmp} (full?)"
trap 'rm -f "${RS_SNAPSHOT:-}" "$RP_SNAPSHOT"' EXIT
P=$RP_SNAPSHOT
say "all: assemble + families on the pooled reads"
# user 2026-12-13 (audit round 5): the pooled reads go through `all --to families`, so they are seeded and layered exactly as
# one sample's reads are (own pool, one-read loci, side products). Until then the two stages were called by name with the pool
# `good`, because `all` needed /usr/bin/time; it has not since 2026-11-06.
bash "$P" all --to families --no-flag --bam "$POOLED" --out "$OUT" "${REST[@]}"
export RP_SWITCHES_CHECKED=1   # the call above named the mistyped switches
# audit 2026-12-13: the count table needs only the assembly and the BAMs, so it is written before the per-sample assign
# runs: one failed sample no longer costs it
GTF=$OUT.final.gtf; [ -s "$GTF" ] && [ ! "$GTF" -ot "$OUT.gtf" ] || GTF=$OUT.gtf
say "counts: per-sample reads on $GTF"
# row 2669: tied reads count as in PREFIX.final.gtf; the genes that share them go beside the table, for the label of `rustle usage` (row 2672)
rm -f "$OUT.counts.shared.tsv"; ties=(--share-ties --shared "$OUT.counts.shared.tsv"); [[ ",${RUSTLE_OFF:-}," != *",gtf-share-ties,"* ]] || ties=()
"$BIN/rustle" sample-counts --threads "$THREADS" --gtf "$GTF" --bam "$(IFS=,; echo "${B[*]}")" --samples "$(IFS=,; echo "${S[*]}")" \
  "${ties[@]}" --out "$OUT.counts.tsv" 2>> "$OUT.samples.log" || die "the per-sample counts failed: $(tail -1 "$OUT.samples.log") (log $OUT.samples.log)"
SD=$OUT.samples; mkdir -p "$SD"
for i in "${!B[@]}"; do
  n=${S[$i]}
  rm -f "$SD/$n".gtf "$SD/$n".families.gtf "$SD/$n".fam.* "$SD/$n".splice.mmi
  for f in "$OUT".gtf "$OUT".families.gtf "$OUT".fam.* "$OUT".splice.mmi; do
    [ -e "$f" ] && ln -sfn "$(readlink -f "$f")" "$SD/$n${f#"$OUT"}"
  done
  say "assign: $n"
  # the catalog comes from the pooled reads: a copy silent in this sample is expected (copy_assign RUSTLE_SHARED_CATALOG)
  RUSTLE_SHARED_CATALOG=1 bash "$P" assign --bam "${B[$i]}" --out "$SD/$n" "${REST[@]}"
done
copy_table "$(IFS=,; echo "${S[*]}")"
say "done: $OUT.counts.tsv, $OUT.copy_counts.tsv, per-sample assign in $SD/ (flag stage not run in multi-sample mode)"
