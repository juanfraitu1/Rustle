#!/bin/bash
# bench/copies_default_roster/run.sh — the runner of docs/archive/2026-11/LEDGER_COPIES.md:136 (PREREG_copies_default_roster_2026-10-06.md): copies with read-level truth on the DEFAULT families roster.
#
#   run.sh roster CONTIG   HEAD assemble (the driver's `assemble` flags, --region CONTIG) + the driver's `families` stage -> W/CONTIG/roster.fam.copies.{tsv,fa,regions};
#                          cmp against the stored e163d955 products where they exist
#   run.sh sim CONTIG      bench/sim.py copies on the roster against the whole-genome splice index, seed 20260925, PARTS mapping parts (chr16 4, chr17 3, chrY 8), one part per call:
#                          re-run until it prints "sim complete"
#   run.sh assign CONTIG   the catalog (roster minus copies without reads), the driver's `assign` stage on the simulated BAM (arm copies) and
#                          copy_assign --union-certificate (arm U2, beside)
#   run.sh assign-levers CONTIG   the same assignment with --skip-poa-diagnostic --region-threads 4 (documented byte-identical; Amendment 1); compares with the assign stage's tables when they exist
#   run.sh score CONTIG    bench/copies_default_roster/report.py (RS_COPIES=PREFIX picks another copies arm, e.g. $A.levers) (CONTIG: chr16 = NPIP, chr17 = TBC1D3, chrY = Y)
# Environment: RS_BIN (HEAD release dir), RS_WORK (products). Nothing is read from a RUSTLE_* variable of the calling shell.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); REPO=$(cd "$HERE/../.." && pwd)
BIN=${RS_BIN:-/mnt/linuxdisk/home/juanfraitu/rustle_target_m2/release}
W=${RS_WORK:-/mnt/linuxdisk/tmp/copies_default_roster_2026-10-06}
HB=/mnt/linuxdisk/home/juanfraitu
BAM=$HB/winloci_data/A119b.t2t.bam; FA=$HB/winloci_data/chm13v2.0.fa
INDEX=$HB/npip_ladder/idx/target.splice.mmi
MOL=/mnt/linuxdisk/tmp/rustle_figures/runs/human_A119b/human_A119b.molecules.tsv
CH=/mnt/linuxdisk/tmp/rustle_figures_dev/container_headroom/data/human_A119b
SEED=20260925
POLISH="--assembly-polish full --polish-isoform-fraction 0.02 --polish-mono-shadow --polish-mono-quantile 0.82 --polish-ism-ratio 0.7 --polish-retained-ratio 10"
export TMPDIR=$W/tmp; mkdir -p "$TMPDIR"
export RLOCK_TIMEOUT=${RLOCK_TIMEOUT:-550}
leak=$(env | grep '^RUSTLE_' || true)
[ -z "$leak" ] || { echo "[copies_default_roster] refusing: RUSTLE_* set in the calling environment: $leak" >&2; exit 2; }
grep -qF -- "POLISH=\"$POLISH\"" "$REPO/tools/rustle_pipeline.sh" || { echo "[copies_default_roster] the driver's POLISH differs from this runner's" >&2; exit 2; }
sha() { sha1sum "$1" | cut -d' ' -f1; }
stamp() { for b in copy_assign mcl_families; do echo "$b	$(sha "$BIN/$b")"; done; echo "sim.py	$(sha "$REPO/bench/sim.py")"; echo "score.py	$(sha "$REPO/bench/score.py")"; echo "head	$(git -C "$REPO" rev-parse --short HEAD)"; }
cmd=${1:?roster|sim|assign|score}; C=${2:?contig (chr16|chr17|chrY)}
D=$W/$C; mkdir -p "$D"
R=$D/roster          # the roster: HEAD default assemble + families on the contig
S=$D/sim             # the simulation
# mapping parts (read-disjoint; they only bound one call's wall time): the part count is fixed per contig and measured at ~0.14 s/read plus a ~1 min index load on the repeat-dense rosters
case "$C" in chr16) PARTS=${RS_PARTS:-4};; chr17) PARTS=${RS_PARTS:-3};; chrY) PARTS=${RS_PARTS:-8};; *) PARTS=${RS_PARTS:-4};; esac
A=$D/asg             # the assignment (the driver's assign stage prefix)
case "$cmd" in
roster)
  mkdir -p "$W/mol"; [ -e "$W/mol/mol.tsv" ] || ln -s "$MOL" "$W/mol/mol.tsv"
  len=$(awk -v c="$C" '$1==c{print $2}' "$FA.fai"); [ -n "$len" ] || { echo "contig $C not in $FA.fai" >&2; exit 2; }
  { echo "date	$(date -Is)"; echo "contig	$C"; stamp; } > "$R.run.log"
  /usr/bin/time -v env RUSTLE_GTF_SECONDARY=1 RUSTLE_GTF_SECONDARY_AS_RATIO=0.98 "RUSTLE_GTF_SECONDARY_AS_TABLE=$W/mol/mol.tsv" \
    bash "$REPO/tools/rlock.sh" heavy "$BIN/copy_assign" --assemble-only --region "$C:0-$len" --assembly-junctions strict $POLISH --bridge-regroup f1v2 --gtf-tpm \
    --bam "$BAM" --fasta "$FA" --out "$R" > "$R.assemble.log" 2> "$R.assemble.stderr"
  rm -f "$R".fam.* "$R.families.log"
  /usr/bin/time -v bash "$REPO/tools/rlock.sh" heavy bash "$REPO/tools/rustle_pipeline.sh" families --bam "$BAM" --fasta "$FA" --out "$R" --bin "$BIN" --threads 4 \
    > "$R.driver.log" 2> "$R.driver.stderr"
  echo "[copies_default_roster] roster $C: $(awk 'NR>1' "$R.fam.copies.tsv" | wc -l) copies in $(awk 'NR>1{print $1}' "$R.fam.copies.tsv" | sort -u | wc -l) families"
  case "$C" in
    chr16|chr17) SA=$CH/asm_f1v2/$C/human_A119b.$C; SF=$CH/fam/$C/D;;
    *) SA=""; SF=$CH/repfam/$C/D;;
  esac
  {
    echo "provenance vs the e163d955 container-headroom products (cmp):"
    if [ -n "$SA" ]; then for p in "gtf|$R.gtf|$SA.gtf" "families.gtf|$R.families.gtf|$SA.families.gtf"; do IFS='|' read -r l x y <<< "$p"; if cmp -s "$x" "$y"; then echo "  $l: identical"; else echo "  $l: DIFFERS"; fi; done; fi
    for p in "clusters|$R.fam.clusters.tsv|$SF.fam.clusters.tsv" "loci.gff3|$R.fam.loci.gff3|$SF.fam.loci.gff3" "copies|$R.fam.copies.tsv|$SF.fam.copies.tsv"; do
      IFS='|' read -r l x y <<< "$p"; if [ ! -e "$y" ]; then echo "  $l: no stored product"; elif cmp -s "$x" "$y"; then echo "  $l: identical"; else echo "  $l: DIFFERS"; fi
    done
  } | tee "$R.provenance.txt" ;;
sim)
  [ -s "$R.fam.copies.tsv" ] || { echo "run roster first" >&2; exit 2; }
  { echo "date	$(date -Is)"; echo "seed	$SEED"; stamp; } >> "$S.run.log"
  # the stage's genome-wide mapping, one part per call (the index load, ~1 min, is paid per part); a finished simulation is marked by S.done
  bash "$REPO/tools/rlock.sh" heavy python3 "$REPO/bench/sim.py" copies "$R.fam.copies.tsv" "$R.fam.copies.fa" "$INDEX" "$S" "$SEED" \
    --threads 4 --parts "$PARTS" --max-parts-per-call 1 --reuse-fastq --sibling none >> "$S.log" 2>&1
  if [ -e "$S.done" ]; then echo "[copies_default_roster] sim complete: $(cat "$S.done")"; else echo "[copies_default_roster] sim: parts remain, re-run: $(tail -1 "$S.log")"; fi ;;
assign)
  [ -e "$S.done" ] || { echo "the simulation is not complete" >&2; exit 2; }
  python3 - "$REPO" "$R" "$S" "$D" <<'PY'
import os, shutil, sys
repo, R, S, D = sys.argv[1:5]
sys.path.insert(0, os.path.join(repo, "figures"))
import _copies
cat = _copies.derive_catalog(f"{R}.fam.copies.tsv", f"{R}.fam.copies.fa", S, f"{D}/cat", force=True)
shutil.copy(cat["tsv"], f"{D}/asg.fam.copies.tsv"); shutil.copy(cat["fa"], f"{D}/asg.fam.copies.fa"); shutil.copy(f"{R}.fam.copies.regions", f"{D}/asg.fam.copies.regions")
print(f"[copies_default_roster] catalog: {sum(1 for _ in open(cat['tsv'])) - 1} copies kept, {sum(1 for _ in open(cat['dropped'])) - 1} dropped (no read over their span)")
PY
  rm -f "$A".assign.*
  /usr/bin/time -v bash "$REPO/tools/rlock.sh" heavy bash "$REPO/tools/rustle_pipeline.sh" assign --bam "$S.bam" --fasta "$FA" --out "$A" --bin "$BIN" --threads 4 \
    > "$A.driver.log" 2> "$A.driver.stderr"
  grep -h "assign:" "$A.driver.stderr" | tail -2
  /usr/bin/time -v bash "$REPO/tools/rlock.sh" heavy "$BIN/copy_assign" --bam "$S.bam" --fasta "$FA" --regions "$A.regions.txt" --families "$A.fam.copies.tsv" \
    --copies-fa "$A.fam.copies.fa" --union-certificate --out "$A.union" > "$A.union.log" 2> "$A.union.stderr"
  echo "[copies_default_roster] assign $C: copies $(grep Elapsed "$A.driver.stderr" | awk '{print $NF}'), U2 $(grep Elapsed "$A.union.stderr" | awk '{print $NF}')" ;;
assign-levers)
  # the same copy_assign command as the driver's `assign` stage plus the two documented byte-identical levers of the merged stage's phase 3
  # (`--skip-poa-diagnostic`, `--region-threads`); regions = the driver's (A.regions.txt, written by the assign stage)
  [ -s "$A.regions.txt" ] || { echo "run assign first (it writes $A.regions.txt)" >&2; exit 2; }
  /usr/bin/time -v bash "$REPO/tools/rlock.sh" heavy "$BIN/copy_assign" --bam "$S.bam" --fasta "$FA" --regions "$A.regions.txt" --families "$A.fam.copies.tsv" \
    --copies-fa "$A.fam.copies.fa" --skip-poa-diagnostic --region-threads 4 --out "$A.levers" > "$A.levers.log" 2> "$A.levers.stderr"
  echo "[copies_default_roster] assign-levers $C: $(grep Elapsed "$A.levers.stderr" | awk '{print $NF}'); $(awk -F'\t' 'NR>1 && $4=="assigned"' "$A.levers.assignments.tsv" | wc -l) assigned rows of $(awk 'NR>1' "$A.levers.assignments.tsv" | wc -l)"
  if [ -e "$A.assign.assignments.tsv" ]; then
    for t in assignments families family_join; do
      if cmp -s "$A.levers.$t.tsv" "$A.assign.$t.tsv"; then echo "  $t.tsv: identical to the default assign stage's"; else echo "  $t.tsv: DIFFERS from the default assign stage's"; fi
    done
  fi ;;
assign-skip)
  # Amendment 2: the assignment with one family left out (copy_assign --skip-families) and the byte-identical levers; arms copies ($A.skip) and U2 ($A.skipunion).
  # When the full run exists ($A.assign / $A.levers) the rows of every other family are compared with it (GS5).
  FID=${3:?family id to skip}
  printf '%s\n' "$FID" > "$A.skip.families.txt"
  for arm in skip skipunion; do
    EXTRA=(); [ "$arm" = skipunion ] && EXTRA=(--union-certificate)
    /usr/bin/time -v bash "$REPO/tools/rlock.sh" heavy "$BIN/copy_assign" --bam "$S.bam" --fasta "$FA" --regions "$A.regions.txt" --families "$A.fam.copies.tsv" \
      --copies-fa "$A.fam.copies.fa" --skip-poa-diagnostic --region-threads 4 --skip-families "$A.skip.families.txt" "${EXTRA[@]}" --out "$A.$arm" > "$A.$arm.log" 2> "$A.$arm.stderr"
    echo "[copies_default_roster] assign-skip $C $arm (skipping $FID): $(grep Elapsed "$A.$arm.stderr" | awk '{print $NF}'); $(awk -F'\t' 'NR>1 && $4=="assigned"' "$A.$arm.assignments.tsv" | wc -l) assigned rows of $(awk 'NR>1' "$A.$arm.assignments.tsv" | wc -l)"
  done
  full=""; [ -e "$A.assign.assignments.tsv" ] && full="$A.assign"
  if [ -n "$full" ]; then
    python3 - "$full" "$A.skip" "$FID" <<'PY'
import sys
full, skip, fid = sys.argv[1:4]
for t, col in (("assignments", 1), ("families", 0), ("family_join", 0)):
    def rows(p, drop):
        with open(p) as fh:
            hdr = fh.readline()
            return hdr, sorted(l for l in fh if l.split("\t")[col] != drop)
    h1, r1 = rows(f"{full}.{t}.tsv", fid)
    h2, r2 = rows(f"{skip}.{t}.tsv", fid)
    same = h1 == h2 and r1 == r2
    print(f"  {t}.tsv: rows of the other families {'IDENTICAL' if same else 'DIFFER'} ({len(r1)} full vs {len(r2)} skip)")
    if not same:
        s1, s2 = set(r1), set(r2)
        print(f"    only in full: {len(s1 - s2)}; only in skip: {len(s2 - s1)}")
PY
  fi ;;
score)
  case "$C" in chr16) T=NPIP;; chr17) T=TBC1D3;; chrY) T=Y;; *) T=none;; esac
  light() { bash "$REPO/tools/rlock.sh" light "$@"; }
  light python3 "$HERE/report.py" --work "$D" --contig "$C" --target "$T" --sim "$S" --catalog "$A.fam.copies.tsv" --copies "${RS_COPIES:-$A.assign}" --u2 "${RS_U2:-$A.union}" ${RS_EXCLUDE:+--exclude-family "$RS_EXCLUDE"} --logs "${RS_LOGS:-$D/score}" | tee "$D/report.txt" ;;
*) echo "usage: run.sh roster|sim|assign|assign-levers|assign-skip|score CONTIG [FAMILY]" >&2; exit 2 ;;
esac
