#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 03:00:00 -J rest_phasetools -o /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29b/rest/log/%x.%j.out
# HG03050, after phase.sbatch dev: FLAIR2, IsoPhase and HapIso (stored runs of rows 2501 / 2568) judged inside the callable spans of today's Rustle run; whole sample and gene panel
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; R=$W/pages_runs_2026-12-29b; D=$R/rest; P=$W/r2568_phased_tools_isophase_hapiso; F=$W/r2501_phased_fresh_hg03050; Z=$F/frozen; HT=$Z/repo/bench/copies_families/hap_truth.py
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$PATH PYTHONDONTWRITEBYTECODE=1; cd $D/phase/dev; B=base/x.hap.callable.bed; mkdir -p tools judge judge20 pj; T=$(mktemp -d)
python3 $Z/flair2_to_hap.py vcf $F/F/ls.vcf $B > tools/F.vcf 2> tools/F.conv.txt || echo "F conv FAILED"
C20=$(seq -f 'chr%.0f' 1 22 | grep -vx -e chr11 -e chr14); for c in $C20; do ( mkdir -p $T/$c; tar -xf $P/I/$c/by_loci.tar -C $T/$c || echo "tar $c FAILED" ) & done; wait
python3 $P/frozen/isophase_to_hap.py $B $(for c in $C20; do echo $T/$c/by_loci; done) > tools/I.vcf 2> tools/I.conv.txt || echo "I conv FAILED"; cat tools/I.conv.txt; echo "converted $SECONDS s"
v() { case $1 in R) echo base/x.hap.vcf;; *) echo tools/$1.vcf;; esac; }
j() { HAP_TRUTH_DUMP=$1/$2.dump.tsv python3 $HT sites win.mat.paf win.pat.paf $3 $4 "fresh:$5" > $1/$2.sites.txt 2> $1/$2.err || echo "$1 $2 judge FAILED: $(tail -1 $1/$2.err)"; }
A22=$(seq -f 'chr%.0f' 1 22 | paste -sd,); for a in R F; do j judge $a $(v $a) $B $A22 & done; for a in R F I; do j judge20 $a $(v $a) $B $(echo $C20 | tr ' ' ,) & done; wait
# the panel keeps its genes; each gets the id of today's gene that shares most with its callable span
python3 - $P/panel.tsv $P/../r2501_phased_fresh_hg03050/R/x.hap.callable.bed $B $P/H/hg <<'Y'
import sys, os, collections
panel, old, new, H = sys.argv[1:]
def spans(p):
    d = collections.defaultdict(list)
    for l in open(p): c, a, b, g = l.split()[:4]; d[g].append((c, int(a), int(b)))
    return d
O, N = spans(old), spans(new); by = collections.defaultdict(list)
for g, v in N.items():
    for c, a, b in v: by[c].append((a, b, g))
L = [l.rstrip('\n').split('\t') for l in open(panel)]; os.makedirs('H/hg', exist_ok=True); out = open('panel.tsv', 'w'); print(*L[0], sep='\t', file=out); used = set()
for f in L[1:]:
    if f[1] != 'hg': continue
    n = collections.Counter()
    for c, a, b in O[f[2]]:
        for x, y, g in by[c]: n[g] += max(0, min(b, y) - max(a, x))
    n = +n; g = n.most_common(1)[0][0] if n else None; tot = sum(b - a for _, a, b in O[f[2]]); print(f[0], f[2], '->', g, f'{n[g] / tot:.2f} of its span' if g else 'NO GENE TODAY', dict(n.most_common(3)))
    if g is None or g in used: g = f[2]   # kept with its old id: nothing judged there
    used.add(g); os.path.lexists(f'H/hg/{g}') or os.symlink(f'{H}/{f[2]}', f'H/hg/{g}'); f[2] = g; print(*f, sep='\t', file=out)
Y
python3 $P/hapiso_to_hap.py panel.tsv H hg $B > pj/H.hg.vcf 2> pj/H.hg.status.txt || echo "H conv FAILED"
for s in S1 S2; do awk -F'\t' -v s=$s '$1==s{print $3}' panel.tsv > pj/$s.genes; awk 'NR==FNR{k[$1]=1;next} k[$4]' pj/$s.genes $B > pj/$s.bed
  for a in R F I H; do x=$(v $a); [ $a = H ] && x=pj/H.hg.vcf
    awk -F'\t' 'NR==FNR{k[$1]=1;next} /^#/{print;next} {g=$8; sub(/.*GENE=/,"",g); sub(/;.*/,"",g); if(k[g])print}' pj/$s.genes $x > pj/$s.$a.vcf; j pj $s.$a pj/$s.$a.vcf pj/$s.bed $A22 & done; wait; done
rm -rf $T; for f in judge20/*.sites.txt pj/S?.?.sites.txt; do echo "== $f"; grep -E "PASS:|lone:|substitutions|phase|blocks" $f | cut -c1-260; done; echo finished
