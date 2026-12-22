#!/bin/bash
# Step 7 (minutes, one core): from $RUN to the tables the page is built from. usage: 7_tables.sh [OUT]   (default ../tables;
# give another folder to compare first). Scores the registered bars, builds the haplotype trees (neighbour joining, in
# score.R), draws the figures and counts what the page text quotes. pop.txt and haps.txt are fixed inputs, not rewritten.
set -euo pipefail; here=$(cd "$(dirname "$0")" && pwd); . "${TREES_CONFIG:-$here/config.sh}"
O=$(mkdir -p "${1:-$here/../tables}" && cd "${1:-$here/../tables}" && pwd); mkdir -p "$O/all" "$O/auto"; cd "$RUN"
[ -s "$O/pop.txt" ] || cp "$here/../tables/pop.txt" "$here/../tables/haps.txt" "$O/"
cp apes.contree apes.treefile apes.scf.cf.tree apes.scf.cf.stat apes.dist.tsv apes.patterns.tsv apes.iqtree sexchr.tsv "$O/"
cp panel.dist.tsv "$O/all/"; cp auto/panel.dist.tsv "$O/auto/"
awk '$2<400{print $1}' sexchr.tsv > "$O/yhaps.txt"   # Y-carrying haplotype = fewer than 400 X models lifted whole (others: about 715)
yclade='suppressMessages(library(ape)); tr<-read.tree("panel.nj.nwk"); y<-readLines("../yhaps.txt"); pp<-prop.part(tr); lb<-attr(pp,"labels"); b<-0; for(cl in pp){n<-sum(lb[cl]%in%y); if(length(cl)<=80 && n>b){b<-n; s<-length(cl)}}; cat("largest clade of <= 80 tips: Y-carrying", b, "of", length(y), "in", s, "tips\n")'
{ (cd "$O" && Rscript "$here/score.R" apes)
  for m in all auto; do echo "== panel, $m models"; (cd "$O/$m" && Rscript "$here/score.R" panel ../pop.txt && Rscript -e "$yclade"); done; } > "$O/score.txt"
Rscript "$here/plot.R" "$O" > /dev/null
python3 - "$O" <<'P'
import sys, glob, statistics, numpy as np
kept = []
for f in glob.glob('haps/*/x.lift.tsv'):
    rows = [l.split('\t') for l in open(f)][1:]; kept.append(sum(r[10] == '1' for r in rows) / len(rows))
n8 = sum(open(f).read().count('>') == 8 for f in glob.glob('ape_loci/*.fa'))
with open('apes.concat.fa') as f: f.readline(); cols = len(f.readline().strip())
out = [('models_chosen', sum(l.split('\t')[2] == 'transcript' for l in open('chosen.gtf')), 'chosen.gtf'),
       ('models_six_apes', len(glob.glob('ape_loci/*.aln')), 'alignments in ape_loci'),
       ('models_eight_species', n8, 'of those, with siamang and macaque'),
       ('columns_apes', cols, 'apes.concat.fa'),
       ('models_panel', len(glob.glob('panel_loci/*.aln')), 'alignments in panel_loci'),
       ('models_panel_autosomal', len(glob.glob('auto/panel_loci/*.aln')), 'not on chrX / chrY'),
       ('median_compared_all', int(np.median(np.load('panel.compared.npy'))), 'bases per pair of sequences'),
       ('median_compared_autosomal', int(np.median(np.load('auto/panel.compared.npy'))), 'bases per pair of sequences'),
       ('median_chain_kept_haplotype', f'{statistics.median(kept):.4f}', 'share of the chosen models with the intron chain kept, median of the haplotypes'),
       ('y_haplotypes', sum(1 for _ in open(sys.argv[1] + '/yhaps.txt')), 'yhaps.txt')]
open(sys.argv[1] + '/counts.tsv', 'w').write('what\tvalue\tfrom\n' + ''.join(f'{a}\t{b}\t{c}\n' for a, b, c in out))
P
cat "$O/score.txt" "$O/counts.tsv"
