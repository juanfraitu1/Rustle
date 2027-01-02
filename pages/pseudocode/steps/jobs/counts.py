#!/usr/bin/env python3
"""counts.py STEPS_DIR PROGRAM COMMIT OLD_counts.tsv > counts.tsv : the A119b counts of the tab, read out of a run of steps.sbatch (STEPS_DIR/all/g.*, all.log, dna.txt).
Rows it cannot read there (candidate members, family-wise assembly: steps that are off by default) keep the value of OLD_counts.tsv."""
import collections, csv, datetime, os, re, subprocess, sys
S, CE, commit, old = sys.argv[1:]; g = S + '/all/g.'; log = open(S + '/all.log').read(); n = lambda x: f'{int(x):,}'
def one(p): m = re.findall(p, log); assert m and len(set(m)) == 1, (p, m); return m[0]
tx = lambda f: n(sum('\ttranscript\t' in l for l in open(f)))
ref = os.environ.get('REFSEQ_A119B') or next(os.path.expandvars(l.split('\t')[4]) for l in open(os.path.dirname(os.path.abspath(__file__)) + '/../../../comparison/jobs/samples.tsv') if l.startswith('A119b\t'))
e = subprocess.run([CE, 'chain-eval', 'table', ref, f'x={g}final.gtf'], capture_output=True, text=True, check=True).stdout.split('\n'); spliced, hit, _, prec = next(l for l in e if l.startswith('x\t')).split('\t')[1:]
lab = collections.Counter(r['psv_label'] for r in csv.DictReader(open(g + 'copies.copies.tsv'), delimiter='\t')); k = f'of {n(sum(lab.values()))} members'
m, f, a, b, c = one(r'(\d+) members of (\d+) families: copy (\d+), copy_locus (\d+), copy_transcript (\d+)'); r = one(r'read_class: (\d+) reads at two or more loci: shared (\d+), contested (\d+)')
h = one(r'(\d+) genes with >= 20 reads, two haplotypes in (\d+),.*?differs in (\d+) of (\d+) genes'); p = [l.split('\t') for l in open(S + '/dna.txt') if 'fam.copies.tsv' in l][0]
new = dict(main=(tx(g + 'gtf'), 'transcripts in g.gtf'), final=(tx(g + 'final.gtf'), 'transcripts in g.final.gtf'), refseq=(n(hit), f'exact RefSeq intron chains among the {n(spliced)} spliced transcripts of g.final.gtf (rustle chain-eval table)'), refseq_p=(f'{float(prec):.3f}', 'their precision'),
  loci=(n(re.search(r'\[locus_reps\] loci (\d+)', open(g + 'famreps.log').read())[1]), 'loci compared (families stage)'), families=(n(f), 'families'), fam_members=(n(m), 'member loci'), copies=(n(int(a) + int(b) + int(c)), 'members with a partner at identity 0.995 over 0.8'), pair_pr=(f'{p[6]} / {p[7]}', 'rustle pair-score against Compara, Simiiformes'),
  multi_reads=(n(r[0]), 'reads at two or more loci (copies stage)'), shared=(n(r[1]), 'shared reads'), contested=(n(r[2]), 'contested reads'), **{w: (n(lab[x]), k) for w, x in (('supported', 'supported'), ('identical', 'identical'), ('notcarried', 'not_carried'), ('unconfirmed', 'unconfirmed'))},
  hap_genes=(n(h[0]), 'genes with 20 reads or more'), hap_two=(n(h[1]), 'genes with two haplotypes'), hap_iso=(f'{n(h[2])} of {n(h[3])}', 'genes tested where isoform use differs between haplotypes'))
print(f'# A119b on CHM13, run of {datetime.date.today()}, commit {commit} (name, value, where it comes from)')
for l in open(old):
    if l[0] != '#': w = l.rstrip('\n').split('\t'); print('\t'.join([w[0], *new.pop(w[0])] if w[0] in new else w))
assert not new, new
