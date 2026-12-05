# hand classes of the pairs in no_true_pairs.tsv (read by name, place and truth columns; 2026-12-05)
import csv, collections, re
SEG = {('AC098850.3','MSTRG.2518'),('LRRC37A2','NSF'),('MSTO1','GON4L'),('MSTRG.397','YY1AP1'),('NSUN5','TRIM73'),('PPIP5K1','CATSPER2'),('SMG1','NPIPB5'),('ZNF286A','FOXO3B'),('EEF2KMT','ALG1L2'),('TMSB15B','SLC25A53')}
COPY = {('AC010422.3','RPL10'),('HSD17B7','AL117339.4'),('RASA4B','AC093668.1'),('ZNF69','AC008770.2'),('OR4M1','AC134980.3'),('OR4N2','AC134980.3')}
PAR = {('MSTRG.5798','GTPBP6'),('ZBED1','DHRSX')}
HERV = {'OR52A1','IL34','TFPI','TRDN','RPL39L','HHLA1','GUCY2C','ABHD12B','C4orf51'}
OTHER = {('RHEX','UBE2D2'),('RHEX','UGT2B17'),('UGT2B17','UBE2D2'),('CARF','IQUB'),('ELAPOR2','GNGT1'),('HNRNPA1P48','SRR'),('KLHL28','ERVW-1')}
def cls(a, b, cmp, hg):
    if (a, b) in PAR: return 'same gene on X and Y (pseudoautosomal)'
    if (a, b) in SEG: return 'different genes sharing a duplicated segment'
    if (a, b) in COPY: return 'unnamed copy of the same gene (likely real, not verified)'
    if a in HERV and b in HERV: return 'UNRELATED: one cluster of nine genes'
    if (a, b) in OTHER: return 'UNRELATED: other'
    if a.startswith('ZNF') and b.startswith('ZNF'): return 'real paralogues: KRAB zinc fingers'
    return 'real paralogues: named family'
R = list(csv.DictReader(open('no_true_pairs.tsv'), delimiter='\t')); tot = collections.Counter(); per = collections.defaultdict(collections.Counter); ex = collections.defaultdict(list)
with open('no_true_pairs.classed.tsv', 'w') as w:
    w.write('class\t' + '\t'.join(R[0].keys()) + '\n')
    for r in R:
        c = cls(r['gene_a'], r['gene_b'], r['compara_any_level'], r['hgnc_group_shared']); tot[c] += 1; ex[c].append(r['gene_a'] + '/' + r['gene_b'])
        if c.startswith('real paralogues: named') and r['compara_any_level'] == 'no' and r['hgnc_group_shared'] == '-': tot['  (named family with no truth source at all)'] += 1; ex['  (named family with no truth source at all)'].append(r['gene_a'] + '/' + r['gene_b'])
        for s in r['samples'].split(','): per[s][c] += 1
        w.write(c + '\t' + '\t'.join(r.values()) + '\n')
for c, n in tot.most_common(): print(f'{n:4d}  {c}: ' + ', '.join(sorted(set(ex[c]))[:14]))
print('per sample:')
for s in ('A', 'H', 'W1', 'W2', 'W3'):
    t = sum(per[s].values()); print(' ', s, t, {k.split(':')[0] if k.startswith('real') else k[:28]: v for k, v in per[s].most_common()})
