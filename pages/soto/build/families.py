"""The tab "What a Soto family is" (register row 2619): families.html filled from ../tables/family_meaning.json. {{expression}} = a number from that table."""
import collections, csv, json, os, re
H = os.path.dirname(os.path.abspath(__file__))
def fragment():
    R = json.load(open(H + '/../tables/family_meaning.json')); T = R['T4']; n = R['families with >= 2 eligible members, members']
    pct = lambda a, b: f'{100 * a / b:.0f}%'
    al, co, ps = (R[f'T3 {k} members'] for k in ('all', 'coding', 'pseudogene'))
    rel = lambda t: t['whole'] + t['part'] + t['half or less']
    ps_piece = ps['part'] + ps['half or less']; co_piece = co['part'] + co['half or less']
    only, only_m = R['PH families made only of pieces, whole gene outside the family; members']
    same, other, no = R['T3 parent gene of the pieces: same Soto family / other Soto family / not in a Soto family']; pieces = same + other + no
    absent, nosd = R['PH parents outside every family: absent from the whole published table; of those with no exon in SD98']; assert absent == nosd
    best = next(k for k in T if k.startswith('protein, best')); prot, rna, seq, full = T[best], T['RNA, Rustle testis families'], T['genome sequence, no copy number'], T['full recipe']
    whole98, part98, one98 = R['members with every exon inside SD98 / part / one exon only (of multi-exon)']; split, split_n = R['PH genes whose pieces sit in 2+ Soto families']
    r0, r1, r2 = R['T4 families with 0 / 1 / 2+ members modelled']; allprot, allrna = R['PH ceilings: families with every member coding / every member with a Rustle model']
    dn, dshare = R['domain: one random pair per Compara family sharing a Pfam domain (n, share)']; drand = R['domain: random gene pairs']; dm, dall = R['domain: members of Soto families with any Pfam domain annotated']
    nocod, onecod, twocod = R['families by number of coding members 0 / 1 / 2+']; ncbi, ncbi_n = R['PH NCBI parent = ours / checked']
    rows = R['T1 rows in table / in our copy / differing']; assert rows[0] == rows[1] and rows[2] == 0
    bp_piece, bp_whole = R['L1 bp, median: pieces, their whole genes']; lp, lps, lco = R['L1 pieces'], R['L1 pseudogene members'], R['L1 coding members']
    np_, wp, sp, base = R['L2 any paralogue: whole genes of pieces (n, with, share), all coding genes']; f66 = R['L2 the 78 piece-only families: whole gene(s) with a paralogue']
    data = dict(P=R['pieces'], kinds=[['Pseudogene members', ps], ['Protein-coding members', co]], hist=R['len_hist'], fam=[[f'Whole genes of the pieces', 100 * sp], ['All coding genes', 100 * base]],
                who=[['Soto\'s full recipe: genome sequence + copy number from DNA reads', *full], ['Genome sequence only', *seq], ['Protein trees (Ensembl Compara)', *prot], ['RNA (Rustle, testis)', *rna]], nf=n[0])
    v2 = list(csv.DictReader(open(H + '/../tables/soto_families_v2.csv'))); chk = json.load(open(H + '/../tables/soto_families_v2.check.json')); assert chk['conflict'] == 0
    cod = collections.Counter({r['family']: 0 for r in v2}); cod.update(r['family'] for r in v2 if r['biotype'] == 'protein_coding'); nf = len(cod)
    c0, c1 = (sum(v == k for v in cod.values()) for k in (0, 1)); c2 = nf - c0 - c1
    sub = [l.rstrip('\n').split('\t')[3].rsplit('|', 1)[1] for l in open(H + '/../tables/truth/80_fams.chr.bed')]; subf = set(sub); subm = sum(r['family'] in subf for r in v2)
    env = {**globals(), **locals()}
    return re.sub(r'\{\{(.+?)\}\}', lambda m: str(eval(m[1], env)), open(H + '/families.html').read()).replace('/*DATA*/', json.dumps(data, separators=(',', ':')))
