#!/usr/bin/env python3
"""Do reads truly originate at the family places we call silent, and could a tie rule give them back? (register 2041)

    silent_place_reads.py TRUTH_READS.tsv PLACES.tsv [PLACES.tsv ...]

TRUTH_READS.tsv = r1785_truth_repair/hg/reads.tsv (HG002 reads judged against its own haplotypes: candidates
`idx:chr:start-end:strand:ASn`, candidate 0 is the primary, `origin_loci` = the candidates the read can come from).
PLACES.tsv = family_places.py's places (state silent / expressed). Per place: truth reads with a candidate there, with their
primary there, with their ORIGIN there, and origin there while the primary is elsewhere, split by the score gap to the primary."""
import sys, collections

def main(truth, *places):
    P = []
    for p in places:
        for l in list(open(p))[1:]:
            f = l.rstrip('\n').split('\t'); P.append((f[0], int(f[1]), int(f[2]), f[7], f[9], p.split('/')[-1].split('.')[1], [tuple(map(int, x.split('-'))) for x in f[10].split(',')] if len(f) > 10 and f[10] else [(int(f[1]), int(f[2]))]))
    S = collections.defaultdict(lambda: collections.Counter())
    for l in list(open(truth))[1:]:
        f = l.rstrip('\n').split('\t')
        if len(f) < 7 or not f[6]: continue
        org = {int(x) for x in f[5].split(',') if x != ''} if f[5] else set(); cand = []
        for x in f[6].split(';'):
            i, c, se, st, a = x.split(':'); s, e = se.split('-'); cand.append((int(i), c, int(s), int(e), int(a[2:])))
        pas = next((a for i, _, _, _, a in cand if i == 0), None)
        for k, (c, s, e, g, st, fam, bl) in enumerate(P):
            here = [x for x in cand if x[1] == c and x[2] < e and x[3] > s and any(x[2] < b and x[3] > a for a, b in bl)]   # the candidate must reach an EXON block of the place: its span also holds other genes
            if not here: continue
            T = S[k]; T['candidate'] += 1; T['primary here'] += any(x[0] == 0 for x in here)
            if f[3] != 'decidable' and f[3] != 'tie': continue
            T['judged'] += 1; oh = [x for x in here if x[0] in org]
            if oh:
                T['origin here'] += 1
                if not any(x[0] == 0 for x in here):
                    gap = pas - max(x[4] for x in oh); T['origin here, primary elsewhere'] += 1; T['  gap 0 (exact tie)' if gap == 0 else '  gap 1-9' if gap < 10 else '  gap >= 10' if gap > 0 else '  origin scores higher'] += 1
                if len(org) > 1: T['origin here among several'] += 1
    keys = ['candidate', 'primary here', 'judged', 'origin here', 'origin here among several', 'origin here, primary elsewhere', '  gap 0 (exact tie)', '  gap 1-9', '  gap >= 10', '  origin scores higher']
    print('family\tplace\tgene\tstate\t' + '\t'.join(k.strip() for k in keys)); tot = collections.defaultdict(collections.Counter)
    for k, (c, s, e, g, st, fam, bl) in enumerate(P):
        print(fam, f'{c}:{s}-{e}', g, st, *[S[k][x] for x in keys], sep='\t')
        for x in keys: tot['silent' if st == 'silent' else 'expressed'][x] += S[k][x]
    for st in ('silent', 'expressed'): print('ALL', st, '', '', *[tot[st][x] for x in keys], sep='\t')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        import tempfile, os, io, contextlib
        d = tempfile.mkdtemp(); open(d + '/t.tsv', 'w').write('read\tstratum\tlead\tstatus\tpicks\torigin_loci\tloci\nr1\tS1\t0\tdecidable\tprimary=0\t1\t0:c:100-200:+:AS50;1:c:1000-1100:+:AS50\n')
        open(d + '/x.F.places.tsv', 'w').write('contig\tstart\tend\tkind\tblocks\tidentity\talignments\tgene\tgene_class\tstate\texon_blocks\nc\t900\t1200\tspliced\t2\t1\t1\tG\tnamed\tsilent\t950-1050,1150-1200\n')
        b = io.StringIO()
        with contextlib.redirect_stdout(b): main(d + '/t.tsv', d + '/x.F.places.tsv')
        r = b.getvalue().split('\n')[1].split('\t'); assert r[4:11] == ['1', '0', '1', '1', '0', '1', '1'], r
        print('silent_place_reads selftest ok')
    else: main(*sys.argv[1:])
