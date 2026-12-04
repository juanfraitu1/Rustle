#!/usr/bin/env python3
"""Row 2103 follow-up: duplicated blocks of family members and candidate places from the locus alignments (no SD track).

    block_labels.py SPECIES.tsv AGE OUT FAMILY[,FAMILY...] GRAPHS[,GRAPHS...] > OUT/blocks.tsv
    block_labels.py --selftest

OUT = graph_places.py's output (L.TAG.paf) with candidates.checked.tsv (candidate_check.py). See the
pre-registration's follow-up for the columns. shortcut: a block ends where the 2 kb flank of a member locus ends;
fetch an SD track to see the whole duplicated segment."""
import sys, os, pickle, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from graph_places import gene_index, fasta_names, graph_dir, species
MINOV, BLOCK, UNIT = 500, 1000, ('MAPKBP1', 'SPTBN5')

def nearest(recs):                                              # [(overlap, divergence, name, q_share)] -> the nearest among the wide ones
    if not recs: return None
    w = max(r[0] for r in recs); return min((r for r in recs if r[0] >= 0.5 * w), key=lambda r: r[1])

def main(sp, age, out, fams, gdirs):
    A = pickle.load(open(os.path.join(age, 'genes.pkl'), 'rb')); P = []          # places: (family, tag, contig, start, end, kind, name)
    for f in fams:
        for n in fasta_names(os.path.join(graph_dir(gdirs, f), 'loci.fa')):
            t, g = n.split('.', 1); c, s, e = gene_index({g: A[t][g]})[2][g]; P.append((f, t, c, s, e, 'member', n))
    for l in list(open(os.path.join(out, 'candidates.checked.tsv')))[1:]:
        c = l.rstrip('\n').split('\t'); P.append((c[0], c[1], c[2], int(c[3]), int(c[4]), 'candidate: ' + c[15] + (', in second annotation' if c[10] not in ('none', '.') else ''), '.'))
    L = collections.defaultdict(list)
    for t, *_ in sp:
        for l in open(os.path.join(out, f'L.{t}.paf')):
            c = l.split('\t', 12); f, q = c[0].split('@', 1)
            if f in fams: L[f, t, c[5]].append((int(c[7]), int(c[8]), q, (int(c[3]) - int(c[2])) / int(c[1]), float(next(x[5:] for x in l.split('\t')[12:] if x.startswith('de:f:')))))
    print('family\tspecies\tcontig\tstart\tend\tkind\tname\tsame_species_partners\tnearest_same\tidentity_same\tplace_covered\tpartner_locus_aligned\tnearest_other\tidentity_other\tnearer\tin_block\tother_unit_family_bp')
    for f, t, c, s, e, kind, n in sorted(P):
        same, other = [], []
        for ts, te, q, qs, de in L[f, t, c]:
            ov = min(e, te) - max(s, ts)
            if ov >= MINOV and q != n: (same if species(q) == t else other).append((ov, de, q, qs))
        a, b = nearest(same), nearest(other)
        near = '.' if not a or not b else 'within species' if a[1] < b[1] else 'across species' if b[1] < a[1] else 'equal'
        d = min((max(s2 - e, s - e2, 0) for f2, t2, c2, s2, e2, *_ in P if t2 == t and c2 == c and f2 != f and f2 in UNIT), default=None) if f in UNIT else None
        print('\t'.join(map(str, [f, t, c, s, e, kind, n, len({r[2] for r in same}), a[2] if a else '.', f'{1 - a[1]:.4f}' if a else '.', f'{min(1, a[0] / (e - s)):.2f}' if a else '.',
                                  f'{a[3]:.2f}' if a else '.', b[2] if b else '.', f'{1 - b[1]:.4f}' if b else '.', near, int(bool(a) and a[0] >= BLOCK), '.' if d is None else d])))

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert nearest([(1000, .05, 'a', 1), (900, .01, 'b', 1), (100, 0, 'c', 1)])[2] == 'b' and nearest([]) is None; print('block_labels selftest ok'); sys.exit()
    sp = [(l.rstrip('\n').split('\t') + [''])[:4] for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
    main(sp, sys.argv[2], sys.argv[3], sys.argv[4].split(','), sys.argv[5].split(','))
