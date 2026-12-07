#!/usr/bin/env python3
"""Description (2026-12-07, with register 2198): why does the protein layer miss an old paralog pair?

    missed_old_pairs.py --gtf RUN.families.gtf --level TAXON,... PROT.gtf PF.all.tsv PF.faa PF.sw.tsv [pairscore's species flags]
    (python with parasail; env as pairscore.py)

Truth pairs as pairscore.py (Compara pairs at --level among expressed protein-coding genes). Every unit of PF.all.tsv is
mapped to its gene by the exons of its protein transcript (famtruth.map_copy). Each truth pair gets one class:
  joined                       the two genes have units in one protein family
  no protein                   a gene has no unit with a protein
  under 50 % identity          best exact alignment of their proteins scores >= 112 and meets the cover
  cover under 35 %             ... meets the identity, not the cover
  under both                   ... meets neither
  score under 112              no exact alignment of their proteins reaches the score floor (best score printed in bands)
Prints the counts, and for `under 50 % identity` the identities."""
import sys, os, collections, statistics
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def klass(pid, cover): return 'joined by the rule' if pid >= 50 and cover >= 0.35 else 'under 50 % identity' if cover >= 0.35 else 'cover under 35 %' if pid >= 50 else 'under both'


def main(a):
    if a == ['--selftest']:
        assert klass(60, 0.5) == 'joined by the rule' and klass(40, 0.5) == 'under 50 % identity' and klass(60, 0.2) == 'cover under 35 %' and klass(30, 0.1) == 'under both'
        print('missed_old_pairs selftest ok'); return
    import famtruth as F, parasail
    species = a[a.index('--species') + 1] if '--species' in a else 'human'; gtf = a[a.index('--gtf') + 1]; level = a[a.index('--level') + 1]
    pg, tab, faa, sw = [x for i, x in enumerate(a) if not x.startswith('--') and a[i - 1] not in F.SPECIES_FLAGS + ('--gtf', '--level')]
    G = F.genes_from_argv(a, species); idx = F.exon_index(G); expressed = F.expressed_from_gtf(gtf, idx)
    truth = {tuple(sorted(p)) for p in F.truth_pairs(G, F.need(F.PARALOGS, 'DENOVO_PARALOGS'), F.levels(level))[0] if p[0] in expressed and p[1] in expressed}
    rep = {}
    for l in list(open(tab))[1:]:
        u, f, t = l.split('\t')[:3]; rep[t] = f
    ex = collections.defaultdict(list); pos = {}
    for l in open(pg):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon':
            t = f[8].split('transcript_id "')[1].split('"')[0]
            if t in rep: ex[t].append((int(f[3]) - 1, int(f[4]))); pos[t] = (f[0], f[6])
    of = collections.defaultdict(list)                           # gene -> its units' protein transcripts
    for t in rep:
        g = F.map_copy(idx, pos[t][0], pos[t][1], ex[t]) if t in pos else None
        if g: of[g].append(t)
    seq, k = collections.defaultdict(str), None
    for l in open(faa):
        if l[0] == '>': k = l[1:].strip()
        else: seq[k] += l.strip().replace('.', 'X').replace('*', 'X')
    hit = {}
    for l in open(sw):
        q, s, pid, n, ql, sl = l.split('\t'); hit[q, s] = (float(pid), int(n) / max(int(ql), int(sl)))
    c = collections.Counter(); ids = []; band = collections.Counter()
    for x, y in truth:
        if not of[x] or not of[y]: c['no protein'] += 1; continue
        if {rep[t] for t in of[x]} & {rep[t] for t in of[y]}: c['joined'] += 1; continue
        h = [hit[p, q] for p in of[x] for q in of[y] if (p, q) in hit]
        if h:
            b = max(h, key=lambda v: (klass(*v) == 'joined by the rule', v[0] * v[1])); k = klass(*b); c[k] += 1
            if k == 'under 50 % identity': ids.append(b[0])
            continue
        s = max(parasail.sw_striped_sat(seq[p], seq[q], 11, 1, parasail.blosum62).score for p in of[x] for q in of[y]); c['score under 112'] += 1
        band['under 40' if s < 40 else '40-59' if s < 60 else '60-79' if s < 80 else '80-111'] += 1
    print(f'truth pairs {len(truth)}'); [print(f'  {v:5d}  {k}') for k, v in c.most_common()]
    if ids: print(f"  identity of the `under 50 %` pairs: median {statistics.median(ids):.1f}, 40-50: {sum(i >= 40 for i in ids)}, 30-40: {sum(30 <= i < 40 for i in ids)}, under 30: {sum(i < 30 for i in ids)}")
    print('  best score of the `score under 112` pairs:', dict(band))


if __name__ == '__main__': main(sys.argv[1:])
