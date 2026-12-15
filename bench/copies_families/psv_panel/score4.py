#!/usr/bin/env python3
"""row 2444 step 4: score4.py SEQUENCES.tsv HAPS.fa PLANTED.tsv READS.fq  |  score4.py pool DIR...  |  --selftest
pool (step 6): units of several samples together; each DIR holds sequences.tsv, haps.fa, planted.tsv, reads.fq
IsoCon-style count test on planted reads: per unit (group, locus read at, isoform) kept sequences v distinct planted haplotype
sequences among the unit's reads (PREREG.md step 4)."""
import collections, csv, sys


def unit_score(names, kept_rows, seq_of):
    """names: the unit's read names (origin = name up to the second '|'); kept_rows: [read name list] per kept candidate;
    seq_of {origin: sequence} -> (true count, kept count, [(main, total) per kept candidate])"""
    org = collections.Counter(seq_of['|'.join(q.split('|')[:2])] for q in names)
    true = sum(1 for n in org.values() if n >= 2)
    pur = []
    for rows in kept_rows:
        c = collections.Counter(seq_of['|'.join(q.split('|')[:2])] for q in rows)
        pur.append((c.most_common(1)[0][1], len(rows)))
    return true, len(kept_rows), pur


def main(*quads):
    H, tier, tot, U = {}, {}, collections.Counter(), collections.defaultdict(list)
    for n, (seqs, haps, planted, fq) in enumerate(quads):       # gene names differ between samples; unit keys get the sample index
        name = None
        for l in open(haps):
            if l[0] == '>': name = l[1:].strip()
            else: H[name] = l.strip()
        T = {r['gene']: r['tier'] for r in csv.DictReader(open(planted), delimiter='\t')}; tier.update(T)
        tot.update(T[l[1:].split('|')[0]] for i, l in enumerate(open(fq)) if i % 4 == 0)
        for r in csv.DictReader(open(seqs), delimiter='\t'):
            U[n, r['group'], r['read_at'], r['isoform']].append(r['read_names'].split(','))
    X = collections.defaultdict(collections.Counter); seen = collections.defaultdict(set)
    for k, rows in U.items():
        names = [q for rw in rows for q in rw]
        t = collections.Counter(tier[q.split('|')[0]] for q in names).most_common(1)[0][0]
        true, kept, pur = unit_score(names, rows, H)
        c = X[t]; c['units'] += 1
        for q in names: seen[tier[q.split('|')[0]]].add((k[0], q))    # share in test: each read once, under its OWN tier (a unit can mix tiers)
        c['equal' if kept == true else 'under' if kept < true else 'over'] += 1
        c['pure'] += sum(a for a, _ in pur); c['in kept'] += sum(b for _, b in pur)
        c['true seqs'] += true; c['kept seqs'] += kept
    for t in seen: X[t]['reads'] = len(seen[t])
    print('tier\tplanted reads\tshare in test\tunits\tkept=true\tkept<true\tkept>true\ttrue seqs\tkept seqs\tpurity')
    for t in ['identical', '>=0.999', '0.995-0.999', '0.99-0.995']:
        c = X[t]; u = c['units'] or 1
        print(f"{t}\t{tot[t]}\t{c['reads'] / max(tot[t], 1):.3f}\t{c['units']}\t{c['equal'] / u:.3f}\t{c['under'] / u:.3f}\t{c['over'] / u:.3f}"
              f"\t{c['true seqs']}\t{c['kept seqs']}\t{c['pure'] / max(c['in kept'], 1):.3f}")
    for t in ['identical', '>=0.999', '0.995-0.999', '0.99-0.995']:
        c = X[t]
        if c['units'] < 20: print(f'{t}: {c["units"]} units < 20, bars not judged'); continue
        if t in ('>=0.999', '0.995-0.999'):
            print(f"R1 {t} kept = true {c['equal'] / c['units']:.3f} (>= 0.8): {'HOLDS' if c['equal'] / c['units'] >= .8 else 'FAILS'}")
        print(f"R3 {t} over-count {c['over'] / c['units']:.3f} (<= 0.05): {'HOLDS' if c['over'] / c['units'] <= .05 else 'FAILS'}")
    p = sum(X[t]['pure'] for t in X) / max(sum(X[t]['in kept'] for t in X), 1)
    print(f"R2 purity over kept candidates {p:.3f} (>= 0.95): {'HOLDS' if p >= .95 else 'FAILS'}")


def selftest():
    seq = {'a|0': 'AC', 'a|1': 'AC', 'b|0': 'AG', 'b|1': 'AT'}
    names = ['a|0|1', 'a|1|2', 'b|0|1', 'b|0|2', 'b|1|1']          # a's haps equal; b|1 has 1 read: not counted
    true, kept, pur = unit_score(names, [['a|0|1', 'a|1|2', 'b|1|1'], ['b|0|1', 'b|0|2']], seq)
    assert (true, kept, pur) == (2, 2, [(2, 3), (2, 2)]), (true, kept, pur)
    import tempfile, os                                       # share in test: a read of tier B inside a tier-A unit counts for B, once
    d = tempfile.mkdtemp()
    open(f'{d}/sequences.tsv', 'w').write('group\tread_at\tisoform\tread_names\n1\tx\t1\ta|0|1,a|0|2,a|0|3\n2\ty\t1\ta|0|1,b|0|1\n')
    open(f'{d}/haps.fa', 'w').write('>a|0\nAC\n>b|0\nAG\n'); open(f'{d}/planted.tsv', 'w').write('gene\ttier\na\tidentical\nb\t>=0.999\n')
    open(f'{d}/reads.fq', 'w').write(''.join(f'@{q}\nA\n+\nI\n' for q in ('a|0|1', 'a|0|2', 'a|0|3', 'b|0|1', 'b|0|2')))
    import io, contextlib
    out = io.StringIO()
    with contextlib.redirect_stdout(out): main(tuple(f'{d}/{f}' for f in ('sequences.tsv', 'haps.fa', 'planted.tsv', 'reads.fq')))
    rows = {l.split('\t')[0]: l.split('\t') for l in out.getvalue().splitlines()}
    assert rows['identical'][2] == '1.000' and rows['>=0.999'][2] == '0.500', rows
    print('selftest ok')


if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    elif sys.argv[1] == 'pool': main(*[tuple(f'{d}/{f}' for f in ('sequences.tsv', 'haps.fa', 'planted.tsv', 'reads.fq')) for d in sys.argv[2:]])
    else: main(tuple(sys.argv[1:5]))
