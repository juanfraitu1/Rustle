#!/usr/bin/env python3
"""What is expressed in a group of copies the reads cannot separate, without naming the copy (row 2306,
docs/PREREG_expressed_sequences_2026-12-10.md). Reads PREFIX.copies.sequences.tsv (recurrence_test.py: IsoCon's test, row 1926).

  expressed.py SEQUENCES.tsv OUT.tsv [--reads TIED.tsv[,TIED.tsv] --class unknown --subset SUBSET.tsv]
  expressed.py --selftest

OUT.tsv, one line per group: copies (its loci), isoforms tested (locus read at x isoform), sequences (the distinct
sequences kept in the one that shows the most), of them reference / non_reference, reads on kept sequences, and the statement:
  at_most_copies        sequences <= copies: at most that many of the copies' sequences are expressed
  alleles_suffice       copies < sequences <= 2 x copies: two alleles per copy are enough to explain them
  more_than_two_per_copy  sequences > 2 x copies: more than the reference's copies can carry in one individual
It never says which copy. --reads: reads of one class of hap_graph.py tied (row 2305): how many are on a kept sequence, and
the lines of their groups go to SUBSET.tsv (same format as SEQUENCES.tsv)."""
import sys, collections

def load(p):
    f = open(p); h = f.readline().rstrip('\n').split('\t')      # by hand: a read-name field can exceed the csv module's limit
    return h, [dict(zip(h, l.rstrip('\n').split('\t'))) for l in f]

def groups(rows):
    """-> {group: (copies, isoforms, sequences, reference, non_reference, reads, statement)}"""
    by = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in rows: by[r['group']][(r.get('read_at', ''), r['isoform'])].append(r)   # an isoform index belongs to the locus the reads are read at
    out = {}
    for g, iso in by.items():
        c = len(next(iter(iso.values()))[0]['loci'].split(',')); best = max(iso.values(), key=lambda v: (len(v), sum(int(r['reads']) for r in v))); s = len(best)
        ref = sum(r['alleles'] == 'reference' for r in best)
        out[g] = (c, len(iso), s, ref, s - ref, sum(int(r['reads']) for v in iso.values() for r in v), 'at_most_copies' if s <= c else 'alleles_suffice' if s <= 2 * c else 'more_than_two_per_copy')
    return out

def main(a):
    h, rows = load(a[0]); G = groups(rows)
    with open(a[1], 'w') as w:
        w.write('group\tcopies\tisoforms\tsequences\treference\tnon_reference\treads\tstatement\n')
        for g in sorted(G): w.write(g + '\t' + '\t'.join(map(str, G[g])) + '\n')
    say = lambda name, gs: print(f'{name}: groups {len(gs)}; ' + ', '.join(f'{k} {sum(G[g][6] == k for g in gs)}' for k in ('at_most_copies', 'alleles_suffice', 'more_than_two_per_copy')) + f'; with a non-reference sequence {sum(G[g][4] > 0 for g in gs)}; sequences {sum(G[g][2] for g in gs)} on {sum(G[g][0] for g in gs)} copies')
    say('all groups', list(G))
    if '--reads' in a:
        cls = a[a.index('--class') + 1]; want = set()
        for p in a[a.index('--reads') + 1].split(','):
            for l in list(open(p))[1:]:
                f = l.split('\t')
                if f[3] == cls: want.add(f[0])
        on = collections.defaultdict(set)
        for r in rows:
            for q in r['read_names'].split(','):
                if q in want: on[r['group']].add(q)
        got = set().union(*on.values()) if on else set()
        print(f'reads of class {cls}: {len(want)}, on a kept sequence {len(got)} = {len(got) / max(1, len(want)):.3f}')
        say(f'groups holding reads of class {cls}', list(on))
        with open(a[a.index('--subset') + 1], 'w') as w:
            w.write('\t'.join(h) + '\n'); w.write(''.join('\t'.join(r[k] for k in h) + '\n' for r in rows if r['group'] in on))

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        R = lambda g, loci, iso, al, n: {'group': g, 'loci': loci, 'isoform': iso, 'alleles': al, 'reads': str(n), 'read_names': ''}
        G = groups([R('a', 'x,y', '1', 'reference', 5), R('a', 'x,y', '1', '10SA', 3), R('a', 'x,y', '2', 'reference', 2),
                    R('b', 'x', '1', 'reference', 4), R('b', 'x', '1', '5ST', 4), R('b', 'x', '1', '9SG', 2), R('c', 'x,y', '1', '7SC', 9)]
                   + [R('d', 'x', '1', f'{i}SA', 2) for i in range(3)])
        assert G['a'] == (2, 2, 2, 1, 1, 10, 'at_most_copies') and G['b'][6] == 'more_than_two_per_copy' and G['c'] == (2, 1, 1, 0, 1, 9, 'at_most_copies') and G['d'][2:5] == (3, 0, 3), G
        two = [dict(R('f', 'x,y', '1', 'reference', 2), read_at='x'), dict(R('f', 'x,y', '1', '3SA', 2), read_at='y')]   # isoform 1 of two loci: two cells, one sequence each
        assert groups(two)['f'][1:3] == (2, 1)
        assert groups([R('e', 'x,y', '1', 'reference', 2), R('e', 'x,y', '1', '1SA', 2), R('e', 'x,y', '1', '2SA', 2)])['e'][6] == 'alleles_suffice'
        print('selftest ok')
    elif len(sys.argv) >= 3: main(sys.argv[1:])
    else: sys.exit(__doc__)
