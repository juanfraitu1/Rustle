#!/usr/bin/env python3
"""ranked_list.py FINAL.gtf ONEREAD_RANKED.gtf OUT.gtf [--sensitive-share 0.1] [--tail RELAXED.gtf | --tail-tables DEFAULT.tsv[,FLOOR1.tsv]]

One ranked list of an assembly (register rows 1880 / 1884; user decision 2026-11-22):
  tier 1  every transcript of FINAL.gtf, most `reads` first (ties keep the file's order);
  tier 2  every one-read chain of ONEREAD_RANKED.gtf whose intron chain FINAL.gtf lacks, best `oneread_score` first.
  tier 3  only with --tail (opt-in, RUSTLE_RANKED_TAIL=1; row 1884): the multi-exon chains of RELAXED.gtf (an assembly with a
          one-read floor and the dropping rules off) that neither earlier tier holds, most `reads` first. A recall tail:
          1.4-1.8% annotated on the two deep human libraries of row 1884, about a million chains there.
          With --tail-tables (the driver's default since 2026-12-04, RUSTLE_RANKED_TAIL unset = tables; rows 2126 / 2129) the tier is read instead from the assembler's own
          tables of dropped transcripts (PREFIX.polish_reasons.tsv of the default run, then of the floor-1 run): no third
          assembly, and each chain carries  dropped_by "RULE";  (and  dropped_run "floor1";  when only the floor-1 run had
          it). NOT the same chain set as --tail: 0.95-0.97 of it on two gorilla samples (row 2126). The tables hold no
          gene, so gene_id = the transcript's own id.
Each transcript line gets  list_tier "1|2|3"; list_rank "N";  and  list_sensitive "1";  when it belongs to the named cut
"sensitive" = tier 1 plus the best 10% of tier 2 (--sensitive-share). No transcript is changed, added or removed; the list is
a reading order. Cut at another assembler's output size it held at least that assembler's number of annotated intron chains
on 65 of 67 comparisons over twenty datasets (row 1880). Tier 2 is a recall tier: one read each.

Prints one summary line. Exit 2 on unusable input."""
import re
import sys

TID = re.compile(r'transcript_id "([^"]*)"')


def blocks(path):
    """Transcripts of a GTF in file order: [transcript line or None, [other lines]], header comments apart."""
    order, by_id, head = [], {}, []
    with open(path) as f:
        for line in f:
            if line.startswith('#'):
                head.append(line)
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 9:
                continue
            m = TID.search(cols[8])
            if not m:
                continue
            key = (cols[0], cols[6], m.group(1))
            if key not in by_id:
                by_id[key] = [None, []]
                order.append(key)
            if cols[2] == 'transcript':
                by_id[key][0] = line
            else:
                by_id[key][1].append(line)
    return head, [(k, by_id[k]) for k in order]


def chain(key, block):
    """(contig, strand, introns) of a transcript; introns = () for a single exon."""
    ex = sorted((int(c[3]), int(c[4])) for c in (l.split('\t') for l in block[1]) if c[2] == 'exon')
    return key[0], key[1], tuple((ex[i][1], ex[i + 1][0] - 1) for i in range(len(ex) - 1))


def number(line, name):
    m = re.search(r'\b' + name + r' "([^"]*)"', line or '')
    try:
        return float(m.group(1)) if m else 0.0
    except ValueError:
        return 0.0


def tag(line, tier, rank, sensitive):
    extra = f' list_tier "{tier}"; list_rank "{rank}";' + (' list_sensitive "1";' if sensitive else '')
    return line.rstrip('\n').rstrip() + extra + '\n'


def table_tail(paths):
    """Multi-exon rows of the dropped-transcript tables as (chain, reads, transcript line, exon lines); first table wins a chain."""
    best = {}
    for n, path in enumerate(paths):
        with open(path) as f:
            for line in f:
                c = line.rstrip('\n').split('\t')
                if len(c) < 6 or c[0] == 'transcript' or ',' not in c[3]:
                    continue
                ex = sorted(tuple(map(int, x.split('-'))) for x in c[3].split(','))
                key = (c[1], c[2], tuple((ex[i][1], ex[i + 1][0] - 1) for i in range(len(ex) - 1)))
                reads = int(c[4])
                if key in best and (best[key][0] < n or best[key][1] >= reads):
                    continue
                tid = c[0] + ('.tail' if n == 0 else '.tail.f1')
                attr = f'gene_id "{tid}"; transcript_id "{tid}";'
                head = (f'{c[1]}\trustle\ttranscript\t{ex[0][0]}\t{ex[-1][1]}\t.\t{c[2]}\t.\t{attr} reads "{reads}"; dropped_by "{c[5]}";'
                        + (' dropped_run "floor1";' if n else '') + '\n')
                body = [f'{c[1]}\trustle\texon\t{a}\t{b}\t.\t{c[2]}\t.\t{attr} exon_number "{i}";\n' for i, (a, b) in enumerate(ex, 1)]
                best[key] = (n, reads, head, body)
    return [(k, v[1], v[2], v[3]) for k, v in best.items()]


def main(argv):
    tail = None
    tables = None
    if '--tail-tables' in argv:
        i = argv.index('--tail-tables')
        if i + 1 >= len(argv) or '--tail' in argv:
            sys.stderr.write(__doc__)
            return 2
        tables = argv[i + 1].split(',')
        argv = argv[:i] + argv[i + 2:]
    if '--tail' in argv:
        i = argv.index('--tail')
        if i + 1 >= len(argv):
            sys.stderr.write(__doc__)
            return 2
        tail = argv[i + 1]
        argv = argv[:i] + argv[i + 2:]
    share = 0.1
    if '--sensitive-share' in argv:
        try:
            share = float(argv[argv.index('--sensitive-share') + 1])
        except (IndexError, ValueError):
            share = -1.0
        argv = [a for k, a in enumerate(argv) if k not in (argv.index('--sensitive-share'), argv.index('--sensitive-share') + 1)]
    args = [a for a in argv if not a.startswith('--')]
    if len(args) != 3 or not 0.0 <= share <= 1.0:
        sys.stderr.write(__doc__)
        return 2
    final, ranked, out = args
    _, t1 = blocks(final)
    _, t2 = blocks(ranked)
    t1 = [(k, b) for k, b in t1 if b[0] is not None]
    t2 = [(k, b) for k, b in t2 if b[0] is not None]
    if not t1:
        sys.stderr.write(f'ranked_list: no transcript line in {final}\n')
        return 2
    have = {chain(k, b) for k, b in t1}
    first = sorted(range(len(t1)), key=lambda i: (-number(t1[i][1][0], 'reads'), i))
    extra = [(k, b) for k, b in t2 if chain(k, b) not in have]
    second = sorted(range(len(extra)), key=lambda i: (-number(extra[i][1][0], 'oneread_score'), i))
    n_sens = int(share * len(second))
    third = []
    if tail:
        _, t3 = blocks(tail)
        have2 = have | {chain(k, b) for k, b in extra}
        seen3 = set()
        for k, b in t3:
            if b[0] is None:
                continue
            c = chain(k, b)
            if not c[2] or c in have2 or c in seen3:
                continue
            seen3.add(c)
            third.append((k, b))
        third.sort(key=lambda kb: -number(kb[1][0], 'reads'))
    third_t = []
    if tables:
        have2 = have | {chain(k, b) for k, b in extra}
        third_t = sorted((r for r in table_tail(tables) if r[0] not in have2), key=lambda r: (-r[1], r[0]))
    with open(out, 'w') as f:
        f.write(f'# ranked list (tools/ranked_list.py): tier 1 = {len(first)} transcripts of the default output by reads; '
                f'tier 2 = {len(second)} one-read chains by oneread_score; list_sensitive = tier 1 + the best {n_sens} of tier 2\n')
        rank = 0
        for i in first:
            rank += 1
            f.write(tag(t1[i][1][0], 1, rank, True))
            f.writelines(t1[i][1][1])
        for j, i in enumerate(second):
            rank += 1
            f.write(tag(extra[i][1][0], 2, rank, j < n_sens))
            f.writelines(extra[i][1][1])
        for k, b in third:   # a second assembly reuses transcript ids of the first: tier 3 gets its own (".tail")
            rank += 1
            rename = lambda l: TID.sub(lambda m: f'transcript_id "{m.group(1)}.tail"', l, count=1)
            f.write(tag(rename(b[0]), 3, rank, False))
            f.writelines(rename(l) for l in b[1])
        for _, _, head, body in third_t:
            rank += 1
            f.write(tag(head, 3, rank, False))
            f.writelines(body)
    print(f'{len(first)} transcripts in tier 1, {len(second)} one-read chains in tier 2 '
          f'({len(t2) - len(extra)} already in tier 1), sensitive cut = tier 1 + {n_sens}'
          + (f', {len(third)} rule-dropped chains in tier 3' if tail else '')
          + (f', {len(third_t)} dropped chains of the tables in tier 3' if tables else ''))
    return 0


def selftest():
    import os, tempfile
    d = tempfile.mkdtemp(); F, R, O, T0, T1 = (os.path.join(d, x) for x in ('f.gtf', 'r.gtf', 'o.gtf', 't0.tsv', 't1.tsv'))
    def tx(tid, exons, attr):
        a = f'gene_id "g"; transcript_id "{tid}";'
        return f'c\tx\ttranscript\t{exons[0][0]}\t{exons[-1][1]}\t.\t+\t.\t{a} {attr}\n' + ''.join(f'c\tx\texon\t{s}\t{e}\t.\t+\t.\t{a}\n' for s, e in exons)
    A, B, C, D = [(1, 10), (21, 30)], [(1, 10), (41, 50)], [(1, 10), (61, 70)], [(1, 10), (81, 90)]
    open(F, 'w').write(tx('a', A, 'reads "2";') + tx('b', B, 'reads "9";'))
    open(R, 'w').write(tx('r1', A, 'oneread_score "0.9";') + tx('r2', C, 'oneread_score "0.2";') + tx('r3', D, 'oneread_score "0.7";'))
    row = lambda tid, ex, n, rule: f'{tid}\tc\t+\t{",".join(f"{s}-{e}" for s, e in ex)}\t{n}\t{rule}\n'
    E_ = [(1, 10), (101, 110)]
    open(T0, 'w').write('transcript\tcontig\tstrand\texons\treads\trule\n' + row('d0', C, 5, 'x') + row('d1', E_, 3, 'low') + row('mono', [(1, 10)], 8, 'x'))
    open(T1, 'w').write(row('d2', E_, 7, 'f1') + row('d3', [(1, 10), (121, 130)], 1, 'f1'))
    assert main([F, R, O, '--sensitive-share', '0.5', '--tail-tables', T0 + ',' + T1]) == 0
    got = [(TID.search(l).group(1), re.search(r'list_tier "(\d)"; list_rank "(\d+)";( list_sensitive)?', l).groups()) for l in open(O) if '\ttranscript\t' in l]
    # tier 1 by reads; tier 2 = chains tier 1 lacks, by score, the best half sensitive; tier 3 = table chains no tier holds,
    # the first table wins a chain, single exons are left out
    assert got == [('b', ('1', '1', ' list_sensitive')), ('a', ('1', '2', ' list_sensitive')), ('r3', ('2', '3', ' list_sensitive')), ('r2', ('2', '4', None)),
                   ('d1.tail', ('3', '5', None)), ('d3.tail.f1', ('3', '6', None))], got
    assert main([F, R, O, '--sensitive-share', '2']) == 2 and main([F, R]) == 2
    print('ranked_list selftest ok')


if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        selftest()
    else:
        sys.exit(main(sys.argv[1:]))
