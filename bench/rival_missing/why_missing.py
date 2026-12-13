#!/usr/bin/env python3
"""Intron chains another assembler reports and Rustle's final.gtf lacks: the first cause that applies (register 2202).

    why_missing.py RIVAL.gtf PREFIX BAM|- OUT.tsv [--f1 FLOOR1.polish_reasons.tsv] [--f1-gtf FLOOR1.gtf] [--fasta GENOME.fa] [--threads N] [--contigs PREFIX]

PREFIX = a finished `all` run (PREFIX.gtf, .final.gtf, .polish_reasons.tsv, .oneread.ranked.gtf). Chains are compared
without strand (FLAIR and StringTie may orient a chain differently). Per missing chain, in this order:
  final layer      in PREFIX.gtf, removed by a layer of final.gtf (chain score, 5' truncation, sub-chain layer)
  rule:NAME        in PREFIX.polish_reasons.tsv: a two-read candidate removed by rule NAME
  one read         in the one-read tier (PREFIX.oneread.ranked.gtf)
  floor1:NAME      in the floor-1 run's table only: a candidate at one read, removed by rule NAME
  floor-1 assembly only   in the floor-1 run's GTF (--f1-gtf) and nowhere above: its reads there come from the wider seeding pool
  junction gate    (with --fasta) not a candidate, and an intron is not GT-AG / GC-AG / AT-AC, or the introns point to both
                   strands: Rustle's strict junction gate; `detail` says what the chain without those introns is
  junction snap    a chain with every junction within 10 bp is in a Rustle product (--polish-junction-snap moves a junction
                   onto a better-supported neighbour BEFORE the tables are written, so the moved chain has no row)
  reads:CLASS      never a candidate: what the alignment records show (classes of bench/copies_truth/missed_evidence.py)"""
import sys, os, re, collections
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'famcmp')); sys.path.insert(0, os.path.join(here, '..', 'copies_truth'))
from curve import load

UNEXPLAINED = {'reads:exact', 'reads:exact_mapq0', 'reads:part', 'reads:none', 'reads:contig not in the BAM', 'reads:not asked'}

def table(path):
    """(contig, chain) -> (rule, reads, strand) of a dropped-transcript table; the first row of a chain wins."""
    out = {}
    with open(path) as f:
        for l in f:
            c = l.rstrip('\n').split('\t')
            if len(c) < 6 or c[0] == 'transcript' or ',' not in c[3]: continue
            e = sorted(tuple(map(int, x.split('-'))) for x in c[3].split(','))
            out.setdefault((c[1], tuple((e[i][1], e[i + 1][0] - 1) for i in range(len(e) - 1))), (c[5], c[4], c[2]))
    return out

def nostrand(d): return {(c, ch): s for c, s, ch in d}

def main(a):
    opt = {}
    for k in ('--f1', '--f1-gtf', '--threads', '--contigs', '--fasta'):
        if k in a: i = a.index(k); opt[k] = a[i + 1]; del a[i:i + 2]
    rival, pre, bam, out = a
    keep = lambda d: {k: v for k, v in d.items() if k[0].startswith(opt.get('--contigs', ''))}
    R = keep(nostrand(load(rival))); F = nostrand(load(pre + '.final.gtf')); M = nostrand(load(pre + '.gtf'))
    O = nostrand(load(pre + '.oneread.ranked.gtf')); D = table(pre + '.polish_reasons.tsv'); D1 = table(opt['--f1']) if '--f1' in opt else {}
    G1 = nostrand(load(opt['--f1-gtf'])) if '--f1-gtf' in opt else {}
    def look(k):
        if k in F: return ('in final.gtf', '.', F[k])
        if k in M: return ('final layer', '.', M[k])
        if k in D: return ('rule:' + D[k][0], D[k][1], D[k][2])
        if k in O: return ('one read', '1', O[k])
        if k in D1: return ('floor1:' + D1[k][0], D1[k][1], D1[k][2])
        if k in G1: return ('floor-1 assembly only', '.', G1[k])
    near_ix = collections.defaultdict(list)                    # every chain Rustle holds anywhere, for the 10 bp neighbour test
    for lab, d in (('final.gtf', F), ('the main assembly', M), ('a table', D), ('the one-read tier', O), ('a table', D1), ('the floor-1 assembly', G1)):
        for c, ch in d: near_ix[(c, len(ch), ch[0][0] // 64)].append((ch, lab))
    def near(c, ch):
        for d in (-1, 0, 1):
            for o, lab in near_ix.get((c, len(ch), ch[0][0] // 64 + d), ()):
                if o != ch and all(abs(a[0] - b[0]) <= 10 and abs(a[1] - b[1]) <= 10 for a, b in zip(ch, o)): return lab
    fa = None
    if '--fasta' in opt: import pysam; fa = pysam.FastaFile(opt['--fasta'])
    PLUS = {('GT', 'AG'), ('GC', 'AG'), ('AT', 'AC')}; MINUS = {('CT', 'AC'), ('CT', 'GC'), ('GT', 'AT')}
    def gate(c, ch):
        """The chain without the introns Rustle's junction gate refuses (not GT-AG / GC-AG / AT-AC on either strand), and
        whether the accepted ones point to both strands."""
        m = [(fa.fetch(c, x, x + 2).upper(), fa.fetch(c, y - 2, y).upper()) for x, y in ch]
        ok = [i for i, v in zip(ch, m) if v in PLUS or v in MINUS]
        return tuple(ok), any(v in PLUS for v in m) and any(v in MINUS for v in m)
    rows = {}; rest = []; detail = {}
    for k, s in R.items():
        if k in F: continue
        v = look(k)
        if v: rows[k] = v; continue
        if fa:
            ok, mixed = gate(*k)
            if len(ok) < len(k[1]) or mixed:
                w = look((k[0], ok)) if ok and len(ok) < len(k[1]) else None
                rows[k] = ('junction gate', '.', s)
                detail[k] = ('introns of both strands' if mixed and len(ok) == len(k[1]) else f'{len(k[1]) - len(ok)} of {len(k[1])} introns refused; ' +
                             ('no intron left' if not ok else 'the rest: ' + (w[0] if w else 'not a candidate')))
                continue
        n = near(*k)
        if n: rows[k] = ('junction snap', '.', s); detail[k] = 'a chain within 10 bp at every junction is in ' + n; continue
        rest.append(k)
    ev = {}
    if rest and bam == '-':                    # table part only (BAM = -)
        for k in rest: rows[k] = ('reads:not asked', '.', R[k])
    elif rest:                                 # never a candidate: ask the reads (missed_evidence, with nothing assembled)
        import missed_evidence as E
        g = out + '.rest.gtf'
        with open(g, 'w') as w:
            for n, (c, ch) in enumerate(rest):
                s = R[(c, ch)] if R[(c, ch)] in '+-' else '+'; a_ = f'gene_id "r{n}"; transcript_id "r{n}";'
                ex = [(max(1, ch[0][0] - 100), ch[0][0])] + [(ch[i][1] + 1, ch[i + 1][0]) for i in range(len(ch) - 1)] + [(ch[-1][1] + 1, ch[-1][1] + 100)]
                for x, y in ex: w.write(f'{c}\tx\texon\t{x}\t{y}\t.\t{s}\t.\t{a_}\n')
        open(out + '.empty.gtf', 'w').close()
        E.main([g, bam, out + '.empty.gtf', out + '.rest.tsv', '--threads', opt.get('--threads', '32')])
        with open(out + '.rest.tsv') as f:
            h = f.readline().rstrip('\n').split('\t')
            for l in f:
                r = dict(zip(h, l.rstrip('\n').split('\t')))
                # missed_evidence reads BAM introns as 0-based [start, end); the GTF chain is (last exon base, next exon start - 1)
                ev[(r['contig'], r['chain'])] = r
        for c, ch in rest:
            r = ev.get((c, ','.join(f'{x}-{y}' for x, y in ch)))
            rows[(c, ch)] = ('reads:' + r['class'], r['exact_primary'], R[(c, ch)]) if r else ('reads:contig not in the BAM', '.', R[(c, ch)])
    C = collections.Counter(v[0] for v in rows.values()); n = len(rows)
    with open(out + '.tmp', 'w') as w:
        w.write('contig\tstrand_rival\tstrand_rustle\tintrons\tcause\treads\tdetail\tchain\n')
        for (c, ch), (cause, reads, s) in sorted(rows.items()):
            w.write(f'{c}\t{R[(c, ch)]}\t{s}\t{len(ch)}\t{cause}\t{reads}\t{detail.get((c, ch), ".")}\t' + ','.join(f'{x}-{y}' for x, y in ch) + '\n')
    os.replace(out + '.tmp', out)
    print(f'rival multi-exon chains {len(R)}; in final.gtf {len(R) - n}; missing {n}')
    for k, v in C.most_common(): print(f'{k}\t{v}\t{v / max(n, 1):.4f}')
    un = sum(v for k, v in C.items() if k in UNEXPLAINED); print(f'UNEXPLAINED (an exact primary read, canonical introns, no Rustle record; or introns no record shows)\t{un}\t{un / max(n, 1):.4f}')
    for (c_, d), v in collections.Counter((rows[k][0], re.sub(r'^\d+ of \d+ introns refused; ', '', d)) for k, d in detail.items()).most_common(12): print(f'    {c_}, {d}\t{v}')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        import tempfile
        d = tempfile.mkdtemp(); p = d + '/t.tsv'
        open(p, 'w').write('transcript\tcontig\tstrand\texons\treads\trule\nA\tc\t+\t1-10,21-30,41-50\t3\tfrac\nB\tc\t+\t1-50\t9\tshadow\n')
        assert table(p) == {('c', ((10, 20), (30, 40))): ('frac', '3', '+')}; print('why_missing selftest ok'); sys.exit(0)
    main(sys.argv[1:])
