#!/usr/bin/env python3
"""Remove real expressed copies from a reference: one copy per multi-copy family of a pipeline run (register 2004).

    hide_real.py FAM_COPIES.tsv GENOME.fa OUT.fa [--part 0] [--parts 3] [--min-reads 30] [--seed 2004]

FAM_COPIES.tsv = PREFIX.fam.copies.tsv of a run on the reads of the reference's own individual, so that the removed
copy is the only thing the reference lacks. A copy is eligible with >= --min-reads reads and a span (locus_start to
locus_end) overlapping no other family copy. The families with an eligible copy are shuffled with --seed and dealt into
--parts disjoint parts; in the families of --part one eligible copy is drawn and its span set to N (coordinates do not
move; as hide_copy.py). Writes OUT.fa, OUT.fa.fai, OUT.fa.hidden.tsv (family, copy, chrom, start, end, reads, copies of
the family) and OUT.fa.hidden.bed. --selftest runs the pure part."""
import sys, os, shutil, random, argparse, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hide_copy import byte_runs

def choose(rows, part, parts, min_reads, seed):
    """rows [(family, copy, chrom, start, end, reads)] -> the rows to hide"""
    fam = collections.defaultdict(list)
    for r in rows: fam[r[0]].append(r)
    free = lambda r: r[5] >= min_reads and not any(v is not r and v[2] == r[2] and v[3] <= r[4] and r[3] <= v[4] for v in rows)
    el = {f: [r for r in v if free(r)] for f, v in fam.items() if len(v) >= 2}; fs = sorted(f for f, v in el.items() if v)
    rng = random.Random(seed); rng.shuffle(fs)
    return sorted(rng.choice(sorted(el[f])) for i, f in enumerate(fs) if i % parts == part)

def main():
    if sys.argv[1:] == ['--selftest']:
        R = [('F', 'a', 'c', 1, 10, 50), ('F', 'b', 'c', 5, 20, 50), ('F', 'c', 'c', 30, 40, 50), ('G', 'x', 'c', 100, 110, 99), ('H', 'y', 'c', 200, 210, 40), ('H', 'z', 'c', 300, 310, 5)]
        got = [choose(R, p, 2, 30, 1) for p in (0, 1)]; assert sorted(x[1] for g in got for x in g) == ['c', 'y'] and all(len(g) == 1 for g in got), got
        print('hide_real selftest ok'); return
    ap = argparse.ArgumentParser(); ap.add_argument('copies'); ap.add_argument('genome'); ap.add_argument('out')
    ap.add_argument('--part', type=int, default=0); ap.add_argument('--parts', type=int, default=3); ap.add_argument('--min-reads', type=int, default=30); ap.add_argument('--seed', type=int, default=2004)
    a = ap.parse_args(); L = [l.rstrip('\n').split('\t') for l in open(a.copies)]; h = {k: i for i, k in enumerate(L[0])}
    rows = [(f[h['family_id']], f[h['gene_id']], f[h['chrom']], int(f[h['locus_start']]), int(f[h['locus_end']]), int(f[h['n_reads']])) for f in L[1:]]
    hid = choose(rows, a.part, a.parts, a.min_reads, a.seed); n = collections.Counter(r[0] for r in rows); fai = {}
    for l in open(a.genome + '.fai'):
        f = l.rstrip('\n').split('\t'); fai[f[0]] = tuple(map(int, f[1:5]))
    tmp = f'{a.out}.tmp.{os.getpid()}'; shutil.copyfile(a.genome, tmp)
    with open(tmp, 'r+b') as fh, open(a.out + '.hidden.tsv', 'w') as w, open(a.out + '.hidden.bed', 'w') as b:
        w.write('family\tcopy\tchrom\tstart\tend\treads\tfamily_copies\n')
        for fam, c, ch, s, e, rd in hid:
            ln, off, lb, lw = fai[ch]
            for o, k in byte_runs(off, lb, lw, max(0, s - 1), min(ln, e)): fh.seek(o); fh.write(b'N' * k)
            w.write(f'{fam}\t{c}\t{ch}\t{s}\t{e}\t{rd}\t{n[fam]}\n'); b.write(f'{ch}\t{max(0, s - 1)}\t{e}\n')
    os.replace(tmp, a.out); shutil.copyfile(a.genome + '.fai', a.out + '.fai')
    print(f'hidden {len(hid)} copies (part {a.part} of {a.parts}); reference written to {a.out}')

if __name__ == '__main__': main()
