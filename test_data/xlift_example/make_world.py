#!/usr/bin/env python3
"""World of the xlift example (registers 2526 / 2536b / 2548): two small synthetic genomes, A and B (B = A + 1 % substitutions).

    make_world.py OUT_DIR [--seed 2548]

Three genes on one contig. Both species splice `same` alike. In `differ` species A ends the first intron at one acceptor and
species B at another, 45 bases further on; both acceptor sites exist in both genomes. `quiet` is a gene only A expresses.
OUT_DIR/A.fa, B.fa, A.gtf (A's assembly, 40 reads per transcript), B.gtf, B.fq (B's reads, 40 per transcript), truth.tsv.
The planted difference is A's junction of `differ`: B has the site and the depth, and no B read carries it."""
import os, random, sys
out = sys.argv[1]; seed = int(sys.argv[sys.argv.index('--seed') + 1]) if '--seed' in sys.argv else 2548
rng = random.Random(seed); os.makedirs(out, exist_ok=True); rnd = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
RC = str.maketrans('ACGT', 'TGCA')
def gene(alt):                                                  # -> sequence, exon chains {name: [(start, end)]} relative to the gene
    e1, e2, e3 = rnd(300), rnd(345), rnd(400); i1 = 'GT' + rnd(700) + 'CTTTTCTTTCTTTCAG'; i2 = 'GT' + rnd(900) + 'TTTCTTCTCTTTTCAG'
    if alt: e2 = e2[:43] + 'AG' + e2[45:]                       # a second acceptor inside exon 2: the intron may end 45 bases later
    s = e1 + i1 + e2 + i2 + e3; a, b, c = len(e1), len(e1 + i1), len(e1 + i1 + e2)
    full = [(0, a), (b, c), (c + len(i2), len(s))]
    return s, {'long': full, 'short': [full[0], (b + 45, c), full[2]]}
A, pos, models = rnd(2000), {}, {}
for name in ('same', 'differ', 'quiet'):
    s, m = gene(name == 'differ'); pos[name] = len(A); models[name] = m; A += s + rnd(3000)
keep = set()                                                    # splice sites are not mutated: both species keep every site
for name, m in models.items():
    for ch in m.values():
        for (_, e), (s2, _) in zip(ch, ch[1:]): keep.update(range(pos[name] + e - 3, pos[name] + e + 6)); keep.update(range(pos[name] + s2 - 20, pos[name] + s2 + 3))
B = ''.join(rng.choice([x for x in 'ACGT' if x != ch]) if i not in keep and rng.random() < 0.01 else ch for i, ch in enumerate(A))
use = {'A': {'same': 'long', 'differ': 'long', 'quiet': 'long'}, 'B': {'same': 'long', 'differ': 'short'}}
for sp, seq in (('A', A), ('B', B)):
    with open(f'{out}/{sp}.fa', 'w') as f: f.write(f'>chr{sp}\n' + '\n'.join(seq[i:i + 80] for i in range(0, len(seq), 80)) + '\n')
    with open(f'{out}/{sp}.gtf', 'w') as f, open(f'{out}/{sp}.fq', 'w') as q:
        for name, form in use[sp].items():
            ex = [(pos[name] + s, pos[name] + e) for s, e in models[name][form]]; at = f'gene_id "{name}"; transcript_id "{name}.1";'
            f.write(f'chr{sp}\texample\ttranscript\t{ex[0][0] + 1}\t{ex[-1][1]}\t.\t+\t.\t{at} reads "40";\n' + ''.join(f'chr{sp}\texample\texon\t{s + 1}\t{e}\t.\t+\t.\t{at}\n' for s, e in ex))
            r = ''.join(seq[s:e] for s, e in ex)
            for k in range(40): q.write(f'@{name}.{k}\n{r}\n+\n{"I" * len(r)}\n')
j = models['differ']['long']; open(f'{out}/truth.tsv', 'w').write(f'gene\ta_start\ta_end\ndiffer\t{pos["differ"] + j[0][1]}\t{pos["differ"] + j[1][0]}\n')
