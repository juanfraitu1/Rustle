#!/usr/bin/env python3
"""World of the missing-copy example (register 2478): synthetic gene families, one copy of each left out of the reference.

    make_world.py OUT_DIR [--seed 2478] [--n 3]

Per family A and B are in the reference; the third sequence is expressed but absent (genome.ref.fa lacks it,
genome.truth.fa has it). Scenarios, --n families each (famsim, bench/unmapped_rescue/synth_world.py):
  ABSENT@D   copy E = A + D substitutions (D = 0.005, 0.01, 0.02, 0.05), B = A + 1.5 D     80 reads per copy
  LOW        as ABSENT@0.05, but E has 15 reads                                           (too few for the call rule)
  ALLELE     H = A + 0.4 %: a second allele of A the reference lacks                       (a sequence, not a copy)
  NULL       A, B (2 %), C (3 %) all in the reference                                      (nothing missing)
OUT_DIR/genome.ref.fa (copy absent), genome.truth.fa (copy present), reads.E0.fq (HiFi-like, err 0.001), copies.tsv,
world.json (family -> scenario). Read names begin with the copy they come from."""
import argparse, os, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(here, '../../bench'), os.path.join(here, '../../bench/unmapped_rescue')]
from synth_world import build_world, _seeded

def specs(seed, n):
    plan = [(f'ABSENT@{d}', d, 80) for d in (0.005, 0.01, 0.02, 0.05) for _ in range(n)] + [('LOW', 0.05, 15)] * n + [('ALLELE', 0.004, 80)] * n + [('NULL', None, 80)] * n
    out = []
    for k, (sc, d, nr) in enumerate(plan):
        name = f'f{k:02d}'; rng = _seeded(seed, 'family', name); m = rng.randint(5, 10)
        exons = [rng.randint(100, 250)] + [rng.randint(90, 350) for _ in range(m - 2)] + [rng.randint(250, 800)]
        introns = [rng.randint(300, 2500) for _ in range(m - 1)]
        snp = lambda r: [{'op': 'snp', 'rate': r}]
        if sc == 'NULL': cp = [{'id': name + 'A'}, {'id': name + 'B', 'ops': snp(0.02)}, {'id': name + 'C', 'ops': snp(0.03)}]
        elif sc == 'ALLELE': cp = [{'id': name + 'A'}, {'id': name + 'B', 'ops': snp(0.03)}, {'id': name + 'H', 'in_reference': False, 'ops': snp(d)}]
        else: cp = [{'id': name + 'A'}, {'id': name + 'B', 'ops': snp(1.5 * d)}, {'id': name + 'E', 'in_reference': False, 'ops': snp(d), 'expression': nr}]
        out.append({'name': name, 'seed': seed * 1000 + k, 'scenario': sc, 'divergence_class': d or 0.0, 'background': {'source': 'random', 'length': 60000},
                    'template': {'source': 'synthetic', 'exons': exons, 'introns': introns}, 'copies': cp,
                    'reads': {'per_copy': 80, 'err': 0.001, 'indel': 0.0003, 'jitter': 30}})
    return out

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('out'); ap.add_argument('--seed', type=int, default=2478); ap.add_argument('--n', type=int, default=3); a = ap.parse_args()
    build_world(a.out, a.seed, log=lambda *x, **k: None, specs=specs(a.seed, a.n))
    for g in ('genome.ref.fa', 'genome.truth.fa'): subprocess.run(['samtools', 'faidx', os.path.join(a.out, g)], check=True)
    print(f'world {a.out}: {7 * a.n} families')
