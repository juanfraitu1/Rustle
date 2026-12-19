#!/usr/bin/env python3
"""S1-S5 of PREREG Amendment 4. usage: satscore.py [T]"""
import sys, os, csv, collections
T = float(sys.argv[1]) if len(sys.argv) > 1 else 0.23
SUF = os.environ.get('SAT_SUFFIX', 'sat')      # sat2 = the post-hoc variant of satposthoc.py
rd = lambda p: list(csv.DictReader(open(p.replace('.sat.tsv', f'.{SUF}.tsv')), delimiter='\t'))
lab = lambda c: 'sd_borne' if c == 'long' else 'no_unique_match' if c in ('none', 'skip_te') else 'skip' if c.startswith('skip') else 'own_diagonal'
for t, name in (('a1', 'S1 A119b'), ('or', 'S5 gorilla'), ('wtc1', '(WTC11)'), ('hg', '(HG002)')):
    v = [(float(r['share']), float(r['truth_frac']) >= 0.5) for r in rd(f'fam_{t}.sat.tsv')]
    tp = sum(x >= T and y for x, y in v); p = sum(x >= T for x, _ in v); n = sum(y for _, y in v)
    print(f'{name}: loci {len(v)}, in satellite (truth) {n}, called {p}: recall {tp / max(1, n):.3f} precision {tp / max(1, p):.3f}')
harm = [0, 0]
for t in ('wtc1', 'hg', 'a1', 'or', 'ptr'):
    sat = {r['locus'] for r in rd(f'fam_{t}.sat.tsv') if float(r['share']) >= T}
    is_sat = lambda r: r['a'] in sat and r['b'] in sat
    m = rd(f'fam_{t}.pairs.tsv')
    good = [r for r in m if lab(r['cls']) in ('sd_borne', 'own_diagonal')]; h = sum(map(is_sat, good)); harm[0] += h; harm[1] += len(good)
    to = [r for r in m if r['cls'] == 'skip_timeout']
    print(f"{t}: loci in an array {len(sat)}; S3 sd_borne / own_diagonal pairs turned satellite_array {h}/{len(good)} = {h / len(good):.4f}"
          + (f"; S2 timed-out pairs turned satellite_array {sum(map(is_sat, to))}/{len(to)} = {sum(map(is_sat, to)) / len(to):.3f}" if to else ''))
    src = next((p for p in (f'fam_{t}.sdscan.pairs.tsv', f'fam_{t}.sedefrows.pairs.tsv') if os.path.exists(p)), None)
    o = {(r['a'], r['b']): r for r in rd(src)}
    k4 = lambda r: 'satellite_array' if is_sat(r) else lab(r['cls'])
    same = sum(k4(r) == k4(o[r['a'], r['b']]) for r in m); old = sum(lab(r['cls']) == lab(o[r['a'], r['b']]['cls']) for r in m)
    print(f"   {'S4 ' if t == 'a1' else ''}same label from SD rows ({src.split('.')[1]}) as from nucmer, all pairs: {same / len(m):.3f} (three kinds: {old / len(m):.3f})")
print(f'S3 pooled {harm[0]}/{harm[1]} = {harm[0] / harm[1]:.4f}')
