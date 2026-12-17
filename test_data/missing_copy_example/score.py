#!/usr/bin/env python3
"""Score the missing-copy example: score.py OUT_DIR (after run.sh). Per family and reference (ref = copy absent, truth =
copy present): placed sequences there, whether one is the absent copy's (>= 0.8 of its cluster reads come from it: truth
from read names, used for scoring only), its `call`, hallmarks, and the share of the absent copy's reads now on a placed
sequence. Then one line per scenario."""
import sys, os, csv, gzip, json, collections
csv.field_size_limit(1 << 40)
fam = lambda q: q.split('|')[0][:-1]; src = lambda q: q.split('|')[0]

def arm(out, a, absent):
    p = f'{out}/{a}/x.placed'; rows = {}
    if not os.path.exists(p + '.tsv'): return rows, collections.Counter()
    C = list(csv.DictReader(open(p + '.calls.tsv'), delimiter='\t')); T = {r['contig']: r for r in csv.DictReader(open(p + '.tsv'), delimiter='\t')}
    for i, c in enumerate(C):
        t = T.get(f'PLACED_{i}')
        if not t: continue
        names = c['read_names'].split(','); f = collections.Counter(map(fam, names)).most_common(1)[0][0]
        k = collections.Counter(map(src, names)); own = f in absent and k[absent[f]] >= 0.8 * len(names)
        rows.setdefault(f, []).append(dict(t, own=own))
    on = collections.Counter(); r = csv.DictReader(gzip.open(p + '.reads.tsv.gz', 'rt'), delimiter='\t')
    for x in r:
        if x['contig'].startswith('PLACED_') and src(x['read']) in absent.values(): on[fam(x['read'])] += 1
    return rows, on

def main(out):
    W = json.load(open(f'{out}/world.json')); absent = {}; nreads = collections.Counter()
    for l in list(open(f'{out}/copies.tsv'))[1:]:
        c, f, *_, inref = l.rstrip('\n').split('\t')
        if inref == 'False': absent[f] = c
    for l in open(f'{out}/reads.E0.fq'):
        if l.startswith('@') and '|' in l: nreads[l[1:].split('|')[0]] += 1
    print('family\tscenario\treference\tplaced\tcalled_absent_copy\tcall\tsubkb\tequidistance\tclip_excess\trule_c\tabsent_reads_on_placed')
    S = collections.defaultdict(lambda: collections.Counter())
    for a in ('ref', 'truth'):
        rows, on = arm(out, a, absent)
        for f in sorted(W):
            sc = W[f]; R = rows.get(f, []); own = [r for r in R if r['own']]; o = own[0] if own else {}
            share = on[f] / nreads[absent[f]] if f in absent else 0
            print('\t'.join(map(str, (f, sc, a, len(R), int(bool(own)), o.get('call', '.'), o.get('subkb', '.'), o.get('equidistance', '.'), o.get('clip_excess', '.'), o.get('rule_c', '.'), f'{share:.2f}' if f in absent else '.'))))
            s = S[(sc, a)]; s['n'] += 1; s['called'] += bool(own); s['other'] += len(R) - len(own); s['rule_c'] += o.get('rule_c') == 'yes'; s['moved'] += share
    print('\nscenario\treference\tfamilies\tabsent copy called\tother placed sequences\trule_c yes\tmean share of absent-copy reads on a placed sequence')
    for (sc, a), s in sorted(S.items()): print(f"{sc}\t{a}\t{s['n']}\t{s['called']}\t{s['other']}\t{s['rule_c']}\t{s['moved'] / s['n']:.2f}")

if __name__ == '__main__': main(sys.argv[1])
