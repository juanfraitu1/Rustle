#!/usr/bin/env python3
"""Score the bootstrap of the copies labels against planted truth, by unit (row 2138).

    boot_score.py PLANT_DIR SCENARIO LABELLED.gtf LABELLED.em.boot.tsv [--tsv OUT]

A unit is CALLED when one of its copies carries a transcript labelled expressed or shared (label_score.py's rule). Under
an arm (column p_keep = every count resampled, p_keep_tied = tied reads only) and a threshold t, a transcript keeps its
label only when its locus has p >= t. Prints, per arm, called expressed / silent units today and at t = 0.95, and the
AUC of the unit's p (the highest t at which it is still called) between called expressed and called silent units."""
import sys, os, re, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import score as S, label_score as LS
GRID = [i / 20 for i in range(21)]

def main():
    d, sc, gtf, boot = sys.argv[1:5]; out = sys.argv[sys.argv.index('--tsv') + 1] if '--tsv' in sys.argv else None
    truth, planted, fam = S.load_plan(d, sc)
    creads = collections.Counter()
    for t, n in planted.items(): creads[truth[t][3]] += n
    U = {l.split('\t')[1]: l.split('\t')[3] for l in list(open(f'{d}/units.tsv'))[1:]}
    units = collections.defaultdict(set)
    for g in creads: units[U[g]].add(g)
    uexp = {u for u, gs in units.items() if any(creads[g] > 0 for g in gs)}
    P = {}
    for l in list(open(boot))[1:]:
        f = l.rstrip('\n').split('\t'); P[f[0]] = (float(f[5]), float(f[6]))
    st, loc = {}, {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'transcript':
            t = re.search(r'transcript_id "([^"]+)"', f[8]); s = re.search(r'copies_status "([^"]+)"', f[8]); g = re.search(r'gene_id "([^"]+)"', f[8])
            if t and s: st[t.group(1)] = s.group(1); loc[t.group(1)] = g.group(1)
    tool = S.load_gtf(gtf)
    def called(arm, t):
        s2 = {x: (v if v == 'homology_only' or P.get(loc[x], (0, 0))[arm] >= t else 'homology_only') for x, v in st.items()}
        cl = LS.copy_labels(truth, tool, s2)
        return {u for u, gs in units.items() if any(cl.get(g) in ('expressed', 'shared') for g in gs)}
    rows = {}
    for arm, name in ((0, 'all'), (1, 'tied')):
        C = [called(arm, t) for t in GRID]; up = {u: max(t for t, c in zip(GRID, C) if u in c) for u in C[0]}
        e = [up[u] for u in C[0] if u in uexp]; s = [up[u] for u in C[0] if u not in uexp]
        auc = (sum((a > b) + 0.5 * (a == b) for a in e for b in s) / (len(e) * len(s))) if e and s else float('nan')
        c95 = C[GRID.index(0.95)]
        print(f'{sc} arm {name}: today called expressed {len(e)} / silent {len(s)}; at 0.95 expressed {len(c95 & uexp)} / silent {len(c95 - uexp)}; AUC {auc:.3f}')
        for u in C[0]: rows.setdefault(u, [u, 'expressed' if u in uexp else 'silent'])[2:] += [up[u]]
    if out:
        with open(out, 'w') as w:
            w.write('unit\ttruth\tp_all\tp_tied\n')
            for r in rows.values(): w.write('\t'.join(map(str, r)) + '\n')

if __name__ == '__main__':
    main()
