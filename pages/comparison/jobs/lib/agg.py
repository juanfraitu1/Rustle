#!/usr/bin/env python3
"""agg.py: gffcompare class codes per assembly, from the .tmap files of $PAGES_RUNS/score/ID/g{1,2,3} and score/ID/cat/g{1,3}.
Output ../../tables/classes/counts.json: sample -> arm -> {"code|multi" or "code|mono": n}. In the guided arms '=' is split into '=g' (the matched
intron chain is in the guide) and '=h' (a hidden transcript: not in the guide)."""
import sys, os, re, gzip, hashlib, json, collections, glob
from multiprocessing import Pool
J = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); RUNS = os.environ['PAGES_RUNS']; OUT = J + '/../tables/classes/counts.json'
op = lambda p: gzip.open(p, 'rt') if p.endswith('.gz') else open(p)
chain = lambda e: tuple((e[i][1], e[i + 1][0] - 1) for i in range(len(e) - 1))
hidden = lambda g: int(hashlib.md5(g.encode()).hexdigest()[-1], 16) < 5
def load(path):
    T = {}
    for l in op(path):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        t = re.search(r'transcript_id "([^"]*)"', f[8]).group(1)
        T.setdefault(t, (f[0], f[6], []))[2].append((int(f[3]), int(f[4])))
    for v in T.values(): v[2].sort()
    return T
def tmap(p, hid=None):
    c = collections.Counter()
    with open(p) as fh:
        next(fh)
        for l in fh:
            f = l.split('\t', 6); code = f[2]; k = 'mono' if f[5] == '1' else 'multi'
            if code == '=' and hid is not None: code = '=h' if f[1] in hid else '=g'
            c[code + '|' + k] += 1
    return dict(c)
def one(row):
    sid, _, _, _, ref, g = row
    R = load(ref); G = load(g + '.guide_decoy.gtf')
    gui = {(c, s, chain(e)) for t, (c, s, e) in G.items() if len(e) > 1 and not t.startswith('DECOY_')}; gid = {t for t in G if not t.startswith('DECOY_')}
    # hidden reference transcripts: multi-exon = intron chain absent from the guide; single-exon = transcript absent from the guide
    hid = {t for t, (c, s, e) in R.items() if ((c, s, chain(e)) not in gui if len(e) > 1 else t not in gid)}
    nh = len({(c, s, chain(e)) for t, (c, s, e) in R.items() if len(e) > 1 and t in hid})
    out = {}; d = RUNS + '/score/%s/' % sid
    for k in ('g1', 'g3', 'g2'):
        for p in sorted(glob.glob(d + k + '/cmp.*.tmap')):
            arm = os.path.basename(p)[4:-9]
            if arm in out: continue
            out[arm] = tmap(p, hid if k == 'g2' else None)
    # the same unguided assemblies against the CAT annotation (cat/score.sbatch); guided arms have no CAT run (their guides are RefSeq)
    cat = {os.path.basename(p)[4:-9]: tmap(p) for k in ('g3', 'g1') for p in sorted(glob.glob(d + 'cat/' + k + '/cmp.*.tmap'))}
    assert len(cat) == 6, (sid, sorted(cat)); cref = len(load(RUNS + '/cat/ref/%s.gtf' % row[1]))
    return sid, out, cat, dict(cat_ref=cref, ref=len(R), ref_multi_chains=len({(c, s, chain(e)) for c, s, e in R.values() if len(e) > 1}), guide=len(gid), hidden_chains=nh, hidden_tx=len(hid))
if __name__ == '__main__':
    rows = [os.path.expandvars(l.rstrip('\n')).split('\t') for l in open(J + '/samples.tsv')]; os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with Pool(6) as p: res = p.map(one, rows)
    json.dump({s: dict(a=o, c=c, g=g) for s, o, c, g in res}, open(OUT + '.tmp', 'w')); os.replace(OUT + '.tmp', OUT)
    for s, o, c, g in res: print(s, g, {a: sum(v.values()) for a, v in o.items()}, 'CAT', {a: sum(v.values()) for a, v in c.items()})
