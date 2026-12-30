#!/usr/bin/env python3
"""share_table.py FOLDER > tables/share.json: the runs of register row 2698 (FOLDER = r2693_copy_independence, sweep_one.py and sweep.py, planted amounts, mean of 20 draws).
set -> [[correlation, error shared equally, error by clear reads, error by clear reads repeated (EM), copies with ties], ...]"""
import glob, json, re, sys
out = {}
for arm in ('psame', 'pother'):
    v = {}
    for f in glob.glob(f'{sys.argv[1]}/sweep.{arm}.0.txt') + glob.glob(f'{sys.argv[1]}/one.0.*.txt') * (arm == 'psame'):
        t = open(f).read(); assert f'{arm}, planted amounts' in t, f
        for l in t.splitlines():
            m = re.match(r'\s+(\d\.\d\d)  (\S+) (\S+) (\S+) (\S+)  (\S+)%  (\d+) (\d+)  (\d+)$', l)
            if m:
                r = [float(m[1]), *map(float, m.group(2, 3, 4)), int(m[9])]; assert v.setdefault(r[0], r) == r, (f, r)
    assert sorted(v) == [0, .25, .5, .75, .95], (arm, sorted(v)); out[arm] = [v[k] for k in sorted(v)]
print(json.dumps(out))
