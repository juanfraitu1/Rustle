#!/usr/bin/env python3
"""build.py OUT_DIR : the 28 served files of "Primary choice versus PSVs" from ../tables and src.html (standard library only)."""
import sys, shutil, pathlib
H = pathlib.Path(__file__).resolve().parent; T = H.parent / 'tables'; O = pathlib.Path(sys.argv[1]); O.mkdir(parents=True, exist_ok=True)
s = (H / 'src.html').read_bytes()
for mark, f in ((b'/*DATA*/', 'page.json'), (b'/*HIST*/', 'hist.json')):
    assert s.count(mark) == 1, mark; s = s.replace(mark, (T / f).read_bytes())
(O / 'index.html').write_bytes(s)
data = [f'dots_{x}_{i}.csv' for x in 'ABH' for i in range(8)] + [f'reads_{x}.json' for x in 'ABH']
for f in data: shutil.copyfile(T / f, O / f)            # the page fetches these; they are tables already
print(len(data) + 1, 'files in', O)
